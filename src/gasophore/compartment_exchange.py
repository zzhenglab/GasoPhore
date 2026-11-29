"""Finite two-phase exchange with explicit partition and sample-removal conventions."""
from hashlib import sha256
import json
from math import isfinite

import numpy as np
import scipy
from scipy.integrate import solve_ivp


MODEL = "finite-two-phase-exchange/1"
UNITS = {"time": "min", "volume": "mL", "amount": "umol", "conductance": "mL/min"}


def _number(value, name, *, positive=False):
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not isfinite(value):
        raise ValueError(f"{name} must be a finite number")
    if value < 0 or (positive and value == 0):
        raise ValueError(f"{name} must be {'positive' if positive else 'nonnegative'}")
    return float(value)


def simulate(raw):
    """Read one complete protocol; return phase amounts and withdrawn sample inventory."""
    if not isinstance(raw, bytes) or len(raw) > 1_000_000:
        raise ValueError("Supply one bounded protocol artifact as bytes")
    protocol = json.loads(raw)
    required = {"schema", "species", "evidence_basis", "source", "specimen", "units", "boundary",
                "phase_volumes", "initial_amounts", "partition_ratio_a_over_b", "conductance",
                "parameter_sources", "time_points", "sampling"}
    if not isinstance(protocol, dict) or set(protocol) != required:
        raise ValueError("Protocol fields differ from the finite-exchange contract")
    if protocol["schema"] != MODEL or protocol["units"] != UNITS:
        raise ValueError("Use the registered schema and explicit min, mL and umol basis")
    if protocol["boundary"] != "closed_with_blank_replacement":
        raise ValueError("This instrument uses two finite phases and blank sample replacement")
    if protocol["evidence_basis"] not in {"synthetic_control", "specified_scenario", "source_parameterized"}:
        raise ValueError("Declare whether parameters are synthetic, specified or source-derived")
    if not all(isinstance(protocol[k], str) and protocol[k].strip() for k in ("species", "source")):
        raise ValueError("A species identity and source locator are required")
    if protocol["specimen"] is not None and not isinstance(protocol["specimen"], str):
        raise ValueError("Specimen must be a source identifier or null")
    ps = protocol["parameter_sources"]
    parameters = {"phase_volumes", "initial_amounts", "partition_ratio_a_over_b", "conductance", "sampling"}
    if not isinstance(ps, dict) or set(ps) != parameters or not all(isinstance(v, str) and v.strip() for v in ps.values()):
        raise ValueError("Each physical input needs its source or scenario declaration")
    if any("gcmc" in ps[k].lower() for k in ("conductance", "sampling")):
        raise ValueError("Equilibrium GCMC does not supply a transfer coefficient or sampling protocol")
    volumes, amounts = protocol["phase_volumes"], protocol["initial_amounts"]
    if not isinstance(volumes, dict) or not isinstance(amounts, dict) or set(volumes) != {"a", "b"} or set(amounts) != {"a", "b"}:
        raise ValueError("Supply the volume and initial amount for each of phases a and b")
    va, vb = (_number(volumes[k], f"volume {k}", positive=True) for k in ("a", "b"))
    state = np.array([_number(amounts[k], f"amount {k}") for k in ("a", "b")])
    total = float(state[0]) + float(state[1])
    if not isfinite(total) or total <= 0:
        raise ValueError("A finite nonzero initial tracer inventory is required")
    partition = _number(protocol["partition_ratio_a_over_b"], "partition ratio", positive=True)
    conductance = _number(protocol["conductance"], "conductance")
    time_points = protocol["time_points"]
    if not isinstance(time_points, list) or not 2 <= len(time_points) <= 4096:
        raise ValueError("Supply between 2 and 4096 requested times")
    times = [_number(t, "time") for t in time_points]
    if times[0] != 0 or any(b <= a for a, b in zip(times, times[1:])):
        raise ValueError("Requested times must start at zero and increase strictly")
    sampling = protocol["sampling"]
    if not isinstance(sampling, list) or len(sampling) > 64:
        raise ValueError("Supply at most 64 sampling events")
    events = {}
    for event in sampling:
        if not isinstance(event, dict) or set(event) != {"time", "volume_removed"}:
            raise ValueError("Each sample has a time and a removed phase-b volume")
        t = _number(event["time"], "sample time", positive=True)
        volume = _number(event["volume_removed"], "sample volume", positive=True)
        if t > times[-1] or volume > vb or t in events:
            raise ValueError("Sample times must be unique within the experiment and volumes must fit phase b")
        events[t] = volume
    # J = g*(C_a/K - C_b), where K = C_a/C_b at equilibrium.
    capacity_a = partition * va
    if not isfinite(capacity_a) or capacity_a <= 0 or not isfinite(capacity_a + vb):
        raise ValueError("Phase capacity exceeds the finite numerical range")
    if not all(isfinite(float(n) / volume) for n, volume in zip(state, (va, vb), strict=True)):
        raise ValueError("Initial concentration exceeds the finite numerical range")
    rates = np.array([conductance / capacity_a, conductance / vb])
    if not np.isfinite(rates).all() or float(rates.sum()) * times[-1] > 100_000:
        raise ValueError("Transfer scale exceeds the validated bounded execution range")
    operator = np.array([[-rates[0], rates[1]], [rates[0], -rates[1]]])
    removed = 0.0
    output = []
    native_intervals = []
    sampling_records = []
    start = 0.0
    boundaries = sorted(set(events) | {times[-1]})
    for end in boundaries:
        current_times = [t for t in times if start <= t <= end]
        requested = sorted(set(current_times) | {start, end})
        result = solve_ivp(lambda t, y: operator @ y, (start, end), state, t_eval=requested,
                           method="Radau", jac=operator, rtol=1e-9, atol=total * 1e-12)
        if not result.success or result.y.shape != (2, len(requested)) or not np.isfinite(result.y).all():
            raise ValueError("Native solver did not return a complete finite trajectory")
        if float(result.y.min()) < -total * 1e-10:
            raise ValueError("Native solver produced negative inventory")
        native_intervals.append({"start_min": start, "end_min": end, "rhs_evaluations": result.nfev,
                                 "jacobian_evaluations": result.njev, "linear_factorizations": result.nlu})
        for index, t in enumerate(requested):
            if t not in current_times or (output and t == start):
                continue
            a, b = map(float, result.y[:, index])
            output.append({"time_min": t, "phase_a_umol": a, "phase_b_umol": b,
                           "phase_a_umol_per_mL": a / va, "phase_b_umol_per_mL": b / vb,
                           "previously_removed_umol": removed, "accounted_umol": a + b + removed,
                           "sample_phase": "before_withdrawal" if t in events else "continuous"})
        state = result.y[:, -1].copy()
        if end in events:
            loss = float(state[1]) * events[end] / vb
            before = float(state[1])
            state[1] -= loss
            removed += loss
            sampling_records.append({"time_min": end, "sample_volume_mL": events[end], "sample_umol": loss,
                                     "phase_b_before_umol": before, "phase_b_after_umol": float(state[1]),
                                     "removed_total_umol": removed})
        start = end
    mass_error = max(abs(row["accounted_umol"] - total) for row in output)
    mass_error = max(mass_error, abs(float(state.sum()) + removed - total))
    if mass_error / total > 1e-8:
        raise ValueError("The complete inventory failed mass conservation")
    rate = float(rates.sum())
    return {"model": MODEL, "protocol_sha256": sha256(raw).hexdigest(), "species": protocol["species"],
            "evidence_basis": protocol["evidence_basis"], "source": protocol["source"], "specimen": protocol["specimen"],
            "parameter_sources": ps, "boundary": protocol["boundary"], "units": UNITS,
            "partition_definition": "K = phase-a concentration / phase-b concentration at equilibrium",
            "flux_definition": "J_a_to_b = conductance*(C_a/K - C_b)",
            "engine": {"package": "SciPy", "version": scipy.__version__, "solver": "Radau", "rtol": 1e-9,
                       "atol_umol": total * 1e-12},
            "uninterrupted_relaxation_time_min": 1 / rate if rate else None,
            "uninterrupted_equilibrium_phase_b_fraction": vb / (partition * va + vb) if rate else None,
            "rows": output, "sampling_events": sampling_records, "native_intervals": native_intervals,
            "final_after_sampling": {"phase_a_umol": float(state[0]), "phase_b_umol": float(state[1]),
                                     "removed_umol": removed, "accounted_umol": float(state.sum()) + removed},
            "max_mass_balance_error_umol": mass_error,
            "scope": "Two well-mixed finite phases, linear reversible transfer and constant volumes. Sampling removes phase-b solute and replaces the volume with blank carrier. This model receives its transfer parameters explicitly."}
