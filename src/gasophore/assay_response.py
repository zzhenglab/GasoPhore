"""Integrate a finite source, dissolved analyte and normalized purified-enzyme response."""
import json
import math

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.special import expit


def positive(value, name):
    if type(value) not in (float, int) or not math.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be finite and positive")
    return float(value)


def concentration(t, initial, release, loss):
    # Use the repeated-root limit and avoid overflow for either ordering of rates.
    delta = abs(release - loss)
    if not delta:
        return initial * release * t * math.exp(-loss * t)
    return initial * release * math.exp(-min(release, loss) * t) * -math.expm1(-delta * t) / delta


def activity(c, half, slope):
    return float(expit(slope * (math.log(c) - math.log(half)))) if c > 0 else 0.


def simulate(protocol_bytes, reference_bytes):
    params, reference = (json.loads(b) for b in (protocol_bytes, reference_bytes))
    if params.get("kind") != "hypothetical_closed_assay" or reference.get("species") != "NO":
        raise ValueError("This protocol compares hypothetical NO inputs to a purified-enzyme calibration")
    initial, loss_half, end = [positive(params[k], k) for k in
                                ("initial_equivalent_nM", "aqueous_loss_half_time_min", "observation_time_min")]
    half_times = [positive(x, "release half-time") for x in params["release_half_times_min"]]
    fits = reference["assay_fits"]
    if not 1 <= len(set(half_times)) == len(half_times) <= 12 or not 1 <= len(fits) <= 8:
        raise ValueError("Supply distinct release scenarios and at least one calibration")
    if len({x["id"] for x in fits}) != len(fits) or any(not f.get("source") or not f.get("locator") for f in fits):
        raise ValueError("Each assay calibration needs a unique ID and source locator")
    curves = [(positive(f["half_response_nM"], "half response"), positive(f["hill_exponent"], "Hill exponent")) for f in fits]
    loss = math.log(2) / loss_half
    times = np.linspace(0, end, 241)
    rows = []
    for half_time in half_times:
        release = math.log(2) / half_time

        def rhs(t, state):
            reservoir, dissolved = state[:2]
            return [-release * reservoir, release * reservoir - loss * dissolved, loss * dissolved,
                    *[activity(dissolved, half, slope) for half, slope in curves]]

        sol = solve_ivp(rhs, (0, end), [initial, 0., 0., *([0.] * len(fits))],
                        method="LSODA", t_eval=times, rtol=1e-9, atol=1e-11)
        if not sol.success or not np.isfinite(sol.y).all():
            raise ValueError("Integration did not reach the assay endpoint")
        reservoir, dissolved, consumed = sol.y[:3]
        def exact(t):
            return concentration(t, initial, release, loss)
        analytic = np.array([exact(t) for t in times])
        drift = float(np.max(np.abs(reservoir + dissolved + consumed - initial)))
        err = float(np.max(np.abs(dissolved - analytic)))
        checks = {}
        for fit, (half, slope), series in zip(fits, curves, sol.y[3:]):
            value = quad(lambda t: activity(exact(t), half, slope), 0, end, epsabs=1e-9)[0]
            checks[fit["id"]] = abs(float(series[-1]) - value)
        if drift > initial * 1e-7 or err > initial * 1e-7 or max(checks.values()) > 1e-7 * max(end, 1):
            raise ValueError("Independent mass, concentration or product check failed")
        rows.append({"release_half_time_min": half_time, "dissolved_nM": dissolved.tolist(),
                     "normalized_product_min": {fit["id"]: s.tolist() for fit, s in zip(fits, sol.y[3:])},
                     "exposure_nM_min": float(consumed[-1])/loss, "mass_residual_nM": drift,
                     "max_concentration_error_nM": err, "quadrature_error_min": checks})
    return {"kind": params["kind"], "time_min": times.tolist(), "rows": rows,
            "assay_fits": fits, "exposure_infinite_nM_min": initial/loss,
            "product_unit": "minutes at the corresponding assay maximum, basal activity subtracted",
            "assumptions": "First-order source and lumped aqueous loss, instantaneous quasi-steady enzyme response and stable product. Rates and input are scenario quantities."}
