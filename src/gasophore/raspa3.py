"""Read single-component absolute loading from RASPA 3.0.24 output."""
import math
import re
from statistics import mean, stdev
from .common import require


def absolute_loading(report, text, framework, component, temperature_K, pressure_Pa, seed):
    require(report["version"] == "3.0.24" and report["seed"] == seed, "RASPA version or seed mismatch")
    init = report["initialization"]
    require(set(init["components"]) == {framework, component} and framework != component,
            "Expected one host and one adsorbate")
    state = init["initialConditions"]
    require(state["temperature"] == temperature_K and state["pressure"] == pressure_Pa,
            "Unexpected thermodynamic conditions")
    require("Simulation finished!" in text, "Incomplete RASPA output")
    sections = re.split(r"(?m)^Loadings\s*\n=+\s*\n", text)
    require(len(sections) == 2, "Expected one final loadings section")
    match = re.match(r"\s*Component 0 \(" + re.escape(component) + r"\)\s*\n"
                     r"((?:[ \t]*Block\[\s*\d+\]\s+\S+[ \t]*\r?\n)+)", sections[1])
    require(match is not None, "Expected absolute-loading blocks for the selected component")
    blocks = re.findall(r"Block\[\s*(\d+)\]\s+(\S+)", match[1])
    require([int(i) for i, _ in blocks] == list(range(len(blocks))) and len(blocks) >= 2,
            "Missing or duplicate block indices")
    mass = init["components"][framework]["mass"]
    require(math.isfinite(mass) and mass > 0, "Invalid framework mass")
    values = [float(v) * 1000 / mass for _, v in blocks]
    matches = re.findall(r"Abs\. loading average\s+(\S+)\s+\+/-\s+(\S+) \[mol/kg-framework\]", sections[1])
    require(len(matches) == 1, "Expected one absolute mol/kg-framework summary")
    loading, confidence = map(float, matches[0])
    require(all(math.isfinite(x) and x >= 0 for x in [loading, confidence, *values]),
            "Invalid absolute loading or uncertainty")
    require(math.isclose(mean(values), loading, rel_tol=3e-6, abs_tol=1e-10),
            "Block values and reported mass loading disagree")
    return dict(absolute_loading_mmol_g=loading, block_values_mmol_g=values,
                block_standard_error_mmol_g=stdev(values) / math.sqrt(len(values)),
                engine_confidence_halfwidth_mmol_g=confidence,
                scope="Block statistics only; stationarity, effective sample size and applicability require review.")
