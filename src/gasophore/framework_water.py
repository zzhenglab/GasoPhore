"""Reweight deposited water macrostates at a specified vapor fugacity."""
from bisect import bisect_left
import csv
import hashlib
import io
import json
import math
from statistics import mean, stdev
from zipfile import ZipFile

import gemmi


# NIST reports these masses for the simulated cells, including the ZIF-8 supercell.
HOSTS = {"CuBTC": ("CuBTC", "cubtc", 9677.91, 4), "ZIF-8": ("ZIF8", "zif8", 21846.91, 6)}
K_B_J_PER_K = 1.380649e-23


def population_mean(particle_counts, log_probabilities, log_activity_change):
    """Evaluate the tilted distribution in log space, with arbitrary normalization."""
    if list(particle_counts) != list(range(len(log_probabilities))) or len(log_probabilities) < 2:
        raise ValueError("A complete consecutive particle-number grid starting at zero is required")
    weights = [value + n * log_activity_change for n, value in enumerate(log_probabilities)]
    if not all(math.isfinite(v) for v in weights):
        raise ValueError("Every log weight must be finite")
    maximum = max(weights)
    probabilities = [math.exp(value - maximum) for value in weights]
    return math.fsum(n * p for n, p in enumerate(probabilities)) / math.fsum(probabilities)


def bracket(values, amounts, point):
    upper = bisect_left(values, point)
    if upper < len(values) and point == values[upper]:
        return amounts[upper]
    if upper == 0 or upper == len(values):
        raise ValueError("Requested fugacity lies outside the source adsorption branch")
    lo, hi = values[upper - 1], values[upper]
    return amounts[upper - 1] + (amounts[upper] - amounts[upper - 1]) * (point - lo) / (hi - lo)


def measure(source_bytes, host, temperature_K, fugacity_Pa):
    """Compare full-ensemble reweighting to the dilute portion of the source AIF."""
    if host not in HOSTS or temperature_K != 300:
        raise ValueError("Choose CuBTC or ZIF-8 at the registered temperature of 300 K")
    if type(fugacity_Pa) not in (float, int) or not 10 <= fugacity_Pa <= 100:
        raise ValueError("The validated dilute comparison covers fugacities from 10 to 100 Pa")
    folder, stem, mass, repeats = HOSTS[host]
    prefix = f"H2O_{folder}/h2o_{stem}.300K."
    with ZipFile(io.BytesIO(source_bytes)) as archive:
        metadata = json.loads(archive.read(prefix + "metadata.json"))
        if (metadata["temperature"] != temperature_K or metadata["temperature_units"] != "K"
                or metadata["z_units"] != "PER-ANG3"):
            raise ValueError("The source temperature or activity units differ from the request")
        # With fugacity in Pa, f/(kT) has units of m^-3. Convert to particles per A^3.
        log_activity_change = math.log(fugacity_Pa * 1e-30 / (K_B_J_PER_K * temperature_K)) - metadata["lnz"]
        loadings = []
        for index in range(repeats):
            source = archive.read(f"{prefix}c{index}.csv").decode("ascii")
            rows = list(csv.DictReader(io.StringIO(source)))
            counts = [int(row["N"]) for row in rows]
            log_pi = [float(row["lnPi(N)"]) for row in rows]
            occupancy = population_mean(counts, log_pi, log_activity_change)
            loadings.append(occupancy * 1000 / mass)
        aif = gemmi.cif.read_string(archive.read(f"AIF/h2o_{stem}_300K.aif").decode("ascii")).sole_block()
        if (aif.find_value("_adsnt_material_id") != host or aif.find_value("_units_fugacity") != "PA"
                or aif.find_value("_units_loading") != "MOL-PER-KiloGM"
                or float(aif.find_value("_exptl_temperature")) != temperature_K):
            raise ValueError("AIF identity, units or temperature mismatch")
        pressure, amount, uncertainty = ([float(v) for v in aif.find_values(tag)] for tag in
            ("_adsorp_fugacity", "_adsorp_amount", "_adsorp_amount_uncertainty"))
        if not pressure or len(pressure) != len(amount) or len(amount) != len(uncertainty) or any(
                b <= a for a, b in zip(pressure, pressure[1:])):
            raise ValueError("A complete, increasing adsorption-branch fugacity grid is required")
        reference = bracket(pressure, amount, fugacity_Pa)
        quoted = bracket(pressure, uncertainty, fugacity_Pa)
    average = mean(loadings)
    difference = abs(average - reference)
    return dict(material=host, fluid="SPC/E water", temperature_K=temperature_K,
                fugacity_Pa=fugacity_Pa, basis="mol per kg of dry simulated framework",
                source="NIST GC-TMMC particle-number distributions and adsorption-branch AIF",
                source_sha256=hashlib.sha256(source_bytes).hexdigest(), model_cell_mass_Da=mass,
                replicate_loadings_mol_kg=loadings, mean_mol_kg=average, replicate_sd_mol_kg=stdev(loadings),
                source_aif_mol_kg=reference, quoted_aif_uncertainty_mol_kg=quoted,
                relative_difference=difference / reference, passes_registered_tolerance=difference <= max(
                    0.03 * reference, 3 * quoted))
