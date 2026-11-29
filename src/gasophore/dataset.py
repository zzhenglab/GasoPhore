"""Read versioned research tables and resolve a single prepared crystal and condition."""
import csv
import gzip
import json
import sysconfig
from functools import lru_cache
from pathlib import Path


def data_directory(path=None):
    if path is not None:
        candidates = [Path(path)]
    else:
        candidates = [Path(__file__).resolve().parents[2] / "data",
                      Path(sysconfig.get_path("data")) / "share/gasophore/data",
                      Path(sysconfig.get_path("data", scheme=sysconfig.get_preferred_scheme("user"))) / "share/gasophore/data"]
    for directory in candidates:
        if (directory / "adsorption.csv.gz").is_file():
            return directory.resolve()
    raise FileNotFoundError("Supply the data directory from the GasoPhore release.")


def read_table(directory, name):
    path = Path(directory) / name
    stream = gzip.open(path, "rt", encoding="utf-8", newline="") if path.suffix == ".gz" else path.open(encoding="utf-8", newline="")
    with stream:
        return list(csv.DictReader(stream))


def read_reference(directory, name):
    return json.loads((Path(directory) / name).read_bytes())


@lru_cache(maxsize=4)
def indices(directory):
    materials = {r["material_id"]: r for r in read_table(directory, "frameworks.csv.gz")}
    measurements = {}
    for row in read_table(directory, "adsorption.csv.gz"):
        key = row["material_id"], row["gas"], int(row["pressure_Pa"]), float(row["temperature_K"])
        if key in measurements:
            raise ValueError(f"Ambiguous protocol for {key}")
        measurements[key] = row
    return materials, measurements


def inventory(material_id, gas, pressure_Pa, temperature_K=298.0, data=None):
    materials, measurements = indices(data_directory(data))
    key = material_id, gas, pressure_Pa, temperature_K
    if key not in measurements:
        raise KeyError(f"No registered short trajectory for {key}")
    row = measurements[key]
    host = materials[material_id]
    admitted = row["chemically_admitted"] == "True"
    returned = row["native_status"] == "returned"
    status = ("charge_hold" if not admitted else row["native_status"] if not returned
              else "precision_pass" if row["precision_pass"] == "True" else "precision_hold")
    return {"material_id":material_id, "material_name":host["material_name"], "source_doi":host["source_doi"],
            "prepared_cif_sha256":host["prepared_cif_sha256"], "gas":gas, "temperature_K":temperature_K,
            "pressure_Pa":pressure_Pa, "status":status, "seed":int(row["seed"]),
            "absolute_loading_mmol_g":float(row["absolute_loading_mmol_g"]) if returned and admitted else None,
            "confidence_halfwidth_mmol_g":float(row["confidence_halfwidth_mmol_g"]) if returned and admitted else None}
