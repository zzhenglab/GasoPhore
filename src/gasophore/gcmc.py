"""Prepare and optionally execute a registered RASPA 3.0.24 short-inventory protocol."""
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from .dataset import data_directory, indices
from .raspa3 import absolute_loading


def prepare(material_id, gas, pressure_Pa, destination, *, seed=None, data=None):
    directory = data_directory(data)
    hosts, records = indices(directory)
    row = records[(material_id, gas, pressure_Pa, 298.0)]
    host = hosts[material_id]
    if row["chemically_admitted"] != "True":
        raise ValueError("This charge preparation failed physical admission.")
    seed = int(row["seed"]) if seed is None else seed
    if type(seed) is not int or not 0 < seed < 2**31:
        raise ValueError("Supply a positive integer seed below 2^31.")
    dest = Path(destination).resolve()
    if dest.exists():
        raise FileExistsError(f"Choose a new run directory: {dest.name}")
    dest.parent.mkdir(parents=True, exist_ok=True)
    cycles = int(row["production_cycles"])
    simulation = dict(SimulationType="MonteCarlo", NumberOfCycles=cycles,
        NumberOfInitializationCycles=int(row["initialization_cycles"]), PrintEvery=cycles, RandomSeed=seed,
        Systems=[dict(Type="Framework", Name="host", NumberOfUnitCells=[int(host["repeat_"+a]) for a in "abc"],
                      ExternalTemperature=298.0, ExternalPressure=pressure_Pa, ChargeMethod="Ewald", UseChargesFrom="CIF_File")],
        Components=[dict(Name=gas, FugacityCoefficient=1.0, IdealGasRosenbluthWeight=1.0, TranslationProbability=0.5,
                         RotationProbability=0.5, SwapProbability=1.0, CreateNumberOfMolecules=0)])
    with ZipFile(directory/"raspa-inputs.zip") as archive, TemporaryDirectory(dir=dest.parent) as tmp:
        run = Path(tmp)/"run"
        run.mkdir()
        cif = archive.read("hosts/"+material_id+".cif")
        ff = archive.read("models/"+row["force_field"]+".json")
        if sha256(cif).hexdigest() != host["prepared_cif_sha256"] or "ff_"+sha256(ff).hexdigest()[:12] != row["force_field"]:
            raise ValueError("The prepared crystal or force field differs from the registered measurement.")
        (run/"host.cif").write_bytes(cif)
        (run/"force_field.json").write_bytes(ff)
        (run/(gas+".json")).write_bytes(archive.read("models/"+gas+".json"))
        (run/"simulation.json").write_text(json.dumps(simulation,indent=2)+"\n",encoding="utf8")
        run.rename(dest)
    return dest


def execute(directory, executable="raspa3", timeout_s=14400):
    """Run the external engine and independently parse its final absolute-loading blocks."""
    directory = Path(directory).resolve()
    if (directory/"output").exists():
        raise FileExistsError("Use a fresh prepared directory for each execution.")
    program = shutil.which(str(executable))
    if program is None:
        raise FileNotFoundError("Install RASPA 3.0.24 or supply its executable path.")
    config = json.loads((directory/"simulation.json").read_bytes())
    env = {**os.environ, "OMP_NUM_THREADS":"1", "OPENBLAS_NUM_THREADS":"1", "MKL_NUM_THREADS":"1"}
    with (directory/"engine.log").open("xb") as log:
        subprocess.run([str(Path(program).resolve())],cwd=directory,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=timeout_s,check=True)
    report, = (directory/"output").glob("output_*.json")
    text, = (directory/"output").glob("output_*.txt")
    system = config["Systems"][0]
    return absolute_loading(json.loads(report.read_bytes()),text.read_text(encoding="utf8"),system["Name"],config["Components"][0]["Name"],
                            system["ExternalTemperature"],system["ExternalPressure"],config["RandomSeed"])
