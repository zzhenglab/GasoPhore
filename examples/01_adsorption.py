"""Retrieve qualified short trajectories and prepare an exact RASPA input offline."""
from pathlib import Path
from tempfile import TemporaryDirectory

from gasophore.dataset import inventory
from gasophore.gcmc import prepare

for gas in ("NO","CO","H2S"):
    result=inventory("16110N3",gas,30000)
    print(gas,result["material_name"],result["absolute_loading_mmol_g"],"mmol/g",result["status"])
with TemporaryDirectory() as work:
    run=prepare("16110N3","CO",30000,Path(work)/"co")
    print("RASPA input files:",", ".join(sorted(p.name for p in run.iterdir())))
