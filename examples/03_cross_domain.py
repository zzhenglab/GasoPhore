"""Compose measured material evidence with conditional purified-enzyme calculations offline."""
from pathlib import Path
from tempfile import TemporaryDirectory

from gasophore.dataset import data_directory,read_reference
from gasophore.instruments import run_skill

for row in run_skill("release_evidence",{})["result"]:
    if row["artery_preparation"]=="intact":
        print(row["material_name"],row["NO_molecules_per_unit_cell"],"NO per unit cell;",
              row["mean_max_relaxation_percent"],"% maximum relaxation")
protocol=read_reference(data_directory(),"no-assay-protocol.json")
protocol.pop("kind")
with TemporaryDirectory() as tmp:
    cache=Path(tmp)/"measurements.sqlite"
    first=run_skill("assay_response",protocol,cache=cache)
    repeated=run_skill("assay_response",protocol,cache=cache)
    assert first["cache"]=="computed" and repeated["cache"]=="hit"
    for row in first["result"]["histories"]:
        print("Prescribed release half-time",row["release_half_time_min"],"min; integrated enzyme responses",row["product_min"])
print("The material-specific comparison requires a measured aqueous NO time course.")
