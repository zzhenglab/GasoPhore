---
name: porous-structure
description: Identify a prepared crystal and examine its framework composition, source and periodic geometry.
metadata:
  domain: Materials
---

# Resolve and inspect the crystal actually supplied to a calculation

Match the material ID, prepared CIF digest and replication before comparing pore or adsorption values. A deposited unit cell and its activated, charged or geometry-optimized derivative are separate preparations even when they share a name.

## Worked example

The catalogue links 1,611 prepared crystals to their source members. In the COF-1 example the registered cell contains 84 atoms. Hashing its CIF bytes identifies the exact structure independently of the filename.

```python
from hashlib import sha256
from zipfile import ZipFile
from gasophore.dataset import data_directory
from gasophore.instruments import run_skill

crystal = run_skill("structure", {"material_id": "05000N2"})["result"]
with ZipFile(data_directory() / "raspa-inputs.zip") as archive:
    cif = archive.read("hosts/05000N2.cif")
assert sha256(cif).hexdigest() == crystal["prepared_cif_sha256"]
print(crystal["cell_formula"], crystal["atoms_per_cell"], crystal["source_member"])
```

Report the coordinates and preparation state used for any derived descriptor. For a new CIF, `gasophore.pore_wall.read_sites` reads a fully occupied P1 structure and returns chemical symbols, fractional coordinates and a cell basis. Supply resolved disorder and symmetry before using that instrument.

[Crystal catalogue](../../data/frameworks.csv.gz) · [CIF reader](https://github.com/zzhenglab/GasoPhore/blob/v1.1.0/src/gasophore/pore_wall.py)
