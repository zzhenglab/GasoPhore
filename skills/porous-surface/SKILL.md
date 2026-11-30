---
name: porous-surface
description: Quantify accessible regions of a periodic crystal and distinguish cavities from winding channels.
metadata:
  domain: Materials
---

# Distinguish a geometric cavity from a connected channel

Declare the probe radius, host atomic radii, grid spacing, fractional offset and periodic boundaries. An adsorption surface area, a geometric void fraction and a percolating channel answer different questions. Compare measurements made under the same probe convention.

## Worked example

The adsorption catalogue reports pore-limiting and largest-cavity diameters in angstroms and area in square metres per gram. A separate set of 184 acquisition candidates has independently evaluated coarse- and fine-mesh accessible fractions; the `mesh_qualified` field identifies the preparation-level agreement.

```python
from gasophore.dataset import data_directory, read_table

rows = read_table(data_directory(), "acquisition-candidates.csv.gz")
row = next(r for r in rows if r["mesh_qualified"] == "True")
print(row["material_id"], row["PLD_A"], row["LCD_A"],
      row["coarse_fraction"], row["fine_fraction"])
```

For a new structure install the `geometry` extra and pass CIF bytes, `probes_A`, `atomic_radii_A`, `shell_width_A`, spacing and offset to `gasophore.channel_measurement.measure`. A second mesh or origin tests whether a narrow bottleneck changes the connectivity classification. Retain both results if it does.

[Independent measurements](../../data/acquisition-candidates.csv.gz) · [Periodic channel calculation](https://github.com/zzhenglab/GasoPhore/blob/v1.1.0/src/gasophore/channel_measurement.py)
