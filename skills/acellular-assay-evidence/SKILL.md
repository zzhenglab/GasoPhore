---
name: acellular-assay-evidence
description: Relate published framework release to the measured chemical or biochemical readout.
metadata:
  domain: Biology
---

# Determine which species and phase an assay actually measured

Resolve the material formulation, stimulus, collection method, reporter, normalization and sampling time. Match observations by specimen and protocol. Swept CO collected from a manganese carbonyl framework and CO captured by myoglobin from a molybdenum system measure different quantities.

## Worked example

The release contains 68 CO observations and eight NO-release/artery summaries across four CPO-27 compositions. The example enumerates the actual CO observables, then retrieves the four intact-artery comparisons by composition.

```python
from collections import Counter
from gasophore.dataset import data_directory, read_table
from gasophore.instruments import run_skill

co = read_table(data_directory(), "co-release.csv")
print(Counter(row["observed"] for row in co))
for row in run_skill("release_evidence", {})["result"]:
    if row["artery_preparation"] == "intact":
        print(row["material_name"], row["NO_molecules_per_unit_cell"],
              row["mean_max_relaxation_percent"])
```

Preserve the normalization in a quantitative comparison. CO per Mn, reporter-bound CO per Mo, NO per unit cell and percentage relaxation describe distinct outcomes. A dissolved-gas time series on the same preparation would connect release to a molecular-exposure model.

[CO measurements and sources](../../data/co-release.csv) · [CPO-27 measurements](../../data/cpo27-release-response.csv) · [Cross-domain example](../../examples/03_cross_domain.py)
