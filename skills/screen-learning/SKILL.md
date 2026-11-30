---
name: screen-learning
description: Estimate the out-of-source predictive contribution of pore geometry, framework charge and wall chemistry.
metadata:
  domain: General
---

# Test which descriptors improve predictions on unseen source families

Choose one gas, pressure, preparation class and uptake basis. Use intrinsic structure descriptors and group related observations by source. Fit imputation and the estimator inside each training fold. Permute descriptor blocks in held-out folds to estimate their conditional predictive contribution.

## Worked example

The release contains 60 held-out descriptor-block comparisons. The example reads the MOF nitric oxide comparison at 0.30 bar and prints each estimate alongside its source-bootstrap interval.

```python
from gasophore.dataset import data_directory, read_table

rows = read_table(data_directory(), "descriptor-importance.csv")
for row in rows:
    if row["condition"] == "MOF NO at 0.30 bar and 298 K":
        print(row["descriptor_block"], row["permutation_loss_mmol_g"],
              row["bootstrap_low"], row["bootstrap_high"])
```

To refit, pass JSON bytes to `gasophore.screen_learning.summarize_screen`. Supply `scope="admitted_research"`, `unit="mmol/g"`, the condition, and one row per crystal with `crystal`, source `group`, `q`, and intrinsic `x` fields listed in `BLOCKS`. The five-fold design requires at least 30 preparations and ten source groups. A positive held-out loss motivates a matched chemical test that can distinguish rival explanations. Install the `chemistry` extra to fit new models.

[Model scores](../../data/screen-learning.csv) · [Permutation results](../../data/descriptor-importance.csv) · [Fitting code and descriptor names](https://github.com/zzhenglab/GasoPhore/blob/v1.1.0/src/gasophore/screen_learning.py)

## Translate an importance ranking into a chemical test

Group the train and test split by source family before fitting. Compare the held-out error with the geometry-only baseline, then inspect whether the descriptor ranking persists within MOFs and COFs. Record the direction of the association and choose a matched chemical intervention with a registered expected direction. The [charge skill](../porous-charge/SKILL.md) measures the response to that perturbation. Report predictive importance and intervention evidence separately.
