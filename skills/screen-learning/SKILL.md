---
name: screen-learning
description: Estimate the out-of-source predictive contribution of pore geometry, framework charge and wall chemistry.
metadata:
  domain: General
---

# Estimate the out-of-source predictive contribution of pore geometry, framework charge and wall chemistry

Use one gas, pressure, preparation population and uptake unit. Group source-related structures before fitting. Exclude target-derived descriptors, fit preprocessing within each training fold and retain missing-property counts. Block permutation measures predictive contribution conditional on the other supplied descriptors.

`gasophore.screen_learning.summarize_screen` accepts JSON bytes with `scope="admitted_research"`, `unit="mmol/g"` a `condition` description and `rows`. Each row carries `crystal`, `group`, `q` and `x`. The descriptor keys are defined in `gasophore.screen_learning.BLOCKS`. Install the `chemistry` extra for this analysis.
