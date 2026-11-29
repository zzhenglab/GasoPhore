---
name: porous-sorption
description: Retrieve pure-gas adsorption, prepare a matched GCMC input or evaluate a single experimental isotherm.
metadata:
  domain: Materials
---

# Retrieve pure-gas adsorption, prepare a matched GCMC input or evaluate a single experimental isotherm

Identify the material, gas, temperature and branch. Inspect the experimental pressure convention and the loading basis before combining endpoints. A short native trajectory carries both its preparation admission and numerical precision.

Run `python examples/01_adsorption.py`. Supply an external RASPA 3.0.24 executable to `gasophore gcmc` to run a new seed. For an experimental trace, `gasophore.material_measurements.sorption_analysis` resolves an ISODB-format record and brackets the requested pressures.

A live study supplied with a local engine can select `gcmc_repeat`. The original seed reuses its registered return. A fresh seed runs the instrument and records a new result.
