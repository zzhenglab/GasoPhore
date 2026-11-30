---
name: porous-charge
description: Evaluate charge admissibility and compare matched charge interventions on identified local environments.
metadata:
  domain: Materials
---

# Test a local charge intervention against its matched control

Start from the prepared CIF and the specified set of atoms. Keep the geometry, guest, electrostatics, dispersion and temperature fixed across the pair. A neutral cell can still contain chemically implausible atomic charges, so inspect site charges as well as the total.

## Worked example

For COF18C6, the archive contains the initial carbonyl intervention and its refinement. Retrieve both attempts and inspect the status beside the Henry ratio and its interval.

```python
from gasophore.instruments import run_skill

rows = run_skill("site_contrast", {"material_id": "21823N2"})["result"]
for r in rows:
    print(r["study"], r["target_group"], r["control_group"], r["henry_ratio"],
          r["ci95_low"], r["ci95_high"], r["status"], r["selected_for_final"])
```

Count a refinement as another measurement of the same preparation. Select a directional claim only after the registered uncertainty and control checks pass. A charge perturbation tests a contribution within the interaction model. An actual functional-group substitution introduces new atoms, geometry and chemistry.

[Matched interventions](../../data/site-interventions.csv) · [Crystal preparation and charge admission](../../data/frameworks.csv.gz)

## Transfer the intervention to a second framework

Match the periodic motif, charge assignment and guest model. Record which atoms change and how compensating charges preserve the cell charge. Compare the same control and intervention within each prepared crystal before combining effects across source families. Carry an imprecise or sign-reversed response back to [hypothesis testing](../porous-design/SKILL.md) with the original prediction and interval.
