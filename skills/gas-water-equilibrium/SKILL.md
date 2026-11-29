---
name: gas-water-equilibrium
description: Resolve the neutral gas, dissolved acid species and reversible binding in a closed equilibrium vial.
metadata:
  domain: Chemistry
---

# Resolve the neutral gas, dissolved acid species and reversible binding in a closed equilibrium vial

Match the Henry-law convention, temperature, headspace, liquid volume and amount unit. Apply acid dissociation to the dissolved pool before assigning the neutral molecular concentration. Reporter-bound material enters the same mass balance as the two phases.

Call `phase_balance` with a `protocol` from `phase-equilibrium.csv.gz` or supply new explicit conditions. The returned gas, neutral, ionized and bound amounts sum to the prescribed input.
