---
name: porous-charge
description: Evaluate charge admissibility and compare matched charge interventions on identified local environments.
metadata:
  domain: Materials
---

# Evaluate charge admissibility and compare matched charge interventions on identified local environments

Trace charges to a specific CIF and assignment procedure. Inspect chemical plausibility as well as net charge. In a matched intervention, retain the geometry and balance the charge transferred across the selected bond. A change in the charged model tests local electrostatics within its chosen force field.

Use `site_contrast` with a material ID. Compare target and control groups, the confidence limits, the status and `selected_for_final`. Multiple refinements for one structure contribute one chemical test.
