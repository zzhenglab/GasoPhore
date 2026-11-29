---
name: biochemical-kinetics
description: Compare source-located first-order steps and evaluate a conditional purified-enzyme response to a specified NO history.
metadata:
  domain: Biology
---

# Compare source-located first-order steps and evaluate a conditional purified-enzyme response to a specified NO history

Bind a source-located table of first-order rates or half-times. Preserve the experimental phase and specimen. Heme dissociation, enzyme deactivation, and disappearance of a charge-transfer intermediate describe different observables. A comparison of rates across those steps needs a mechanistic model.

`kinetics` checks source-defined half-times. `assay_response` integrates the finite source, aqueous loss and both published purified-sGC calibrations. Inspect conservation and independent quadrature. `python examples/03_cross_domain.py` shows how a material experiment can motivate a distinct liquid-phase measurement.
