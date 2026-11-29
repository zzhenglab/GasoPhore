---
name: isotope-accounting
description: Calculate isotope-resolved elemental balances and nominal molecular isotope envelopes.
metadata:
  domain: Chemistry
---

# Calculate isotope-resolved elemental balances and nominal molecular isotope envelopes

Specify isotopes on the molecular graph. Distinguish a nominal molecular envelope from an experimental mass spectrum, which adds ionization, adducts and a detector response. In a reaction balance retain atom identity, isotopic labels and formal charge.

With the `chemistry` extra, use `gasophore.isotope_accounting.composition(smiles)` or `balance(packet)`. Input species must include their isotopic labels wherever a tracer is claimed.

The research harness exposes this calculation as `isotopes`.
