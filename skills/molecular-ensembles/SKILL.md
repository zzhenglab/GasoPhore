---
name: molecular-ensembles
description: Calculate molecular descriptors and low-energy conformer ensembles for a specified free molecular graph.
metadata:
  domain: Chemistry
---

# Calculate molecular descriptors and low-energy conformer ensembles for a specified free molecular graph

Preserve stereochemistry, formal charge and disconnected components. Inspect embedding failures and the force-field applicability returned by the procedure. Conformer energies refer to the chosen molecular form and force field.

Use `gasophore.molecular_ensemble.descriptors(smiles)` or `gasophore.molecular_ensemble.ensemble(smiles, conformers=16, seed=20317)` with the `chemistry` extra. Free-precursor descriptors and hydration references are separate tables.
