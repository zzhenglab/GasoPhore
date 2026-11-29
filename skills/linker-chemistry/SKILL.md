---
name: linker-chemistry
description: Characterize an identified organic building block and preserve the distinction between a precursor and a crystal fragment.
metadata:
  domain: Chemistry
---

# Characterize an identified organic building block and preserve the distinction between a precursor and a crystal fragment

Bind explicit molecular graphs with their charge, stereochemistry and source. A free neutral precursor and a coordinated or condensed residue have different formulas and hydrogen counts. A shared scaffold establishes a relationship between the two forms.

Install the `chemistry` extra, then call `gasophore.linker_chemistry.profile(smiles)`. It returns graph identity, composition, descriptors and functional-group matches. Framework component graphs and their material associations are provided in the data directory.

The research harness exposes this calculation as `linker_profile`.
