---
name: linker-chemistry
description: Characterize an identified organic building block and preserve the distinction between a precursor and a crystal fragment.
metadata:
  domain: Chemistry
---

# Describe an organic precursor or an incorporated framework fragment

Supply an explicit molecular graph and identify its role in the material. Preserve formal charge, disconnected components and stereochemistry. Condensation changes the atom inventory of a free COF precursor, and metal coordination changes the state of a MOF ligand.

## Worked example

GasoPhore releases 471 free-precursor graph records and 460 unique MOF organic component records. The [precursor calculation table](../../data/precursor-calculations.csv.gz) joins 401 conformer searches and 231 solvation evaluations to those precursor graph identities. Compute the descriptors of free terephthalic acid and inspect the functional groups before using the result as a feature.

```python
from gasophore.instruments import run_skill

profile = run_skill("linker_profile", {"smiles": "O=C(O)c1ccc(C(=O)O)cc1"})["result"]
print(profile["formula"], profile["formal_charge"], profile["molar_mass_g_mol"])
print(profile["functional_group_counts"]["carboxylic_acid"])
```

The free molecule has formula C8H6O4 and two carboxylic acids. For incorporated components join `component_smiles` to `material_ids` in the component table. Reuse descriptors once per distinct molecular state. Install the `chemistry` extra to profile a new graph.

[MOF components](../../data/framework-components.csv.gz) · [Free precursors](../../data/free-precursor-descriptors.csv.gz) · [Descriptor calculation](https://github.com/zzhenglab/GasoPhore/blob/v1.1.0/src/gasophore/linker_chemistry.py)
