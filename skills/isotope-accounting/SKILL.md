---
name: isotope-accounting
description: Calculate isotope-resolved elemental balances and nominal molecular isotope envelopes.
metadata:
  domain: Chemistry
---

# Count explicit isotopes and predict a nominal molecular envelope

Supply an isotope-labelled SMILES with its formal charge. The calculation reports integer atom counts, explicit labels and exact mass using the most abundant isotope for each unlabelled atom. Its nominal envelope sums the natural isotope probabilities for the remaining atoms.

## Worked example

Compare carbon monoxide carrying ¹²C at natural abundance with a graph that fixes ¹³C. The calculation reuses the same oxygen abundance table in both cases.

```python
from gasophore.instruments import run_skill

for smiles in ("[C-]#[O+]", "[13C-]#[O+]"):
    report = run_skill("isotopes", {"smiles": smiles})["result"]
    print(report["formula"], report["explicit_isotope_counts"],
          report["exact_mass_most_abundant_unlabeled_isotopes_u"])
```

For reaction accounting, pass stoichiometric reactants and products to `gasophore.isotope_accounting.balance` and inspect elemental and isotope residuals. Interpret peak intensities experimentally only with an acquisition method, ion assignment and response model. Install the `chemistry` extra to run the graph calculation.

[Isotope and reaction accounting](https://github.com/zzhenglab/GasoPhore/blob/v1.1.0/src/gasophore/isotope_accounting.py) · [Independent labelled-graph check](https://github.com/zzhenglab/GasoPhore/blob/v1.1.0/tests/test_optional.py)
