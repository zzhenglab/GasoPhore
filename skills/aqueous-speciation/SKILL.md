---
name: aqueous-speciation
description: Calculate dissolved sulfide species fractions at a specified pH using sourced dissociation constants.
metadata:
  domain: Chemistry
---

# Calculate dissolved sulfide species at a stated pH

Match the pKa convention, temperature, medium and concentration basis. The packaged reference describes dilute water at 298.15 K. Supply pH on that basis. The calculation returns molecular H₂S, HS⁻ and S²⁻ mole fractions of the dissolved sulfide pool.

## Worked example

At pH 7.4, the reference constants give about 0.309 molecular H₂S and 0.691 HS⁻. Repeating the evaluation at the same pH with a different pKa model constitutes a separate calculation.

```python
from gasophore.instruments import run_skill

result = run_skill("speciation", {"pH": 7.4})["result"]
fractions = result["mole_fractions"]
assert abs(sum(fractions.values()) - 1.0) < 1e-12
print(fractions, result["source_doi"])
```

To convert a molecular fraction into a concentration, supply total dissolved sulfide. For a closed vessel with headspace compose the equilibrium skill with the phase volumes and total amount. Sampling losses, oxidation and chemical consumption require their own observations or specified kinetics.

[Equilibrium constants and primary source](../../data/sulfide-constants.json) · [Speciation equations](https://github.com/zzhenglab/GasoPhore/blob/v1.1.0/src/gasophore/speciation.py)
