---
name: molecular-ensembles
description: Calculate molecular descriptors and low-energy conformer ensembles for a specified free molecular graph.
metadata:
  domain: Chemistry
---

# Generate and qualify a free-molecule conformer ensemble

Use an explicit graph with its stereochemistry, protonation state and formal charge. Record the embedding seed, requested conformer count, minimization method, convergence and representative rule. A conformer search can return fewer distinct structures than requested.

## Worked example

The protocol admitted 401 of 471 free precursor graphs. Of those, 395 passed numerical review. Five failed energy reconstruction and one failed embedding. With the `chemistry` extra installed, generate an ensemble for ethanol. The package embeds conformers with ETKDGv3, minimizes supported structures and retains the calculated geometries and relative energies.

```python
from gasophore.molecular_ensemble import ensemble

result = ensemble("CCO", conformers=8, seed=31)
print(result["formula"], result["embedded"], result["converged"], result["status"])
print(result["representative_rule"], result["optimized_representative_ids"])
```

Start a new ensemble for a different protomer, coordination environment or stereoisomer. These are free-molecule force-field results. The separate hydration table compares calculated descriptors with measured hydration free energies for 100 reference solutes in kcal/mol. Use that table for solvent validation.

## Reuse a precursor calculation

For terephthalaldehyde, the registered conformer ensemble spans 0.767 kcal/mol. Its water–gas solvation estimate is −3.95 kcal/mol at the gas-optimized geometry. These are calculated molecular properties. Join the same canonical free graph to both operations before requesting a new run.

```python
from hashlib import sha256
from rdkit import Chem
from gasophore.dataset import data_directory, read_table

graph = Chem.MolToSmiles(Chem.MolFromSmiles("O=Cc1ccc(C=O)cc1"), isomericSmiles=True)
identity = sha256(graph.encode()).hexdigest()
for row in read_table(data_directory(), "precursor-calculations.csv.gz"):
    if row["graph_sha256"] == identity:
        print(row["calculation"], row["status"], row["energy_span_kcal_mol"], row["hydration_proxy_kcal_mol"])
```

[Population calculations](../../data/precursor-calculations.csv.gz) · [Ensemble calculation](https://github.com/zzhenglab/GasoPhore/blob/v1.1.0/src/gasophore/molecular_ensemble.py) · [Hydration references](../../data/hydration.csv)
