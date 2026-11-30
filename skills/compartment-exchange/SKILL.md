---
name: compartment-exchange
description: Calculate finite phase exchange and the effects of sampling on a specified molecular inventory.
metadata:
  domain: Biology
---

# Resolve finite-phase transfer and sample removal by mass balance

Supply phase volumes, starting amounts, the direction of the partition coefficient, conductance, sampling times and the replacement rule. This instrument uses K equal to phase-A concentration divided by phase-B concentration at equilibrium.

## Worked example

The archive contains 120 registered finite-phase numerical experiments. Recalculate the first from its stored protocol, including material withdrawn in any sampled aliquot. The result is expressed in μmol.

```python
import json
from gasophore.dataset import data_directory, read_table
from gasophore.instruments import run_skill

table = read_table(data_directory(), "exchange.csv.gz")
protocol = json.loads(table[0]["protocol_json"])
run = run_skill("exchange", {"protocol": protocol})["result"]
print(run["endpoint"], run["mass_residual_umol"])
```

Compare the sum remaining in both phases plus all removed solute with the initial inventory. For a different sampling schedule, update the entire protocol and recompute. For a named material, connect conductance and initial amount to independent measurements before interpreting a time course.

[Finite-phase scenarios](../../data/exchange.csv.gz) · [Equations, integrator and sampling rule](https://github.com/zzhenglab/GasoPhore/blob/v1.1.0/src/gasophore/compartment_exchange.py)
