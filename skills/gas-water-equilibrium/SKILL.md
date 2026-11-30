---
name: gas-water-equilibrium
description: Resolve the neutral gas, dissolved acid species and reversible binding in a closed equilibrium vial.
metadata:
  domain: Chemistry
---

# Balance a volatile molecule between liquid and headspace

Specify the species, temperature, total amount, liquid and headspace volumes, and Henry convention. Include dissolved ionization or finite binding sites only when the specified species and reference support them. The input uses amounts and volumes explicitly.

## Worked example

Select a CO vial with 1 mL of water, 0.1 mL of headspace and zero protein binding sites from 1,575 registered protocols and reproduce its equilibrium with the same source constants. The result contains the neutral aqueous concentration in μM, the gas partial pressure in Pa, phase amounts and a mass-balance residual in nmol.

```python
import json
from gasophore.dataset import data_directory, read_table
from gasophore.instruments import run_skill

rows = read_table(data_directory(), "phase-equilibrium.csv.gz")
protocol = next(p for row in rows if (p := json.loads(row["protocol_json"]))["species"] == "CO"
                and p["headspace_mL"] == 0.1 and p["site_totals_uM"]["reduced_equine_myoglobin"] == 0)
vial = run_skill("phase_balance", {"protocol": protocol})["result"]
print(vial["species"], vial["neutral_free_uM"], vial["partial_pressure_Pa"])
print(vial["phase_amounts"], vial["balance_residual_nmol"])
```

Change the vial volumes or species by constructing a new complete protocol. These calculations represent specified closed equilibria. To examine elapsed time or sampling, pass a source-supported or explicitly assumed transfer coefficient to compartment exchange.

[Reference vials](../../data/phase-equilibrium.csv.gz) · [Species constants](../../data/phase-references.json) · [Equilibrium solver](https://github.com/zzhenglab/GasoPhore/blob/v1.1.0/src/gasophore/acellular_measurement.py)
