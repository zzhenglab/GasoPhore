---
name: porous-sorption
description: Retrieve pure-gas adsorption, prepare a matched GCMC input or evaluate a single experimental isotherm.
metadata:
  domain: Materials
---

# Retrieve a qualified loading or prepare a matched GCMC trajectory

Specify the prepared material, pure gas and pressure in pascals. The released inventory uses 298 K, 1,500 initialization cycles and 5,000 production cycles. Each record gives the native return state, chemical admission, sampling precision and five block means in mmol/g where a trajectory returned.

## Worked example

Look up CO at 0.30 bar in 16110N3. The original loading is 0.1526721 mmol/g. The same call at 100,000 Pa identifies the separate 1-bar trajectory.

```python
from gasophore.dataset import inventory

for pressure in (30000, 100000):
    row = inventory("16110N3", "CO", pressure)
    print(pressure, row["status"], row["absolute_loading_mmol_g"],
          row["confidence_halfwidth_mmol_g"])
```

Use the native seed for exact reuse. To calculate a new seed, run `gasophore gcmc 16110N3 CO 30000 co-run --seed 89117 --engine raspa3` with Linux RASPA 3.0.24. The input preparer also runs offline when the engine flag is omitted. A timeout leaves the loading empty. A diagnostic result from a chemically excluded preparation stays outside rankings.

## Compare populations and pressures

The short inventory registers 1,583 preparations at 0.30 bar and 1,611 at 1.00 bar for each gas. Join the two states on the prepared material identifier. A gas-specific pressure comparison uses the preparations whose two returns pass chemical admission and numerical precision. A three-gas comparison adds that requirement for every gas. The [census](../../data/inventory-census.json) reports both completion and three-gas precision. Singly sampled GCMC returns estimate equilibrium loading under the chosen force field.

### Reproduce a pressure comparison from the download

Unzip the [GCMC results](https://github.com/zzhenglab/GasoPhore/releases/download/v1.1.0/gasophore-gcmc-results-v1.1.0.zip) and read `data/adsorption.csv`. Choose one gas, require `native_status=returned`, `chemically_admitted=True` and `precision_pass=True`, then pair rows by material ID and temperature. Subtract the 30,000 Pa loading from the 100,000 Pa loading before taking the median across preparations. Joining the pairs to `data/frameworks.csv` gives separate MOF and COF distributions. For H?S the reference medians are 0.971 and 2.198 mmol/g, respectively. Use the five blocks to inspect the precision of an unusual point. A new seed supplies an independent measurement.

## Examine dilute affinity

The two-cutoff study supplies 24 independent-seed trajectories in two public COFs. Select the H₂S/CO ratio to evaluate whether changing a dispersion cutoff changed the relative affinity. The source table retains both seed intervals for each preparation.

```python
from gasophore.dataset import data_directory, read_table

rows = read_table(data_directory(), "dispersion-contrasts.csv")
for row in rows:
    if row["material_id"] == "13077N2" and row["observable"] == "H2S_over_CO":
        print(row["seed"], row["ratio_14A_to_12A"], row["simultaneous_low"],
              row["simultaneous_high"], row["two_seed_status"])
```

At 298 K the ratio increased by about 9% in both seeds. Both intervals included unity. A reader can inspect the [underlying Henry coefficients](../../data/affinity-trajectories.csv.gz) before transferring this cutoff comparison to another framework.

[All registered short states](../../data/adsorption.csv.gz) · [Inputs and numerical conditions](../../data/README.md) · [Offline example](../../examples/01_adsorption.py)
