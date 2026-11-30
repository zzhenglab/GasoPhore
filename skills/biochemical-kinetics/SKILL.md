---
name: biochemical-kinetics
description: Compare source-located first-order steps and evaluate a conditional purified-enzyme response to a specified NO history.
metadata:
  domain: Biology
---

# Relate a specified NO exposure history to a calibrated enzyme response

Define the input amount, exposure duration, aqueous loss, release time scale and enzyme preparation. Retain the identity of the biochemical observable. A ligand dissociation rate, enzyme deactivation time and accumulated normalized product enter different equations.

## Worked example

The released reference library contains 88 conditional scenarios and two published purified-sGC calibrations. Execute the two release histories in the study protocol and compare responses at the same total NO input.

```python
from gasophore.dataset import data_directory, read_reference
from gasophore.instruments import run_skill

protocol = read_reference(data_directory(), "no-assay-protocol.json")
protocol.pop("kind")
out = run_skill("assay_response", protocol)["result"]
for row in out["histories"]:
    print(row["release_half_time_min"], row["exposure_nM_min"], row["product_min"])
```

Compare the two calibrations separately and inspect the mass residual before interpreting an effect of timing. The investigators prescribed these input histories. A material-specific prediction requires measured release in the relevant medium and an applicable exposure-loss model.

[Scenario library](../../data/sgc-response.csv.gz) · [Calibrations and primary sources](../../data/sgc-calibrations.json) · [Numerical solver](https://github.com/zzhenglab/GasoPhore/blob/v1.1.0/src/gasophore/assay_response.py)

## Carry an exposure estimate into the assay

Specify enzyme preparation and calibration, sampling time and the dissolved NO concentration history. Keep the published calibrations separate when their responses diverge. The [cross-domain example](../../examples/03_cross_domain.py) retrieves release evidence, runs the same exposure protocol through both calibrations and verifies reuse of the numerical result. Report the direction of the response under each calibration and identify which aqueous measurement could discriminate between the proposed histories.
