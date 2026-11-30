---
name: porous-design
description: Register a chemical hypothesis, its competing explanation and a result that would change a decision.
metadata:
  domain: General
---

# Test a hypothesis against independent measurements

Specify the material, gas pair, pressure, directional prediction, minimum effect and observable that would reverse the decision. Keep the observations used to form the prediction separate from the observations used to score it.

## Worked example

In COF 20531N2 the registered question was whether the NO loading exceeds the CO loading by at least 0.02 mmol/g at 298 K and 0.30 bar. The data contain one matched gas pair for each of two independent seeds.

```python
from gasophore.instruments import run_skill

test = run_skill("contrast_test", {})["result"]
for trial in test["independent_repeats"]:
    print(trial["difference_mmol_g"], trial["envelope_mmol_g"])
print(test["margin_mmol_g"], test["supported_on_both"])
```

The observed differences are 0.0750 and 0.0782 mmol/g. The scorer subtracts the sum of the two native half-widths from each difference before applying the margin. This rule evaluates the stated contrast in this preparation. Transfer to a new family requires a fresh material and a recorded prediction.

[Four gas observations](../../data/hypothesis-repeats.csv) · [Executable example](../../examples/02_hypothesis.py)
