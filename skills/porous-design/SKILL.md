---
name: porous-design
description: Register a chemical hypothesis, its competing explanation and a result that would change a decision.
metadata:
  domain: General
---

# Register a chemical hypothesis, its competing explanation and a result that would change a decision

Define the estimand, candidate family, allowable action, visible evidence, budget and stopping condition. Gas held at one pressure, dry working capacity over two endpoints and source-measured release are distinct objectives. Freeze the choice before independent measurements are revealed.

Run `python examples/02_hypothesis.py` for a registered NO versus CO contrast. The test compares each independent seed against the original margin using the sum of the two halfwidths. Record ties and reversals in their original direction.
