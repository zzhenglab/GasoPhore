---
name: porous-campaign
description: Run a bounded research session or replay a sequence of acquisitions with a matched budget.
metadata:
  domain: General
---

# Select an acquisition and score its discovery trajectory

Start with a candidate panel, initially visible observations, a query budget and a scoring endpoint. Keep material families together when defining partitions. Give every policy the same starting information and charge for each newly queried material.

## Choose the evaluation unit

Keep the panel, starting observations, objective and query budget together when comparing policies. A new starting condition on the same panel measures sensitivity to initialization. A source-disjoint panel tests transfer to different materials. Compute recovery within each panel before summarizing across panels. Trace a change in the frontier back to the queried preparation and its independent endpoint. The [acquisition example](../../examples/04_acquisition.py) reconstructs the round history for each material population.

## Worked example

The released eight-round campaigns span 184 crystals across mixed, MOF and COF panels. The two-objective study uses a separate 80-crystal population. Frontier area measures the volume of objective space recovered. Frontier membership measures how many independently qualified materials the policy found.

```python
from gasophore.evaluation import replay, numerical_replay

history = replay(campaign="mixed", panel="P1", start=1, policy="astra")
print([round(row["top3_recovery"], 2) for row in history])
print(numerical_replay(campaign="mixed", policy="expected_improvement"))
```

Replay returns scores for archived decisions. To make new decisions, pass a research question, model and persistent SQLite study to the live example. In the two-objective comparison, equal budgets gave 86.2% member recovery for GasoPhore, 88.8% for expected improvement and 38.1% for random selection. Average starts within their source panel before comparing methods.

[Acquisition histories](../../data/acquisition-histories.csv.gz) · [Multiobjective results](../../data/multiobjective-recovery.csv) · [Live agent](../../examples/05_live_research.py)
