---
name: porous-campaign
description: Run a bounded research session or replay a sequence of acquisitions with a matched budget.
metadata:
  domain: General
---

# Run a bounded research session or replay a sequence of acquisitions with a matched budget

Retain the starting observations, eligibility rules, scoring endpoint and source-family partition. Expose the visible observations to the selecting policy. Score its purchases on the independent endpoint. Random acquisition, diversity ranking and expected improvement need the same acquisition budget.

Run `python examples/04_acquisition.py` to rescore archived model choices. For a live model use `gasophore research` with a question, model name and memory file. A new hypothesis or tool choice belongs to the actor that actually made it.
