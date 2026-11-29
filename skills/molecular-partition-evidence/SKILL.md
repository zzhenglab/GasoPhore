---
name: molecular-partition-evidence
description: Evaluate whether an experimental partition measurement applies to the stated species and assay.
metadata:
  domain: Biology
---

# Evaluate whether an experimental partition measurement applies to the stated species and assay

Identify the two phases, molecular graph, temperature, pH and ionization state. Distinguish a measured partition coefficient for a neutral species from a pH-dependent distribution ratio or a computed hydrocarbon–water descriptor.

Install the `chemistry` extra and call `gasophore.molecular_partition.lookup(smiles, pH, phases, assay)`, or use the `measure(request, bound)` entry point with a source-linked assay. Closed gas–water partitioning uses the separate `phase_balance` action.
