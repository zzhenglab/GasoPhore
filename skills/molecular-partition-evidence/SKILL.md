---
name: molecular-partition-evidence
description: Evaluate whether an experimental partition measurement applies to the stated species and assay.
metadata:
  domain: Biology
---

# Match a free molecule to a measured distribution coefficient

Match the isomeric molecular graph, pH and ordered phase pair to the experiment. This skill preserves replicates, measurement qualifiers and the activity identifier. Fragment log P for an input graph and measured log D at pH 7.4 have different physical definitions.

## Worked example

The AstraZeneca ChEMBL deposit contains 4,200 assay records. The source evaluation included 4,189 distinct quantitative graphs. CHEMBL1778865 has a measured octanol/water log D of 1.8 in this assay.

```python
from gasophore.dataset import data_directory
from gasophore.molecular_partition import lookup, read_assay

raw = (data_directory() / "octanol-water-assay.json.gz").read_bytes()
assay = read_assay(raw)
graph = "COc1cc(F)ccc1-c1cncc(CNCC2CC2)n1"
result = lookup(graph, 7.4, ["octan-1-ol", "water"], assay)
print(result["status"], result["observations"])
```

Use RDKit 2025.09.6 to reproduce the qualified graph projection. Reversing phases or changing pH gives a condition mismatch. A graph absent from the source returns an explicit missing measurement. A metal-bound residue needs its own specimen and phase definition.

[Curated assay, CC BY-SA 3.0](../../data/octanol-water-assay.json.gz) · [AstraZeneca deposit in ChEMBL](https://doi.org/10.6019/CHEMBL3301361) · [Matching code](https://github.com/zzhenglab/GasoPhore/blob/v1.1.0/src/gasophore/molecular_partition.py)
