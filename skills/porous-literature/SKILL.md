---
name: porous-literature
description: Resolve source publications and discriminate materials, specimens and observed endpoints.
metadata:
  domain: General
---

# Trace a material to its published preparation

Use this procedure when a name or database identifier has to resolve to a specimen. Search by reported name, collection identifier or DOI. Inspect the preparation and `source_member` before joining a crystal measurement to a publication. One paper can describe several activated or solvated structures.

## Worked example

The released catalogue identifies 810 MOFs and 801 COFs. The example resolves Py-DBA-COF-1 to its reporting paper, then retrieves the exact prepared structure used for adsorption.

```python
from gasophore.instruments import run_skill

hits = run_skill("sources", {"query": "Py-DBA-COF-1"})["result"]
row = next(hit for hit in hits if hit["material_id"] == "16000N2")
crystal = run_skill("structure", {"material_id": row["material_id"]})["result"]
print(row["source_doi"], crystal["source_member"], crystal["prepared_cif_sha256"])
```

Carry both the reporting DOI and the preparation identifier into the next skill. For experimental evidence retain temperature, medium, branch, units and the original figure or table. Record an ambiguous match when the source does not distinguish activation states.

[Framework catalogue](../../data/frameworks.csv.gz) · [Source filters](https://github.com/zzhenglab/GasoPhore/blob/v1.1.0/src/gasophore/material_measurements.py)
