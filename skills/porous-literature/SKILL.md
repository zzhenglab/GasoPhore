---
name: porous-literature
description: Resolve source publications and discriminate materials, specimens and observed endpoints.
metadata:
  domain: General
---

# Resolve source publications and discriminate materials, specimens and observed endpoints

Identify the material, activation state, species, temperature, branch and observable. A source DOI can describe several specimens. Record the figure or table locator for an experimental comparison. Preserve ambiguous matches when a name alone cannot resolve the specimen.

Call `sources` with a material name, database ID or DOI. Follow `source_member` and `dataset_doi` in `frameworks.csv.gz` to recover its structure. The portable `gasophore.material_measurements.literature_rows` filters additional source tables by gas, DOI, endpoint and specimen.
