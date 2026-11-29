---
name: porous-structure
description: Identify a prepared crystal and examine its framework composition, source and periodic geometry.
metadata:
  domain: Materials
---

# Identify a prepared crystal and examine its framework composition, source and periodic geometry

Bind the scientific identity to the prepared CIF. A database entry may have several charge, activation and coordinate variants. Match the CIF checksum and the source member before transferring a descriptor or a measurement.

Use `structure` with `material_id`. `frameworks.csv.gz` gives atom count, cell formula and replication. Prepared CIF bytes are indexed under `hosts/` in `raspa-inputs.zip`. `gasophore.pore_wall.read_sites` reads explicit fully occupied P1 sites with `gemmi`.
