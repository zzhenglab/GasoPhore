---
name: porous-surface
description: Quantify accessible regions of a periodic crystal and distinguish cavities from winding channels.
metadata:
  domain: Materials
---

# Quantify accessible regions of a periodic crystal and distinguish cavities from winding channels

Choose a probe radius, a set of atomic radii, periodic boundary conditions, grid spacing and origin. Report surface area, pore volume and periodically connected volume separately. Challenge discretization with a second spacing or offset before interpreting an ordering.

`gasophore.channel_measurement.measure(cif, chemistry, spacing, offset)` operates on CIF bytes. Supply `probes_A`, `atomic_radii_A` and `shell_width_A` as required by the instrument. Install the `geometry` extra. `frameworks.csv.gz` records available surface areas and independent numerical uncertainties.
