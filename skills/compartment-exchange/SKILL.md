---
name: compartment-exchange
description: Calculate finite phase exchange and the effects of sampling on a specified molecular inventory.
metadata:
  domain: Biology
---

# Calculate finite phase exchange and the effects of sampling on a specified molecular inventory

Declare phase volumes, initial amounts, directional concentration convention, conductance, sampling schedule and boundary conditions. Track removed material explicitly. A dry loading supplies an inventory measurement. Application to liquid release requires an independent source term and transport parameters.

Use `gasophore.compartment_exchange.simulate` on the encoded protocol in `exchange.csv.gz`. Each row records the scenario inputs, endpoint amounts and independent numerical check.

The research harness exposes this calculation as `exchange`.
