---
name: aqueous-speciation
description: Calculate dissolved sulfide species fractions at a specified pH using sourced dissociation constants.
metadata:
  domain: Chemistry
---

# Calculate dissolved sulfide species fractions at a specified pH using sourced dissociation constants

Bind a source-located reference matching the medium, temperature and pKa convention. Calculate neutral H₂S and the ionic fractions on the same total dissolved basis. The second dissociation constant has a literature sensitivity check. Headspace and binding require a phase balance.

Call `speciation` with `pH`. The packaged reference is for dilute water at 298.15 K. Call `phase_balance` with the full acellular protocol for a closed vial with defined gas and liquid volumes.
