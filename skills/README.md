# Scientific skills

The instructions below describe the evidence needed for each operation. Run `gasophore skills` to list the actions available to the live research harness. Additional Python instruments accept user-supplied structures, graphs and experimental records.

| Domain | Procedures |
| --- | --- |
| General | [porous-literature](porous-literature/SKILL.md), [porous-design](porous-design/SKILL.md), [porous-campaign](porous-campaign/SKILL.md), [screen-learning](screen-learning/SKILL.md) |
| Materials | [porous-sorption](porous-sorption/SKILL.md), [porous-structure](porous-structure/SKILL.md), [porous-surface](porous-surface/SKILL.md), [porous-charge](porous-charge/SKILL.md) |
| Chemistry | [linker-chemistry](linker-chemistry/SKILL.md), [molecular-ensembles](molecular-ensembles/SKILL.md), [aqueous-speciation](aqueous-speciation/SKILL.md), [gas-water-equilibrium](gas-water-equilibrium/SKILL.md), [isotope-accounting](isotope-accounting/SKILL.md) |
| Biology | [acellular-assay-evidence](acellular-assay-evidence/SKILL.md), [biochemical-kinetics](biochemical-kinetics/SKILL.md), [compartment-exchange](compartment-exchange/SKILL.md), [molecular-partition-evidence](molecular-partition-evidence/SKILL.md) |

For a single calculation, `gasophore.instruments.run_skill(name, arguments, cache=...)` keys result reuse to the model version, source bytes and scientific conditions. The optional live agent selects its next action from the returned observations. Its study memory records its hypothesis, rationale, chosen instrument, result and revision at each step.
