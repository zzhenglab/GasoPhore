# Scientific skills

GasoPhore has 17 documented skills. Each guide supplies a scientific question, the inputs that identify the experiment, executable Python, and the meaning of the result. The base installation runs the adsorption, aqueous-phase, kinetic and acquisition examples offline. The chemistry and geometry guides identify their optional dependencies.

| Domain | Skill | Worked investigation |
| --- | --- | --- |
| General | [Literature and specimens](porous-literature/SKILL.md) | Trace Py-DBA-COF-1 from a published material name to its prepared CIF and source DOI. |
| General | [Hypothesis testing](porous-design/SKILL.md) | Test a registered NO–CO loading difference in COF 20531N2 using two independent seed pairs. |
| General | [Active learning](porous-campaign/SKILL.md) | Replay an eight-round acquisition panel and score its discoveries against independent measurements. |
| General | [Screen learning](screen-learning/SKILL.md) | Test descriptor importance on held-out source families and compare the ranking with a numerical baseline. |
| Materials | [Crystal identity](porous-structure/SKILL.md) | Resolve a COF-1 preparation and verify the coordinates supplied to its simulation. |
| Materials | [Pore geometry](porous-surface/SKILL.md) | Read pore apertures and distinguish geometric void volume from the volume accessible to a probe. |
| Materials | [Gas adsorption](porous-sorption/SKILL.md) | Retrieve the 0.30-bar CO inventory of 16110N3 or prepare an independent RASPA trajectory. |
| Materials | [Charge interventions](porous-charge/SKILL.md) | Compare local charge attenuation with its matched control in COF18C6 and inspect the uncertainty. |
| Chemistry | [Linker chemistry](linker-chemistry/SKILL.md) | Describe free terephthalic acid and compare component identities across 471 precursors and 460 incorporated MOF fragments. |
| Chemistry | [Conformer ensembles](molecular-ensembles/SKILL.md) | Inspect the 401-precursor ensemble screen, then generate a new ethanol ensemble and check its energies. |
| Chemistry | [Aqueous speciation](aqueous-speciation/SKILL.md) | Resolve molecular H₂S and HS⁻ at a specified pH. |
| Chemistry | [Gas–water equilibrium](gas-water-equilibrium/SKILL.md) | Recalculate a closed CO vial from the 1,575-protocol library and check the mass balance. |
| Chemistry | [Isotope accounting](isotope-accounting/SKILL.md) | Compare the isotope envelopes of natural-abundance CO and explicitly labeled ¹³CO. |
| Biology | [Assay evidence](acellular-assay-evidence/SKILL.md) | Distinguish swept-gas CO from reporter-bound CO and retrieve composition-matched CPO-27 observations. |
| Biology | [Biochemical kinetics](biochemical-kinetics/SKILL.md) | Compare two equal-dose NO histories under two independently published purified-sGC calibrations. |
| Biology | [Compartment exchange](compartment-exchange/SKILL.md) | Reproduce a reference transfer experiment, accounting for both phases and the amount removed by sampling. |
| Biology | [Molecular partition evidence](molecular-partition-evidence/SKILL.md) | Match a molecular graph and assay conditions to measured octanol/water log D at pH 7.4. |

## Released workloads

| Investigation | Computational or experimental coverage |
| --- | --- |
| Framework adsorption | 9,582 registered finite-pressure states, with loading, five block means and run time for each native return. The temperature and cutoff studies add 1,456 dilute-affinity trajectories. [Adsorption tables](../data/README.md#dry-framework-inventory) |
| Molecular chemistry | 471 free precursors, 460 incorporated component graphs and 632 conformer or solvation attempts. An unresolved calculation retains its chemical identity and status. [Precursor calculations](../data/precursor-calculations.csv.gz) |
| Chemical biology | 1,575 gas–water equilibrium calculations, 120 phase-exchange scenarios and 88 NO–sGC responses. A separate table contains 68 published CO release and reporter measurements. [CO observations](../data/co-release.csv) |
| Adaptive acquisition | 184 registered candidates in eight source-disjoint panels. The separate two-objective evaluation covers 80 preparations in four panels, with two initial conditions per panel. [Acquisition histories](../data/acquisition-histories.csv.gz) |

## Follow a research question through the skills

| Research question | Sequence and decision | Evidence to retain |
| --- | --- | --- |
| Which crystals gain the most H?S between 0.30 and 1.00 bar? | Resolve the preparation with [crystal identity](porous-structure/SKILL.md). Retrieve both inventories with [gas adsorption](porous-sorption/SKILL.md). Pair the same host and retain preparations passing both qualification checks at both pressures. | Two loadings, their halfwidths, the paired gain in mmol/g and the number of eligible pairs in each framework class. |
| Does pore chemistry account for a population trend? | Use [screen learning](screen-learning/SKILL.md) to test generalization across source families. Select a candidate motif and use [charge interventions](porous-charge/SKILL.md) to compare its perturbed and control preparations at matched conditions. | Held-out error, the direction and uncertainty of the intervention, and any families with an opposing sign. |
| Can a storage observation inform a biochemical measurement? | Trace the specimen through [literature](porous-literature/SKILL.md), identify the measured species with [assay evidence](acellular-assay-evidence/SKILL.md), then supply a measured or explicitly prescribed exposure history to [kinetics](biochemical-kinetics/SKILL.md). | Material identity, assay matrix, independent calibration and the measurement needed to test the predicted response. |
| Did acquisition outperform conventional selection? | Use [campaign evaluation](porous-campaign/SKILL.md) with identical panels, starts and query budgets for each policy. Score independently measured endpoints after every round. | Panel-level trajectories, recovery, cost, ties and baseline wins. |

## Run the worked examples

From the repository root, install the scientific extras and execute the guides as an offline test. The RDKit version below reproduces the molecular graphs used by the published partition assay.

```sh
python -m pip install ".[chemistry,geometry]" "rdkit==2025.9.6"
python -m unittest discover -s tests -p test_skill_guides.py -v
```

## Composing an investigation

A materials-to-biology investigation begins by identifying a framework preparation and its release assay. Compare the collected gas species, measurement basis and conditions before fitting a release model. A supplied exposure history then becomes an explicit input to the enzyme calculation. The [cross-domain example](../examples/03_cross_domain.py) runs this sequence with archived measurements and two conditional kinetic responses.

Run `gasophore skills` for the instrument actions available to the research model. Several guides also call standalone Python tools for user-supplied molecules or structures. `run_skill(name, arguments, cache=...)` reuses results by scientific conditions, model version and source bytes. The [live research example](../examples/05_live_research.py) keeps the model’s hypotheses, purchases, observations and revisions in a named SQLite study. The [data guide](../data/README.md) documents coverage, units and qualifications.
