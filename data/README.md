# Computational data

Join tables by `material_id`. Use a prepared CIF checksum to match coordinate and charge variants. Source DOIs identify the publication describing each material. Blank cells indicate an unavailable value. A numeric zero is an observation.

### Dry framework inventory

| File | Contents |
| --- | --- |
| `frameworks.csv.gz` | 810 CoRE MOFs and 801 CURATED COFs. Identity, source member, replication, cell formula, pore-limiting and largest-cavity diameters (Å), surface area (m²/g), density (g/cm³), pore volume (cm³/g), component graphs, periodic motifs and charge admission. Lists use a vertical bar. |
| `adsorption.csv.gz` | All 9,582 registered host–gas–pressure conditions. Each native return gives absolute loading, all five block means and the engine confidence halfwidth in mmol/g, together with the seed, force field and runtime. Recovery fields retain the original and final attempt states, the count of recorded timeouts and each attempted wall-time limit in seconds. A missing return has blank numerical fields. |
| `raspa-inputs.zip` | The exact 1,611 prepared CIFs, per-gas molecular definitions and matched force fields. `gasophore gcmc` binds a single row to its simulation inputs and preserves the source preparation. |
| `fixed-cof-adsorption.csv.gz` | Released longer fixed-cohort and interior COF measurements and matched charge-null interventions. Stage, independent seed, block error and applied charge condition distinguish each trajectory. |
| `dilute-insertions.csv.gz`, `adsorption-enthalpy.csv` | Widom insertions by gas, temperature and seed. Enthalpies are expressed in kJ/mol with their endpoint sensitivity intervals and classifications. |
| `site-interventions.csv`, `hypothesis-repeats.csv` | Conditional H₂S Henry-coefficient ratios after local charge attenuation relative to the matched control, and the independent NO/CO measurements testing a registered margin. |

| Pressure | NO returns | CO returns | H₂S returns | Admitted three-gas sets | Three-gas precision passed |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0.30 bar | 1,583 | 1,583 | 1,583 | 1,581 | 1,404 |
| 1.00 bar | 1,611 | 1,611 | 1,609 | 1,607 | 1,539 |

Rigid hosts used their prepared charges in the Ewald sum. Pure-component short trajectories used 1,500 initialization and 5,000 production cycles at 298 K with a shifted 12 Å dispersion cutoff and unit fugacity coefficient. The short screen used 0.30 and 1.00 bar. A fresh build of the release deck reproduced the archived CO loading and halfwidth for 16110N3 on Linux RASPA 3.0.24 (seed 41017). The Windows 3.0.24 binary used for a separate portability check timed out after 900 seconds. Precision passed when loading and halfwidth were positive and the halfwidth was at most the larger of 0.01 mmol/g and 10% of loading. Two COF charge preparations failed chemical admission. Their numerical returns are retained for diagnosis. Apply both qualification columns for a precision-qualified chemical comparison.

[Inventory census](inventory-census.json) gives the sampling time, each gas disposition, per-gas median and 90th-percentile run times, total single-worker hours for returned states, and the number of complete and precision-qualified three-gas triplets. Figure 2 and Table S2 use the current census. The first release used 9,503 returns at 19:50:38 UTC on November 29, 2026. Select `in_v1_0_0_snapshot=True` to recover its 1,581 and 1,530 chemically admitted triplets at 0.30 and 1.00 bar, respectively. Of those, 1,404 and 1,467 passed three-gas precision.

`affinity-trajectories.csv.gz` gives native five-block Widom coefficients in mol kg⁻¹ Pa⁻¹, insertion counts and preparation identities. It covers the registered 100-family temperature study (1,204 trajectories), its 19-family precision follow-up (228), and the two-COF dispersion test (24). `thermal-contrasts.csv` gives the H₂S-minus-CO apparent dilute enthalpy difference in kJ/mol and its endpoint bounds separately for each study. Match the preparation, sample size, gas and temperature before combining trajectories.

`dispersion-contrasts.csv` compares Henry coefficients at 14 and 12 Å in each seed. For a gas pair the observable is the ratio of its two Henry coefficients. The tabulated bounds propagate the simultaneous within-host endpoint intervals. The H₂S/CO change remained unresolved in both COFs.

### Molecular and biochemical evidence

- `framework-components.csv.gz` reports graph descriptors for public MOFid organic fragments and their source preparations. `free-precursor-descriptors.csv.gz` gives calculated descriptors for free precursor graphs, keyed by graph identity. Coordinated components and free molecular precursors have different chemical forms.
- `precursor-calculations.csv.gz` joins 401 ETKDGv3/MMFF94s ensemble calculations and 231 GFN2-xTB/ALPB water–gas estimates to the published free-precursor graph identities. The reference protocol used 16 conformer trials and a 0.25 Å RMS pruning distance. Independent checks admitted 395 conformer and 222 solvation records. Empty estimates carry the numerical hold in the same row. The solvent energy differences apply to the stated gas-optimized geometry.
- `hydration.csv` compares calculated hydration estimates with FreeSolv measurements in kcal/mol. Status fields retain applicability and numerical holds.
- `phase-equilibrium.csv.gz`, `sgc-response.csv.gz` and `exchange.csv.gz` store 1,575 equilibrium vials, 88 enzyme-response scenarios and 120 finite-phase exchanges. Read `protocol_json` for the exact inputs. The units, phase conditions and prescribed rates distinguish these numerical scenarios from material-specific release measurements. Reference constants and both purified-sGC calibrations accompany the tables.
- `cpo27-release-response.csv` contains humidity-triggered molecules per unit cell and mean maximum relaxation with SEM, measured in separate protocols on matched CPO-27 compositions. `co-release.csv` gives digitized swept-gas CO/Mn and reporter-bound CO/Mo. The Mo bounds are published triplicate whiskers of unspecified type. CORF-1 rows are release-curve centers digitized at the scheduled sample times. Timing and row-level source DOIs identify the original figures.
- `binding-site-geometry.csv` gives PDB, chain and ligand identifiers, Fe–ligand distances and iron displacements in Å, and solvent-accessible ligand areas in Å². `sulfide-identifiability.csv.gz` gives the conditional probability of assigning the two rates under the specified sample count, pH, rate ratio, per-reading noise and shared blank error. Each grid cell represents a design condition.
- The CPO-27 humidity-release and myography comparison is from [Cattaneo et al.](https://doi.org/10.1039/C5RA24023A). Purified-sGC calibrations correspond to the [chemical concentration clamp](https://doi.org/10.1124/mol.64.6.1349) and [erythrocyte concentration clamp](https://doi.org/10.1074/jbc.m205936200).

`screen-learning.csv` reports held-out prediction error and rank correlation by gas, pressure and framework class. `descriptor-importance.csv` reports block-permutation loss and source-group bootstrap limits. The model-training cohort is the registered retrospective subset. `reporter-design.csv.gz` records which additional measurement channels distinguish the two sulfide rate assignments.

### Research evaluation

The acquisition tables contain independent fine-grid measurements, coarse observations, round-wise scores and recorded purchases for four mixed, two external MOF and two COF panels. Each study used two common starts and eight subsequent acquisitions. An exact-random expectation or a mean over random draws has no single purchase sequence. The public example recomputes scores from the acquired identities. The numerical replay uses the original pore descriptors, common starts and sequentially revealed coarse measurements.

The multiobjective tables connect 80 preparations to their gas-loading and geometric objectives and report panel-level hypervolume and frontier recovery at 2, 4, 6 and 8 queried materials. `capacity-trajectories.csv` covers independent-seed working-capacity regret for ten development COFs. `capacity-decisions.csv` retains the corresponding model choices, rationales and conditions for revision. `temperature-transfer.csv.gz`, `external-transfer.csv` and `assay-forecast-evaluation.csv` retain paired starts, numerical comparators, model outcomes and baseline advantages. In the pore campaigns, `astra` and `sol` identify GasoPhore-α (gpt-6.2-astra) and GasoPhore-β (gpt-6.2-sol). Report source panels as the independent units.

`octanol-water-assay.json.gz` contains 4,200 ChEMBL assay records. Each observation preserves its relation, validity flags, molecule identity and measured log D at pH 7.4. The exact-graph lookup uses RDKit 2025.09.6.

### Sources and reuse

Original GasoPhore numerical results are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Retain the original credit when redistributing derived tables or input structures.

- The prepared COFs originate from Daniele Ongari, Miriam J. Pougin, Aliaksandr V. Yakutovich, Leopold Talirz and Berend Smit. The optimized, DDEC-charged coordinates are from CURATED v10. [Materials Cloud dataset and CC BY 4.0 terms](https://doi.org/10.24435/materialscloud:cz-kq).
- The MOFs originate from the CoRE MOF 2025 SI collection by Guobin Zhao, Logan M. Brabson, Saumil Chheda and colleagues. Source member paths and publication DOIs identify each preparation. The archive includes the exact bytes used in the simulation. [CoRE MOF 2025 v1.0 and CC BY 4.0 terms](https://zenodo.org/records/15621349).
- The octanol/water assay is attributed to AstraZeneca through [ChEMBL deposit 3301361](https://doi.org/10.6019/CHEMBL3301361), assay CHEMBL3301363. The release selects activity fields and adds canonical isomeric SMILES. This adapted dataset retains its original [CC BY-SA 3.0 Unported license](https://creativecommons.org/licenses/by-sa/3.0/).
- Hydration measurements originate from David L. Mobley and J. Peter Guthrie's FreeSolv database. [Dataset and CC BY 4.0 terms](https://github.com/MobleyLab/FreeSolv). Structure-derived protein measurements identify the corresponding [Protein Data Bank entries](https://www.rcsb.org/).
- Simulation input files encode the laboratory's RASPA configurations. Numerical parameters follow [UFF](https://doi.org/10.1021/ja00051a040), the [monomer NO model](https://doi.org/10.1039/D5CP00784D), [CO model](https://doi.org/10.1021/jp211563e) and [four-site H₂S model](https://doi.org/10.1039/C3RA41682H). Install the [RASPA 3 engine](https://github.com/iRASPA/RASPA3) separately under its upstream license. The software license applies to GasoPhore code.
