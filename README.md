<img src="assets/gasophore.svg" alt="GasoPhore" width="350">

## Overview

GasoPhore connects a research model to instruments in materials chemistry and chemical biology. Its demonstration follows nitric oxide, carbon monoxide and hydrogen sulfide from adsorption in porous frameworks to measurements of release and biochemical response. Each research session retains the hypothesis, instrument choice, observation and revision.

<img src="assets/overview.svg" alt="Gas inventories for 1,404 qualified frameworks and frontier recovery over three acquisition rounds." width="720">

At 0.30 bar, each point represents a framework with precision-qualified measurements for all three gases. The acquisition curves give mean frontier-member recovery across four independent panels. [Reproduce the figure](examples/06_plot_overview.py).

## Installation

Use Python 3.10 or newer in a virtual environment. The downloadable wheel also includes the skill guides, example programs and research tables.

```sh
git clone --branch v1.1.0 https://github.com/zzhenglab/GasoPhore.git
cd GasoPhore
python -m pip install .
```

Optional extras install the model client (`.[agent]`), molecular tools (`.[chemistry]`), crystal geometry tools (`.[geometry]`) or plotting (`.[plots]`).

## Scientific skills

The [17 skill guides](skills/README.md) give the inputs, executable example, supporting dataset and interpretation for each operation. Start with [gas adsorption](skills/porous-sorption/SKILL.md), [descriptor importance](skills/screen-learning/SKILL.md) or [biochemical kinetics](skills/biochemical-kinetics/SKILL.md). Run `gasophore skills` for the actions available to the live agent.

## Quick start

```sh
python examples/01_adsorption.py
python examples/02_hypothesis.py
python examples/03_cross_domain.py
python examples/04_acquisition.py
```

These offline examples retrieve and prepare GCMC, test a registered chemical hypothesis, compare exposure histories and rescore archived acquisitions. To execute an independent trajectory with Linux RASPA 3.0.24 installed:

```sh
gasophore gcmc 16110N3 CO 30000 co-run --seed 89117 --engine raspa3
```

For an NO tutorial at 298 K and 1 bar, prepare inputs with `gasophore gcmc 16110N3 NO 100000 no-run --seed 89117`; add `--engine raspa3` to run them with Linux RASPA 3.0.24 installed.
The [live agent example](examples/05_live_research.py) uses an available model, the agent extra and `OPENAI_API_KEY`. A named SQLite study retains decisions and results between invocations.

## Computational data

[Download the GCMC results ZIP](https://github.com/zzhenglab/GasoPhore/releases/download/v1.1.0/gasophore-gcmc-results-v1.1.0.zip) for the finite-pressure inventories, block uncertainties, native engine properties, fixed-cohort results and matched simulation inputs.

The [tables and inputs](data/README.md) cover 810 MOFs and 801 COFs, 9,582 registered gas–pressure conditions, molecular and biochemical references, chemical interventions and independent acquisition benchmarks. At 1 bar, 1,609 of 1,611 H₂S trajectories returned. Each return includes the loading, uncertainty and five block means. The census gives the population shown in Figure 2. The `in_v1_0_0_snapshot` field also recovers the first release.

<img src="assets/cpo27.svg" alt="Humidity-triggered NO release and intact-artery relaxation for four CPO-27 compositions, measured in separate assays." width="480">

## Testing

```sh
python -m unittest discover -s tests -v
```

## Citation and license

Cite the [versioned release](https://github.com/zzhenglab/GasoPhore/releases/tag/v1.1.0) using [CITATION.cff](CITATION.cff). The [MIT license](LICENSE) covers the software. [Data credits and reuse terms](data/README.md#sources-and-reuse) identify third-party sources.
