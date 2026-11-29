<img src="assets/gasophore.svg" alt="GasoPhore" width="350">

## Overview

GasoPhore connects a research model to scientific instruments for materials chemistry and chemical biology. Its published demonstration follows nitric oxide, carbon monoxide and hydrogen sulfide from porous framework inventories to questions about molecular availability. Each research session records the hypothesis, selected skill, returned evidence and revision.

## Installation

Use Python 3.10 or newer. From a terminal in an activated virtual environment, run

```sh
git clone --branch v1.0.0 https://github.com/zzhenglab/GasoPhore.git
cd GasoPhore
python -m pip install .
```

The base installation includes the scientific tables and four offline examples. Optional extras install the live model client (`.[agent]`), molecular descriptors and learning (`.[chemistry]`), or periodic geometry tools (`.[geometry]`).

## Scientific skills

[Skill instructions](skills) cover evidence retrieval, acquisition, crystal identity, sorption, charge interventions, linker chemistry, speciation, phase exchange and biochemical kinetics. Run `gasophore skills` to list the actions available to the research model.

## Quick start

```sh
python examples/01_adsorption.py
python examples/02_hypothesis.py
python examples/03_cross_domain.py
python examples/04_acquisition.py
```

These examples retrieve a GCMC result and prepare its inputs, test a registered hypothesis, compare published release evidence with conditional enzyme responses, and independently score archived agent purchases. To execute a new simulation, supply a Linux RASPA 3.0.24 executable:

```sh
gasophore gcmc 16110N3 CO 30000 co-run --seed 89117 --engine raspa3
```

[Live research](examples/05_live_research.py) requires the agent extra, an available model and `OPENAI_API_KEY`. Each step can purchase one provider call. Passing `--engine` to `gasophore research` enables model-selected local GCMC repeats. A named SQLite study retains the evidence and decisions across invocations.

## Computational data

The [data directory](data) contains 9,503 returned short trajectories across 810 MOFs and 801 COFs, structural descriptors, dilute affinities, charge interventions, molecular and biochemical calculations, and independent evaluation results. The [data guide](data/README.md) gives conditions, qualification rules, source credit and units.

<img src="assets/cpo27.svg" alt="Humidity-triggered NO release and intact-artery relaxation for four CPO-27 compositions, measured in separate assays." width="480">

## Testing

```sh
python -m unittest discover -s tests -v
```

## Citation and license

Cite the [versioned release](https://github.com/zzhenglab/GasoPhore/releases/tag/v1.0.0) using [CITATION.cff](CITATION.cff). The [MIT license](LICENSE) covers the software. Data attribution and reuse terms appear in the [data guide](data/README.md).
