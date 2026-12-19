# Contents of the repository

| path | contents |
|---|---|
| [`twinfit/`](../twinfit/) | the package as PyPI distributes it, with its manual, tutorial, worked examples from other fields, and the pages for an AI agent |
| [`notebooks/five_minutes.ipynb`](../notebooks/five_minutes.ipynb) | the five-minute example of the manual as a notebook |
| [`toy/`](../toy/README.md) | the test bench: a five-term model of the two-photon line of rubidium from 5S to 6S, from which synthetic traces of known truth are simulated, the programs of the Monte Carlo studies run on them, and their tables |
| [`runs/`](../runs/) | the result of each realization of three of those studies, from which their tables are recomputed |
| [`tools/met.py`](../tools/met.py) | the comparison of every validation criterion of `toy/thresholds.toml` with the tables |
| [`data/noise/`](../data/noise/) | the noise model of each of my recorded traces, without any sample of them |
| [`docs/VALIDATION.md`](VALIDATION.md) | the rates the package was measured to achieve on synthetic data, with the criteria met and not met |
| [`docs/ANALYSES.md`](ANALYSES.md) | the analyses of two public datasets and of synthetic cases, with their limits |
| [`docs/analyses/`](analyses/) | one folder per analysis, with its page, data, programs and figures |
| [`docs/figures/`](figures/) | the figures of the first page, and the program of the two drawn from synthetic data. The figure of the recorded spectra is drawn from my traces, which are not in the repository |
| [`docs/LIMITS.md`](LIMITS.md) | the scope and the limits: the conditions under which the results of the first page hold, what is not yet validated, the known weak points of the fit and the roadmap |
| [`docs/NUMERICS.md`](NUMERICS.md) | the numerical checks of the fit in full: undetermined parameters, the retention of a term, convergence and uncertainties, with what was measured on which version |
| [`docs/ROADMAP.md`](ROADMAP.md) | the next versions, known issues and the rules for a new version |
| [`docs/DECISIONS.md`](DECISIONS.md) | the design decisions and the thresholds set after results were seen |
| [`docs/BUS_TEST.md`](BUS_TEST.md) | the test of whether a newcomer can continue the work from PyPI and this repository alone, and its results |

My recorded traces are not in the repository. The package does not need them, and the test bench simulates its traces from the five-term model.

A researcher taking over the work starts with [`twinfit/CONTINUING.md`](../twinfit/CONTINUING.md): where each part is, what to run in the first hour, and where each line of work starts. In an installed package it stands beside the manual, in the folder of the package, which `python -m twinfit guide readme` prints.
