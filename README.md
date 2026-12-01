# twinfit

[![PyPI](https://img.shields.io/pypi/v/twinfit)](https://pypi.org/project/twinfit/) [![the five-minute example on Python 3.12](https://github.com/MichelangeloDondi/twinfit/actions/workflows/ci.yml/badge.svg)](https://github.com/MichelangeloDondi/twinfit/actions/workflows/ci.yml) [![MIT license](https://img.shields.io/badge/license-MIT-blue)](LICENSE) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24731495.svg)](https://doi.org/10.5281/zenodo.24731495)

twinfit tests whether a fitted model misses an effect, and where, by reading the fit's residuals against a digital twin of the measurement.

You fit one model to several measured curves at once. twinfit computes many statistics of the residuals and compares each with its value on a digital twin. The twin is synthetic data drawn from the fitted model with the noise estimated from the data, fitted and analyzed in the same way. The report says where on the curves the model misses, what shape the misfit has, and which experimental setting it follows. The setting is the weaker answer: on synthetic curves it is named first on about half of the draws of the count of `docs/VALIDATION.md`, below its mark, and on 1 to 46 percent of the effects of the seven conditions of `docs/analyses/checks`. It names no physical term. You write the term, and twinfit keeps it where its fit ends inside its bounds, the Bayesian information criterion falls by more than 2 and the twin admits the new model. A wrong term that mimics the missing one can also meet these conditions. Its rates are measured on synthetic curves: [docs/VALIDATION.md](https://github.com/MichelangeloDondi/twinfit/blob/v0.2.1/docs/VALIDATION.md). In statistical terms, the twin is a parametric bootstrap from the fitted model, and the report is a specification test by weighted moments of the residuals. Section 1 of the tutorial, [`twinfit/TUTORIAL.md`](twinfit/TUTORIAL.md), maps the package's words to those of the statistics literature.

<!-- calibration -->
On seven kinds of synthetic controls its line, the 95th percentile of the twin and a nominal 5 percent, flags 5 to 9 percent of the fits whose model misses nothing. The highest, 9, is on counts of Rabi flopping, and 8 is where the noise of neighboring points is correlated 0.4 and the description says so. The count, its marks and those that were not met: [docs/analyses/checks](docs/analyses/checks/README.md). A worked example on a published pair of Rydberg states, where a usual check flags more and the package names the setting: [docs/analyses/two-atoms](docs/analyses/two-atoms/README.md).

To install:

```bash
pip install twinfit
```

Linux and macOS, Python 3.12 or later.

![Public cavity ring-down spectra of CO2: what the Voigt profile and the authors' profile leave](twinfit/examples/figures/co2_residuals.png)

*Public cavity ring-down spectra of CO2 (Mondelain et al. 2023, Zenodo record 7687926): the R(24) line at 245 K and three pressures. Left, the Voigt profile, and right, the authors' speed-dependent profile, both fitted here to every temperature at once, without the authors' drift correction. On this line, the one of four where it does so, twinfit puts the Voigt's misfit first at the line center, with the wings changing along the pressure. Over all temperatures the authors' profile lowers this line's reduced chi square from 78.6 to 7.4, and still leaves a misfit beyond its twin, for which this refit is the first suspect.*

Every result, the criteria it met and missed, and which of them came after a fit: [docs/ANALYSES.md](docs/ANALYSES.md).

The page of the package, with a first run of five minutes, is [`twinfit/README.md`](twinfit/README.md). It is also the page of the package on PyPI.

The same five minutes as a notebook, [`notebooks/five_minutes.ipynb`](notebooks/five_minutes.ipynb), whose first cell installs the package with pip and whose commands run through the shell. It is checked on Python 3.12 and 3.14 and not yet in a hosted notebook such as Colab, which opens it at https://colab.research.google.com/github/MichelangeloDondi/twinfit/blob/main/notebooks/five_minutes.ipynb. To cite the package, [`CITATION.cff`](CITATION.cff), which GitHub shows as "Cite this repository".

## Contents of this repository

| folder | contents |
|---|---|
| [`twinfit/`](twinfit/) | the package as PyPI ships it, with its tutorial, its gallery of other fields and the card of an agent |
| [`toy/`](toy/README.md) | the bench of the package: a model of five terms of the author's own line, the two photon line of rubidium from 5S to 6S, from which synthetic traces of known truth are drawn, the programs that count what the package does on them, and their tables |
| [`runs/`](runs/) | the kept row of each draw of three of the counts behind the shares of the README (the pointing, with the place, the setting and the right models, the gallery, and power), from which a table is counted again and a draw made again |
| [`tools/met.py`](tools/met.py) | the reader of every criterion of `toy/thresholds.toml` on the tables |
| [`docs/`](docs/) | [`ANALYSES.md`](docs/ANALYSES.md), two public datasets, the cavity ring-down spectra of four lines of CO2 and the rotation curves of twelve galaxies, every result and its limits, the failures first, [`VALIDATION.md`](docs/VALIDATION.md), what the package was measured to do, [`analyses/probe-line`](docs/analyses/probe-line/README.md), a worked example of which settings make the parameters of a line identifiable, with its own program, [`ROADMAP.md`](docs/ROADMAP.md), the versions that follow, [`DECISIONS.md`](docs/DECISIONS.md), the decisions taken and the questions left open, and [`BUS_TEST.md`](docs/BUS_TEST.md), whether another researcher, a person or an agent, continues the work from PyPI and this repository alone |
| [`data/noise/`](data/noise/) | the law of the noise of each recorded trace of the author, read from the traces, without any sample of them |

The recorded traces of the author are not in this repository. The package does not need them, and the bench draws its traces from the model of five terms.

## Versions and citation

The changes of each version are in [`CHANGELOG.md`](CHANGELOG.md). To cite twinfit: M. Dondi, twinfit, version 0.2.1 (2026), Zenodo, https://doi.org/10.5281/zenodo.24731496. Every version together is https://doi.org/10.5281/zenodo.24731495. GitHub's "Cite this repository" reads [`CITATION.cff`](CITATION.cff), which carries the DOI of every version together.

## Taking the work over

[`twinfit/CONTINUING.md`](twinfit/CONTINUING.md) is written for a researcher who continues this work. It states where each part is, what to run in the first hour, and where each line of work starts. In an installed package it stands beside the README, in the folder that `python -m twinfit guide readme` names.

## Licence

MIT, [`LICENSE`](LICENSE).
