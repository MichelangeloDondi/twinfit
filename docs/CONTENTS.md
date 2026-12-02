# Contents and hand-over

## Contents of the repository

| folder | contents |
|---|---|
| [`twinfit/`](../twinfit/) | the package as PyPI ships it, with its tutorial, its gallery of other fields and the card of an agent |
| [`toy/`](../toy/README.md) | the bench of the package: a model of five terms of the author's own line, the two photon line of rubidium from 5S to 6S, from which synthetic traces of known truth are drawn, the programs that count what the package does on them, and their tables |
| [`runs/`](../runs/) | the kept row of each draw of three of the counts behind the shares of the README (the pointing, with the place, the setting and the right models, the gallery, and power), from which a table is counted again and a draw made again |
| [`tools/met.py`](../tools/met.py) | the reader of every criterion of `toy/thresholds.toml` on the tables |
| [`docs/`](.) | [`ANALYSES.md`](ANALYSES.md), two public datasets, the cavity ring-down spectra of four lines of CO2 and the rotation curves of twelve galaxies, every result and its limits, the failures first, [`VALIDATION.md`](VALIDATION.md), what the package was measured to do, [`analyses/probe-line`](analyses/probe-line/README.md), a worked example of which settings make the parameters of a line identifiable, with its own program, [`ROADMAP.md`](ROADMAP.md), the versions that follow, [`DECISIONS.md`](DECISIONS.md), the decisions taken and the questions left open, and [`BUS_TEST.md`](BUS_TEST.md), whether another researcher, a person or an agent, continues the work from PyPI and this repository alone |
| [`data/noise/`](../data/noise/) | the law of the noise of each recorded trace of the author, read from the traces, without any sample of them |

The recorded traces of the author are not in this repository. The package does not need them, and the bench draws its traces from the model of five terms.

## Taking the work over

[`twinfit/CONTINUING.md`](../twinfit/CONTINUING.md) is written for a researcher who continues this work. It states where each part is, what to run in the first hour, and where each line of work starts. In an installed package it stands beside the README, in the folder that `python -m twinfit guide readme` names.
