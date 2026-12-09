# Twinfit

[![PyPI](https://img.shields.io/pypi/v/twinfit)](https://pypi.org/project/twinfit/) [![The five-minute example](https://github.com/MichelangeloDondi/twinfit/actions/workflows/ci.yml/badge.svg)](https://github.com/MichelangeloDondi/twinfit/actions/workflows/ci.yml) [![MIT license](https://img.shields.io/badge/license-MIT-blue)](https://github.com/MichelangeloDondi/twinfit/blob/main/LICENSE) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24731495.svg)](https://doi.org/10.5281/zenodo.24731495)

**Locate what your model is missing.**

Twinfit is a Python package for the joint fit of one model to several measured curves, such as spectra recorded at different powers, temperatures or pressures. It compares the residuals of the fit with those of a digital twin, synthetic data drawn from the fitted model with the noise of the measurement. It reports where the model misses, with what shape, and along which setting, at the rates measured below on synthetic curves.

## Motivation

A fit splits a missing effect in two. The free parameters absorb one part, which biases them and never appears in the residuals. The other part stays in the residuals. The absorbed part biases the parameters, and only the remainder shows in the residuals. That remainder is the clue: Twinfit uses it to locate the effect, so that the right term can be added to the model.

![The part of a missing effect that a fit absorbs, the part left in the residuals, and the bias](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/absorbed.png)

*A Lorentzian line with a weak satellite, 3.5 percent of its height, fitted with the Lorentzian alone. The center and the width move by 4 standard errors.*

## Method

Twinfit draws synthetic sets from the fit and its noise, fits each in the same way, and compares weighted moments of the residuals with theirs, under one critical value for the whole family. In statistics this is a parametric bootstrap.

![A fit with a good chi square, and its residuals against the twin](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/twin.png)

*The same line, one noisy set. The reduced chi square is 1.06, and the residuals stand beyond the twin.*

The report names no physics. You, or an AI agent, propose the term. Twinfit keeps it when the Bayesian information criterion falls by more than 2 and the residuals of the new model pass against its own twin. A wrong term that mimics the effect can pass as well.

## Example

```python
import json
from twinfit import loop
from twinfit.examples import gallery

gallery.write("clock", "clock")        # five synthetic spectra of a clock, with a light shift planted
loop.run("clock", n=0, sets=30)        # the fit, its twin and the report, one to two minutes
first = json.load(open("clock/loop/model_0.json"))["where"]["first_of_each_question"]
print(first["where"], "|", first["changes along"])
# the asymmetry | the core along power
```

The residuals are odd about the line center and their sign flips with the probe power: the center moves with the power, as a probe light shift moves it. The printed line is that of the example's seeded noise. Over 40 noise seeds the report names the power in all 40, "the asymmetry along power" 25 times and "the core along power" 15 times.

## Validation

| On synthetic curves | Result |
|---|---|
| False-positive rate, nominal 5 percent | 5 to 9 percent on seven kinds of null simulations, above 5 by an exact test on two: Rabi flopping, 9 percent, and correlated noise, 8 percent |
| Location of the omitted term ranked first or tied, against the location the package reads on noiseless curves (chance 25 to 50 percent) | 76 percent of 1600 simulated data sets of a vapor-cell line (target 60), 45 percent for a width that grows steeply along a control parameter |
| Correct control parameter ranked first | 55 percent of 800 simulated data sets of a vapor-cell line (target 60), 21 percent over seven other kinds of effect |
| Detection rate against the best of seven standard residual tests | Higher on one kind of effect of seven, a width that grows with the pressure, by 33 points [+18, +43]. On the six others the 95 percent interval of the difference reaches zero, and the criteria for claiming a higher rate were not met |

The Monte Carlo studies, with the criteria that were not met, are in [VALIDATION](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/VALIDATION.md) and in the [comparison with the standard tests](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/analyses/checks/README.md). Two public datasets, CO2 spectra and galaxy rotation curves, and a design study on a published Rydberg pair are in [ANALYSES](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/ANALYSES.md).

## Installation

```bash
pip install twinfit
```

Linux and macOS, Python 3.12 or later, numpy 2.5 or later and scipy 1.16 or later.

## Use of AI

Twinfit was developed with Claude Code, which wrote code, tests and documentation under my direction. The aims, the physics and the scientific decisions are my own, as is the responsibility for the content. The rates were estimated by programs of the repository on the code of 0.1.3, which later versions do not change in the parts the studies use.

In use AI is optional: an agent can propose terms as a researcher does, and both are tested in the same way.

## Documentation

| | |
|---|---|
| [Tutorial](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/TUTORIAL.md) | From a first project to the best model |
| [Manual](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/README.md) | Every command, file and term |
| [Examples](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/EXAMPLES.md) | Projects of other fields |
| [Contents](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/CONTENTS.md) | What each folder of the repository holds |
| [Agents](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/agent/AGENT.md) | How an AI agent runs the loop |

## Citation

M. Dondi, *Twinfit*, https://doi.org/10.5281/zenodo.24731495. MIT license.

Related work by the same author: [EIT cooling of ⁸⁷Rb in a hollow-core fiber](https://github.com/MichelangeloDondi/Rb87-D1-clock-EIT-infiber-cooling), [Rb 5S→6S two-photon spectroscopy and its digital twin](https://github.com/MichelangeloDondi/Rb-5S-6S-analysis).
