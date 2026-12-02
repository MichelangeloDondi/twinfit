# Twinfit

[![PyPI](https://img.shields.io/pypi/v/twinfit)](https://pypi.org/project/twinfit/) [![The five-minute example](https://github.com/MichelangeloDondi/twinfit/actions/workflows/ci.yml/badge.svg)](https://github.com/MichelangeloDondi/twinfit/actions/workflows/ci.yml) [![MIT license](https://img.shields.io/badge/license-MIT-blue)](https://github.com/MichelangeloDondi/twinfit/blob/main/LICENSE) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24731495.svg)](https://doi.org/10.5281/zenodo.24731495)

**Locate what your model is missing.**

Twinfit is a Python package for the joint fit of one model to several measured curves, such as spectra recorded at different powers, temperatures or pressures. It compares the residuals of the fit with those of a digital twin, synthetic data drawn from the fitted model with the noise of the measurement. It reports where the model misses, with what shape, and along which setting.

## Motivation

A fit splits a missing effect in two. The free parameters absorb one part, which biases them and never appears in the residuals. The other part stays in the residuals. The bias comes from the part that cannot be seen. The part that can be seen is the clue: Twinfit uses it to locate the effect, so that the right term can be added to the model.

![The part of a missing effect that a fit absorbs, the part left in the residuals, and the bias](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/absorbed.png)

*A Lorentzian line with a weak satellite, 3.5 percent of its height, fitted with the Lorentzian alone. The center and the width move by 4 standard errors.*

## Method

Twinfit draws synthetic sets from the fit and its noise, fits each in the same way, and compares weighted moments of the residuals with theirs, under one critical value for the whole family. In statistics this is a parametric bootstrap.

![A fit with a good chi square, and its residuals against the twin](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/twin.png)

*The same line, one noisy set. The reduced chi square is 1.06, and the residuals stand beyond the twin.*

The report names no physics. You, or an AI agent, propose the term. Twinfit keeps it when the Bayesian information criterion falls by more than 2 and the twin of the new model admits it. A wrong term that mimics the effect can pass as well.

## Example

```python
import json
from twinfit import loop
from twinfit.examples import gallery

gallery.write("clock", "clock")        # five synthetic spectra of a clock, with a light shift planted
loop.run("clock", n=0, sets=30)        # the fit, its twin and the report, about a minute
first = json.load(open("clock/loop/model_0.json"))["where"]["first_of_each_question"]
print(first["where"], "|", first["changes along"])
# the asymmetry | the core along power
```

The misfit of a Lorentzian line follows the power of the probe, as a light shift does.

## Validation

| On synthetic curves | Result |
|---|---|
| False alarms, nominal 5 percent | 5 to 9 percent on seven kinds of controls |
| Right setting named first | 55 percent of 800 draws of the bench's synthetic line (target 60), 21 percent over seven other kinds of effect |
| Detection against the best of seven usual checks | Better on one kind of effect of seven, and not distinguishable on the others |

The counts, with the criteria that were not met, are in [VALIDATION](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/VALIDATION.md) and in the [comparison with the usual checks](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/analyses/checks/README.md). Two public datasets, CO2 spectra and galaxy rotation curves, are in [ANALYSES](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/ANALYSES.md).

## Installation

```bash
pip install twinfit
```

Linux and macOS, Python 3.12 or later, the versions that numpy 2.5 supports. Twinfit takes numpy 2.5 as its oldest numpy: in one timing on each machine it convolved 12.5 times faster than numpy 1.26 on Apple silicon, the operation behind the terms that broaden a line, and 1.2 times slower on Linux x86-64.

## Use of AI

Twinfit was developed with Claude Code, which wrote code, tests and documentation under my direction. The aims, the physics and the scientific decisions are my own, as is the responsibility for the content. Every rate of the validation table is computed by a program of this repository from its counts.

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
