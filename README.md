# Twinfit

[![PyPI](https://img.shields.io/pypi/v/twinfit)](https://pypi.org/project/twinfit/) [![The example, tested on Python 3.12 to 3.15](https://github.com/MichelangeloDondi/twinfit/actions/workflows/ci.yml/badge.svg)](https://github.com/MichelangeloDondi/twinfit/actions/workflows/ci.yml) [![MIT license](https://img.shields.io/badge/license-MIT-blue)](https://github.com/MichelangeloDondi/twinfit/blob/main/LICENSE) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24731495.svg)](https://doi.org/10.5281/zenodo.24731495)

**Locate what your model is missing.**

**Status:** beta, version 0.2.6. Tested on simulated data and on two public datasets, not yet used by a researcher outside the project.

Twinfit is a Python package for the joint fit of one model to several measured curves, such as spectra recorded at different powers, temperatures or pressures. It compares the residuals of the fit with those of a digital twin, synthetic data drawn from the fitted model with the noise of the measurement, and reports where the model misses, with what shape, and along which control parameter.

**A Rydberg example.** A simulated study of this repository takes the Rydberg pair of [W. Xu et al., Phys. Rev. Lett. 127, 050501 (2021)](https://doi.org/10.1103/PhysRevLett.127.050501) on its full fine and Zeeman structure. It uses none of that experiment's data and does not model it. With the pair's structure, the Gaussian shape of the cloud, the field and the line width known, the excitation line of a probe atom selects the 1/R³ law of the pair without the cloud's size in 39 of 40 simulated data sets at 9 G and 117 shots per detuning, 95 percent interval 87 to 100 percent, and in 34 of 40 at the χ² threshold of 3.84, a small instance of Hamiltonian learning with a local probe. The line cannot fix C₃ without the cloud's size, a degeneracy that a tweezer array, where the distances are set, would remove. This model selection uses standard least-squares fits. In a second study of the same pair, at 1031 shots per detuning, twinfit detects a fit that omits the exchange term in 90 percent of the simulated data sets and the best of seven standard residual tests in 88 percent, a difference of +2 percentage points [-5, +10] ([the study](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/analyses/two-atoms/README.md)).

## Motivation

A fit splits a missing effect in two. The free parameters absorb one part, which biases them and never appears in the residuals. The rest stays in the residuals, and Twinfit uses it to locate the effect, so that the right term can be added to the model.

![The part of a missing effect that a fit absorbs, the part left in the residuals, and the bias](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/absorbed.png)

**Fig. 1. A missing effect, split by the fit.** *Left, a satellite 3.5 percent of the height of a Lorentzian line (dashed), fitted with the Lorentzian alone: the part the fit absorbs (blue, 72 percent of the effect's sum of squares) and the part left in the residuals (orange), which stays inside the noise of one sample (gray band). Right, the resulting biases: the center and the width move by 4 standard errors.*

## Method

Twinfit draws synthetic sets from the fit and its noise, fits each in the same way, and compares weighted moments of the residuals with the same moments of the synthetic residuals, under one familywise critical value, which bounds the false-positive rate over all the statistics together. In statistics this is a parametric bootstrap.

![A fit with a good chi square, and its residuals against the twin](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/twin.png)

**Fig. 2. A good χ² and the residuals against the twin.** *Left, one noisy set of the line of Fig. 1 and its Lorentzian fit, reduced χ² 1.06. Right, the residuals in 16 bins, in units of their error, against 200 synthetic sets drawn from the fit (blue band, 95 percent): one bin, at one width from the center, reaches 4.4 against the familywise critical value of 2.7 (dashed). Drawn with scipy by `docs/figures/make_figures.py`, as an illustration of the method.*

The report names no physics. You, or an AI agent, propose the term. Twinfit keeps it when the Bayesian information criterion falls by more than 2 and the residuals of the new model pass against its own twin. A wrong term that mimics the effect can pass as well.

## Installation

```bash
pip install twinfit
```

Linux and macOS, Python 3.12 or later, numpy 2.5 or later and scipy 1.16 or later. Windows is not supported, since the loop locks its files with `fcntl`.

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

The residuals are odd about the line center and their sign flips with the probe power: the center moves with the power, as a probe light shift moves it. The printed line gives where the residuals deviate, then the part of the line that changes and the control parameter it changes along. It is that of the example's fixed noise seed. Over 40 noise seeds the report names the power in all 40, "the asymmetry along power" 25 times and "the core along power" 15 times.

## Validation

| On simulated data | Result |
|---|---|
| False-positive rate, nominal 5 percent | 5 to 9 percent on seven kinds of null simulations, above 5 by an exact test on two, Rabi flopping, 9 percent, and correlated noise, 8 percent, and on Rabi flopping alone after a Bonferroni correction for the seven |
| Location of the omitted term ranked first or tied, against the location the package reads on noiseless curves (chance 25 to 50 percent) | 76 percent of 1600 simulated data sets of a vapor-cell line, each omitted term at the size it has in the simulated line (target 60), and 8 percent at half that size. 45 percent for collisional broadening, a width that grows steeply along a control parameter |
| Correct control parameter ranked first | 55 percent of 800 simulated data sets of a vapor-cell line at the same size (target 60, not met). 21 percent over seven other kinds of effect, each sized to raise the noiseless χ² by 16 to 51, 18 for most |
| Detection rate against the best of seven standard residual tests, at the same sizes | Higher on one kind of effect of seven, a width that grows with the pressure, by 33 points [+18, +43]. On the six others the 95 percent interval of the difference reaches zero, and the criteria for claiming a higher rate were not met |

The Monte Carlo studies, with the criteria that were not met, are in [VALIDATION](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/VALIDATION.md) and in the [comparison with the standard tests](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/analyses/checks/README.md). Two public datasets, CO2 spectra and galaxy rotation curves, and the design study on the Rydberg pair of W. Xu et al. are in [ANALYSES](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/ANALYSES.md). One realization of the location study is made again from its seed in about 30 seconds, on Python 3.14, whose syntax trees the study's checks compare:

```bash
git clone https://github.com/MichelangeloDondi/twinfit && cd twinfit
python toy/again.py "2 hidden under 1" 7
```

## Use of AI

Twinfit was developed with Claude Code, which wrote code, tests and documentation under the author's direction. The aims, the physics and the scientific decisions are the author's, as is the responsibility for the content. The rates of VALIDATION were estimated on the code of 0.1.3, and the comparison with standard tests on that of 0.2.0, which keeps the code of 0.1.3 in the parts both use.

Using the package requires no AI: an agent can propose terms as a researcher does, and both are tested in the same way.

## Documentation

| | |
|---|---|
| [Tutorial](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/TUTORIAL.md) | From a first project to the best model |
| [Manual](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/README.md) | Every command, file and term |
| [Examples](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/EXAMPLES.md) | Projects of other fields |
| [Contents](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/CONTENTS.md) | What each folder of the repository holds |
| [Agents](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/agent/AGENT.md) | How an AI agent runs the loop |

## Citation

M. Dondi, *Twinfit*, version 0.2.6 (2026), https://doi.org/10.5281/zenodo.24731495. MIT license.

## Related work

Two other public works by the same author:

- [Rb-5S-6S-analysis](https://github.com/MichelangeloDondi/Rb-5S-6S-analysis): two-photon spectroscopy of the rubidium 5S→6S line at 993 nm, with the line built atom by atom and a digital twin of the experiment.
- [Rb87-D1-clock-EIT-infiber-cooling](https://github.com/MichelangeloDondi/Rb87-D1-clock-EIT-infiber-cooling): a design study of EIT ground-state cooling of ⁸⁷Rb atoms in a hollow-core fiber lattice, refined one physical effect at a time.
