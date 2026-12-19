# Twinfit

[![tests](https://github.com/MichelangeloDondi/twinfit/actions/workflows/ci.yml/badge.svg)](https://github.com/MichelangeloDondi/twinfit/actions/workflows/ci.yml) [![release](https://img.shields.io/github/v/release/MichelangeloDondi/twinfit)](https://github.com/MichelangeloDondi/twinfit/releases) [![python](https://img.shields.io/badge/python-3.12%20%7C%203.13%20%7C%203.14%20%7C%203.15-3776AB?logo=python&logoColor=white)](https://pypi.org/project/twinfit/) [![license: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](https://github.com/MichelangeloDondi/twinfit/blob/main/LICENSE)

**Twinfit finds where a fitted physical model falls short, and tests the physical terms proposed to fix it.**

In precision spectroscopy and metrology, an effect that the model lacks ends up in the systematic uncertainty, or biases the fitted parameters while the fit still passes the χ² test. Twinfit fits all the measurements of an experiment jointly, simulates the experiment under the fitted model and compares the residuals with those of the simulations. Read against the simulations, the residuals show where the model fails, with which shape and along which experimental control. This constrains the mathematical form of the missing term.

The researcher, or an AI agent, then proposes physical terms of that form, and Twinfit tests each one on the data and on simulations. The search is driven by the data and the choice by the physics. The aim is to move effects out of the systematic uncertainty and into the model, where their size is fitted with an uncertainty.

## The recorded spectra

I proposed, built and ran a [Doppler-free two-photon experiment on rubidium](https://github.com/MichelangeloDondi/Rb-5S-6S-analysis) at 993 nm at OIST, and wrote Twinfit for a problem in its [spectra](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/RUBIDIUM.md): a power-dependent broadening and a change in laser noise could leave similar signatures in the wings of the line.

![Eight recorded spectra of the two-photon line of rubidium, fitted jointly, with their residuals](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/recorded.png)

**Fig. 1. Joint fit of eight recorded spectra.** *The 5S → 6S two-photon line of ⁸⁵Rb (F = 3), recorded at four cell temperatures (at 225 mW) and five probe powers (at 130 °C), with the joint fit of one model (colored lines). Lower panels: the residuals averaged over each MHz, in units of their standard error. The gray band marks ±1.96.*

The model has five contributions to the line shape: the natural linewidth, self-broadening by collisions between rubidium atoms, pressure broadening by a gas that permeated the cell, the frequency noise of the laser and transit-time broadening. Its reduced χ² is 1.07. Against the simulations, Twinfit finds that the wings change with probe power, with a statistic of 6.51 against a critical value of 2.92, the 95th percentile of the largest statistic over the simulated data sets. The light shift of the probe, power broadening and saturation are the candidate terms to test next.

## A good χ² can hide a bias

A simulated satellite with 3.5% of the height of the main peak shifts the fitted center of a single Lorentzian by four standard errors, at a reduced χ² of 1.06. The residuals, read against simulations, show where the model fails.

![The part of a missing effect that a fit absorbs, the part left in the residuals, and the bias](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/absorbed.png)

**Fig. 2. Bias from an unresolved satellite.** *The Lorentzian fit absorbs 72% of the satellite’s squared signal (blue). What remains (orange) lies within the noise of a single sample (gray). Right: the bias of the fitted center and width.*

![A fit with a good chi square, and its residuals against the twin](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/twin.png)

**Fig. 3. Residuals against simulations.** *Left: the Lorentzian fit to one noisy realization, reduced χ² 1.06. Right: the standardized residuals in 16 bins against 200 simulations of the fitted model (blue band, 95%). One linewidth from the center the residual reaches 4.4 standard errors, above the familywise threshold of 2.7 for known noise (dashed).*

## The method

1. **Fit jointly.** One physical model is fitted to curves recorded at several powers, temperatures or pressures, each curve with its own nuisance parameters.
2. **Simulate and refit.** Synthetic data are drawn from the fitted model and the specified noise process and fitted again. This parametric bootstrap shows which residual patterns the fit itself produces.
3. **Locate the discrepancy.** The residuals are compared with the simulated ones by their sign, their position on the line and their change along each experimental control.
4. **Test a physical term.** The extended model is kept when its fit converges inside its bounds, the Bayesian information criterion falls by more than two, and fits of data simulated from it return its shared parameters.

The diagnostics include generalized moments of the residuals about the fitted center, paired frequency windows, level crossings on the two flanks, robust loss functions, and Fourier and wavelet scans.

## Which parameters the data determine

A fit cannot separate two contributions that enter the model only through their sum, and Twinfit reports this in place of two uncertainties. Below, the half width of a Lorentzian line is the sum of a constant part and a part that grows in proportion to the density. Measured at one density, the two parts cannot be distinguished. Measured at three densities, both are determined.

```python
import numpy as np
from twinfit import fit
from twinfit.problem import Problem, Record


def model(x, shared, own, design):
    width = shared[0] + shared[1] * design["density"]
    return own[0] / (1.0 + (x / width) ** 2) + own[1]


def measured(densities):
    rng, x = np.random.default_rng(2), np.linspace(-10.0, 10.0, 201)
    return [Record(x, model(x, [0.6, 0.4], [1.0, 0.0], {"density": d}) + 0.01 * rng.standard_normal(x.size),
                   np.full(x.size, 0.01), {"density": d}, f"density {d:g}") for d in densities]


for densities in ((1.0, 1.0, 1.0), (0.5, 1.0, 2.0)):
    problem = Problem(measured(densities), model, ("width at zero density", "width per unit density"),
                      ("height", "level"), [0.5, 0.5], lambda rec: [1.0, 0.0],
                      bounds_shared=([0.0, 0.0], [5.0, 5.0]))
    out = fit(problem)
    print("densities", densities)
    for j, name in enumerate(problem.shared):
        why = out.no_bar(j, problem.shared)
        print(f"  {name}: {out.shared[j]:.3f} ± {out.sd[j]:.3f}" if why is None else f"  {name}: {why}")
```

```
densities (1.0, 1.0, 1.0)
  width at zero density: not told apart from width per unit density
  width per unit density: not told apart from width at zero density
densities (0.5, 1.0, 2.0)
  width at zero density: 0.599 ± 0.007
  width per unit density: 0.402 ± 0.006
```

The simulated values are 0.6 and 0.4. The design that separates two contributions is a control along which they change differently, here the density.

Where the design cannot tell two contributions apart, the data fix only their combination, and one of them must come from an independent calibration, with its uncertainty carried as a systematic.

## Results on simulated data

On simulated spectra, where the truth is known, Twinfit

- retained all four contributions to a rubidium line, each given to it as a candidate term, in **389 of 400** sequential model selections, and rejected a broad pedestal absent from the data in all 400,
- detected an omitted pressure broadening in **62%** of trials, against 29% for the best of seven standard residual tests at the same false-positive rate, with no difference established on six other effects, and
- ranked the location of the discrepancy first, or tied for first, in **76%** of 1,600 vapor-cell datasets at full effect size, against 25 to 50% by chance.

I also applied it to public [CO₂ spectra and galaxy rotation curves](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/ANALYSES.md). The [validation page](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/VALIDATION.md) gives every criterion with its result, and [scope and limits](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/LIMITS.md) the conditions under which these numbers hold.

## Outlook

A longer-term goal is for Twinfit to rank candidate measurements by how well they determine the parameters and separate competing predictions. In spectroscopy, the design variables include temperature, optical power and scan range.

## Installation

```bash
python -m pip install twinfit==0.2.12
```

or, from the release tag:

```bash
python -m pip install git+https://github.com/MichelangeloDondi/twinfit@v0.2.12
```

Linux and macOS, Python 3.12 or later, numpy 2.5 or later and scipy 1.16 or later.

## Documentation

| | |
|---|---|
| [Tutorial](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/TUTORIAL.md) | Fitting a first model and testing extensions |
| [Manual](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/README.md) | Every command, file and term |
| [Examples](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/EXAMPLES.md) | Worked examples from other fields |
| [Rubidium](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/RUBIDIUM.md) | The recorded spectra and the report on them |
| [Validation](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/VALIDATION.md) | The studies on simulated data, criterion by criterion |
| [Scope and limits](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/LIMITS.md) | Assumptions, open points and the roadmap |
| [Contents](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/CONTENTS.md) | Source files, datasets and benchmarks |

## Related work

- [Rubidium 5S → 6S two-photon spectroscopy](https://github.com/MichelangeloDondi/Rb-5S-6S-analysis): I proposed, built and ran this experiment during a six-month visit to the unit of Professor Síle Nic Chormaic at OIST in 2025. Its analysis fits all the spectra jointly and plans with simulations how new measurements can improve and extend the results.
- [EIT cooling of ⁸⁷Rb to the axial ground state in a hollow-core fiber](https://github.com/MichelangeloDondi/Rb87-D1-clock-EIT-infiber-cooling): in Bologna I designed and built a 1064 nm optical conveyor belt to transport ⁸⁷Rb atoms into a hollow-core fiber. I designed EIT cooling for atoms inside the fiber, modeled how the guided intensity profile affects it and proposed a Raman sideband measurement to test the prediction.

## Citation

M. Dondi, *Twinfit*, version 0.2.12 (2026), https://github.com/MichelangeloDondi/twinfit. MIT license.

[`CITATION.cff`](https://github.com/MichelangeloDondi/twinfit/blob/main/CITATION.cff) gives the same reference, and [`CHANGELOG.md`](https://github.com/MichelangeloDondi/twinfit/blob/main/CHANGELOG.md) lists the contents of each version.

## Author

**Michelangelo Dondi.** Cooling, control and spectroscopy of atomic clouds through light-shift distributions. PhD candidate in AMO physics at the University of Bologna (project [CRYST³](https://www.cryst3.com/)). Incoming research fellow at the University of Florence (project [TICTOCGRAV](https://cordis.europa.eu/project/id/772126)).

michelangelo.dondi@unibo.it · [ORCID 0009-0006-9050-2881](https://orcid.org/0009-0006-9050-2881) · [Teaching materials](https://github.com/MichelangeloDondi/Geometria_dal_piano_allo_spazio) · [Research profile](https://github.com/MichelangeloDondi)

I wrote Twinfit to analyze the 5S → 6S spectra of rubidium that I recorded at OIST. This package was developed with the assistance of Claude Code and ChatGPT for coding, documentation and workflow support. The package design, the methods and the scientific decisions are my own.
