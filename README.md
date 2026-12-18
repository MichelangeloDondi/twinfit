# Twinfit

[![tests](https://github.com/MichelangeloDondi/twinfit/actions/workflows/ci.yml/badge.svg)](https://github.com/MichelangeloDondi/twinfit/actions/workflows/ci.yml) [![release](https://img.shields.io/github/v/release/MichelangeloDondi/twinfit)](https://github.com/MichelangeloDondi/twinfit/releases) [![python](https://img.shields.io/badge/python-3.12%20%7C%203.13%20%7C%203.14%20%7C%203.15-3776AB?logo=python&logoColor=white)](https://pypi.org/project/twinfit/) [![license: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](https://github.com/MichelangeloDondi/twinfit/blob/main/LICENSE)

I proposed, built and ran a [Doppler-free two-photon experiment on rubidium](https://github.com/MichelangeloDondi/Rb-5S-6S-analysis) at 993 nm at OIST, and wrote Twinfit to investigate a problem in its [spectra](#the-recorded-spectra). The residuals in the wings changed with probe power. A power-dependent broadening mechanism and a change in laser noise could produce similar signatures.

Twinfit fits several measurements jointly, simulates the experiment under the fitted model and refits each simulation. It compares the signed residuals across the line and across experimental conditions. Given a candidate physical correction, it automates the fit, model comparison and residual tests. The method is driven by the data and by the physics, with the statistics as the bridge between them. The residuals show where the model fails and along which experimental condition, and the researcher names the physical term to test.

## The recorded spectra

![Eight recorded spectra of the two-photon line of rubidium, fitted jointly, with their residuals](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/recorded.png)

**Fig. 1. Joint fit of eight recorded spectra.** *The 5S → 6S two-photon line of ⁸⁵Rb (F = 3), recorded at four cell temperatures (at 225 mW) and five probe powers (at 130 °C), with the joint fit of one model (colored lines). Lower panels: the residuals averaged over each MHz, in units of their standard error. The gray band marks ±1.96.*

The model has five contributions to the line shape. They are the natural linewidth, self-broadening by collisions between rubidium atoms, pressure broadening by a gas that permeated the cell, the frequency noise of the laser and transit-time broadening. The reduced χ² is 1.07, close to one.

Twinfit compares its residuals with those of data simulated under the fitted model. It finds a change of the wings with probe power, with a statistic of 6.51 against a critical value of 2.92, the 95th percentile of the largest statistic over the simulated data sets. The five contributions do not describe how the line changes with power. The light shift of the probe, power broadening and saturation are candidate terms, and each can be tested as a term added to the model. The [rubidium page](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/RUBIDIUM.md) shows the full report.

## Parameter bias from an unresolved satellite

A fit can absorb a missing effect into its parameters and still pass the χ² test. A simulated satellite with 3.5% of the main peak height shifts the fitted center by four standard errors. The reduced χ² of the fit is 1.06. The residuals reveal where the single-line model fails.

![The part of a missing effect that a fit absorbs, the part left in the residuals, and the bias](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/absorbed.png)

**Fig. 2. Parameter bias and residuals from an unresolved satellite.** *The Lorentzian fit absorbs 72% of the satellite’s squared signal (blue). The remaining discrepancy (orange) lies within the noise of a single sample (gray). The right panel shows the resulting bias in the fitted center and width.*

## The method

1. **Fit the experiment.** Fit a shared physical model to curves recorded at several powers, temperatures or pressures. Allow individual curves to have their own nuisance parameters.
2. **Simulate and refit.** Generate synthetic measurements from the fitted model and the specified noise process. Refit each synthetic dataset to determine which residual patterns the fitting procedure itself can produce. This is a parametric bootstrap.
3. **Locate the discrepancy.** Compare the observed residuals with the simulations. Examine their sign, position and dependence on the experimental controls.
4. **Test a physical hypothesis.** Supply a candidate term, such as a power-dependent light shift. Twinfit refits the extended model, compares it with the previous model and checks on new simulations that the fit of the extended model returns its shared parameters.

![A fit with a good chi square, and its residuals against the twin](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/twin.png)

**Fig. 3. Frequency-resolved residuals and bootstrap threshold.** *The Lorentzian fit to one noisy realization gives a reduced χ² of 1.06 (left). The right panel compares standardized residuals in 16 bins with 200 simulations under the fitted model (blue band, 95%). One linewidth from the center, the residual reaches 4.4 standard errors. The familywise threshold for the 16 bins is 2.7 (dashed) for known noise.*

The residual diagnostics include generalized moments about the fitted center, paired frequency windows, level crossings on the two flanks, robust loss functions, and Fourier and wavelet scans. By default, Twinfit retains a proposed term when three conditions hold. Its fit converges inside its bounds, the Bayesian information criterion falls by more than two, and fits of data simulated from the extended model return its shared parameters.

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

Learning a Hamiltonian from a few local probes poses the same question: which parameters the chosen measurements determine, and which change of the design separates the others. A numerical [design study](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/analyses/probe-line/README.md) in this repository, separate from the package, asks it of a probe atom beside an ensemble that holds one excitation. The excitation shifts the probe's line by a van der Waals interaction C/r⁶, at a distance that varies from shot to shot. In that model, five distances of one cloud do not separate the size of the cloud from the jitter of its distance. With the same total number of shots, one cloud and one point-like partner determine C, the size and the jitter.

## Results on simulated data

On simulated spectra, where the truth is known, Twinfit

- retained all four contributions to a rubidium line, each given to it as a candidate term, in **389 of 400** sequential model selections, and rejected a broad pedestal absent from the data in all 400,
- detected an omitted pressure broadening in **62%** of trials, against 29% for the best of seven standard residual tests at the same false-positive rate, with no difference established on six other effects, and
- ranked the location of the discrepancy first, or tied for first, in **76%** of 1,600 vapor-cell datasets at full effect size, against 25 to 50% by chance.

I also applied it to public [CO₂ spectra and galaxy rotation curves](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/ANALYSES.md). The [validation page](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/VALIDATION.md) gives every criterion with its result, and [scope and limits](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/LIMITS.md) the conditions under which these numbers hold.

## Outlook

A longer-term goal is for Twinfit to rank candidate measurements by how well they determine the parameters and separate competing predictions, as the design study above does for two plans. In spectroscopy, the design variables include temperature, optical power and scan range.

## Installation

```bash
python -m pip install twinfit==0.2.10
```

or, from the release tag:

```bash
python -m pip install git+https://github.com/MichelangeloDondi/twinfit@v0.2.10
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

- [Rubidium 5S → 6S two-photon spectroscopy](https://github.com/MichelangeloDondi/Rb-5S-6S-analysis): I designed, built and ran this experiment during a six-month visit to the unit of Professor Síle Nic Chormaic at OIST in 2025. Its analysis fits all the spectra jointly and plans with simulations how new measurements can improve and extend the results.
- [EIT cooling of ⁸⁷Rb to the axial ground state in a hollow-core fiber](https://github.com/MichelangeloDondi/Rb87-D1-clock-EIT-infiber-cooling): in Bologna I designed and built a 1064 nm optical conveyor belt to transport ⁸⁷Rb atoms into a hollow-core fiber. I designed EIT cooling for atoms inside the fiber, modeled how the guided intensity profile affects it and proposed a Raman sideband measurement to test the prediction.

## Citation

M. Dondi, *Twinfit*, version 0.2.10 (2026), https://github.com/MichelangeloDondi/twinfit. MIT license.

[`CITATION.cff`](https://github.com/MichelangeloDondi/twinfit/blob/main/CITATION.cff) gives the same reference, and [`CHANGELOG.md`](https://github.com/MichelangeloDondi/twinfit/blob/main/CHANGELOG.md) lists the contents of each version.

## Author

**Michelangelo Dondi.** Control and spectroscopy of atomic clouds through light-shift distributions. PhD candidate in AMO physics at the University of Bologna (project [CRYST³](https://www.cryst3.com/)). Incoming research fellow at the University of Florence (project [TICTOCGRAV](https://cordis.europa.eu/project/id/772126)).

michelangelo.dondi@unibo.it · [ORCID 0009-0006-9050-2881](https://orcid.org/0009-0006-9050-2881) · [Teaching materials](https://github.com/MichelangeloDondi/Geometria_dal_piano_allo_spazio) · [Research profile](https://github.com/MichelangeloDondi)

I wrote Twinfit to analyze the 5S → 6S spectra of rubidium that I recorded at OIST. This package was developed with the assistance of Claude Code and ChatGPT for coding, documentation and workflow support. The package design, the methods and the scientific decisions are my own.
