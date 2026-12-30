# Twinfit

[![tests](https://github.com/MichelangeloDondi/twinfit/actions/workflows/ci.yml/badge.svg)](https://github.com/MichelangeloDondi/twinfit/actions/workflows/ci.yml) [![release](https://img.shields.io/github/v/release/MichelangeloDondi/twinfit)](https://github.com/MichelangeloDondi/twinfit/releases) [![python](https://img.shields.io/badge/python-3.12%20%7C%203.13%20%7C%203.14%20%7C%203.15-3776AB?logo=python&logoColor=white)](https://pypi.org/project/twinfit/) [![license: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](https://github.com/MichelangeloDondi/twinfit/blob/main/LICENSE) [![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.24731495-blue)](https://doi.org/10.5281/zenodo.24731495)

**Twinfit shows where a fitted physical model falls short and at which settings of the experiment, and tests the physical terms proposed to repair it.**

A fit can look good and still give a wrong number. A small term that the model lacks is absorbed in part into the fitted parameters, which are then biased. The rest of it stays in the residuals.

An experiment often records the same curve at several settings c, for example a spectral line at different powers and temperatures, and one model describes all the curves:

> y(x) = f(x; θ, c) + noise

Twinfit fits the parameters θ to all the curves jointly. It then simulates the same measurement from the fitted model, the digital twin that gives the package its name, and compares the measured residuals with the simulated ones. Where they differ, it reports the part of the curve, the shape of the deviation and the setting along which it changes. This constrains the mathematical form of the missing term. The researcher or an AI agent then proposes physical terms of that form, and Twinfit tests each of them on the data and on simulations.

In precision spectroscopy and metrology, the aim of Twinfit is to move effects out of the systematic uncertainty and into the model, where their size is fitted with an uncertainty.

## Bias of a fit with a good χ²

In Fig. 1 a line with an unresolved satellite of 3.5% of its height is fitted with a single line. The fit absorbs most of the satellite. The reduced χ² is 1.06, and the fitted center and width are wrong by four standard errors.

![What a fit absorbs of an unresolved satellite, what it leaves in the residuals, and the bias of its parameters](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/absorbed.png)

**Figure 1.** *Fit of a line with an unresolved satellite. (a) The satellite (dashed), the part absorbed by the fit (blue) and the part left in the residuals (orange). The gray band is the noise of one sample. (b) Bias of the fitted parameters in units of their standard error. The gray band marks one standard error.*

## Procedure

One model is fitted jointly to all the curves (Fig. 2). Data simulated from the fitted model are fitted in the same way, which gives the residuals that chance alone produces. Statistics of the measured residuals are compared with those of the simulated ones.

A physical term is then added to the model. It is retained if the fit converges inside its bounds, the Bayesian information criterion decreases by more than two and fits of simulated data return its parameters. The [method](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/METHOD.md) defines every quantity.

![The four steps of the procedure on a simulated line whose center shifts with power](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/method.png)

**Figure 2.** *The procedure on a simulated line whose center shifts with power. (1) Curves at three of the five powers, fitted with one width and one center. (2) Residuals of data simulated from this fit. (3) The measured residuals (orange) and the band of 95% of the simulations (blue). Their sign reverses from low to high power. (4) The residuals with a shift proportional to the power in the model.*

## Comparison of causes

Several causes can leave the same deviation. Twinfit fits the proposed causes alone and in combination and searches for the smallest set that describes the curves. A cause is called needed only if all the others on the list together cannot replace it. Causes that the data cannot separate are reported as a group, and if no set describes the curves, the list or the model of the noise is incomplete. In Fig. 3 one density cannot separate two causes of the same broadening, and three densities can.

![Residuals of simulated spectra at one density and at three, after a fit with one cause and with two](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/examples/two-causes/causes.png)

**Figure 3.** *Two causes of one broadening. (a) Linewidth of three simulated spectra at one density, displaced horizontally, with the fits of collisions (blue) and of a foreign gas (orange, dashed). Both agree with the data. (b) Linewidth at three densities. Only the fit with both causes (black) agrees. (c) Residuals of the spectrum at the highest density after the three fits of (b), averaged over 1 MHz. The standard errors in (a) and (b) are smaller than the points. The [example](https://github.com/MichelangeloDondi/twinfit/blob/main/examples/two-causes/README.md) runs in a few seconds.*

The comparison was tested on 360 simulated spectra of the rubidium line of the next section, with twelve physical effects and eight instrumental faults on the list. In 965 cases an effect leaves at least six standard deviations in the spectrum. Twinfit names it alone in 775 of them and as one of a group in 144. With every true cause on the list, no absent effect is named. If the right cause was left off the list, a wrong one was named in 42 of 144 spectra and in 13 of 48 joint fits, usually with a good χ² ([tests](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/CAUSES.md)).

## Application to a two-photon line of rubidium

I wrote Twinfit for the [spectra](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/RUBIDIUM.md) of my [Doppler-free two-photon experiment on rubidium](https://github.com/MichelangeloDondi/Rb-5S-6S-analysis) at 993 nm at OIST. A broadening that depends on the power and a change of the laser noise can leave similar signatures in the flanks and the wings of the line.

![Eight recorded spectra of the two-photon line of rubidium, fitted jointly, with their residuals](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/recorded.png)

**Figure 4.** *Joint fit of eight recorded spectra of the 5S → 6S two-photon line of ⁸⁵Rb (F = 3), (a) at 225 mW and four temperatures and (b) at 130 °C and five powers. The points are averages over 0.5 MHz above the fitted background with their standard errors, and the lines are the fitted model. Averages below zero cannot be shown on this scale. (c) Residuals averaged over 1 MHz, in units of their standard error, orange above the fit and blue below. (d) The same for one data set simulated from the fit.*

The model of Fig. 4 has five contributions to the line shape, from the natural linewidth to the transit time of the atoms, and a reduced χ² of 1.07. Twinfit still finds that the flanks of the line change with the power of the probe, with an [excess](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/METHOD.md#excess-and-critical-value) of 10.9 against a critical value of 4.1. A slow drift of the laser during the scan [can cause this change](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/LIMITS.md#recorded-spectra), and so can the light shift and the saturation, which the model does not contain yet.

## Parameters that the data determine

A fit cannot separate two contributions that enter the model only through their sum. In Fig. 5 the width of a line is the sum of a constant part and a part proportional to the density. At one density only the sum is determined, and Twinfit gives no uncertainty to either part. At three densities both parts are determined.

![The region of the two widths allowed by the data, for one density and for three](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/determined.png)

**Figure 5.** *Two contributions to one linewidth, for curves (a) at one density and (b) at three densities. The colors give the regions allowed at one, two and three standard deviations, and the cross marks the true values.*

## Results on simulated data

With one term left out of the model of the rubidium line, Twinfit finds the same location of the deviation as without noise in 80% of 1,400 simulated measurements, where chance gives 25 to 50% (Fig. 6). The best of seven standard tests at the same false-positive rate detects a missing pressure broadening in 29% of the simulated experiments, and Twinfit in 62%. No difference is established for six other effects.

![Location, detection and selection rates on simulated data](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/results.png)

**Figure 6.** *Rates on simulated data with their standard errors, most of which are smaller than the points. (a) Location of the deviation with one term left out of the model, in 200 to 400 simulations for each term (version 1.0.0). The right location is that found without noise. The gray band is the rate of a random choice. (b) Detection of a missing effect in seven simulated experiments with 300 simulations each, by Twinfit (blue) and by the best of seven standard tests (open circles) at the same false-positive rate (version 0.2.0). The gray row marks the only difference that is established. (c) Selection of four true terms and an absent one in 400 simulations (version 0.1.3).*

The [validation page](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/VALIDATION.md) gives every criterion with its result, and [scope and limits](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/LIMITS.md) gives the conditions under which these numbers hold. The [roadmap](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/ROADMAP.md#open-points-of-version-100) lists the open points of this version.

## Installation and first report

```bash
python -m pip install "twinfit[log]"
python -m twinfit example nmr my_nmr   # four simulated spectra and a first model
python -m twinfit loop my_nmr          # the fit and its report, in half a minute
```

The report `my_nmr/loop/report.md` gives the result on one page with a figure. For this example it concludes:

> What is missing from the model therefore changes the flanks and core of the curves with temperature. Its physical origin is to be proposed by the researcher.

Twinfit runs on Linux and macOS with Python 3.12 or later. The commands, the project files and the main Python names [stay the same](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/README.md#what-version-1-keeps) in every version 1.x.

## Documentation

- The [tutorial](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/TUTORIAL.md) leads from this example to your own data. A [notebook](https://github.com/MichelangeloDondi/twinfit/blob/main/examples/five_minutes.ipynb) shows the first steps in five minutes.
- The [manual](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/README.md) describes the commands, the files and the Python interface.
- The [method](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/METHOD.md) defines the statistics and compares Twinfit with related software.
- [Eleven simulated examples](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/EXAMPLES.md) from other fields and [analyses of published CO₂ spectra and galaxy rotation curves](https://github.com/MichelangeloDondi/twinfit/blob/main/examples/README.md) show it at work.

Questions and problem reports are welcome in the [issues](https://github.com/MichelangeloDondi/twinfit/issues). [CONTRIBUTING.md](https://github.com/MichelangeloDondi/twinfit/blob/main/CONTRIBUTING.md) explains how to take part, and [maintenance](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/CONTINUING.md) how the results are reproduced and a version is released.

## Related work

- [Rubidium 5S → 6S two-photon spectroscopy](https://github.com/MichelangeloDondi/Rb-5S-6S-analysis): I proposed, built and ran this experiment during a six-month visit to the unit of Professor Síle Nic Chormaic at OIST in 2025. Its analysis fits all the spectra jointly and plans with simulations how new measurements can improve and extend the results.
- [A design for EIT cooling of ⁸⁷Rb in a hollow-core fiber](https://github.com/MichelangeloDondi/Rb87-D1-clock-EIT-infiber-cooling): in Bologna I designed and built a 1064 nm optical conveyor belt to transport ⁸⁷Rb atoms into a hollow-core fiber. I designed EIT cooling for atoms inside the fiber, modeled how the guided intensity profile affects it and proposed a Raman sideband measurement to test the prediction.

## Citation

M. Dondi, *Twinfit*, version 1.0.0 (2026), https://doi.org/10.5281/zenodo.24731495. MIT license.

[`CITATION.cff`](https://github.com/MichelangeloDondi/twinfit/blob/main/CITATION.cff) gives the same reference with the address of the repository. [`CHANGELOG.md`](https://github.com/MichelangeloDondi/twinfit/blob/main/CHANGELOG.md) lists the contents of each version.

## Author

**Michelangelo Dondi.** Cooling, control and spectroscopy of atomic clouds through light-shift distributions. PhD candidate in AMO physics at the University of Bologna (project [CRYST³](https://www.cryst3.com/)). Research fellow at the University of Florence from January 2027 (project [TICTOCGRAV](https://cordis.europa.eu/project/id/772126)).

michelangelo.dondi@unibo.it · [ORCID 0009-0006-9050-2881](https://orcid.org/0009-0006-9050-2881) · [Teaching materials](https://github.com/MichelangeloDondi/Geometria_dal_piano_allo_spazio) · [Research profile](https://github.com/MichelangeloDondi)

This package was developed with the assistance of Claude Code and ChatGPT for coding, documentation and workflow support. The package design, the methods and the scientific decisions are my own.
