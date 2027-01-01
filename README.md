# Twinfit

[![tests](https://github.com/MichelangeloDondi/twinfit/actions/workflows/ci.yml/badge.svg)](https://github.com/MichelangeloDondi/twinfit/actions/workflows/ci.yml) [![release](https://img.shields.io/github/v/release/MichelangeloDondi/twinfit)](https://github.com/MichelangeloDondi/twinfit/releases) [![python](https://img.shields.io/badge/python-3.12%20%7C%203.13%20%7C%203.14%20%7C%203.15-3776AB?logo=python&logoColor=white)](https://pypi.org/project/twinfit/) [![license: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](https://github.com/MichelangeloDondi/twinfit/blob/main/LICENSE) [![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.24731495-blue)](https://doi.org/10.5281/zenodo.24731495)

**Twinfit locates the deviations of a fitted physical model from the data, along the curve and along the settings of the experiment, and tests the physical terms proposed to describe them.**

A fit with a good χ² can still return biased parameters. If the model lacks a small term, the fitted parameters absorb a part of it, and only the rest remains in the residuals.

An experiment often records the same curve at several settings c, for example a spectral line at different powers and temperatures, and one model describes all the curves:

> y(x) = f(x; θ, c) + noise

Twinfit fits the parameters θ to all the curves jointly. It then simulates the same measurement from the fitted model, the digital twin that gives the package its name, and compares the measured residuals with the simulated ones. Where they differ, it reports the part of the curve, the shape of the deviation and the setting along which it changes. This constrains the mathematical form of the missing term. The researcher then proposes physical terms of that form, optionally with the help of an [AI agent](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/LIMITS.md#use-of-ai), and Twinfit tests each of them on the data and on simulations.

In precision spectroscopy and metrology, an effect that the model does not describe enters the systematic uncertainty. The aim of Twinfit is to describe it by a term of the model, whose size is fitted with an uncertainty.

[Recorded spectra of rubidium](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/RUBIDIUM.md) · [Design study of a probe line](https://github.com/MichelangeloDondi/twinfit/blob/main/examples/probe-line/README.md) · [First report in half a minute](https://github.com/MichelangeloDondi/twinfit#installation-and-first-report) · [Documentation](https://github.com/MichelangeloDondi/twinfit#documentation)

## Bias of a fit with a good χ²

![What a fit absorbs of an unresolved satellite, what it leaves in the residuals, and the bias of its parameters](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/absorbed.png)

**Figure 1.** *Fit of a simulated line with an unresolved satellite. (a) The satellite (dashed), the part absorbed by the fit (blue) and the part left in the residuals (orange). The gray band is the noise of one sample. (b) Bias of the fitted parameters, calculated without noise, in units of their standard error. The gray band marks one standard error.*

In Fig. 1 a line with an unresolved satellite of 3.5% of its height is fitted with a single line. The fit absorbs 72% of the satellite, measured by the sum of squares, and this biases the center and the width by four standard errors. The reduced χ² of a simulated measurement with 401 samples is still 1.06, within one standard deviation of the expected value of 1.

## Procedure

![The four steps of the procedure on a simulated line whose center shifts with power](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/method.png)

**Figure 2.** *The procedure on a simulated line whose center shifts with power. (1) Curves at three of the five powers P, in arbitrary units, fitted with one width and one center. (2) Residuals of data simulated from this fit. (3) Residuals of the data (orange) and the band of 95% of the simulations (blue). The sign of the residuals reverses from low to high power. (4) The residuals with a shift proportional to the power in the model.*

One model is fitted jointly to all the curves (Fig. 2). Data simulated from the fitted model are fitted in the same way, which gives the residuals that chance alone produces. Statistics of the measured residuals are compared with those of the simulated ones.

A physical term is then added to the model. It is retained if the fit converges inside its bounds, the Bayesian information criterion decreases by more than two and fits of simulated data return its parameters. The [method](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/METHOD.md) defines every quantity.

## Comparison of causes

![Residuals of simulated spectra at one density and at three, after a fit with one cause and with two](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/examples/two-causes/causes.png)

**Figure 3.** *Two causes of one broadening. (a) Linewidth of three simulated spectra at one density, displaced horizontally, with the fits of self-broadening by collisions between the atoms (blue) and of broadening by a foreign gas (orange, dashed). Both agree with the data. (b) Linewidth at three densities. Only the fit with both causes (black) agrees. (c) Residuals of the spectrum at the highest density after the three fits of (b), averaged over 1 MHz. The standard errors in (a) and (b) are smaller than the points. The [example](https://github.com/MichelangeloDondi/twinfit/blob/main/examples/two-causes/README.md) runs in a few seconds.*

Several causes can leave the same deviation. Twinfit fits the proposed causes alone and in combination and searches for the smallest set that describes the curves. A cause is called needed only if all the others on the list together cannot replace it. Causes that the data cannot separate are reported as a group, and if no set describes the curves, the list or the model of the noise is incomplete. In Fig. 3 one density cannot separate two causes of the same broadening, and three densities can.

The comparison was tested on simulated spectra of the rubidium line of the next section, with twelve physical effects and eight instrumental faults on the list. The noise was that of the recorded spectra or 10 to 10,000 times smaller. In the first test every true cause was on the list. In 360 spectra an effect is visible with at least six standard deviations in 965 cases. Twinfit identifies it uniquely in 774 of them and as a member of a group in 148. No absent effect is identified uniquely, and every group contains one that is present, if only with 1% of its calculated size. At the noise of the recorded spectra only the transit time is visible in a single spectrum.

In the second test the right cause was omitted from the list. Twinfit then named a wrong cause in 42 of 144 spectra and in 13 of 48 joint fits, with a good χ² in 48 of these 55 ([tests](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/CAUSES.md)). A [drift of the frequency axis](https://github.com/MichelangeloDondi/twinfit/blob/main/examples/two-causes/README.md#a-drift-of-the-frequency-axis) can take the place of a cause in the same way.

## Application to a two-photon line of rubidium

I wrote Twinfit for the [spectra](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/RUBIDIUM.md) of my [Doppler-free two-photon experiment on rubidium](https://github.com/MichelangeloDondi/Rb-5S-6S-analysis) at 993 nm at OIST. The package addresses a difficulty of these spectra: a broadening that depends on the power and a change of the laser noise can leave similar signatures in the flanks and the wings of the line.

![Eight recorded spectra of the two-photon line of rubidium, fitted jointly, with their residuals](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/recorded.png)

**Figure 4.** *Joint fit of eight recorded spectra of the 5S → 6S two-photon line of ⁸⁵Rb (F = 3), (a) at 225 mW and four temperatures and (b) at 130 °C and five powers. The points are averages over 0.5 MHz above the fitted background with their standard errors, and the lines are the fitted model. Averages below zero cannot be shown on this scale. (c) Residuals averaged over 1 MHz, in units of their standard error, orange above the fit and blue below. (d) The same for one data set simulated from the fit.*

The model of Fig. 4 has five contributions to the line shape: the natural linewidth, self-broadening, broadening by a foreign gas, the laser noise and the transit time of the atoms. Its reduced χ² is 1.07, but the recorded line is narrower at high power, which the model does not describe. Twinfit finds this change in the core and in the flanks of the line, with an [excess](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/METHOD.md#excess-and-critical-value) of 8.6 and 6.9 against a critical value of 2.8. An excess of 1 is the 95th percentile of a statistic over simulated data without a missing effect. The values 8.6, 6.9 and 2.8 hold for a noise that is independent from sample to sample. With a random walk of the laser frequency in the simulations they are 2.1, 1.2 and 3.0, so the eight spectra alone do not exclude such a walk.

The repeated recordings show the same narrowing, by 2.61 ± 0.57% between 75 and 225 mW. A random drift differs from scan to scan and is therefore excluded as its cause ([recorded spectra](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/LIMITS.md#recorded-spectra)). Calculated for this experiment, the light shift and the saturation together would broaden the line by 2.7% between these powers. The model does not contain them yet, and the cause of the narrowing is open.

## Parameters that the data determine

![The region of the two widths allowed by the data, for one density and for three](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/determined.png)

**Figure 5.** *Two contributions to the width of a simulated line, from curves (a) at one density and (b) at three densities. The colors give the regions allowed at one, two and three standard deviations, and the cross marks the true values.*

A fit cannot separate two contributions that enter the model only through their sum. In Fig. 5 the width of a line is the sum of a constant part and a part proportional to the density. At one density only the sum is determined, and Twinfit gives no uncertainty to either part. At three densities both parts are determined.

## Results on simulated data

![Location, detection and selection rates on simulated data](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/results.png)

**Figure 6.** *Rates on simulated data. (a) Location of the deviation with one term omitted from the model, in 200 to 400 simulations for each term (version 1.0.0). The right location is the one found without noise, and a report names up to three of four locations. The gray marks are the rate of a random choice of as many locations. (b) Detection of a missing effect in seven simulated experiments with 300 simulations each, by Twinfit (blue) and by the best of seven standard tests (open circles) at the same false-positive rate (version 0.2.0). The gray row marks the only difference that is established. (c) Selection of four true terms and an absent one in 400 simulations (version 0.1.3). The standard errors are at most 2.9% and are not drawn.*

With one term omitted from the model of the rubidium line, Twinfit assigns the deviation to the core, the flanks, the wings or the asymmetry of the line and names up to three of these locations. They contain the one found without noise in 80% of 1,400 simulated measurements (Fig. 6a). A random choice of as many locations would contain it in 42%, and the constant answer *core* would be right in 71%. The core is the location of three of the four terms, and this answer always misses the fourth, the self-broadening. The location listed first is right in 58% ([location study](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/VALIDATION.md#the-location-study-on-version-100)). The setting with which the deviation changes is ranked first in 80% of 600 simulated measurements, where a random choice gives 50%. This rate is lower for [weaker effects](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/LIMITS.md#setting).

The best of seven standard tests at the same false-positive rate detects a missing pressure broadening in 29% of the simulated experiments, and Twinfit in 62% (Fig. 6b). No difference is established for the other six effects.

The [validation page](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/VALIDATION.md) gives every criterion with its result, and [scope and limits](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/LIMITS.md) gives the conditions under which these numbers hold. The [roadmap](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/ROADMAP.md#open-points) lists the open points of this version.

## Installation and first report

```bash
python -m pip install "twinfit[log]"
python -m twinfit example nmr my_nmr   # four simulated spectra and a first model
python -m twinfit loop my_nmr          # the fit and its report, in half a minute
```

The report `my_nmr/loop/report.md` gives the result on one page with a figure. For this example it concludes:

> What is missing from the model therefore changes the flanks and core of the curves with temperature. Its physical origin is to be proposed by the researcher.

Twinfit runs on Linux and macOS with Python 3.12 or later. The commands, the project files and the main Python names [stay the same](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/README.md#names-kept-in-version-1) in every version 1.x.

## Documentation

- The [tutorial](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/TUTORIAL.md) leads from this example to your own data. A [notebook](https://github.com/MichelangeloDondi/twinfit/blob/main/examples/five_minutes.ipynb) shows the first steps in five minutes.
- The [manual](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/README.md) describes the commands, the files and the Python interface.
- The [method](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/METHOD.md) defines the statistics and compares Twinfit with related software.
- [Eleven simulated examples](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/EXAMPLES.md) from other fields and [analyses of published CO₂ spectra and galaxy rotation curves](https://github.com/MichelangeloDondi/twinfit/blob/main/examples/README.md) illustrate its use.
- A separate [design study](https://github.com/MichelangeloDondi/twinfit/blob/main/examples/probe-line/README.md) calculates which measurements on a probe atom determine its van der Waals interaction with a cloud, the size of the cloud and the jitter of the distance.

Questions and problem reports are welcome in the [issues](https://github.com/MichelangeloDondi/twinfit/issues). [CONTRIBUTING.md](https://github.com/MichelangeloDondi/twinfit/blob/main/CONTRIBUTING.md) explains how to take part, and [maintenance](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/CONTINUING.md) how the results are reproduced and a version is released.

## Related projects

- [Rubidium 5S → 6S two-photon spectroscopy](https://github.com/MichelangeloDondi/Rb-5S-6S-analysis): I proposed, built and ran this experiment during a six-month visit to the unit of Professor Síle Nic Chormaic at OIST in 2025. Its analysis fits all the spectra jointly and plans with simulations how new measurements can improve and extend the results.
- [A design for EIT cooling of ⁸⁷Rb in a hollow-core fiber](https://github.com/MichelangeloDondi/Rb87-D1-clock-EIT-infiber-cooling): in Bologna I designed and built a 1064 nm optical conveyor belt to transport ⁸⁷Rb atoms into a hollow-core fiber. I designed EIT cooling for atoms inside the fiber, modeled how the guided intensity profile affects it and proposed a Raman sideband measurement to test the prediction.

## Citation

M. Dondi, *Twinfit*, version 1.0.1 (2027), https://doi.org/10.5281/zenodo.24731495. MIT license.

[`CITATION.cff`](https://github.com/MichelangeloDondi/twinfit/blob/main/CITATION.cff) gives the same reference in a machine-readable form. [`CHANGELOG.md`](https://github.com/MichelangeloDondi/twinfit/blob/main/CHANGELOG.md) lists the contents of each version.

## Author

**Michelangelo Dondi.** Cooling, control and spectroscopy of atomic clouds through light-shift distributions. PhD candidate in AMO physics at the University of Bologna (project [CRYST³](https://www.cryst3.com/)). Research fellow at the University of Florence from January 2027 (project [TICTOCGRAV](https://cordis.europa.eu/project/id/772126)).

michelangelo.dondi@unibo.it · [ORCID 0009-0006-9050-2881](https://orcid.org/0009-0006-9050-2881) · [Teaching materials](https://github.com/MichelangeloDondi/Geometria_dal_piano_allo_spazio) · [Research profile](https://github.com/MichelangeloDondi)

This package was developed with the assistance of Claude Code and ChatGPT for coding, documentation and workflow support. The package design, the methods and the scientific decisions are my own.
