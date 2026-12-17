# Twinfit

[![tests](https://github.com/MichelangeloDondi/twinfit/actions/workflows/ci.yml/badge.svg)](https://github.com/MichelangeloDondi/twinfit/actions/workflows/ci.yml) [![release](https://img.shields.io/github/v/release/MichelangeloDondi/twinfit)](https://github.com/MichelangeloDondi/twinfit/releases) [![python](https://img.shields.io/badge/python-3.12%20%7C%203.13%20%7C%203.14%20%7C%203.15-3776AB?logo=python&logoColor=white)](https://pypi.org/project/twinfit/) [![license: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](https://github.com/MichelangeloDondi/twinfit/blob/main/LICENSE)

I proposed, built and ran a [Doppler-free two-photon experiment on rubidium](https://github.com/MichelangeloDondi/Rb-5S-6S-analysis) at 993 nm at OIST, and wrote Twinfit to investigate a problem in its [spectra](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/RUBIDIUM.md). The residuals in the wings changed with probe power. A power-dependent broadening mechanism and a change in laser noise could produce similar signatures.

Twinfit fits several measurements jointly, simulates the experiment under the fitted model and refits each simulation. It compares the signed residuals across the line and across experimental conditions. Given a candidate physical correction, it automates the fit, model comparison and residual tests. The method is driven by the data and by the physics, with the statistics as the bridge between them: the residuals show where, and along which experimental condition, the model fails, and the researcher names the physical term to test.

**Version 0.2.8 · beta.** I tested the diagnostics on simulations and applied them to two public datasets in exploratory analyses. The package needs no AI to run: the researcher reads the report and names the physical term. In an optional, experimental workflow an AI agent proposes the term in the researcher's place. The package suggests none to it: the agent works from the report, the literature and what the researcher tells it.

## Parameter bias from an unresolved satellite

A simulated satellite with 3.5% of the main peak height shifts the fitted center by four standard errors. The reduced χ² is 1.06 in the noisy example below. The residuals reveal where the single-line model fails.

![The part of a missing effect that a fit absorbs, the part left in the residuals, and the bias](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/absorbed.png)

**Fig. 1. Parameter bias and residuals from an unresolved satellite.** *The Lorentzian fit absorbs 72% of the satellite’s squared signal (blue). The remaining discrepancy (orange) lies within the noise of a single sample (gray). The right panel shows the resulting bias in the fitted center and width.*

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

The same check covers a parameter fitted separately for each curve, and a parameter at a bound. If each line also had a nonnegative extra width of its own, the common width would no longer be determined: lowering it and raising every extra width by the same amount gives the same curves. On three such simulated lines, the fit reports that the common width cannot be distinguished from the extra width of each curve, and counts as fitted parameters only the combinations that the curves determine, so that χ² has the right number of degrees of freedom. It gives the interval over which χ² was evaluated and found unchanged, from 0.1, the lower bound given to the common width, to 0.9971 for that noise seed: a set of evaluated values, not a confidence interval. The value returned for such a parameter is the point at which the search stopped, which can be its starting value, and is not an estimate. On 200 noise seeds of that example the fit converges each time and reports each time that the width is not determined, and so in each of 14 units of the abscissa from 1e-9 to 1e15, on 20 seeds each. Each version from 0.0.7 to 0.2.7 returned the common width as 0.9971 ± 0.0033.

## Automated model refinement

1. **Fit the experiment.** Fit a shared physical model to curves recorded at several powers, temperatures or pressures. Allow individual curves to have their own nuisance parameters.
2. **Simulate and refit.** Generate synthetic measurements from the fitted model and the specified noise process. Refit each synthetic dataset to determine which residual patterns the fitting procedure itself can produce. This is a parametric bootstrap.
3. **Locate the discrepancy.** Compare the observed residuals with the simulations. Examine their sign, position and dependence on the experimental controls.
4. **Test a physical hypothesis.** Supply a candidate term, such as a power-dependent light shift. Twinfit refits the extended model, compares it with the previous model and checks on new simulations that the fit of the extended model returns its shared parameters.

### Residual diagnostics

| Diagnostic | Spectroscopic application |
|---|---|
| Generalized moments about the fitted center | Power, inverse and exponential weights emphasize different parts of the core and wings. |
| Paired frequency windows | Sums and differences across symmetric windows separate even and odd residual structure. |
| Two-dimensional residual grids | Counts in bins of frequency and signed residual reveal where the residual distribution changes. |
| Generalized χ functions | Comparing quadratic, fractional-power, Huber and Student losses tests sensitivity to extreme observations. |
| Level crossings | Comparing the two flanks at fixed fractions of the peak height tests for changes in width and asymmetry. |
| Fourier scans and wavelets | Frequency and scale dependence help localize oscillatory residuals. |

These diagnostics examine the same measurements. Agreement between them does not constitute independent evidence for a mechanism. The [manual](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/README.md) describes the available diagnostics. The bootstrap comparison uses a common threshold across the selected statistics. The [validation studies](#validation) measure how often this procedure flags a correct model.

![A fit with a good chi square, and its residuals against the twin](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/twin.png)

**Fig. 2. Frequency-resolved residuals and bootstrap threshold.** *The Lorentzian fit to one noisy realization gives a reduced χ² of 1.06 (left). The right panel compares standardized residuals in 16 bins with 200 simulations under the fitted model (blue band, 95%). One linewidth from the center, the residual reaches 4.4 standard errors. The familywise threshold for the 16 bins is 2.7 (dashed) for known noise. Figure generated by `docs/figures/make_figures.py`.*

By default, Twinfit retains a proposed term on three conditions. The fit converges inside its bounds. The Bayesian information criterion falls by more than two, or the term's file says `keep = True`. Fits of data simulated from the extended model return its shared parameters with a bias, a standard deviation of the estimates and a coverage inside stated bands, each widened to three standard errors of its statistic: with the default 30 simulated data sets, a bias under 0.55 of that standard deviation, that standard deviation between 0.61 and 1.39 times the standard error, and a coverage of at least 0.83. The searches must converge on 98% of the simulated data sets, with no parameter at a bound on more than 5% of them. The residuals of the extended model are then reported again and can still show structure. Different mechanisms can satisfy these conditions. Distinguishing them may require a new measurement.

### Sequential model selection in simulated rubidium spectra

In a [stored benchmark](https://github.com/MichelangeloDondi/twinfit/blob/main/toy/chosen.py), each trial started from the natural linewidth. I supplied four contributions in a fixed order and an additional broad pedestal absent from the simulated data. The collision and transit contributions were fixed at their theoretical values. The fit estimated the gas and laser contributions.

With noise estimated from neighboring samples, the refinement procedure retained all four contributions in **389 of 400 trials** and rejected the extra pedestal in **all 400**. These [results](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/VALIDATION.md), obtained with version 0.1.3, quantify selection among specified candidates. The study also uses my recorded traces, which are not public, so it cannot be repeated from the repository. Autonomous discovery of physical mechanisms remains unvalidated.

## Installation

```bash
python -m pip install twinfit==0.2.8
```

The command names the version, so it cannot install an older one. If PyPI does not hold 0.2.8 yet, install the same code from its tag: `python -m pip install git+https://github.com/MichelangeloDondi/twinfit@v0.2.8`. Each version from 0.0.7 to 0.2.7, among them the 0.0.7, 0.1.1 and 0.2.1 that PyPI holds, returns a standard deviation for a shared parameter that the parameters fitted separately for each curve compensate, which the data do not determine, as [described above](#which-parameters-the-data-determine).

Linux and macOS, Python 3.12 or later, numpy 2.5 or later and scipy 1.16 or later. Windows is not supported, since the model-refinement procedure locks its files with `fcntl`.

## Light-shift detection in simulated clock spectra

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

In this synthetic example the line center shifts with probe power. The residuals change sign across the resonance. That pattern helps distinguish a shift from symmetric broadening.

Across 40 noise realizations, Twinfit identified power as the relevant control in all 40. It reported a change in asymmetry along power, the finding expected for the injected shift, in 25 cases, and a change in the core along power, which the study counts as a miss, in 15. The example above uses a fixed noise seed, and its output is one of these 15. These counts describe this simulated experiment.

## Validation

The Monte Carlo validation used v0.1.3, and the comparison with standard residual tests used v0.2.0. Version 0.2.8 changed the fit, as the [changelog](https://github.com/MichelangeloDondi/twinfit/blob/main/CHANGELOG.md) describes, and the studies were not repeated on it. A sample of their tables was computed again on its code of 16 December 2026, before the last changes of its fit, 33 rows of one study and 800 fits of another: the 33 rows and 701 fits were identical, and the other 99 fits, in which a parameter stands at a bound during the search, changed by at most 2.8e-5 in relative terms with every outcome unchanged. None of the rates quoted on this page was computed again on 0.2.8. Release 0.4.0 will repeat the studies on its code.

In a simulated pressure-broadening experiment, Twinfit detected the omitted effect in **62% of trials**, compared with **29% for the best of seven standard residual tests**, each set to the false-positive rate that Twinfit had on the same simulations. This was the only one of seven effects for which the comparison established a gain. The comparison met two of its four criteria and partly met a third, and it does not show that Twinfit outperforms standard practice.

| On simulated data | Result, measured with v0.1.3 and v0.2.0 |
|---|---|
| False positives at a nominal 5% | 5 to 9% across seven null simulations. Rabi flopping (9%) and correlated noise (8%) exceeded the nominal rate in individual tests. Only the Rabi result remained significant after Bonferroni correction. The Ramsey and Rabi simulations drew binomial counts, which the installed package does not. Five correctly specified vapor-cell models gave 7 to 10% (8% pooled). |
| Location of discrepancy ranked first or tied | 76% across 1,600 simulated vapor-cell datasets at full effect size (target 60%, chance 25 to 50%). The reference location comes from noiseless curves. Performance fell to 8% at half strength, counting nondetections as misses. At half strength, 26% yielded a detection. The full-strength result for collisional broadening was 45%. |
| Correct experimental control ranked first | 55% across 800 simulated vapor-cell datasets (target 60%). The rate was 21% across seven other effects that increased noiseless χ² by 16 to 51. |
| Detection gain over the best of seven standard tests | +33 percentage points for pressure-dependent broadening (95% interval +18 to +43). The intervals reached zero for the other six effects. |

Details and unmet criteria appear in [VALIDATION](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/VALIDATION.md) and in the [comparison with the standard tests](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/analyses/checks/README.md). Applications to CO₂ spectra and galaxy rotation curves appear in [ANALYSES](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/ANALYSES.md). To reproduce one realization of the location study from its seed, run the following commands with Python 3.14, the only version on which the studies check their own code.

```bash
git clone https://github.com/MichelangeloDondi/twinfit && cd twinfit
python toy/again.py "2 hidden under 1" 7
```

## Numerical validation and experimental design

**Convergence.** The fit checks each reported minimum along the parameter combinations that its derivatives leave undetermined, reports nonconvergence when its finite-difference derivatives are unreliable, and takes every derivative step inside the parameter bounds, in `fit` and in `plane_fit` under a law of the variance. A fit with bounds does not evaluate the model outside them. A finite-difference step whose two evaluations differ by rounding alone is enlarged by factors of 100, at most six times and inside the bounds, and the larger step is used only where its derivative agrees with that of the step before. `plane_fit` under a law of the variance does not enlarge its step. Each of the 108 fits of the changelog with an exact compensation between a shared parameter and the parameters of each curve converges. Where the compensation is only approximate, 198 of 240 and 143 of 200 problems converge. In a related example, a width that one curve determines beside two curves 1e5 times more precise, 4 fits of 20 still report nonconvergence. Convergence does not guarantee the best point. A fit finds a local minimum, and from a poor starting point it can converge where the model does not fit: read χ² against its degrees of freedom. On deliberately ill-conditioned problems some fits still report convergence away from the best point, and some are rejected at the start, each with its cause. The [changelog](https://github.com/MichelangeloDondi/twinfit/blob/main/CHANGELOG.md) gives the counts. Compare the objective across starting points and inspect the identifiable parameter combinations before interpreting individual estimates.

**Uncertainties.** The standard deviations are first-order estimates for independent samples. A noise correlation declared for a curve enters the simulations and not the fit: the standard deviations are then too small for a parameter whose effect varies slowly from one sample to the next, by a factor of 4.1 for the mean of 100 samples with an AR(1) coefficient of 0.9, and `Fit.correlated` flags it. A problem returned by `noise.with_law` or `noise.settle` carries no declared correlation, whatever its curves declared: declare it again on the curves of that problem. When a parameter stands at a bound, the standard deviations of the other parameters are conditional on it, and `Fit.sd_released` gives them once more with the bound free. For a width that a reference curve determines, beside two curves 1000 times more precise, a fit that converges with an extra width at the bound of zero gives 3.3e-6 in `Fit.sd` and 0.0033 in `Fit.sd_released`. `Fit.sd_released` is infinite where a parameter is not determined once the parameters at a bound are free. Each combination of the parameters is compared with the rounding error of the derivatives of the parameters that enter it, so that an imprecise derivative does not discard a weakly determined combination of other parameters: for two Lorentzian heights whose widths differ by 1e-6 to 3e-5, beside a slope that a slope of each curve compensates, 148 of the 151 fits that converge give a height the standard deviation of the linear least-squares problem, to 1%, and 3 give none. A parameter has no standard deviation where a change of the parameters that raises χ² by at most 1/4, of up to 4096 times their size or to a bound, moves it farther than half of that standard deviation, however small its share of the change. In y = (a + b) x + εb + c the data determine a + b and c + εb, and c only where ε = 0. For ε from 1e-10 to 1e-7 the standard deviation of c + εb can be up to 4.0e4 times smaller than a change of c that leaves the curve unchanged, and the fit gives c none, in 128 fits of 128. Where such a change moves c less, at ε = 1e-10 and a noise of 1e-5, c keeps its standard deviation. The coverage on simulated data sets, which `twin.admission` measures, tests these assumptions.

Release 0.4.0 will repeat the Monte Carlo studies on its code, calibrate the detection threshold for the number of simulated data sets, and give standard deviations that account for a declared correlation. Beyond them, the [roadmap](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/ROADMAP.md) lists derivative steps scaled to the model, recovery from poor starting points in nearly degenerate fits, and calibration of the false-positive rate with finite simulation samples.

A longer-term goal is to rank candidate measurements by how well they separate competing predictions. In spectroscopy, the design variables include temperature, optical power and scan range.

## Documentation

| | |
|---|---|
| [Tutorial](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/TUTORIAL.md) | Fitting a first model and testing extensions |
| [Manual](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/README.md) | Every command, file and term |
| [Examples](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/EXAMPLES.md) | Projects of other fields |
| [Contents](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/CONTENTS.md) | Source files, datasets and benchmarks |
| [Agents](https://github.com/MichelangeloDondi/twinfit/blob/main/twinfit/agent/AGENT.md) | Agent-assisted hypothesis testing |

## Related work

- [Rubidium 5S → 6S two-photon spectroscopy](https://github.com/MichelangeloDondi/Rb-5S-6S-analysis): I designed, built and ran this experiment during a six-month visit to the unit of Professor Síle Nic Chormaic at OIST in 2025. Its analysis fits all the spectra jointly and plans with simulations how new measurements can improve and extend the results.
- [EIT cooling of ⁸⁷Rb to the axial ground state in a hollow-core fiber](https://github.com/MichelangeloDondi/Rb87-D1-clock-EIT-infiber-cooling): in Bologna I designed and built a 1064 nm optical conveyor belt that transports the atoms into the fiber. For the atoms inside it I designed EIT cooling, modeled how the guided intensity profile affects it and proposed a Raman sideband measurement to test the prediction.

## Citation

M. Dondi, *Twinfit*, version 0.2.8 (2026), https://github.com/MichelangeloDondi/twinfit. MIT license.

[`CITATION.cff`](https://github.com/MichelangeloDondi/twinfit/blob/main/CITATION.cff) gives the same reference, and [`CHANGELOG.md`](https://github.com/MichelangeloDondi/twinfit/blob/main/CHANGELOG.md) lists the contents of each version.

## Author

**Michelangelo Dondi.** Control and spectroscopy of atomic clouds through light-shift distributions. PhD candidate in AMO physics at the University of Bologna (project [CRYST³](https://www.cryst3.com/)). Incoming research fellow at the University of Florence (project [TICTOCGRAV](https://cordis.europa.eu/project/id/772126)).

michelangelo.dondi@unibo.it · [ORCID 0009-0006-9050-2881](https://orcid.org/0009-0006-9050-2881) · [Teaching materials](https://github.com/MichelangeloDondi/Geometria_dal_piano_allo_spazio) · [Research profile](https://github.com/MichelangeloDondi)

I wrote Twinfit to analyze the 5S → 6S spectra of rubidium that I recorded at OIST. This package was developed with the assistance of Claude Code and ChatGPT for coding, documentation and workflow support. The package design, the methods and the scientific decisions are my own.
