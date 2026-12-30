# Scope and limits

This page gives the conditions under which the results of Twinfit hold, and what has not been tested. The rates come from the [validation](VALIDATION.md).

## Recorded spectra

The eight recorded spectra of the first page are not public. The repository contains their plots, the noise model and the height of each, and the values of the joint fit. The spectrum at 225 mW and 130 °C belongs to the temperature and to the power series, and it enters the joint fit once.

In the model of five contributions the self-broadening and the transit-time broadening are fixed at their theoretical values. The contribution of the permeated gas and the laser noise are fitted, and their values are preliminary.

The critical value of 4.12 assumes a noise that is independent from sample to sample. In the residuals of the spectrum at 225 mW and 130 °C the sums of 64 neighboring samples have 2.5 times the variance of independent ones. A slow drift of the laser during the scan would give this, and so would a missing effect. I repeated the analysis with such a drift in 100 simulated data sets, for each spectrum as large as its residuals allow. The change of the flanks with the power is then no longer significant. A change of the core stays just above the critical value, with an excess of 3.4 against 2.9. A drift of the laser can therefore cause most of the deviation.

The light shift, the power broadening, the saturation and the laser noise read from each spectrum all change with the power. At this noise [a single spectrum](CAUSES.md#every-cause-on-the-list) cannot distinguish most of them, so the cause is not identified.

## Validation

All rates were measured on simulated data, which contain the same physics as the fitted models. A real experiment can contain an effect of another form. The [roadmap](ROADMAP.md#tests-closer-to-a-real-experiment) lists the tests for this case.

### Versions

The study of the location was [repeated with version 1.0.0](VALIDATION.md#the-location-study-on-version-100), and so was that of two series of curves. The other studies were made with version 0.1.3, and the comparison with standard tests with version 0.2.0. Version 1.0.0 repeated 50 realizations of each of the 14 conditions of this comparison and gave the same answer in 680 of the 700. The [numerical notes](NUMERICS.md#versions-of-the-fit) describe how the fit changed between the versions.

### False positives

At a nominal rate of 5%, Twinfit flagged a correct model in 5 to 9% of the cases in seven simulated experiments and in 4.0 ± 1.6% of 150 realizations of the rubidium line. Only the rate of 9%, for Rabi flopping, remains significant after a Bonferroni correction.

Part of the excess comes from the finite number of simulated data sets. In an idealized case with 16 independent statistics the critical value is exceeded in 6.65 ± 0.18% of the cases with 30 data sets and in 5.71 ± 0.16% with 100 ([`threshold_size.py`](../validation/threshold_size.py)). The page of `turn` counts the measured curves as one more set, which gives 4.03 ± 0.14% and 4.86 ± 0.15%.

![The rate of the right location at full and at half amplitude, and the rate at which a difference between two series is found](figures/sensitivity.png)

**Figure 1.** *Dependence of the rates on the size of the effect. (a) How often the right location is ranked first, with each omitted term at full and at half amplitude (version 0.1.3). (b) How often a difference between two series of curves is found, for a bump of increasing height (version 1.0.0).*

### Location

The rate of 80% on the first page holds for the full size of the effects. At half size it was 8% with version 0.1.3, where a missed detection counts as a miss and only 26% of the cases gave a detection (Fig. 1a). A missing self-broadening deviates in the flanks and in the core with nearly the same excess. The report names the flanks in 58% of the realizations and the core in 35%. The reference location comes from noiseless curves.

### Setting

The right setting is ranked first in 80% of 600 simulated measurements, where a random choice between temperature and power gives 50%. The rate is 96% for the self-broadening and 50% for the transit time, whose width changes by only 8% between the coldest and the hottest spectrum. For seven other effects, which increased the noiseless χ² by 16 to 51, the rate was 21% with version 0.2.0.

In 40 simulated measurements of a clock transition with a light shift, Twinfit always named the probe power as the relevant setting. It named the asymmetry as the affected property in 25 of them and the core in the other 15.

### Comparison with standard tests

An advantage over the best of seven [standard residual tests](../validation/standard-tests/README.md) was established for one effect of seven, the broadening with pressure. The difference is 33 percentage points, with a 95% interval from 18 to 43. For the other six effects the interval contains zero.

### Selection of terms

The rate of 389 of 400 was measured with version 0.1.3. The four contributions were offered in a fixed order, and two of them were fixed at their theoretical values. The rate therefore describes the selection among given candidates. The study also uses the recorded spectra and cannot be repeated from the repository.

### Comparison of causes

The answers of `turn` hold for the causes on the list. If the right cause was left off the list, a wrong one was named in 42 of 144 simulated spectra and in 13 of 48 joint fits, usually with a good χ². At the noise of the recorded spectra Twinfit reported the missing effect in none of 36 spectra and named a wrong cause in five ([tests](CAUSES.md#right-cause-left-off-the-list)).

An error of the instrument that is the same in all recordings cannot be distinguished from a missing effect by repeating the measurement. Another setting, a calibration or another instrument can show it.

If neighboring samples share their noise, an absent cause is named more often, in 24% of the simulations of one line with a weak slow noise and in 46% with a drift of the laser frequency. The page of `turn` [warns](CAUSES.md#noise-shared-by-neighboring-samples) if the residuals show such a noise, which a single curve does not always do.

### Retention of a term

A term is retained only if fits of data simulated from the extended model return its shared parameters. For the default of 30 simulated data sets the limits are

- a bias below 0.55 standard deviations of the estimates
- a standard deviation of the estimates between 0.61 and 1.39 times the standard error
- a coverage of the 95% intervals of at least 0.83
- convergence on 98% of the data sets, with no parameter at a bound on more than 5% of them.

Different mechanisms can fulfill these conditions, and a new measurement can be necessary to distinguish them.

### Other fields

The analyses of [CO₂ spectra](../examples/co2/README.md) and of [galaxy rotation curves](../examples/galaxies/README.md) are exploratory. Their results were not compared with an independent measurement.

## Fit

A fit finds a local minimum. From a poor starting point it can converge where the model does not describe the data, so χ² has to be compared with its degrees of freedom and across several starting points. Some fits with nearly degenerate parameters do not converge, and the report says so.

The standard errors are first-order estimates. They contain a correlation of the noise only if it is declared, and are otherwise too small for a parameter whose effect varies slowly from sample to sample. A correlation that is estimated from the residuals is too small on average, so a known one should be given as a number. If a parameter is at a bound, those of the others are conditional on it. The [numerical notes](NUMERICS.md#uncertainties) give the size of both effects.

Versions before 0.2.12 return a standard error for some parameters that the data do not determine. Some of them are still on PyPI and should not be used.

The commands `loop`, `turn` and `scan` do not run on Windows, because they lock their files with `fcntl`. The fit runs.

## Use of AI

The package runs without AI, and the researcher names the physical term. In an optional [workflow](../twinfit/agent/AGENT.md) an AI agent proposes it. The package suggests no term to the agent, which works from the report, the literature and the information that the researcher gives. This workflow is not validated.
