# Scope and limits

This page gives the conditions under which the results of Twinfit hold, and what has not been tested. The rates come from the [validation](VALIDATION.md).

## Recorded spectra

![The width of all recordings of the line along the power, a random walk of the frequency, its residuals and the excess](figures/drift.png)

**Figure 1.** *Change of the recorded line with the power, and the effect of a random walk of the laser frequency. (a) Full width at half maximum of the five recordings at each power and 130 °C (gray, displaced to the left) and their mean with its standard error (black). Each recording is fitted alone with a free Lorentzian width. The horizontal line is the width from the joint fit, and the band shows the standard deviation that the walk gives to the width of a single recording. The dashed line is the width calculated with the light shift and the saturation. (b) Simulated walk during one scan, on the scale of the transition frequency, against the detuning and the time of the scan. The standard deviation of its change in 60 ms is 55 kHz. (c) Residuals that it leaves in the spectrum at 225 mW and 130 °C after the joint fit, without other noise and averaged over 0.5 MHz. The gray band is one standard error. (d) Excess of the change of the core and of the flanks with the power, against 100 simulated data sets with independent noise (orange) and with such a walk (blue). The black marks are the critical values, 2.8 with independent noise and 3.0 with the walk.*

The eight recorded spectra of the first page are not public. The repository contains their plots, the noise model and the height of each, and the values of the joint fit. The spectrum at 225 mW and 130 °C belongs to the temperature and to the power series, and it enters the joint fit once. All widths and frequencies are on the scale of the transition, twice the laser frequency.

In the model of five contributions the self-broadening and the transit-time broadening are fixed at their theoretical values. The broadening by a foreign gas that permeated the cell and the laser noise are fitted, and their values are preliminary.

### Change with the power

The core and the flanks of the line change with the power, with excesses of 8.6 and 6.9 against a critical value of 2.8 (Fig. 1d). The line becomes narrower, by 0.143 ± 0.031 MHz between 75 and 225 mW (Fig. 1a).

### Random walk of the laser frequency

The critical value assumes a noise that is independent from sample to sample. In the residuals of the spectrum at 225 mW and 130 °C, however, the sums of 64 neighboring samples have 2.6 times the variance of independent ones. A slow drift of the laser during the scan would increase this variance, since it changes the signal on the slopes of the line, and so would a missing effect. An analysis of the single recordings of the experiment, which is not part of this repository, finds asymmetries that suggest a random walk of the laser frequency. On the scale of the transition the standard deviation of its change is 55 kHz in the 60 ms in which a scan crosses the line (Fig. 1b and c).

I repeated the analysis with this walk in the same simulated data sets. Neither change is then significant, with 2.1 for the core and 1.2 for the flanks against 3.0. A change of the core of this size occurs in 2 of the 100 simulated data sets. In 18 of the 100 at least one of the 62 statistics has an excess this large. The eight spectra alone therefore do not exclude a drift of the laser as the cause.

### Repeated recordings

The repeated recordings exclude a random drift, which differs from scan to scan and gives no common trend. The joint fit uses the first of five recordings of each condition. The mean width of all five is 5.444 ± 0.042 MHz at 25 mW, 5.491 ± 0.028 MHz at 75 mW and 5.348 ± 0.013 MHz at 225 mW (Fig. 1a). A straight line through the 25 recordings has a slope of −0.074 ± 0.016 MHz per 100 mW. Each recording has a weight from the uncertainty of its fit, 0.10 MHz at 25 mW and 0.01 MHz at 225 mW, and from the standard deviation that the walk gives. Without weights the slope is −0.053 ± 0.017 MHz per 100 mW. The weighted slopes of the three other hyperfine lines are −0.086 ± 0.021, −0.035 ± 0.024 and −0.016 ± 0.018 MHz per 100 mW.

The scales of the frequency axis from the calibration scans before and after the series of a line differ by up to 1.4%. If the scan rate changes steadily in between, the four slopes are −0.063, −0.072, −0.037 and −0.055 MHz per 100 mW. They then agree with each other, with χ² = 1.3 for three degrees of freedom (8.9 without this correction). Their mean is −0.058 ± 0.010 MHz per 100 mW. A separate analysis of the recordings, in the [power sweep](https://github.com/MichelangeloDondi/Rb-5S-6S-analysis/blob/main/results/power_sweep.csv) of the experiment, gives this line 5.481 ± 0.030 MHz at 75 mW and 5.311 ± 0.030 MHz at 225 mW.

### Possible causes

The light shift and the saturation of the transition would broaden the line. Integrated with the optical Bloch equations along the paths of the atoms, with a program outside this repository, they increase the width by 0.143 MHz between 75 and 225 mW (Fig. 1a, dashed line). The light shift alone gives 0.025 MHz of it. The recorded width decreases by 0.143 MHz, so these two effects are not the cause of the narrowing.

The cause is open. The powers of each line were recorded one after the other, from high to low. A slow change of the apparatus, such as a change of the laser noise, is therefore as possible as an effect of the atoms. Since the four lines change alike, it would have to recur in each of their series.

A detector whose response grows by 8% up to the strongest signal would give this line the same narrowing, and its linearity was not measured. It would narrow the four lines in proportion to their signals, which are 4.3, 1.0, 2.6 and 1.9 V at 225 mW. The slopes do not follow the signals, with χ² = 9.0 for three degrees of freedom, so a nonlinear detector is not a likely cause.

At this noise [a single spectrum](CAUSES.md#every-cause-on-the-list) cannot distinguish most effects. With the walk four of the 62 statistics still exceed the critical value, all on the size of the residuals and with up to 13.7. They show that the noise has heavy tails, so its description is not complete.

## Validation

All rates were measured on simulated data, which contain the same physics as the fitted models. A real experiment can contain an effect of another form. The [roadmap](ROADMAP.md#tests-closer-to-a-real-experiment) lists the tests for this case.

### Versions

The study of the location was [repeated with version 1.0.0](VALIDATION.md#the-location-study-on-version-100), and so was that of two series of curves. The other studies were made with version 0.1.3, and the comparison with standard tests with version 0.2.0. Version 1.0.0 repeated 50 realizations of each of the 14 conditions of this comparison and gave the same answer in 680 of the 700. The [numerical notes](NUMERICS.md#versions-of-the-fit) describe how the fit changed between the versions.

### False positives

At a nominal rate of 5%, Twinfit reported a deviation of a correct model in 5 to 9% of the cases in seven simulated experiments and in 4.0 ± 1.6% of 150 realizations of the rubidium line. Only the rate of 9%, for Rabi flopping, remains significant after a Bonferroni correction.

Part of the excess comes from the finite number of simulated data sets. In an idealized case with 16 independent statistics the critical value is exceeded in 6.65 ± 0.18% of the cases with 30 data sets and in 5.71 ± 0.16% with 100 ([`threshold_size.py`](../validation/threshold_size.py)). The command `turn` counts the measured curves as one more set, which gives 4.03 ± 0.14% and 4.86 ± 0.15%.

### Location

The rate of 80% on the first page holds for the full size of the effects. The report names up to three of the four locations if it cannot distinguish them, and the right one is listed first in 58% of the realizations. The core is the right location for three of the four effects, so the constant answer *core* would be right in 71%. At half size the rate was 8% with version 0.1.3, where a missed detection counts as a miss and only 26% of the cases gave a detection ([dependence on the size](VALIDATION.md#dependence-on-the-size-of-the-effect)). A missing self-broadening deviates in the flanks and in the core with nearly the same excess. The report names the flanks in 58% of the realizations and the core in 35%. The reference location comes from noiseless curves.

### Setting

The right setting is ranked first in 80% of 600 simulated measurements, where a random choice between temperature and power gives 50%. The rate is 96% for the self-broadening and 50% for the transit time, whose width changes by only 8% between the coldest and the hottest spectrum. For seven other effects, which increased the noiseless χ² by 16 to 51, the rate was 21% with version 0.2.0.

In 40 simulated measurements of a clock transition with a light shift, Twinfit always found that the deviation changes with the power of the probe, which is the only setting of this example. It named the asymmetry as the property that changes in 25 of them and the core in the other 15.

### Comparison with standard tests

An advantage over the best of seven [standard residual tests](../validation/standard-tests/README.md) was established for one effect of seven, the broadening with pressure. The difference is 33 percentage points, with a 95% interval from 18 to 43. For the other six effects the interval contains zero.

### Selection of terms

In 389 of 400 simulations version 0.1.3 retained all four true contributions. They were offered in a fixed order, and two of them were fixed at their theoretical values. The rate therefore describes the selection among given candidates. The study also uses the recorded spectra, and only its simulated part can be repeated from the repository.

### Comparison of causes

The answers of `turn` hold for the causes on the list. If the right cause was omitted from the list, a wrong one was named in 42 of 144 simulated spectra and in 13 of 48 joint fits. In 48 of these 55 fits χ² lies within two standard deviations of its expected value. At the noise of the recorded spectra Twinfit reported the missing effect in none of 36 spectra and named a wrong cause in five ([tests](CAUSES.md#right-cause-omitted-from-the-list)).

An error of the instrument that is the same in all recordings cannot be distinguished from a missing effect by repeating the measurement. Another setting, a calibration or another instrument can show it.

If the noise of neighboring samples is correlated, an absent cause is named more often, in 24% of the simulations of one line with a weak slow noise and in 46% with a drift of the laser frequency. The report of `turn` [gives a warning](CAUSES.md#correlated-noise) if the residuals show such a noise, which a single curve does not always do.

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
