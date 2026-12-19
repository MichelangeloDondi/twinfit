# Scope and limits

Twinfit is in beta. The [first page](https://github.com/MichelangeloDondi/twinfit#readme) shows what it does, and this page says under which conditions its results hold, what I have not validated yet and where the fit is known to be weak. The complete tables are in [VALIDATION.md](VALIDATION.md), and the [changelog](../CHANGELOG.md) describes each change of the fit.

## The recorded spectra

The eight spectra of Fig. 1 are my own data and they are not public. The repository holds their plots and the noise model fitted to each trace, not the samples.

In the model of five contributions, the self-broadening and the transit-time broadening are fixed at their theoretical values. The fit estimates the contribution of the permeated gas and the laser noise. I treat the fitted values as results of the package on one data set, not as measurements.

The statistic quoted for the change of the wings with power is measured against the simulations. It is the value found on the data, less the median over the simulated data sets, divided by the distance from that median to their 95th percentile. A value of 1 is therefore the 95th percentile of one statistic. The report reads many statistics at once, so its critical value is higher: 2.92 is the 95th percentile of the largest statistic found in each simulated data set.

I have not identified the cause of the power dependence. The light shift of the probe, power broadening and saturation all change with power, and so does the laser noise that I read from each trace. No study yet shows that the refinement procedure can tell these apart.

## Validation

All the rates were measured on simulated data, where the truth is known.

**Versions.** The Monte Carlo studies were run with version 0.1.3, and the comparison with standard residual tests with version 0.2.0. Version 0.2.8 changed the fitting routine, and I have not repeated the studies since. Versions 0.2.9 to 0.2.11 have the same fit, and 0.2.12 changes only how it decides which standard deviations the data support where they leave a direction of the parameters unfixed. As a spot check I recomputed 33 rows of one study and 800 fits of another on the code of 16 December 2026, before the last changes to the fit. The 33 rows and 701 of the fits were identical. The other 99 fits, in which a parameter sits at a bound during the search, changed by at most 2.8e-5 in relative terms, and no outcome changed.

**False positives.** At a nominal 5%, Twinfit flagged a correct model in 5 to 9% of cases across seven null simulations, and in 7 to 10% (8% pooled) for five correctly specified vapor-cell models. Rabi flopping (9%) and correlated noise (8%) were above the nominal rate, and only the Rabi result remained significant after a Bonferroni correction. The test is somewhat liberal. Part of the excess comes from the number of simulated data sets: in an idealised case of 16 independent statistics and a correct model (the statistics of the report are correlated), the critical value alone is exceeded in 6.65 ± 0.18% of cases with 30 sets and in 5.71 ± 0.16% with 100, over 20,000 trials each ([`threshold_size.py`](threshold_size.py)). The Ramsey and Rabi simulations drew binomial counts, which the installed package does not do.

**Location of the discrepancy.** The 76% of the first page holds at full effect size. At half strength the rate fell to 8% when a missed detection counts as a miss, and only 26% of those cases gave a detection at all. For collisional broadening the rate at full strength was 45%. The reference location comes from noiseless curves.

**Experimental control.** The correct control was ranked first in 55% of 800 simulated vapor-cell datasets, below my target of 60%. Across seven other effects, which increased the noiseless χ² by 16 to 51, the rate was 21%.

**Comparison with standard tests.** A gain over the best of seven standard residual tests was established for one effect of seven, the pressure-dependent broadening: 33 percentage points, with a 95% interval from 18 to 43. For the other six effects the interval reached zero. The comparison met two of its four criteria and partly met a third. It does not show that Twinfit outperforms standard practice in general.

**Model selection.** The 389 of 400 was obtained with version 0.1.3, with the noise estimated from neighboring samples. I supplied the four contributions in a fixed order, with the collision and transit contributions fixed at their theoretical values. The result measures selection among candidates that are given. Finding a mechanism without a candidate remains unvalidated. The study also uses my recorded traces, so it cannot be repeated from the repository.

**Clock spectra.** On simulated clock spectra with a light shift, Twinfit named the probe power as the relevant control in all 40 noise realizations. The finding expected for the injected light shift, a change of asymmetry along power, came out in 25 of them. In the other 15, among them the fixed seed of the example in the manual, the report gave a change of the core along power, which the study counts as a miss.

**Retention of a term.** Fits of data simulated from the extended model must return its shared parameters inside three bands, each widened to three standard errors of its statistic. With the default 30 simulated data sets, these are a bias under 0.55 of the standard deviation of the estimates, that standard deviation between 0.61 and 1.39 times the standard error, and a coverage of at least 0.83. The searches must converge on 98% of the simulated data sets, with no parameter at a bound on more than 5% of them. A term's file can also keep the term with `keep = True`. Different mechanisms can satisfy these conditions, and telling them apart may need a new measurement.

**Diagnostics.** They all examine the same measurements, so agreement between them is not independent evidence for a mechanism.

**Other fields.** The analyses of CO₂ spectra and of galaxy rotation curves are exploratory.

## The fit

A fit finds a local minimum. From a poor starting point it can converge where the model does not fit, so compare the objective across starting points and read χ² against its degrees of freedom.

Nearly degenerate problems are the hard case. Where the parameters of each curve compensate a shared parameter exactly, all 108 test fits of the changelog converge. Where the compensation is only approximate, 198 of 240 and 143 of 200 do.

The standard deviations are first-order estimates for independent samples. A noise correlation declared for a curve enters the simulations and not the fit. The standard deviations are then too small for a parameter whose effect varies slowly from one sample to the next, by a factor of 4.1 for the mean of 100 samples with an AR(1) coefficient of 0.9. `Fit.correlated` flags this case.

When a parameter sits at a bound, the standard deviations of the other parameters are conditional on it. `Fit.sd_released` gives them again with the bound released.

A parameter that the data do not determine gets no standard deviation. Versions 0.0.7 to 0.2.7, among them the 0.0.7, 0.1.1 and 0.2.1 on PyPI, returned one where the parameters of each curve compensate a shared parameter, and versions 0.2.8 to 0.2.11 in the two cases of the [numerical notes](NUMERICS.md#which-parameters-the-data-determine). Please use 0.2.12.

The refinement procedure locks its files with `fcntl`, so Windows is not supported. If PyPI does not hold 0.2.12 yet, the tag installs the same code: `python -m pip install git+https://github.com/MichelangeloDondi/twinfit@v0.2.12`.

The [manual](../twinfit/README.md#what-it-cannot-do) lists further limits of the method, and the [numerical notes](NUMERICS.md) give the checks of the fit in full.

## Roadmap

Release 0.4.0 will repeat the Monte Carlo studies on its code, calibrate the detection threshold for the number of simulated data sets, and give standard deviations that account for a declared correlation. The [roadmap](ROADMAP.md) lists what comes after.

## Use of AI

The package runs without AI: the researcher reads the report and names the physical term. An optional, experimental [workflow](../twinfit/agent/AGENT.md) lets an AI agent propose the term in the researcher's place. The package suggests none to it: the agent works from the report, the literature and what the researcher tells it. I have not validated this workflow.
