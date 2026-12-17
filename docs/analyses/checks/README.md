# twinfit against standard residual tests

*A Monte Carlo study on synthetic curves, made with version 0.2.0 of the package. 0.2.8 changed the fit, which the study uses, as the changelog describes, and the study was not run again on it. It makes no claim about recorded data.*

**Result.** At matched false-positive rates, twinfit detects the omitted term more often than the best of seven standard residual tests on one condition of seven, a line width that grows with the pressure, by +33 [+18, +43] percentage points. A trend test of a few lines, the mean residual in bins regressed on the control parameter, matches it on time of flight and trap loss, where the residual structure is a trend along that parameter. The success criteria fixed before the study were not all met, so the study does not support a claim that twinfit outperforms standard practice.

![Detection rates of twinfit and of the best standard test, and twinfit's false-positive rate](checks.png)

**Fig. 1. Detection rates in the seven conditions.** *Twinfit's detection rate (blue) and that of the best standard test at the same false-positive rate (orange), in percent of the signal realizations of each condition, with twinfit's false-positive rate on the null realizations (black).*

## Design

Seven conditions, each with 400 null realizations, which omit nothing, and 300 signal realizations, which omit one term, 4900 realizations in all, at seeds not used before. Seven tests read the same residuals: the χ² of the residuals, the residuals in bins, the runs test, the correlation of neighboring residuals (`twinfit.standard.serial`, two-sided), the χ² after whitening by the lag-one correlation, the χ² of the mean residual in six bins of the abscissa of each curve (binned-mean χ²), and the largest trend of a bin's mean residual along the control parameter. Each test is set at the level at which its false-positive rate on the null realizations equals twinfit's, so the comparison is of power at matched size. The best of the seven is chosen on these realizations, and the 95 percent interval of the difference resamples the null and signal realizations and chooses it again. At the matched level the whitened χ² detects exactly as often as the χ² in every condition, so the seven tests are six distinct ones.

The criteria were committed to a local git repository before the first realization. That time is not attested by a third party.

| criterion | requirement | result |
|---|---|---|
| K1 | time of flight and trap loss: twinfit's detection rate minus the best test's above zero, with its lower bound above zero, on both | **not met** |
| K2 | oscillation and line width, where the residual structure grows along the control parameter: the same, on both | partly met: oscillation **not met**, line width met |
| K3 | Ramsey fringes and Rabi flopping, where no gain is expected: a difference between -15 and +10 points, or an interval containing zero, on both | met |
| K4 | time of flight with correlated noise: twinfit's false-positive rate between 2 and 12 percent | met |

A claim that twinfit detects the omitted term more often than the best standard test required K1, K2 and K4 to be met.

## Results

The differences are in percentage points of the 300 signal realizations, with their 95 percent interval. The exact lower bound on the oscillation is 0.0. The sizes of the omitted terms were set before the study. The last column is the fraction of the converged signal realizations on which twinfit ranks first the control parameter along which the residual structure changes.

| condition | omitted term | false-positive rate of twinfit, percent | detection rate of twinfit, percent | best test and its detection rate, percent | difference, points | control parameter ranked first, percent |
|---|---|---|---|---|---|---|
| tof | time of flight of a cloud, a second component that grows with the time | 6 | 55 | trend test: 48 | +7 [-4, +16] | 25 |
| loss | trap loss, a two-body term that grows with the density | 7 | 58 | trend test: 61 | -3 [-13, +9] | 46 |
| osc | dipole oscillation, the frequency grows with the amplitude | 6 | 40 | binned residuals: 27 | +13 [+0, +25] | 2 |
| width | an absorption line, the width grows with the pressure | 5 | 62 | trend test: 29 | +33 [+18, +43] | 43 |
| ramsey | Ramsey fringes, a thermal spread of the light shift (counts) | 7 | 80 | binned residuals: 86 | -6 [-12, +7] | 18 |
| flop | Rabi flopping, a spread of the drive (counts) | 9 | 21 | binned residuals: 26 | -5 [-17, +3] | 1 |
| tof_colored | time of flight with noise correlated 0.4 between neighboring points, the description saying so | 8 | 27 | trend test: 20 | +7 [-6, +12] | 11 |

Realizations whose fit did not converge: 0.

## False-positive rates

twinfit's critical value is the 95th percentile of its parametric bootstrap, a nominal 5 percent. On the null realizations it rejects 5 to 9 percent. Two conditions exceed 5 percent by a two-sided exact binomial test, Rabi flopping at 9 percent (p = 0.0005) and correlated noise at 8 percent (p = 0.02), and after a Bonferroni correction for seven conditions only Rabi flopping remains significant. Ramsey fringes and Rabi flopping are counted events, which the simulation samples from a binomial distribution that the package does not model. For these two conditions the benchmark also replaces the package's generator of the twin's data sets with binomial sampling (`shots.py`), which the installed package does not do, so their two rows are not reproduced by the package as installed.

The standard tests at their own nominal 5 percent, on the null realizations of each condition, in percent:

| test | tof | loss | osc | width | ramsey | flop | tof_colored |
|---|---|---|---|---|---|---|---|
| χ² | 5 | 4 | 5 | 4 | 6 | 6 | 2 |
| binned residuals | 5 | 4 | 6 | 6 | 6 | 7 | 87 |
| runs test | 6 | 6 | 7 | 6 | 6 | 6 | 98 |
| neighbor correlation | 12 | 8 | 14 | 12 | 10 | 6 | 100 |
| whitened χ² | 5 | 4 | 4 | 4 | 6 | 6 | 2 |
| binned-mean χ² | 0 | 0 | 0 | 0 | 0 | 2 | 15 |

The trend test has no nominal level. The correlation of neighboring residuals rejects 6 to 14 percent under white noise, because a fit leaves some correlation in its residuals. Under correlated noise the binned residuals, the runs test and the neighbor correlation reject 87, 98 and 100 percent, the χ² 2, and twinfit, whose description declares the correlation, 8. A script that whitens the residuals first would not reject there, so twinfit is not credited with that difference.

## Localization

twinfit ranks first the control parameter along which the residual structure changes on 1 to 46 percent of the converged signal realizations, 21 percent overall, and on 2 percent for the oscillation, where the structure grows along it.

## Post hoc analysis

An earlier, unpublished study of the same conditions, 100 realizations each, without criteria, compared twinfit with four of these tests, the χ², the binned residuals, the runs test and the neighbor correlation. Against those four, the realizations of this page give differences of +22 [+13, +33] on tof, +16 [+8, +30] on loss, +13 [+0, +25] on osc, +38 [+25, +48] on width, -6 [-12, +7] on ramsey, -5 [-17, +3] on flop, +8 [-3, +15] on tof_colored. The trend test, added in this study, detects 48 and 61 percent on time of flight and trap loss, the binned-mean χ² 47 and 52, and twinfit 55 and 58. Where the residual structure is a trend along a control parameter, a short script testing that trend performs as well as twinfit.

## Reproducing

With twinfit installed, `python confirm.py pilot tof effect 6001` makes one realization, `python confirm.py run "tof effect" 6001 6010` ten, stored in `kept/`, and `python confirm.py table` the table of a complete study, written to `confirm_again.json` beside `confirm.json`. A realization takes ten seconds to a minute on one core, so the 4900 take about 14 to 80 core hours. `cases.py` holds four of the cases and `confirm.py` the other two, with what is read. `confirm_sizes.json` and `confirm_older.json` were made by earlier programs of my private repository, which read paths of my machine, so they are not released here and those two files cannot be regenerated. The released programs reproduce the tables digit for digit on four realizations that were compared, a spot check. `python make_page.py` writes this page and its figure.
