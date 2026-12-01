# The package against checks of the same residuals

*A count on synthetic sets of curves, made with version 0.2.0 of the package. It is no claim on recorded data and no claim that the package beats standard practice: of its three deciding marks one was not met and one was partly met. The programs in this folder give the same result, digit for digit, with the package of this repository, on four draws that were compared.*

**False alarm.** The package's line is the 95th percentile of its own twin, a nominal 5 percent. On the 400 controls of each of seven kinds it alarms on 5 to 9 percent of fits whose model misses nothing. Two of the seven stand above 5 by an exact test: Rabi flopping at 9 percent (p = 0.0005) and the correlated noise at 8 percent (p = 0.02), which the package is told of by its description. Ramsey and flopping are counts, and their twin draws them by a binomial law that `shots.py` adds and the package does not have.

**How often the setting is named.** The package names the setting that the misfit follows on 1 to 46 percent of the effects whose fit ended, 21 percent in all, and on the oscillation, where the misfit grows along it, on only 2 percent.

![the shares of the effects that the package and the best check flag](checks.png)

## The marks, fixed before any draw

Committed to a local repository before the first draw, its time attested by no third party. 400 controls (nothing left out) and 300 draws with an effect for each of seven conditions, 4900 in all, at seeds that no earlier count used. Each of seven checks of the same residuals is read at the level at which it alarms on the package's own share of the controls: the chi square, the residuals in bins, the runs test, the correlation of neighboring residuals (`twinfit.standard.serial`, two-sided), the chi square of the residuals whitened by their own lag-one correlation, the chi square of the mean residual in six bins of the abscissa in each curve (the map), and the largest trend of a bin's mean residual along the setting. The best of the seven, chosen on these draws, is the rival, and the 95 percent interval of the difference resamples the controls and the effects and chooses it again. The whitened chi square came out equal to the chi square at the matched level in every condition, since whitening by the residuals' own correlation leaves their sum of squares nearly unchanged, so the seven are six distinct checks, and the best of them is unchanged by it.

| mark | asked | read |
|---|---|---|
| C1 | tof and loss: the package's share less the best rival's above zero with its lower bound above zero, on both | **not met** |
| C2 | osc and width, the stated property (a misfit that grows along the setting): the same on both, one of the two being partly met | partly met: osc **not met**, width met |
| C3 | ramsey and flop, expected to add nothing: a difference between -15 and +10 points, or an interval that holds zero, on both | met |
| C4 | on tof with correlated noise the package's false alarm between 2 and 12 percent | met |

The sentence that the marks would have licensed, that the package flags the missing term more often than the best of seven checks, asks C1, C2 and C4 all met, and is not licensed.

## The table

The differences are in points of the share of the 300 effects, with their 95 percent interval, the exact lower bound on osc being 0.0. The sizes of the effects were set before the draws. The last column is the share of the effects whose fit ended for which the package names the setting that the misfit follows.

| condition | what the model leaves out | false alarm of the package, percent | effects that it flags, percent | the best check and its share, percent | difference, points | names the setting, percent |
|---|---|---|---|---|---|---|
| tof | time of flight of a cloud, a second component that grows with the time | 6 | 55 | trend along the setting: 48 | +7 [-4, +16] | 25 |
| loss | trap loss, a two-body term that grows with the density | 7 | 58 | trend along the setting: 61 | -3 [-13, +9] | 46 |
| osc | dipole oscillation, the frequency grows with the amplitude | 6 | 40 | bins: 27 | +13 [+0, +25] | 2 |
| width | an absorption line, the width grows with the pressure | 5 | 62 | trend along the setting: 29 | +33 [+18, +43] | 43 |
| ramsey | Ramsey fringes, a thermal spread of the light shift (counts) | 7 | 80 | bins: 86 | -6 [-12, +7] | 18 |
| flop | Rabi flopping, a spread of the drive (counts) | 9 | 21 | bins: 26 | -5 [-17, +3] | 1 |
| tof_colored | time of flight with noise correlated 0.4 between neighboring points, the description saying so | 8 | 27 | trend along the setting: 20 | +7 [-6, +12] | 11 |

Draws on which a fit did not end: 0.

## The checks at their own 5 percent

On the 400 controls of each condition, in percent. The trend along the setting has no nominal level. The correlation of neighboring residuals alarms on 6 to 14 percent where the noise is white, since a fit leaves some correlation in its residuals, so its nominal level is not its level. The comparison above reads each check at the package's own share of alarms and not at its nominal level.

| check | tof | loss | osc | width | ramsey | flop | tof_colored |
|---|---|---|---|---|---|---|---|
| chi square | 5 | 4 | 5 | 4 | 6 | 6 | 2 |
| bins | 5 | 4 | 6 | 6 | 6 | 7 | 87 |
| runs | 6 | 6 | 7 | 6 | 6 | 6 | 98 |
| neighbours | 12 | 8 | 14 | 12 | 10 | 6 | 100 |
| prewhitened chi square | 5 | 4 | 4 | 4 | 6 | 6 | 2 |
| map chi square | 0 | 0 | 0 | 0 | 0 | 2 | 15 |

Where the noise is correlated (tof_colored) the bins, the runs and the neighbors' correlation alarm on 87, 98 and 100 percent, while the chi square alarms on 2 and the package, told of the correlation, on 8. A script that first whitens the residuals by their own correlation would not alarm there, and no check here is told of it. The package is not credited with that.

## Why C1 fails, read after the draws and with no mark

A first count of the same cases (100 draws a cell, no marks on its shares, not published) compared the package with four of these checks, the chi square, the residuals in bins, the runs test and the correlation of neighbors. On the draws of this page the same four give the package a difference of +22 [+13, +33] on tof, +16 [+8, +30] on loss, +13 [+0, +25] on osc, +38 [+25, +48] on width, -6 [-12, +7] on ramsey, -5 [-17, +3] on flop, +8 [-3, +15] on tof_colored. The trend along the setting, a script of a few lines, was added in this count: it flags 48 and 61 percent on time of flight and trap loss, the map 47 and 52, and the package 55 and 58. So where the misfit is a trend along the setting that a few-line script can test, that script does as well. On the line whose width grows with the pressure the package is ahead of the best check by +33 [+18, +43] points.

## To do it again

`python confirm.py pilot tof effect 6001` makes one draw, `python confirm.py run "tof effect" 6001 6010` ten, kept in `kept/`, and `python confirm.py table` the table of a whole count, written to `confirm_again.json` to set beside `confirm.json`, refused where draws are missing. A draw takes from ten seconds to a minute on one core. `cases.py` holds four of the cases, `confirm.py` the other two and what is read, and `confirm_sizes.json` and `confirm_older.json` are kept as they were made, by programs not released here, and `python make_page.py` writes this page from `confirm.json` and `confirm_older.json`.
