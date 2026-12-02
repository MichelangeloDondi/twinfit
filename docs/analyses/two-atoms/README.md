# A synthetic test on the constants of a published Rydberg pair

*An example of what the package reports, made with version 0.2.0 on synthetic curves. It takes two interaction constants from "Fast preparation and detection of a Rydberg qubit using atomic ensembles", Phys. Rev. Lett. 127, 050501 (2021), arXiv:2105.11050, uses none of that experiment's data and does not model that experiment. Its criteria were fixed before any draw (`MARKS.md`).*

## Summary

- A model without the exchange term, fitted to curves drawn with it at 351 shots per point, returns over 98 draws a median C₆ of 2800 GHz µm⁶ and a median line width of 1.9 MHz, against true values of 6310 GHz µm⁶ and 1 MHz. The χ² test at 5 percent rejects 88 percent of these fits at 351 shots and 21 percent at 117.
- The best of seven usual residual checks detects the missing term at least as often as the package. At 351 shots it flags 94 percent of the draws and the package 86, a difference of -8 [-16, -1] points. The page shows what the package reports on such a case, not an advantage over those checks.

![The pair shift and the fitted values](fits.png)

*Left, the two branches of the pair's shift at θ = 0, where g = 1, and the shift C₆/R⁶ of the model without exchange, at the published C₆ and at the median C₆ fitted at 351 shots per point. Middle and right, the C₆ and the width that this model returns on each draw, black bars the medians, the true values in orange.*

## The case

A probe atom and a partner atom are drawn from the same isotropic Gaussian cloud. Its rms per axis is 6, 8, 12 or 16 µm, one value per curve, so the rms distance between the two atoms is 14.7, 19.6, 29.4 or 39.2 µm. Each curve is the probe atom's excitation against the detuning from its unshifted line, counted over the shots of each point.

The pair's shift has two branches, C₆/R⁶ + C₃g/R³ and C₆/R⁶ − C₃g/R³, with the constants published for the pair of rubidium states 92S₁/₂, m_j = 1/2 and 91P₃/₂, m_j = 3/2 at θ = 0: C₆/h = 6310 GHz µm⁶ and C₃/h = 23.6 GHz µm³ (arXiv:2105.11050, Fig. S6). θ is the angle of the pair to the quantization axis, and g = |3cos²θ − 1|/2 is the exchange's angular factor, over an isotropic angle. Each pair is taken in an equal superposition of the two branches, so each branch carries half of the line's weight. C₆ is taken the same at every angle, a simplification of a fine-structure pair, and the probe's line is a Lorentzian of 1 MHz full width at half maximum, of height 0.45 over a floor of 0.03 in excitation, an assumption. The letter writes both terms of the pair's shift. The fitted model leaves the exchange out on purpose, to show what the package reports when a model lacks a term: it has the one shift C₆/R⁶, one shared C₆, one shared width and one shared center, a height and a floor for each curve.

In the four clouds the median exchange shift, |C₃g|/R³, is 3.47, 1.46, 0.43 and 0.18 MHz, against the line's 1 MHz: several widths of the line in the smallest cloud, a fraction of one in the largest.

The ensemble of arXiv:2105.11050 is smaller: its per-axis rms is 2.4, 4.6 and 2.9 µm and its rms pair distance 8.4 µm (its supplement). Its detection reads the transmission of a probe through the ensemble under electromagnetically induced transparency, and its supplement puts the detection blockade radii of the two branches at 12.7 and 6.2 µm. The clouds here are larger and the line is that of one atom, so the example is not a model of that experiment.

## What the package reports on one draw

| draw | where the misfit stands | its shape | what it changes along |
|---|---|---|---|
| control | nothing beyond the twin | - | - |
| effect | the flanks | - | the flanks along cloud |

"Along cloud" means that the misfit on the line's flanks changes from curve to curve with the cloud's size. A dash is a question that the report leaves without an answer.

![One draw and its residuals](example.png)

*One draw at 351 shots per point, the model without exchange fitted, and its residuals in units of the noise.*

## The count

A draw is one synthetic set of the four curves. A control is a draw with no exchange, an effect a draw with it. The twin is the package's synthetic copy of a fitted model, against which it reads the residuals. Each usual check reads the same residuals: the χ² of the residuals in bins, the χ² of their mean in bins of each curve (map χ²), and the trend of a bin's mean residual along the setting, among others (`../checks`). Each is read at the level at which it flags the package's own share of the controls.

| condition | shots per point | controls and effects | package's false alarms, percent | effects flagged by the package, percent | best usual check and its share, percent | difference, points | cloud's size named first, percent of the fits that ended |
|---|---|---|---|---|---|---|---|
| marginal | 117 | 120 and 100 | 5 | 21 | map chi square: 29 | -8 [-25, +4] | 10 |
| triple | 351 | 120 and 100 | 6 | 86 | bins: 94 | -8 [-16, -1] | 68 |

Draws on which a fit did not end, counted as not flagged by any method: 10. With one setting, the trend check names the same setting as the package whenever it flags.

| criterion, fixed before the draws | asked | read |
|---|---|---|
| E1 | false alarms between 2 and 12 percent in both conditions | met: 5 and 6 percent |
| E2 | at 351 shots, at least 80 percent of the effects flagged, and the cloud's size named first in at least half of them | met: 86 and 68 percent |
| E3 | at 351 shots, the package's share less the best check's not below −10 points | met: -8 [-16, -1] |

## The fits of the model without the exchange

| draws | number | χ² accepted at 5 percent, percent | accepted with a C₆ more than three bars from the published one, percent | median fitted C₆, GHz µm⁶ | median fitted width, MHz |
|---|---|---|---|---|---|
| marginal control | 120 | 95 | 0.0 | 6265 | 0.99 |
| marginal effect | 92 | 79 | 0.0 | 3712 | 1.80 |
| triple control | 120 | 98 | 0.8 | 6193 | 1.00 |
| triple effect | 98 | 12 | 0.0 | 2789 | 1.86 |

The fourth column is a reading after the count and not a criterion. At 117 shots the χ² test accepts 79 percent of the fits of the effects. Their C₆ is then a median 0.6 of its own bars below the published value, within its uncertainty, while their width is a median 4.2 bars above 1 MHz: the missing exchange shows in the width and not in C₆.

## To do it again

`MARKS.md` is printed as it was committed before the first draw, with one path changed and a note added on 2 December. The programs that wrote `branches_sizes.json`, `example/first.json` and `example/residuals.csv` are not released here, and those files are kept as they were made. `python write_fits.py` writes `fits.csv` from the kept draws, which are not released. With twinfit 0.2.0 or later installed, `python branches.py pilot triple effect 7001` makes one draw, `python branches.py run "triple effect" 7001 7010` ten, and `python branches.py table` the table of the count, once all 440 draws are made. The statistics, the checks and the drawing of the curves are those of `../checks/confirm.py`, and `python make_page.py` writes this page.
