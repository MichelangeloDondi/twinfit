# Two atoms in one cloud, a published pair of two branches, fitted with one

*An example that the package runs on a case out of the literature, made with version 0.2.0. Its marks were fixed before any draw (`MARKS.md`). Nothing here is recorded data.*

**Fitted with C6 / R^6 alone, the published pair is read as C6 = 2789 GHz um^6 and a line of 1.86 MHz at 351 shots a point, for 6310 and 1 in truth**, the medians of 98 draws, and the chi square rejects 88 percent of these fits. At 117 shots the fits read 3712 and 1.80, and the chi square accepts 79 percent of them. The C6 is wide and biased low: its bar on log C6 is a median 0.57 at 351 shots and 0.89 at 117, the fit sits a median 1.4 and 0.6 of these bars below the published value, and no fit with a bar is more than 2.9 bars from it. 4 of the 92 fits at 117 shots and 0 at 351 end at the lower bound that the fit allows C6, 1 GHz um^6, where they have no bar. The width is confidently wrong: it sits a median 7.7 of its own bars above the planted 1 MHz at 351 shots (the least 5.1) and 4.2 at 117 (the least 2.2).

![left, the two branches of the pair's shift at theta = 0, where g = 1, and the first model's one branch, at the published C6 and at the median C6 fitted at 351 shots a point. Middle and right, the C6 and the width that the first model returns on each draw, black bars the medians, the planted values in orange: the planted C6 is the published one](fits.png)

**The usual checks detect the missing branch as well as the package or better.** The best check of the same residuals, chosen again in each resample of the interval, flags 94 percent of the effects against the package's 86 at 351 shots (-8 [-16, -1] points, the interval below zero), and 29 against 21 at 117. What the package adds is the setting: it names the cloud's size first on 68 percent of the effects whose fit ended at 351 shots and 10 at 117, a question that none of the checks answers. The marks, fixed before any draw (`MARKS.md`), are met, so the example stands in the documents: the third asks the package's share less the best check's to be no lower than -10 points, and it is met on the point estimate, not on the whole interval.

## The case

One probe atom and one partner drawn from the same isotropic Gaussian cloud, of rms 6, 8, 12 and 16 um, the setting of the four curves, the line of the probe against the detuning, counts of shots a point. The pair's energy has two branches, C6 / R^6 + C3 g / R^3 and C6 / R^6 - C3 g / R^3, half the shots in each, with the constants published for the pair of states 92S1/2 and 91P3/2 of rubidium at theta = 0, C6/h = 6310 GHz um^6 and C3/h = 23.6 GHz um^3 (arXiv:2105.11050, Fig. S6), the exchange's angular factor g = |3 cos^2 theta - 1| / 2 over an isotropic angle, and C6 the same at every angle, a simplification of a fine-structure pair. The probe's line is a Lorentzian of 1 MHz, an assumption. The two terms are equal at 6.4 um at theta = 0, and the exchange, at its angle, is the larger on 70, 83, 93 and 96 percent of the pairs of the four clouds. A real pair of these two states has more branches than two, by its Zeeman sublevels, and its C6 has an angular law of its own, which the example does not keep: C6 is taken as the positive constant printed at theta = 0 and the same at every angle. The example tests the package on a line of two branches built from published constants, and it is not a model of that pair.

The first model is the one a researcher would start from who expects a van der Waals shift: C6 / R^6 alone, one shared C6, one shared width and one shared center, a height and a floor for each curve. On the noiseless curves at 100 shots a point it leaves a chi square of 15.4 on 244 points, and returns C6 = 4200 GHz um^6 and a width of 1.8 MHz: a number that the exchange makes and not the C6 of the atoms.

![one draw at 351 shots a point, the first model fitted, and its residuals in units of the noise](example.png)

## What the package says of one draw

| draw | where the misfit stands | its shape | what it changes along |
|---|---|---|---|
| control | nothing beyond the twin | - | - |
| effect | the flanks | - | the flanks along cloud |

"Along cloud" is the package's way of saying that the misfit on the flanks changes from curve to curve with the setting, the size of the cloud. A dash is a question that the report leaves without answer.

## The count, at one false alarm

Two conditions: 117 shots a point, where the noiseless misfit is 18, and 351, three times it. 120 controls with no exchange and 100 effects each. The package's share of the effects beside the best of the checks of the same residuals (`../checks`), each read at the level at which it alarms on the package's own share of the controls, with the 95 percent interval of the difference.

| condition | shots a point | controls and effects | false alarm of the package, percent | effects that it flags, percent | the best check and its share, percent | difference, points | names the cloud's size first, percent of the fits that ended |
|---|---|---|---|---|---|---|---|
| marginal | 117 | 120 and 100 | 5 | 21 | map chi square: 29 | -8 [-25, +4] | 10 |
| triple | 351 | 120 and 100 | 6 | 86 | bins: 94 | -8 [-16, -1] | 68 |

Draws on which a fit did not end, counted as no flag for every method: 10.

| mark | asked | read |
|---|---|---|
| E1 | false alarm between 2 and 12 percent in both conditions | met: 5 and 6 percent |
| E2 | at 351 shots at least 80 percent of the effects flagged, and the cloud's size named first in at least half of them | met: 86 and 68 percent |
| E3 | at 351 shots the package's share less the best check's not below -10 points | met: -8 [-16, -1] |

## What the first model says of its own fit

| draws | number | chi square accepted at 5 percent, percent | accepted with a C6 more than three bars from the published one, percent (mark E4) | median fitted C6, GHz um^6 | median fitted width, MHz |
|---|---|---|---|---|---|
| marginal control | 120 | 95 | 0.0 | 6265 | 0.99 |
| marginal effect | 92 | 79 | 0.0 | 3712 | 1.80 |
| triple control | 120 | 98 | 0.8 | 6193 | 1.00 |
| triple effect | 98 | 12 | 0.0 | 2789 | 1.86 |

At 351 shots the chi square of the first model's fit rejects it on most draws, and at 117 it accepts it on 79 percent while the fitted C6 sits at 0.59 of the published one and the width at 1.8 MHz for a line of 1.

## To do it again

`MARKS.md` is printed as it was committed before the first draw, its words unchanged but one path, `../checks/confirm.py` in place of the folder where the count ran; the command `sizes` that it names, and the programs that wrote `branches_sizes.json`, `example/first.json` and `example/residuals.csv`, are not released here, and those files are kept as they were made. `python write_fits.py` writes `fits.csv` from the draws kept in `kept/`. `python branches.py pilot triple effect 7001` makes one draw, `python branches.py run "triple effect" 7001 7010` ten, and `python branches.py table` the table of a whole count. A draw takes about three minutes on one core. The statistics, the checks and the drawing of the curves are those of `../checks/confirm.py`, and `python make_page.py` writes this page.
