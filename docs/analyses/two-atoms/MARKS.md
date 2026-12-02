# A published pair with two branches, fitted with one: the plan, fixed before any draw

Written at 06:04 of 1 December 2026, before any draw of the count was made or read. `branches.py` holds the case, the shots, the draws and what is read, `branches_sizes.json` the shots. The marks E1 to E3 were first written at 05:24, before any pilot had ended. The pilot draws of seeds 9950 and 9951 were run to see that the programs run and how long a unit takes, and their printed answers of the package were seen: one control gave no flag, one effect of `marginal` no flag, two effects of `triple` flags (the first of those on an earlier geometry of the pair). No mark, size, window, number of draws or check was changed for an answer. The model was cut three times in its bins and points for its time, on the noiseless curves, and the geometry was made consistent once by an outside reader (an isotropic cloud with the exchange's angular factor in place of one orientation), before the last pilot. Seeds of the count start at 7001.

*A note added on 2 December 2026, after the count: the first model is a test model left without the exchange on purpose. The sentence below that calls it the model a researcher would start from is withdrawn, since for a pair of opposite parity the exchange leads and the published letter writes both terms. The plan itself is printed as it was committed.*

## The case

Two atoms in one isotropic Gaussian cloud, the rms of the cloud s the setting that changes from curve to curve (6, 8, 12, 16 um). The line of a probe atom beside one excited partner is recorded against the detuning, 61 points from -15 to 15 MHz. The distance R of two atoms of one cloud has the density R^2 exp(-R^2 / (4 s^2)), and the pair's shift is C6 / R^6 +- C3 g / R^3 in two branches of equal weight, with the constants published for the pair of states 92S1/2 and 91P3/2 of rubidium at theta = 0: C6/h = 6310 GHz um^6 and C3/h = 23.6 GHz um^3 (arXiv:2105.11050, Fig. S6), the angle theta of the pair with the axis isotropic, g = |3 cos^2 theta - 1| / 2, and C6 the same at every angle. The two terms are equal at 6.4 um, where each is 88 MHz: at the distances of these clouds the exchange is the larger. The line's width is 1 MHz, its height 0.45 and its floor 0.03, all assumptions of this example and printed as such. The first model holds the C6 branch alone, with one shared coefficient, one shared width and one shared center, and for each curve a height and a floor, all free. It is the model that a researcher would start from: one coefficient, one line, one laser.

Assumptions of the physics, printed on the page: an isotropic Gaussian cloud, one partner a shot, an exchange whose angular factor is g and a C6 that does not depend on the angle (a simplification of a fine-structure pair), the exchange at its full published strength, no light shift, no motion, no third atom.

## What the first model does to the noiseless curves, computed before this page

At 100 shots a point the misfit left is 15.4 on 244 points less 11 free numbers, and the fitted C6 is 4200 GHz um^6, 0.67 times the published one, a number that the exchange makes and not the C6 of the atoms, with a width of 1.8 MHz for a line of 1. The standard deviation of the chi square is 22, so the chi square of the fit sees 0.7 of it. The control, the same curves with no exchange, leaves 8e-03. The program is `python branches.py sizes`. What the fit returns for C6 and the width depends on the window and the points of the curves: on other windows the fitted C6 is another one, which the program that chose the window did not look at the package's answer to.

Two conditions: `marginal`, the shots a point at which the noiseless misfit is 18, the noncentrality of the conditions of `../checks/confirm.py` (117 shots), and `triple`, three times that, 54 (351 shots). 120 controls and 100 effects each, the control with no exchange.

## What is read

The package reports, its loop with 30 sets, as `confirm.py` reads it. The seven rival checks of the same residuals, the same reading: each at the level at which it alarms on the package's own share of the controls, and the best of the seven, chosen on these draws, is the rival. The 95 percent interval resamples the controls and the effects and chooses the best rival again. Beside it, what the fit itself says: the share of draws whose chi square is accepted at 5 percent, the share whose fitted C6 is more than three of its bars from the published value, the share with both, and the median of the fitted C6 and width. A fit that does not end is a draw on which no method reports.

## Marks

| | mark |
|---|---|
| E1 | the package's false alarm on the controls is between 2 and 12 percent, in both conditions |
| E2 | in `triple` the package reports a missing term in at least 80 percent of the effects, and names the cloud's size as the setting along which it grows in at least half of them |
| E3 | in `triple` the package's share minus the best rival's is not below -10 points |
| E4 | printed, no mark: the share of draws with an accepted chi square and a wrong C6, the median of the fitted C6 and width |

**The page is shown in the package's documents only if E1, E2 and E3 all hold.** If one fails, no page shows the example as a success, and the failure is printed in this repository. Whatever it says about the rival is said with its interval: no sentence says that the package beats the checks unless the lower bound of the difference is above zero. The figures of the page are drawn from the kept draws by a program.
