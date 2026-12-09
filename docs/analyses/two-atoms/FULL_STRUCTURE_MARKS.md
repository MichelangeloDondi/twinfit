# The published pair on its full structure, fitted with one C6: the plan, fixed before any draw

Written at 02:40 of 8 December 2026, before any draw of the count was made or read. It is the plan of `runs/branches_030/MARKS.md` of 1 December, the count of the two-atom page, made again with the curves drawn from the pair's full fine and Zeeman structure, as the author asked on 3 December. Everything that is not said here to change is as there: the fitted model, the statistics, the rival checks, the number of draws and the marks. `branches.py` holds the case, the shots, the draws and what is read, `branches_sizes.json` the shots, `field_scan_tables.jsonl` the pair's structure. Seeds of the count start at 7501. Two pilot draws, of seeds 9960 and 9961, will be run after this page to time a unit, and no mark, size or check is changed for their answers.

## The case, and what changes

Two atoms in one isotropic Gaussian cloud, the rms of the cloud s the setting that changes from curve to curve (6, 8, 12, 16 um), the line of a probe atom beside one excited partner at 61 detunings from -15 to 15 MHz, the distance R of the two with the density R^2 exp(-R^2 / (4 s^2)), the line's width 1 MHz, its height 0.45 and its floor 0.03, as before.

What changes is the pair. In place of two branches C6 / R^6 +- C3 g / R^3 with one C6 at every angle, each curve is the sum over the eigenstates of the pair's Zeeman states of their weight on the excited pair state times the probe's Lorentzian at their energy, over the distances and over 16 nodes of cos theta of an isotropic cloud, at the letter's field of 9 G along the axis. The effects are the letter's pair, 92S1/2 m_j = 1/2 with 91P3/2 m_j = 3/2 of rubidium, among its 16 Zeeman pair states. The controls are a pair with no exchange, 92S1/2 m_j = 1/2 twice, among its 4: runs/branches_030 drew its controls from its effects' model with the exchange set to zero, which a pair on its full structure has no counterpart to. Each pair's states are given by `pairinteraction` 2.7.0 on a pair basis of 12 GHz as an effective Hamiltonian E0 + A / R^3 + C / R^6, solved at 20 and 30 um, `field_scan_tables.jsonl` of the field scan of the two-atom page. Against the effective Hamiltonian computed at 10 and 15 um it differs by at most 6e-06 of its size. The form was not checked below 10 um, where 29, 14, 5, 2 percent of the pairs of the four clouds lie.

At 16 um the two-branch curve and this one differ by 0.009 in excitation at most, against a height of 0.45.

Assumptions of the physics, printed on the page: an isotropic Gaussian cloud, one partner a shot, the field along the axis, the pair's states at second order in a basis of 12 GHz, no light shift, no motion, no third atom.

## What the first model does to the noiseless curves, computed before this page

At 100 shots a point the misfit left on the effects is 5.2 on 244 points less 11 free numbers, and the fitted C6 is 22013 GHz um^6, 3.5 times the published one, with a width of 1.45 MHz for a line of 1. The standard deviation of the chi square is 22. On the controls the misfit left is 0.02, with a C6 of 21949 GHz um^6 and a width of 1.00 MHz: the first model describes the pair with no exchange. The program is `python branches.py sizes`.

Two conditions, as before by their noncentrality: `marginal`, the shots a point at which the noiseless misfit is 18 (344 shots), and `triple`, 54 (1031 shots). 120 controls and 100 effects each. The full structure leaves less of a misfit than the two branches did, so the shots are larger than the 117 and 351 of runs/branches_030.

## What is read, and the marks

As in runs/branches_030: the package's reports, its loop with 30 sets, as `confirm.py` reads them, the seven rival checks of the same residuals at the level at which each alarms on the package's own share of the controls, the best of the seven chosen on these draws, the 95 percent interval resampling the controls and the effects, and what the fit itself says.

| | mark |
|---|---|
| E1 | the package's false alarm on the controls is between 2 and 12 percent, in both conditions |
| E2 | in `triple` the package reports a missing term in at least 80 percent of the effects, and names the cloud's size as the setting along which it grows in at least half of them |
| E3 | in `triple` the package's share minus the best rival's is not below -10 points |
| E4 | printed, no mark: the share of draws with an accepted chi square and a C6 more than three bars from the published one, the median of the fitted C6 and width |

**The page shows the count as a success only if E1, E2 and E3 all hold.** If one fails, the failure is printed on the page. Whatever it says about the rival is said with its interval: no sentence says that the package beats the checks unless the lower bound of the difference is above zero. The figures of the page are drawn from the kept draws by a program.

## Note of 8 December 2026

After the first realizations, the name of the author's own record of this plan was taken out of its first paragraph for the public repository. Nothing of the plan changed.

*Edited on 9 December 2026 in the words of its provenance alone, which named the author's working notes. The marks, the sizes and the dated notes are as committed before the first realization, in this repository's history.*
