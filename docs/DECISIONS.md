# Design decisions

The decisions that shape what twinfit reports, where each is implemented, and what changing it costs. The terms are those of section 1 of [`TUTORIAL.md`](../twinfit/TUTORIAL.md). A realization is one synthetic data set of the toy model of `toy/`, a model of a rubidium line with five terms (natural width, collisions, permeated gas, laser noise, transit). A Monte Carlo study runs the package on many realizations, and a validation criterion is a rate that `tools/met.py` compares with a threshold of `toy/thresholds.toml`.

| decision | where | cost of changing it |
|---|---|---|
| A general tool. No term of a field is named, and my recorded traces are not needed to use it. Programs that read those traces are not distributed. | the package | none for studies on synthetic data |
| A blind report. The report names no term. A list of generic terms is read only with the option `--dictionary`. | `twinfit/loop.py` | a table made in another mode meets no validation criterion |
| Joint fits only, the global parameters being the quantities sought, and the researcher writes each term as `terms/NN.py`, with a reason of six words or more. | `twinfit/fit.py`, `twinfit/loop.py` | a curve-by-curve mode is new code |
| A theory value is fixed with its uncertainty and freed only as a test. Fixing the transit width at theory moved the fitted laser noise of the recorded traces from 0.455 ± 0.039 to 0.369 ± 0.028 MHz. | `theory_moves` in `twinfit/best.py` | criterion C7 scores the fit that frees it |
| First-order uncertainties are used only where they agree with a refit within half a standard error on 95 percent of the bootstrap realizations, and no uncertainty is printed for a parameter correlated beyond 0.999 with another. | `twinfit/unsuspected.py`, `TOLD_APART` in `twinfit/best.py` | a lower limit drops strongly correlated parameters, a higher one prints uncertainties the data do not fix |
| Two locations tie when their statistics differ by less than 1.96 standard deviations of their difference. | `TIE` in `twinfit/where.py` | criterion C1 scores the first location or a tie: on 400 realizations of an earlier table, the first location alone was right on 0.432 ± 0.025 and the first or a tie on 0.780 ± 0.021 |
| A term is retained when its fit converges inside its bounds, the Bayesian information criterion falls by more than 2 or the term's file says `keep = True`, and the twin, a parametric bootstrap from the fitted model, admits the larger model: fits of data sets simulated from it, started at its fitted values, return its shared parameters inside stated bands. | `twinfit/loop.py` | every Monte Carlo study must be run again |
| numpy 2.5 is the oldest supported version, for a speed gain measured on one machine. | `pyproject.toml` | the code itself uses nothing newer than numpy 1.17 |
| Every change is a new version, identified by a digest of the package, and an uploaded version is never replaced. | `twinfit/version.py` | none |

## Thresholds set after results were seen

The thresholds of `toy/thresholds.toml` were drafted before the first study and revised once. The following were set or changed after tables had been read, and are therefore not independent tests:

- the thresholds of C6, C7 and C10, and the band of C7
- the minimum number of realizations of C2, from 30 to 36
- the bound of C5c, 0.12, set while an earlier estimate of 0.188 ± 0.025 stood

Criteria C3 and C8 were withdrawn with the dictionary, C9 has no threshold, and C12 is proposed in [`ROADMAP.md`](ROADMAP.md).

## Open question

C1 on collisions. The collisional term is located first or tied on 0.448 ± 0.025 of 400 realizations, against a threshold of 0.60, while the pooled validation criterion is met. In an earlier study of 100 realizations, with the term at two and three times its value in the toy model, the rate rose to 0.61 and 0.91, but the transit and the laser noise were then located wrongly. A statistic for a broadening of the whole line, estimated by `toy/broad.py`, detects the collisions on 100 of 100 realizations without locating them, but its false-positive rate, 0.300 ± 0.032 on 200 true models, is above the bound of C5c ([`ROADMAP.md`](ROADMAP.md)).

## Comments in the code

Comments in the code and in `twinfit/version.py` cite my private notes by number. None of them is needed to run or to understand the package.
