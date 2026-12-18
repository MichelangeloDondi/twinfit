# Validation on synthetic data

The Monte Carlo studies use simulated spectra from a five-term model of a rubidium transition. The resulting detection and false-positive rates apply to these simulations.

Each trial fits either the full model or a model with one term omitted. The twin of a fit is the fitted model with its noise model, used as a simulator, which is a parametric bootstrap. For a success fraction p in n independent trials, the estimated standard error is √[p(1 − p)/n]. The thresholds were drafted before the studies, and those set or changed after results were seen are listed in [`DECISIONS.md`](DECISIONS.md). The location criterion C1 is scored against the location that the package reads on noiseless curves of the same term, not against an independent truth, and a tie of two locations is credited: one location of four agrees by chance on a quarter of the realizations, and on a half where two tie. The control parameter along which the omitted term changes is ranked first on 0.551 ± 0.018 of 800 realizations, against a threshold of at least 0.60, not met.

The studies were run on the code of 0.1.3. 0.2.8 changed the fit, which they use, as the changelog describes, and the studies were not run again on it. The tables are read for the release 0.2.10. The number of release that a table carries is the release that reads it, and the code that it ran on is named by its digest. `toy/benchmark.json` was made at 0.1.1 and is not read, and the `before` entries of `toy/pointing.json` keep a study made at 0.0.8, for comparison. The tables hold the digests that the code of 0.2.7 computes: `toy/carried.json` names the files that 0.2.8 changed, with the lines they were, and what was made again on its code of 16 December 2026, before the last changes of its fit: 33 rows of the study of the worked examples (3 of the 40 realizations of each of its 11 examples), every row equal to the stored one, and the 100 realizations of 8 of the 10 models of `toy/draws.json`, 800 fits, of which 701 are equal to the stored ones. The other 99 are fits of one model, the one with four widths free, in which the laser-noise width stands at its lower bound during the search: the derivative step of 0.2.8 stays inside that bound, their values move by 2.8e-5 of themselves at most and their standard deviations by 2.2e-8, and no fit, share or verdict of that model changes. No row of the pointing, power, chosen, scoreboard or scale studies was made again. This page is written by `python docs/validation.py` from the tables, and `python docs/validation.py --check` verifies that it still is. [`toy/README.md`](../toy/README.md) says how each study is run and how one realization is made again.

## Summary

19 of the 22 readings of the criteria are met. Not met:

- C1, the location, collisions: 0.448 ± 0.025 of 400 realizations, against at least 0.60
- C4, the control parameter, pooled over the terms that change along one: 0.551 ± 0.018 of 800 realizations, against at least 0.60
- C2, the kind of effect on the benchmark: 0.480 ± 0.079 of 40 realizations, against at least 0.50

## Validation criteria

| criterion | reading | rate | realizations | threshold | |
|---|---|---|---|---|---|
| C1 | the location, pooled over the hidden terms | 0.760 ± 0.011 | 1600 | at least 0.60 | met |
| C1 | the location, collisions | 0.448 ± 0.025 | 400 | at least 0.60 | **not met** |
| C1 | the location, gas width | 0.660 ± 0.024 | 400 | at least 0.60 | met |
| C1 | the location, laser noise | 0.9925 ± 0.0043 | 400 | at least 0.60 | met |
| C1 | the location, transit | 0.940 ± 0.012 | 400 | at least 0.60 | met |
| C4 | the control parameter, pooled over the terms that change along one | 0.551 ± 0.018 | 800 | at least 0.60 | **not met** |
| C5 | a false positive on a correct model, pooled | 0.0815 ± 0.0061 | 2000 | at most 0.12 | met |
| C5c | a false positive on a correct model against its own twin at the default number of simulated data sets, pooled | 0.080 ± 0.017 | 250 | at most 0.12 | met |
| C2 | the kind of effect on the benchmark | 0.480 ± 0.079 | 40 | at least 0.50 | **not met** |
| C2b | the kind of effect on the held-out questions | 0.571 ± 0.045 | 120 | at least 0.28 | met |
| C5b | something missing on a correct model, pooled | 0.060 ± 0.017 | 200 | at most 0.08 | met |
| C6 | the refinement procedure reaches the fifth model | 0.9725 ± 0.0082 | 400 | at least 0.80 | met |
| C6 | the refinement procedure rejects the term that the toy model lacks | 1.000, at least 0.993 at 95 percent | 400 | at least 0.85 | met |
| C7 | the truth within one standard error, collisions, the noise estimated from neighboring samples | 0.720 ± 0.022 | 400 | 0.62 to 0.75 | met |
| C7 | the truth within one standard error, gas width, the noise estimated from neighboring samples | 0.701 ± 0.023 | 395 | 0.62 to 0.75 | met |
| C7 | the truth within one standard error, laser noise, the noise estimated from neighboring samples | 0.689 ± 0.023 | 392 | 0.62 to 0.75 | met |
| C7 | the truth within one standard error, transit, the noise estimated from neighboring samples | 0.703 ± 0.023 | 400 | 0.62 to 0.75 | met |
| C7 | the truth within one standard error, collisions, the toy model's noise model | 0.744 ± 0.022 | 399 | 0.62 to 0.75 | met |
| C7 | the truth within one standard error, gas width, the toy model's noise model | 0.722 ± 0.023 | 396 | 0.62 to 0.75 | met |
| C7 | the truth within one standard error, laser noise, the toy model's noise model | 0.708 ± 0.023 | 390 | 0.62 to 0.75 | met |
| C7 | the truth within one standard error, transit, the toy model's noise model | 0.707 ± 0.023 | 399 | 0.62 to 0.75 | met |
| C10 | toy/benchmark.json was made at 0.1.1, not at 0.2.10 | | | not read |
| C11 | pooled | 0.730 ± 0.021 | 440 | at least 0.50 | met |

## Estimators and benchmark datasets

| criterion | what it measures | the study |
|---|---|---|
| C1 | the location of each of the four terms beyond the natural width, hidden at its amplitude in the toy model, put first or tied for first by the report | `toy/pointing.py`, its table `toy/pointing.json` |
| C4 | the control parameter along which the hidden term changes, named first where it changes along one | `toy/pointing.py`, its table `toy/pointing.json` |
| C5 | a correct model read against the twin of its case: at least one statistic above its critical value, a false positive | `toy/pointing.py`, its table `toy/pointing.json` |
| C5c | a correct model read against the twin of its own fit at the refinement procedure's default of 30 simulated data sets, as a researcher runs it: at least one statistic above its critical value, the false-positive rate the default gives | `toy/pointing.py`, its table `toy/pointing.json` |
| C2 | what the blind report puts first on the benchmark of injected shapes at the noise of the toy model, the location, the shape, the noise and the control parameter pooled over its questions, against keys that name no term | `toy/scoreboard.py`, its table `toy/scoreboard.json` |
| C2b | the same on the held-out questions, at most 0.20 below the benchmark | `toy/scoreboard.py`, its table `toy/scoreboard.json` |
| C5b | a correct model: the package says that something is missing, a false positive of toy/power.py | `toy/power.py`, its table `toy/power.json` |
| C6 | the refinement procedure with the researcher's choices reaches the fifth model, and rejects the term that the toy model lacks | `toy/chosen.py`, its table `toy/chosen.json` |
| C7 | the truth within one standard error of each parameter of the final model, separately on each arm of the study of the refinement procedure, the noise read from neighboring samples and the toy model's noise model: the collisions and the transit, fixed at their theoretical values, by the fit that frees them as a test | `toy/chosen.py`, its table `toy/chosen.json` |
| C10 | the package sees a hidden term more often than the best standard test by two standard errors of their difference, each standard test set at a false-positive rate of 5 percent on the correct model of its case and the package at its own, pooled over the terms at their amplitude in the toy model, on the realizations of toy/power.py | `toy/benchmark.py`, its table `toy/benchmark.json` |
| C11 | another field: location, shape of the residuals and control parameter pooled over the worked examples, against keys that name no term | `toy/gallery_count.py`, its table `toy/gallery.json` |

## Supplementary performance estimates

`tools/met.py` does not print these. Each is read here from its source.

| reading | rate | realizations | source |
|---|---|---|---|
| the location of a hidden term at half its amplitude in the toy model, pooled over the four | 0.0838 ± 0.0069 | 1600 | `toy/pointing.json` |
| a false positive on a correct model against its own twin at 100 simulated data sets | not counted at this version | 0 | `runs/pointing_own100_*` |
| the location on the eleven worked examples of other fields | 0.662 ± 0.037 | 160 | `toy/gallery.json` |

Not measured at all: use by a researcher outside the project, the agent-driven workflow, and terms beyond the fifth ([`CONTINUING.md`](../twinfit/CONTINUING.md)).

## The optional grouping covariate

A covariate marked `group = true` in the description is read even where it takes two values, by the optional module `twinfit/groups.py`, added in 0.2.0. It changes no file that the studies above use, except that of the worked examples, which was run again on the code of 0.2.0 with identical results on its 440 realizations. Its own study, `toy/grouping.py`, simulates twelve Lorentzian curves in two marked series, the second with a bump at the line center. The report ranks the series first, above the bootstrap critical value, on 30 of 30 realizations with a bump 6.7 times the noise at its peak, against a threshold of 24. With no bump, a statistic along the series exceeds the critical value on 0 of 30 realizations, against a threshold of at most 5. With smaller bumps it ranks the series first on 30 of 30 at 3 times the noise, 24 of 30 at 2 times and 9 of 30 at the noise level, with no threshold. The thresholds were fixed before the realizations, and the bootstrap injects one shape only, a bump at the line center. On public data, the CO2 spectra of [`analyses/co2-series`](analyses/co2-series/README.md), I identified the series before the validation criteria were fixed, so that test is not blind: a covariate that separates them was ranked first on 0 of 4 lines with the step alone marked, and on 1 of 4 with every field marked.

## Reproduction of validation tables

```bash
python tools/met.py M456,M505,M457,M458,M441,M444,M459 --counted
```

```bash
python toy/pointing.py --check
```

```bash
python toy/again.py "2 hidden under 1" 7
```

The first prints every validation criterion of this page from the seven tables of the studies, named by their identifiers, and not the three rates of the third table, which no validation criterion reads. The second compares the digest of the code of the study of the location and the control parameter with that of its table and sums again the rows that the table holds. The third makes one realization of that study again from its seed and sets it beside its stored row.
