# Validation on synthetic data

The rates at which the report of twinfit does what it is meant to do, measured in Monte Carlo studies on synthetic data drawn from the toy model of `toy/`, a five-term model of a rubidium line with known truth. No rate on this page is measured on recorded data.

Each study draws realizations, omits one term of the model or none, runs the package on each realization and compares its report with the truth. A rate is the fraction of realizations on which the report does what the criterion asks, with its standard error, the square root of p(1 - p)/n. The thresholds were drafted before the studies, and those set or changed after results were seen are listed in [`DECISIONS.md`](DECISIONS.md). The location criterion C1 is scored against the location that the package reads on noiseless traces of the same term, not against an independent truth, and a tie of two locations is credited: one location of four agrees by chance on a quarter of the realizations, and on a half where two tie. The control parameter along which the omitted term changes is ranked first on 0.551 ± 0.018 of 800 realizations, against a threshold of at least 0.60, not met.

The studies were run on the code of 0.1.3, which no later version changes in the parts they use, and the tables are read for the release 0.2.5. This page is written by `python docs/validation.py` from the tables, and `python docs/validation.py --check` verifies that it still is. [`toy/README.md`](../toy/README.md) says how each study is run and how one realization is made again.

## Summary

19 of the 22 readings of the criteria are met. Not met:

- C1, the place, collisions: 0.448 ± 0.025 of 400 realizations, against at least 0.60
- C4, the setting, pooled over the terms that change along one: 0.551 ± 0.018 of 800 realizations, against at least 0.60
- C2, the kind on the bench: 0.480 ± 0.079 of 40 realizations, against at least 0.50

## Every criterion

| criterion | reading | rate | realizations | threshold | |
|---|---|---|---|---|---|
| C1 | the place, pooled over the hidden terms | 0.760 ± 0.011 | 1600 | at least 0.60 | met |
| C1 | the place, collisions | 0.448 ± 0.025 | 400 | at least 0.60 | **not met** |
| C1 | the place, gas_width | 0.660 ± 0.024 | 400 | at least 0.60 | met |
| C1 | the place, laser_noise | 0.9925 ± 0.0043 | 400 | at least 0.60 | met |
| C1 | the place, transit | 0.940 ± 0.012 | 400 | at least 0.60 | met |
| C4 | the setting, pooled over the terms that change along one | 0.551 ± 0.018 | 800 | at least 0.60 | **not met** |
| C5 | a false alarm on a right model, pooled | 0.0815 ± 0.0061 | 2000 | at most 0.12 | met |
| C5c | a false alarm on a right model against its own twin at the default sets, pooled | 0.080 ± 0.017 | 250 | at most 0.12 | met |
| C2 | the kind on the bench | 0.480 ± 0.079 | 40 | at least 0.50 | **not met** |
| C2b | the kind on the held-out questions | 0.571 ± 0.045 | 120 | at least 0.28 | met |
| C5b | something missing on a right model, pooled | 0.060 ± 0.017 | 200 | at most 0.08 | met |
| C6 | reached_the_fifth | 0.9725 ± 0.0082 | 400 | at least 0.80 | met |
| C6 | refused_the_absent | 1.000, at least 0.993 at 95 percent | 400 | at least 0.85 | met |
| C7 | one bar holds the truth, collisions, the noise from neighboring samples | 0.720 ± 0.022 | 400 | 0.62 to 0.75 | met |
| C7 | one bar holds the truth, gas_width, the noise from neighboring samples | 0.701 ± 0.023 | 395 | 0.62 to 0.75 | met |
| C7 | one bar holds the truth, laser_noise, the noise from neighboring samples | 0.689 ± 0.023 | 392 | 0.62 to 0.75 | met |
| C7 | one bar holds the truth, transit, the noise from neighboring samples | 0.703 ± 0.023 | 400 | 0.62 to 0.75 | met |
| C7 | one bar holds the truth, collisions, the toy's law of the noise | 0.744 ± 0.022 | 399 | 0.62 to 0.75 | met |
| C7 | one bar holds the truth, gas_width, the toy's law of the noise | 0.722 ± 0.023 | 396 | 0.62 to 0.75 | met |
| C7 | one bar holds the truth, laser_noise, the toy's law of the noise | 0.708 ± 0.023 | 390 | 0.62 to 0.75 | met |
| C7 | one bar holds the truth, transit, the toy's law of the noise | 0.707 ± 0.023 | 399 | 0.62 to 0.75 | met |
| C10 | toy/benchmark.json was made at 0.1.1, not at 0.2.5 | | | not read |
| C11 | pooled | 0.730 ± 0.021 | 440 | at least 0.50 | met |

## What each criterion measures, and where it is estimated

| criterion | what it measures | the study |
|---|---|---|
| C1 | the place of each term of tiers 2 to 5, hidden at the size of the twin, put first or tied for first by the report | `toy/pointing.py`, its table `toy/pointing.json` |
| C4 | the setting along which the hidden term changes, named first where it changes along one | `toy/pointing.py`, its table `toy/pointing.json` |
| C5 | a right model read against the twin of its case: some answer beyond the twin, a false alarm | `toy/pointing.py`, its table `toy/pointing.json` |
| C5c | a right model read against the twin of its own fit at the loop's default of 30 sets, as a researcher runs it: some answer beyond the twin, the false alarm the default gives | `toy/pointing.py`, its table `toy/pointing.json` |
| C2 | what the blind report puts first on the bench of planted shapes at the toy's noise, the place, the shape, the noise and the setting pooled over its questions, against keys that name no term | `toy/scoreboard.py`, its table `toy/scoreboard.json` |
| C2b | the same on the held-out questions, at most 0.20 under the bench | `toy/scoreboard.py`, its table `toy/scoreboard.json` |
| C5b | a right model: the package says that something is missing, a false alarm of toy/power.py | `toy/power.py`, its table `toy/power.json` |
| C6 | the loop with the researcher's choices reaches the fifth model, and refuses the term that the toy lacks | `toy/chosen.py`, its table `toy/chosen.json` |
| C7 | one bar of each parameter of the final model holds its truth, on each arm of the loop count apart, the noise read from neighboring samples and the toy's law of the noise: the collisions and the transit, held at theory, by the fit that frees them as a test | `toy/chosen.py`, its table `toy/chosen.json` |
| C10 | the package sees a hidden term more often than the best usual check of an analyst by two standard errors of their difference, each usual check set at a false alarm of 5 percent on the right model of its case and the package at its own, pooled over the terms at the size of the twin, on the draws of toy/power.py | `toy/benchmark.py`, its table `toy/benchmark.json` |
| C11 | another field: place, shape of the residuals and setting pooled over the projects of the gallery, against keys that name no term | `toy/gallery_count.py`, its table `toy/gallery.json` |

## Rates quoted in the manual that no criterion reads

`tools/met.py` does not print these. Each is read here from its source.

| reading | rate | realizations | source |
|---|---|---|---|
| the place of a hidden term at half the size of the twin, pooled over the four | 0.0838 ± 0.0069 | 1600 | `toy/pointing.json` |
| a false alarm on a right model against its own twin at 100 sets | not counted at this version | 0 | `runs/pointing_own100_*` |
| the place on the gallery of eleven projects of other fields | 0.662 ± 0.037 | 160 | `toy/gallery.json` |

Not measured at all: use by a researcher outside the project, the agent-driven workflow, and terms beyond the fifth ([`CONTINUING.md`](../twinfit/CONTINUING.md)).

## The optional grouping covariate

A covariate marked `group = true` in the description is read even where it takes two values, by the optional module `twinfit/groups.py`, added in 0.2.0. It changes no file that the studies above use, except the gallery's, which was run again on the code of 0.2.0 with identical results on its 440 realizations. Its own study, `toy/grouping.py`, draws twelve Lorentzian curves in two marked series, the second with a bump at the line center. The report ranks the series first, beyond the bootstrap critical value, on 30 of 30 realizations with a bump 6.7 times the noise at its peak, against a threshold of 24. With no bump, a statistic along the series exceeds the critical value on 0 of 30 realizations, against a threshold of at most 5. With smaller bumps it ranks the series first on 30 of 30 at 3 times the noise, 24 of 30 at 2 times and 9 of 30 at the noise level, with no threshold. The thresholds were fixed before the realizations, and the bootstrap plants one shape only, a bump at the line center. On public data, the CO2 spectra of [`analyses/co2-series`](analyses/co2-series/README.md), the series were identified by the author before the criteria were fixed, so that test is not blind: a covariate that separates them was ranked first on 0 of 4 lines with the step alone marked, and on 1 of 4 with every field marked.

## Read it again

```bash
python tools/met.py M456,M505,M457,M458,M441,M444,M459 --counted
```

```bash
python toy/pointing.py --check
```

```bash
python toy/again.py "2 hidden under 1" 7
```

The first prints every criterion of this page, and not the three shares of the third table, which no criterion reads. The second compares the digest of the code of the count of the place and the setting with that of its table and sums again the rows that the table holds. The third makes one draw of that count again from its seed and sets it beside its kept row.
