# What the package was measured to do

The report says where on the curves the model misses, what shape the misfit has, and which experimental setting it follows, at rates measured on synthetic curves and some of them under their marks, each below: the setting is named first on 0.551 ± 0.018 of 800 draws, against a mark of at least 0.60, which is not met.

C1, the place of a hidden term, scores the report's first place against the place that the package reads on noiseless traces of the same term, a tie of two places credited, so that one place of four agrees by chance on a quarter of the draws and on a half where two tie.

Every share of the first table below is read by `tools/met.py` from the tables of the counts in `toy/`, against the thresholds of `toy/thresholds.toml`, for the release 0.2.2. This page is written by `python docs/validation.py` from those tables, and `python docs/validation.py --check` says whether it still is the page they give. No number here is typed.

A count draws synthetic traces from the toy model of `toy/` with a known truth, hides a term or none, runs the package on each draw and reads what its report says. A share is the fraction of draws on which the report did what the criterion asks, with its standard error, the square root of p(1 - p)/n over its n draws. A threshold was drafted before the counts, and the header of `toy/thresholds.toml` and `docs/DECISIONS.md` say which were set again after tables were read. `toy/README.md` says how each count is made and how to make one draw of it again.

## Met at this release

19 of the 22 readings of the criteria are met.

- C1: 4 of 5 readings met
- C4: 0 of 1 reading met
- C5: 1 of 1 reading met
- C5c: 1 of 1 reading met
- C2: 0 of 1 reading met
- C2b: 1 of 1 reading met
- C5b: 1 of 1 reading met
- C6: 2 of 2 readings met
- C7: 8 of 8 readings met
- C11: 1 of 1 reading met

## Not met at this release

- C1, the place, collisions: 0.448 ± 0.025 of 400 draws, against at least 0.60
- C4, the setting, pooled over the terms that change along one: 0.551 ± 0.018 of 800 draws, against at least 0.60
- C2, the kind on the bench: 0.480 ± 0.079 of 40 draws, against at least 0.50

## Every criterion

| criterion | reading | share | draws | threshold | |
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
| C10 | toy/benchmark.json was made at 0.1.1, not at 0.2.2 | | | not read |
| C11 | pooled | 0.730 ± 0.021 | 440 | at least 0.50 | met |

## What each criterion measures, and where it is counted

| criterion | what it measures | the count |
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

## Shares that the README quotes beside the criteria

No criterion of `toy/thresholds.toml` reads these, so `tools/met.py` does not print them. Each is read here from its source.

| reading | share | draws | source |
|---|---|---|---|
| the place of a hidden term at half the size of the twin, pooled over the four | 0.0838 ± 0.0069 | 1600 | `toy/pointing.json` |
| a false alarm on a right model against its own twin at 100 sets | not counted at this version | 0 | `runs/pointing_own100_*` |
| the place on the gallery of eleven projects of other fields | 0.662 ± 0.037 | 160 | `toy/gallery.json` |

What was not measured at all, an outside user, the agentic version and terms after the fifth, is said in `twinfit/CONTINUING.md`.

## The opt-in grouping reading of 0.2.0

A covariate that the description marks `group = true` is read even where it takes two values, by the module `twinfit/groups.py`. It changes no file that four of the counts above ran, so their digests and their check stand. The gallery's count, which reads every file of the package, was made again on the code of 0.2.0, each of its 440 draws equal to 0.1.3's. Its own count, `toy/grouping.py`, draws twelve Lorentzian curves in two series, the second carrying a bump at the line center, the series marked. The report names the series first, beyond its twin, on 30 of 30 draws with a bump 6.7 times the noise at its peak, against a pass mark of 24. With no bump, an answer along the series stands beyond its twin on 0 of 30 draws, against a pass mark of at most 5. With smaller bumps, it names the series on 30 of 30 at 3 times the noise, 24 of 30 at 2 times and 9 of 30 at the noise itself, read with no mark. Each pass mark was committed before its draws, and the 150 rows were drawn on the code that the count runs in 0.2.0. The twins plant one shape, a bump at the line center on Lorentzian curves. On public data, the CO2 spectra of Zenodo record 7687926, a person found that the files fall in two series. Against marks committed before the fits, a field that parts the series came first on 0 of 4 lines with the step alone marked. With every field of the record marked, it came first on 1 of 4, as [its page](analyses/co2-series/README.md) reads.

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
