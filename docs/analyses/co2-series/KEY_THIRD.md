# The third pass mark of the CO2 analysis of v0.2.0, the opt-in grouping reading

Written by `runs/pages/co2_key_v3_020.py` of the analysis repository at 01:29 of 2026-11-27, and committed to git before any fit that it marks. Nothing on this page is changed after the fits. The first and second pass marks, `co2-020/KEY.md` and `co2-020-v2/KEY.md`, stand as they were.

## What stands before this mark

A person found from the record that its spectra fall into two series, `co2-020-v2/KEY.md`. The second pass mark gave the package the step alone. This one gives it every field that the record carries for each spectrum, so that the package, and not a person, chooses among them.

## The reading and the projects

The package of the development copy `m530` at its commit `89011e1`, frozen for these fits as `co2-030-pkg`, its default report that of 0.2.0: a covariate that the description marks `group = true` is read even where it takes two values. For each of the four lines, one project, **meta**, every spectrum of the record, 272 in all, with model A of the first pass mark, the authors' profile, one fit of every temperature at once, and these settings, each read from the record:

| setting | from | read as |
|---|---|---|
| pressure | the mean of the file's pressure column, Torr | a covariate |
| temperature | the mean of the file's temperature column, K | a covariate |
| step | the median spacing of the file's wavenumbers, cm-1 | a covariate |
| dated | 1 where the file's name carries a date, 0 where it does not | a grouping, `group = true` |
| offset | the frequency in MHz that the file's name carries: P16 [-95.7, -95.6], P28 [-95.6], R24 [-94.15, -94.0], R30 [-94.15, -94.0] | a grouping, `group = true`, where it takes two values, and fixed where it takes one |

The date itself is no setting, since the undated files have none. The noise of each sample is read once by the package from what one fit leaves, as before. Each loop runs with no term file: the fit, its twin of 30 sets, and its report.

## The mark

1. **meta, the report**: on each line, the report's first answer to the question along which setting the misfit changes names a field of the record's provenance, the step, dated or offset, and not the temperature or the pressure. Read line by line, met or not met. For P(28) and R(24) the undated series is their 296 K spectra alone, so the provenance and the temperature part only through the shape of the change along each. For P(16) and R(30) it holds their 330 K spectra too.

## Read with no mark

2. **meta**: the rank of each setting among the answers along which the misfit changes, and whether each stands beyond its twin.
