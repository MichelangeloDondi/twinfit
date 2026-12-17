# The CO2 spectra in two series: the second and third analyses

The spectra are public, Zenodo record 7687926. The programs that built the twinfit projects from them, ran the fits and wrote this page from their output files are in my private repository. They read paths of my machine and are not yet released here, so the tables cannot yet be regenerated from this repository alone ([`ROADMAP.md`](../../ROADMAP.md)). The twin of a fit is the fitted model with its noise model, used as a simulator, which is a parametric bootstrap.

## Prior analysis of the CO₂ spectra

The Zenodo record's 272 spectra fall into two series. The 70 files whose names carry no date, P16 at 296 K, P16 at 330 K, P28 at 296 K, R24 at 296 K, R30 at 296 K, R30 at 330 K, were recorded at a step of 0.0025, 0.0048, 0.0049, 0.005, 0.0051, 0.0052, 0.0053, 0.0054, 0.0055, 0.0056, 0.0057, 0.0058 cm-1 and carry another frequency in their names than the dated files. They had the worst fits of the first analysis. I read this from the Zenodo record, and the package was not asked. The two analyses below ask it, each against a pass criterion committed before its fits. The step does not part the series cleanly: below 500 Torr, 2 undated files carry the dated series' step and 3 dated files the undated one's, against what the second pass criterion assumed.

**Pre-registration.** The second pass criterion was committed at 00:08 on 27 November 2026, the reading of the grouping at 01:28 and the third pass criterion at 01:29, before any project of the second pass criterion had ended, the first at 03:53. These are times of a private repository, which no third party attests. The two files are public and unchanged since 29 November 2026. I chose which fields to declare as groupings, the date in a file's name and its frequency, the two in which I had found the series to differ.

## Scan step as an experimental control

Its pass criterion, committed before its fits, `KEY_SECOND.md` beside this page: on each line, the report's first finding along an experimental condition names the step. Met on 0 of 4 lines read so far.

| line | the pass criterion | the first finding along an experimental condition | findings above the critical value along an experimental condition |
|---|---|---|---|
| P(16) | not met | the wings along pressure | 11, the wings along pressure, the wings along step, the wings along temperature, the core along pressure ... |
| P(28) | not met | the wings along pressure | 10, the wings along pressure, the wings along step, the asymmetry along pressure, the asymmetry along step ... |
| R(24) | not met | the asymmetry along pressure | 11, the asymmetry along pressure, the asymmetry along step, the wings along temperature, the wings along step ... |
| R(30) | not met | the flanks along pressure | 11, the flanks along pressure, the wings along temperature, the flanks along step, the asymmetry along pressure ... |

## Analysis with all recorded covariates

Its pass criterion, committed before its fits, `KEY_THIRD.md` beside this page: on each line, the report's first finding along an experimental condition names a field of the files' provenance, the step, whether the file is dated, or its frequency, read through the opt-in grouping, and not the pressure or the temperature. Its loops ran on the development copy's package at `89011e1`, which read the grouping in the package's own files. Each is run again on the package of 0.2.0, where the grouping is its own module, and the two reports are set side by side below once they end. Met on 1 of 4 lines read so far.

| line | the pass criterion | the first finding along an experimental condition | findings above the critical value along an experimental condition | on the package of 0.2.0 |
|---|---|---|---|---|
| P(16) | met | the wings along dated | 19, the wings along dated, the wings along offset, the wings along pressure, the wings along step ... | met: the wings along dated |
| P(28) | not met | the wings along pressure | 14, the wings along pressure, the wings along step, the asymmetry along pressure, the asymmetry along step ... | not met: the wings along pressure |
| R(24) | not met | the asymmetry along pressure | 19, the asymmetry along pressure, the asymmetry along step, the wings along offset, the wings along dated ... | not met: the asymmetry along pressure |
| R(30) | not met | the flanks along pressure | 19, the flanks along pressure, the wings along temperature, the wings along offset, the flanks along step ... | not met: the flanks along pressure |

On the package of 0.2.0 the report is the same on 4 of 4 lines, its first finding and every finding above its critical value, with its location and the statistic that found it. On P(16), where the pass criterion is met, the first three findings along an experimental condition are "the wings along dated", "the wings along offset", "the wings along pressure", among 19 that exceed the critical value, and the report reads no margin between them.

## γ0 at 296 K on the dated series alone, read with no pass criterion

The authors' profile fitted to the dated spectra, every temperature at once, γ0 at 296 K less the bias that its twin measures, against Table 2 of the authors, in cm-1 atm-1.

| line | γ0 less the twin's bias | Table 2 | percent | combined standard deviations | chi square a degree of freedom | quotable by the report |
|---|---|---|---|---|---|---|
| P(16) | 0.07532 ± 0.00002 | 0.07531 | +0.02 | 0.5 | 2.5 | no |
| P(28) | 0.06980 ± 0.00001 | 0.06986 | -0.08 | 1.1 | 3.3 | no |
| R(24) | 0.07057 ± 0.00001 | 0.07049 | +0.12 | 3.8 | 5.9 | no |
| R(30) | 0.06841 ± 0.00004, no bias measured by its twin | 0.06890 | -0.71 | 10.8 | 10.8 | no |

These numbers test no pass criterion: the authors' route on the same dated series, previewed before the second pass criterion and named in it, had already given P(16) -0.01, P(28) -0.07, R(24) +0.13, R(30) -0.70 percent from Table 2. The standard deviations are the fits' own, scaled by the root of a chi square a degree of freedom of 2.5 to 10.8.
