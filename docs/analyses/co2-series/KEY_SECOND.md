# The second pass mark of the CO2 analysis of v0.2.0

Written by `runs/pages/co2_key_v2_020.py` of the analysis repository at 00:08 of 2026-11-27, and committed to git before any fit that it marks. Nothing on this page is changed after the fits. The first pass mark, `co2-020/KEY.md`, stands as it was, and its results stand beside these.

## What a person found before this mark

The record's 272 spectra fall into two series. The files whose names carry no date, P16 at 296 K, P16 at 330 K, P28 at 296 K, R24 at 296 K, R30 at 296 K, R30 at 330 K, 70 spectra, are recorded at a step of about 5e-3 cm-1 at every pressure and at another frequency in MHz in their names than the dated files, which follow the authors' section 2.2. The undated series holds the worst fits of the first analysis. A person read this from the record, `runs/pages/co2_series_probe_020.py`, and the package was not asked. The authors' route of one fit per temperature, its power laws fitted again to the dated temperatures alone, `runs/pages/co2_dated_preview_020.py`, was seen before this mark and carries none: γ0 P(16) -0.01, P(28) -0.07, R(24) +0.13, R(30) -0.70 per cent from Table 2.

The first analysis read 262 spectra where the record holds 272: the ten of R(30) at 296 K, whose file names part their words with underscores, were not read. This analysis reads all 272.

## The projects

For each of the four lines, with model A of the first pass mark, the authors' speed-dependent Nelkin-Ghatak profile with first-order line mixing, its widths and its mixing powers of the temperature, one fit of every temperature at once, its neighbours from HITRAN2024 as before:

- **all**: every spectrum of the record, the description given one setting beside the pressure and the temperature, the **step**, the median spacing of each spectrum's wavenumbers in cm-1, added after a person found the series. The series, 1 for an undated file and 0 for a dated one, is written in the description too, but the package reads as a setting only a key that takes more than two values (`twinfit.candidates.covariates_of`), so the step stands for the series. Below 500 Torr it parts them, 2.5e-3 against 5e-3, and above 500 Torr both series share 5e-3.
- **dated**: the dated spectra alone, the pressure and the temperature its settings.

The noise of each sample is read once by the package from what one fit of the project leaves, as before. The package is the one frozen for the first analysis, `co2-020-pkg`. Each loop runs with no term file: the fit, its twin of 30 sets, and its report.

## The mark

1. **all, the report**: on each line, the report's first answer to the question along which setting the misfit changes names the step. Read line by line, met or not met. For P(28) and R(24) the undated series is their 296 K spectra alone, so the series and the temperature part only through the shape of the change along each. For P(16) and R(30) it holds their 330 K spectra too, which part the series from the temperature.

## Read with no mark

2. **dated, γ0**: on each line, γ0 at 296 K of model A fitted to the dated series, less the bias that its twin measures, against Table 2, in per cent and in combined bars, as it comes. No count of lines is set, since the preview of the authors' route on the same series was seen before this page.
3. **all, the rest of the report**: its first answers to where and which shape, and whether the series or the step stands among its answers beyond the twin at all.
