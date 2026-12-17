# CO₂ cavity ring-down spectra and line-shape comparison

The spectra are public, Zenodo record 7687926. The programs that built the twinfit projects from them, ran the fits and wrote this page from their output files are in my private repository. They read paths of my machine and are not yet released here, so the tables cannot yet be regenerated from this repository alone ([`ROADMAP.md`](../../ROADMAP.md)). The twin of a fit is the fitted model with its noise model, used as a simulator, which is a parametric bootstrap.

**The data.** Zenodo record 7687926, doi:10.5281/zenodo.7687926, comb-referenced cavity ring-down spectra of the P(16) and P(28) lines of the 20012-00001 band and the R(24) and R(30) lines of the 20013-00001 band of 12CO2 in air, at 245 to 330 K and 50 to 750 Torr, by D. Mondelain, A. Campargue, H. Fleurbaey, S. Kassi and S. Vasilchenko, CC BY 4.0. The first analysis read 262 of the Zenodo record's 272 spectra, each its own curve with its own area, center and straight baseline: its reader of the files missed the ten of R(30) at 296 K, whose names part their words with underscores, as the second analysis found. **The reference.** Table 2 of their paper, J. Quant. Spectrosc. Radiat. Transf. 298 (2023) 108485, read in its accepted manuscript, HAL hal-04221921v1.

**Pre-registration.** The pass criteria, the file [`KEY.md`](KEY.md) beside this page, were committed at 15:13 on 25 November 2026, before any fit of the projects that they score, though earlier analyses of these spectra by the package with other models preceded them. That is the time of a private repository, which no third party attests. The file is public and unchanged since 29 November 2026, and its SHA-256 digest begins `8a271c7baa3c93fd`. The pass criteria asked γ0 within 0.1 percent of Table 2, the accuracy that the CO2M mission asks of an air-broadening coefficient, from one fit of every temperature at once.

## Fit results

Fitted with the authors' own profile, the residuals that the package reads give the largest share of the lack of fit to the spectra recorded at 296 K: they carry 31 to 51 percent of the chi square of every line whose 296 K spectra the first analysis read, and on each of those lines the largest chi square per sample, 14 to 72, and they stay poor even when fitted alone, a reduced chi square of 70 on P(16). At 500 and 750 Torr their residual holds a peak at the line center about one Doppler width wide, 2 samples of the step at those pressures, which the profile does not hold. Through the authors' procedure, one fit per temperature and then their power laws, run with the package after the pass criteria were committed, γ0 differs from their Table 2 by -0.52 to +0.16 percent, still outside the 0.1 percent of the pass criterion on 4 of 4 lines. The cause of the lack of fit at 296 K is not known. The figure shows R(24) at 245 K at three pressures, as the Voigt profile and the authors' profile leave it, both fitted to every temperature at once.

![R(24) at 245 K at three pressures: the data less the Voigt profile and less the authors' profile, in 1e-10 cm-1](co2_residuals.png)

**Fig. 1. The residuals of R(24) at 245 K.** *The data less the fitted Voigt profile (left) and less the authors' profile (right), at 50, 250 and 750 Torr, offset for clarity, in units of 10⁻¹⁰ cm⁻¹.*

## Primary analysis

Model A is the authors' profile, the speed-dependent Nelkin-Ghatak profile with first-order line mixing. As the pass criteria registered it, γ0, aw, β and ζ each follow a power law in the temperature, fitted across every temperature at once. Each standard deviation is the fit's, multiplied by the root of the reduced chi square. The difference is taken after the bias that the twin measures is subtracted, which changes it by at most 0.001 percent.

| line | γ0 of Table 2 (cm-1/atm) | γ0 of model A | difference, percent | difference in combined standard deviations | chi square a degree of freedom | the pass criterion of 0.1 percent | nγ0 |
|---|---|---|---|---|---|---|---|
| P(16) | 0.07531 | 0.07466 ± 0.00002 | -0.86 | 24.6 | 24.1 | not met | 0.725 against 0.684 |
| P(28) | 0.06986 | 0.06973 ± 0.00001 | -0.19 | 2.6 | 4.9 | not met | 0.735 against 0.741 |
| R(24) | 0.07049 | 0.07061 ± 0.00001 | +0.17 | 5.7 | 7.4 | not met | 0.711 against 0.738 |
| R(30) | 0.06890 | 0.06854 ± 0.00001 | -0.52 | 14.4 | 9.8 | not met | 0.751 against 0.744 |

The pass criterion on γ0 is met on 0 of 4 ended lines, and that on nγ0 on 0 of 4. A reduced chi square well above one means the model does not fit to the noise, so no standard deviation of this table is a measurement of a coefficient.

The third pass criterion asked aw, β and ζ each within two combined standard deviations of Table 2, ζ of its sign, each standard deviation of model A times the root of its reduced chi square:

| line | aw | β (cm-1/atm) | ζ (1/atm) |
|---|---|---|---|
| P(16) | 0.0626 against 0.0911, 17.2 standard deviations, not met | 0.005926 against 0.00173, 7.2 standard deviations, not met | -0.002949 against -0.00075, 13.5 standard deviations, not met |
| P(28) | 0.07158 against 0.0794, 3.3 standard deviations, not met | 0.003849 against 0.00259, 4.5 standard deviations, not met | 0.003763 against 0.00327, 2.3 standard deviations, not met |
| R(24) | 0.08897 against 0.0847, 9.0 standard deviations, not met | 0.001743 against 0.00269, 6.6 standard deviations, not met | -0.00333 against -0.00556, 14.8 standard deviations, not met |
| R(30) | 0.0603 against 0.0774, 11.5 standard deviations, not met | 0.004699 against 0.00257, 5.4 standard deviations, not met | -0.01161 against -0.00897, 12.8 standard deviations, not met |

It is met for aw on 0 of 4 lines, for β on 0 and for ζ on 0. On model A itself, the sixth pass criterion, the report has a finding above its critical value on every line: P(16) 61 findings, first 'the wings' and 'the wings along pressure', P(28) 55 findings, first 'the wings' and 'the wings along pressure', R(24) 58 findings, first 'the asymmetry' and 'the asymmetry along pressure', R(30) 59 findings, first 'the wings' and 'the flanks along pressure'. So model A is not complete on any line.

## Residual structure across temperature and pressure

Fitted alone at each temperature, the authors' profile leaves these reduced chi squares:

| line | 245 K | 260 K | 275 K | 296 K | 330 K | share of model A's chi square at 296 K, percent |
|---|---|---|---|---|---|---|
| P(16) | 3.1 | 2.3 | 2.5 | 70.1 | 47.4 | 51 |
| P(28) | 2.7 | 2.6 | 2.8 | 13.7 | 5.6 | 40 |
| R(24) | 2.9 | 6.4 | 4.7 | 15.6 | 9.8 | 31 |
| R(30) | 17.5 | 6.7 | 8.4 | not read | 6.0 | its 296 K spectra not read |

The spectra recorded at 296 K carry the largest share of the lack of fit wherever they exist, 31 to 51 percent, and the largest chi square per sample, 14 to 72, and they stay poor even when fitted alone. At 500 and 750 Torr their residual holds a peak at the line center about one Doppler width wide, 2 samples of the step at those pressures. The authors report residuals at their noise level for R(24) at 245 K, which they show (their Figure 1), and at 330 K after their correction of the drift, so the first suspect is this analysis and not the Zenodo record. The spectra at 330 K are also poor, a reduced chi square of 47.4 on P(16) fitted alone, and the shares above are of the chi square summed over unequal numbers of spectra. The cause is not known. One cause was tested after the pass criteria were committed and refuted: a component at the line center of the Doppler width alone, as CO2 at a pressure near zero would leave, lowers the reduced chi square at 296 K only from 70.1 to 69.8 on P(16), 13.7 to 13.6 on P(28) and 15.6 to 15.6 on R(24). The authors correct every spectrum for the change of the CO2 mixing ratio with time, their equation 2, within 1 to 2 percent below 330 K and several percent at 330 K for the 6 ppm mixture, and this analysis takes the Zenodo record's spectra as they stand. Fitted to model A's residuals after the pass criteria were committed, the shape that such a drift leaves takes at most 16 percent of the chi square at one temperature, and at most 2 on P(16), so it is not the main cause.

## The Voigt profile, model B

| line | γ of the Voigt profile | against γ0 of Table 2, percent | chi square a degree of freedom | where the report puts the lack of fit first | along which experimental condition |
|---|---|---|---|---|---|
| P(16) | 0.07412 | -1.58 | 59.5 | the wings | the flanks along pressure |
| P(28) | 0.06895 | -1.31 | 34.8 | the wings | the wings along pressure |
| R(24) | 0.06968 | -1.15 | 78.6 | the core | the wings along pressure |
| R(30) | 0.06798 | -1.34 | 57.7 | the asymmetry | the asymmetry along pressure |

Against Table 2 the Voigt profile reads its width -1.58 to -1.15 percent, as expected of a Voigt profile fitted to a line narrowed by the speed dependence and by the collisions. The fourth pass criterion compares it with γ0 of model A and asks 1 to 2 percent below: P(16) -0.72, P(28) -1.12, R(24) -1.32, R(30) -0.82 percent, met on 2 of 4. The pass criteria asked the report to put the lack of fit first at the core. It puts it there on 1 of 4 lines, so the fifth pass criterion, which asks the core and the pressure, is met on 1 of 4. On every line the first finding along an experimental condition names the pressure, at the location that the table gives: the flanks along pressure, the wings along pressure, the wings along pressure, the asymmetry along pressure.

## Post hoc reproduction of the published fit

The authors fit each temperature on its own and the power laws afterwards. A route modeled on theirs through the package, one project for each line and temperature, then the power laws fitted to their values, each value with its standard deviation scaled by its reduced chi square. It differs from theirs in a free center for each spectrum, the neighbors of HITRAN2024 where they used HITRAN2020, these standard deviations where they weight by their final uncertainties, and the spectra as the Zenodo record gives them, without their correction of the drift:

| line | temperatures | γ0 at 296 K | against Table 2, percent | difference in combined standard deviations | nγ0 | aw | β (cm-1/atm) | ζ (1/atm) |
|---|---|---|---|---|---|---|---|---|
| P(16) | every temperature | 0.07506 ± 0.00022 | -0.34 | 1.2 | 0.704 ± 0.021 against 0.684 | 0.0913 ± 0.0063 against 0.0911 | 0.00102 ± 0.00064 against 0.00173 | -0.00171 ± 0.00072 against -0.00075 |
| P(16) | without 296 K | 0.07518 ± 0.00015 | -0.17 | 0.8 | 0.693 ± 0.015 against 0.684 | 0.0917 ± 0.0066 against 0.0911 | 0.00097 ± 0.00055 against 0.00173 | -0.00057 ± 0.00056 against -0.00075 |
| P(28) | every temperature | 0.06978 ± 0.00005 | -0.12 | 1.2 | 0.735 ± 0.005 against 0.741 | 0.0752 ± 0.0025 against 0.0794 | 0.00323 ± 0.00041 against 0.00259 | 0.00382 ± 0.00037 against 0.00327 |
| P(28) | without 296 K | 0.06981 ± 0.00001 | -0.07 | 1.0 | 0.733 ± 0.001 against 0.741 | 0.0764 ± 0.0012 against 0.0794 | 0.00305 ± 0.00022 against 0.00259 | 0.00382 ± 0.00053 against 0.00327 |
| R(24) | every temperature | 0.07061 ± 0.00005 | +0.16 | 2.3 | 0.711 ± 0.005 against 0.738 | 0.0890 ± 0.0013 against 0.0847 | 0.00187 ± 0.00022 against 0.00269 | -0.00344 ± 0.00014 against -0.00556 |
| R(24) | without 296 K | 0.07058 ± 0.00006 | +0.13 | 1.5 | 0.713 ± 0.006 against 0.738 | 0.0883 ± 0.0012 against 0.0847 | 0.00190 ± 0.00028 against 0.00269 | -0.00361 ± 0.00008 against -0.00556 |
| R(30) | every temperature | 0.06854 ± 0.00003 | -0.52 | 8.9 | 0.747 ± 0.004 against 0.744 | 0.0606 ± 0.0011 against 0.0774 | 0.00452 ± 0.00032 against 0.00257 | -0.01170 ± 0.00034 against -0.00897 |

Taking out each per-temperature value's bias on its own twin before the power laws moves γ0 at 296 K by -0.0020 to +0.0031 percent, under the smallest standard deviation of the table, 0.017 percent, so the route's values stand as the table gives them.

## Validation criteria

One fit of model A again, on its own noise, each change of γ0 against the fit of every spectrum with HITRAN's lines within 6 cm-1:

| line | without the spectra at 330 K, percent | with HITRAN's lines only within 2 cm-1, percent |
|---|---|---|
| P(16) | -0.25 | -0.02 |
| P(28) | -0.13 | -0.01 |
| R(24) | +0.03 | -0.04 |
| R(30) | -0.18 | -0.04 |

## Limitations and missing inputs

The cause of the lack of fit of the spectra recorded at 296 K, and the deviation of R(30)'s aw, β and ζ from Table 2.
