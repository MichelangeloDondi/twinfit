# The pass mark of the CO2 analysis

Written by `runs/pages/co2_key_020.py` of the analysis repository at 15:13 of 2026-11-25, and committed to git before any fit of the projects it marks. Nothing on this page is changed after the fits: a mark that a line fails stays failed, and the page of the results says so.

## The data and the reference

- The spectra: Zenodo record 7687926, cavity ring-down spectra of four lines of 12CO2 in air by D. Mondelain, A. Campargue, H. Fleurbaey, S. Kassi and S. Vasilchenko, CC BY 4.0. Every spectrum of the record is used, 262 in all: P(16) 69, P(28) 66, R(24) 70 and R(30) 57, at 245 to 330 K and 50 to 750 Torr. Each spectrum is its own curve, with its own area, which carries the mole fraction of CO2 that the authors also fit for each spectrum, its own centre, which carries the pressure shift, and its own straight baseline.
- The reference: Table 2 of D. Mondelain et al., J. Quant. Spectrosc. Radiat. Transf. 298 (2023) 108485, read in the accepted manuscript HAL hal-04221921v1, whose file has the SHA-256 digest beginning `9e99f87ce2a5da6f`. The authors fit each temperature with the speed-dependent Nelkin-Ghatak profile and first-order line mixing (their section 3.1), then fit power laws in the temperature about 296 K (section 3.2). Their bars are one standard deviation in the last digit.

| line | γ0 (cm-1/atm) | nγ0 | aw | n of aw | β (cm-1/atm) | nβ | ζ (1/atm) | nζ |
|---|---|---|---|---|---|---|---|---|
| R(24) | 0.07049(2) | 0.738(3) | 0.0847(2) | 0.33(2) | 0.00269(7) | 1.2(2) | -0.00556(14) | 2.1(2) |
| R(30) | 0.06890(2) | 0.744(3) | 0.0774(7) | 0.36(8) | 0.00257(27) | 1.8(8) | -0.00897(17) | 1.7(2) |
| P(16) | 0.07531(2) | 0.684(2) | 0.0911(8) | 0.33(9) | 0.00173(47) | 3.4(21) | -0.00075(12) | -0.7(14) |
| P(28) | 0.06986(5) | 0.741(6) | 0.0794(23) | 0.22(24) | 0.00259(24) | 1.4(8) | 0.00327(20) | 2.6(5) |

## The two models of each line

- **Model A, the authors' profile.** The speed-dependent Nelkin-Ghatak profile with first-order line mixing, a quadratic speed dependence of the width and none of the shift, as the authors fit it. γ0, aw = γ2/γ0, β and ζ each follow a power law in 296 K over the temperature, so one fit takes every temperature at once, where the authors fit each temperature and then the laws.
- **Model B, the Voigt profile.** Its Lorentzian width γ follows the same power law in the temperature, and its Gaussian width is the Doppler width.
- **Both** carry every line of the HITRAN2024 file of the analysis within 6 cm-1 of the line and above a hundred thousandth of its intensity, each a Voigt profile at its HITRAN place, pressure shift, air broadening and exponent, its amount tied to the area of the line by the ratio of their HITRAN intensities at the temperature of each spectrum. The authors treat the weak neighbours with HITRAN2020 Voigt profiles too (their section 3.1).
- **The noise** of each sample is read once, by the package's `twinfit.noise.from_residuals`, from what one fit of model A leaves, and given to both models as a column of their curves.
- **The package** runs its loop on each of the eight projects with no term file: the fit, its twin on 30 synthetic sets, and its report.

## The marks

For each of the four lines:

1. **γ0 of model A**, less the bias that its twin measures, agrees with Table 2 within 0.1 per cent. The authors give 0.1 per cent as the accuracy that the CO2M mission asks of an air-broadening coefficient, and as theirs. The difference is also given in combined bars, the package's bar times the root of the reduced chi square where that exceeds 1, together with Table 2's bar.
2. **nγ0 of model A** agrees with Table 2 within 0.005, the mission's accuracy for the exponent.
3. **aw, β and ζ of model A** each agree with Table 2 within 2 combined bars, and ζ has the sign of Table 2.
4. **γ of model B** reads 1 to 2 per cent below γ0 of model A: a Voigt profile fitted to a line whose core is narrowed by the speed dependence and by the collisions reads its width low.
5. **The report on model B** answers the question where the model misses first with the core, and the question along which setting with the pressure.
6. **The report on model A**: an answer that stands beyond its twin is named on the page of the results, and model A is then not called complete.

Each mark is counted as passed on k of the four lines. A line that fails a mark is said to fail, beside the package's reading of what model A leaves on it.

## Checks that carry no mark

Model A fitted again without the spectra at 330 K, where the authors report that the mole fraction of the 6 ppm mixture drifted by several per cent during a recording, and without the HITRAN lines beyond 2 cm-1: each change of γ0 is given beside the result.
