# Carbon dioxide spectra

Satellites that measure CO₂ in the atmosphere need the pressure broadening of its lines. For the mission CO2M the required accuracy is 0.1%, according to the published analysis cited below. I took published cavity ring-down spectra of four CO₂ lines in air, at 245 to 330 K and 50 to 750 Torr, fitted them with Twinfit and compared the result with the authors' own values.

![Residuals of one line under two line shapes](co2_residuals.png)

**Figure 1.** *Residuals of the measured line R(24) at 245 K and three pressures, offset for clarity. (a) Joint fit with the Voigt profile. (b) Joint fit with the authors' profile, which includes the speed dependence and the mixing of neighboring lines.*

The residuals of the Voigt profile have the form expected for collisional narrowing. The authors' profile removes most of the structure. The reduced χ² of the joint fits still lies between 4.9 and 24.

![The broadening coefficient from five analyses, against the published value](gamma0.png)

**Figure 2.** *The broadening coefficient γ₀ at 296 K. Deviation from the published value for four lines (colors) and for five ways of fitting the same spectra. The bars are the standard deviations of the fits, scaled by the root of the reduced χ². The Voigt profile gives none. The fourth row has no point for R(30), whose spectra at 296 K were not read in this analysis.*

The criterion was an agreement within 0.1%, as satellite measurements require, from one fit of all the spectra. No line meets it. These fits do not reach the noise, so their small error bars do not represent the uncertainty of a measurement. The published analysis fits the data to their noise, so the difference probably comes from my analysis.

## Temperatures with a poor fit

![The reduced chi square of a separate fit at each temperature](temperatures.png)

**Figure 3.** *The misfit by temperature. Reduced χ² of the authors' profile fitted to each temperature on its own. The spectra of R(30) at 296 K were not read in this analysis.*

The spectra at 296 K and at 330 K are not described even if each temperature is fitted alone. For R(30) the misfit is largest at 245 K. The files of the data set fall into two series with different scan steps and different names. The spectra at 296 K and some of those at 330 K belong to the second. If only the first series is fitted, γ₀ agrees with the published value within 0.12% for three of the four lines (last row of Fig. 2). I tried this after seeing the data, so it tests no criterion.

To test whether Twinfit finds the two series, I marked the scan step as an experimental parameter. The report ranked it first on none of the four lines. With every field of the file names marked, it ranked the series first on one line, P(16), and the pressure on the others. Two physical causes that I tried do not explain the misfit at 296 K: an unbroadened component at the line center, and a drift of the CO₂ concentration, which accounts for at most 16% of the χ² at any temperature.

## The other coefficients

![Four other coefficients of each line against the published values](coefficients.png)

**Figure 4.** *The other coefficients of the profile: the temperature exponent n of γ₀, the speed dependence a_w = γ₂/γ₀, the narrowing β and the line mixing ζ. This analysis, one fit per temperature followed by power laws in the temperature, against the published values. The dashed line is equality.*

For the speed dependence, the narrowing and the line mixing the largest deviations are those of R(30). This line also deviates most in γ₀ where each temperature or the first series is fitted alone (Fig. 2). The cause is not known. The procedure follows that of the authors in outline. It differs in a free line center for each spectrum, in the newer HITRAN2024 list for the neighboring lines, in the weights, and in taking the spectra without the authors' correction for the drift of the mixture.

## Criteria fixed in advance

I wrote the criteria before the fits that they judge, though after earlier fits of the same spectra with other models: [the first analysis](KEY.md), [the scan step](KEY_SECOND.md) and [every recorded field](KEY_THIRD.md). They were committed on 25 and 27 November 2026 to a private repository, whose dates cannot be verified by others, and they have been public and unchanged since 29 November. Most were not met.

- **γ₀ and its temperature exponent** within the required range from one joint fit: met on no line.
- **The other coefficients** of the same joint fit, which Fig. 4 does not show, within two standard deviations of the published ones: met on no line, with deviations of 2.3 to 17 standard deviations.
- **The Voigt profile** 1 to 2% below the authors' profile: met on two lines of four.
- **The report** naming the line core and the pressure as the first misfit of the Voigt profile: the pressure on all four lines, the core on one.
- **The scan step** ranked first: on no line. **A field of the file names** ranked first: on one line of four.

## Data and programs

The spectra are Zenodo record [7687926](https://doi.org/10.5281/zenodo.7687926) (CC BY 4.0), and the published values Table 2 of D. Mondelain, A. Campargue, H. Fleurbaey, S. Kassi and S. Vasilchenko, *J. Quant. Spectrosc. Radiat. Transf.* **298**, 108485 (2023), [doi:10.1016/j.jqsrt.2023.108485](https://doi.org/10.1016/j.jqsrt.2023.108485). The first analysis read 262 of the 272 spectra: its reader missed the ten of R(30) at 296 K. The neighboring lines are from I. E. Gordon et al., the HITRAN2024 molecular spectroscopic database, *J. Quant. Spectrosc. Radiat. Transf.* **353**, 109807 (2026), [doi:10.1016/j.jqsrt.2026.109807](https://doi.org/10.1016/j.jqsrt.2026.109807).

[`results.json`](results.json) holds the values of the figures, and `python make_figures.py` draws them. The programs that ran the fits read paths of my computer and are not released yet, so the fits cannot be repeated from this repository alone.
