# Application to the two-photon line of rubidium

I recorded the spectra of this page during a visit to OIST in 2025. They show the 5S → 6S two-photon transition of rubidium at 993 nm in a vapor cell, excited by a focused and retroreflected beam. The spectra are shown as plots, and the package does not hold their samples. The 16 traces of the three figures are the eight conditions of one hyperfine peak, the three other peaks, four further repetitions and a frequency ruler.

![Eight recorded spectra with their joint fit, and the residuals of the measured and of a simulated data set](examples/rubidium/1_eight_conditions.png)

**Figure 1.** *Joint fit of eight spectra of ⁸⁵Rb (F = 3), (a) at 225 mW and four temperatures and (b) at 130 °C and five powers. The points are averages over 0.5 MHz above the fitted background with their standard errors, and the lines are the fitted model. Averages below zero cannot be shown on this scale. (c) Residuals averaged over 1 MHz, in units of their standard error, orange above the fit and blue below. (d) The same for one data set simulated from the fit.*

The function fitted to each spectrum is

> y(ν) = A s(ν − ν₀)/s(0) + B + C ν, with s(ν) = ∫ exp(−πΓ|t|) g(t) h(t) cos(2πνt) dt,

with the integral over all t, the time conjugate to ν. Here ν is twice the laser frequency, A the height, ν₀ the center and B + C ν a linear background. The model has five contributions. Three of them add to the Lorentzian width Γ. They are the natural linewidth, the self-broadening by collisions between the rubidium atoms and the broadening by a gas that permeated the cell. The factor g(t) = exp(−2π²σ²t²) describes the frequency noise of the laser, with the standard deviation σ on the scale of ν. The factor h(t) = 1/[1 + (ut/w₀)²] describes the transit of atoms with the most probable speed u through a beam of waist w₀. The natural linewidth is fixed at its value from the literature, and the self-broadening and the transit time at their theoretical values. The broadening by the gas and the laser noise are fitted jointly to the eight spectra. The reduced χ² is 1.07 (Fig. 1).

![The findings of the report on the recorded spectra and on simulated spectra](examples/rubidium/2_where_to_search.png)

**Figure 2.** *Excess E of the statistics of the report (a) on the recorded spectra and (b) on one data set simulated from the same model. The dashed line is the critical value, the 95th percentile of the largest excess in each simulated data set.*

The excess of a statistic S is E = (S − m)/(q − m), where m and q are its median and its 95th percentile over the simulated data sets.

On the recorded spectra the largest excess that gives a location is a change of the flanks along the power, with 10.9 over a critical value of 4.12 (Fig. 2). One statistic has a larger excess, the prediction of each curve from the fit of the others, with 28.6. It measures the size of the deviation and gives no location. On the simulated data set the core exceeds the critical value slightly, as some statistic does for 4.0 ± 1.6% of correct models of this line.

For a noise that is independent from sample to sample, the five contributions do not describe the change of the line with the power. In the residuals of the spectrum at 225 mW and 130 °C, however, sums of 64 neighboring samples have 2.5 times the variance of independent ones. A slow drift of the laser during the scan would cause this. If it causes all of the additional variance, the change of the flanks is no longer significant. A change of the core with the power then stays just above the critical value, with an excess of 3.4 over 2.9 ([scope and limits](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/LIMITS.md#recorded-spectra)).

The physical cause is open. In this line the light shift of the probe, the power broadening and the saturation all change with the power, and so does the laser noise read from each spectrum. My [analysis of this line](https://github.com/MichelangeloDondi/Rb-5S-6S-analysis) finds less saturation in the spectra than the theory gives. The next step is to test a term for each effect.

![The four hyperfine peaks, five repetitions of one of them and a frequency ruler](examples/rubidium/3_peaks_repetitions_ruler.png)

**Figure 3.** *Spectra at 130 °C and 225 mW. (a) The four hyperfine peaks over their height. (b) Five repetitions of the peak at 993.4192 nm as the oscilloscope recorded them. (c) A frequency ruler. Its sidebands have a known frequency and convert the time of the scan into a frequency.*

The four peaks of Fig. 3a are those of ⁸⁷Rb with F = 1 (993.4121 nm), of ⁸⁵Rb with F = 2 (993.4154 nm) and F = 3 (993.4192 nm), and of ⁸⁷Rb with F = 2 (993.4207 nm). These labels come from an uncalibrated wavemeter. They identify the lines and do not measure their wavelength.

The command `python -m twinfit example rubidium DIR` writes a project with eight simulated spectra of this experiment. They have the heights of the recorded spectra and the fitted values of the joint fit, which are listed in `examples/rubidium_twin/truth.json`. The project starts from a single Lorentzian line, and the researcher writes the terms of the five contributions. With three term files the procedure takes between three and ten minutes on a laptop.

The fitted values are the result of the package for one set of recorded spectra, and they are preliminary. The broadening by the permeated gas is 0.037 ± 0.015 MHz, and the frequency noise of the laser has a standard deviation of 0.369 ± 0.028 MHz. The [guide of the validation programs](https://github.com/MichelangeloDondi/twinfit/blob/main/validation/toy/README.md) gives the values of the whole model. Version 0.2.7 of the package defined the change along a setting in another way and gave a change of the wings with the power, with an excess of 6.51 over a critical value of 2.92. `python -m twinfit guide rubidium` prints this page with the folder of its figures.
