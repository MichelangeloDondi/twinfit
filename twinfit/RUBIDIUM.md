# Application to the two-photon line of rubidium

I recorded the spectra of this page during a visit to OIST in 2025. They are shown as plots, and the package does not hold their samples.

## Experiment

![The levels of rubidium, the beam in the vapor cell and the paths of three atoms through the beam](examples/rubidium/0_experiment.png)

**Figure 1.** *Scheme of the experiment. (a) Levels of rubidium. Two photons of 993 nm excite the 5S → 6S transition, and the light of 795 nm from the decay through 5P₁/₂ is detected. The splitting of 5P is drawn larger than its scale. (b) The beam is focused into the heated cell, and a mirror sends it back on the same path. (c) Intensity of the beam at the focus, with its waist w₀ of 43 µm and the paths of three atoms.*

An atom that absorbs one photon from each direction sees two opposite Doppler shifts, which cancel to first order. At 130 °C the Doppler width of this transition is 0.9 GHz, and the recorded line has a width of 5 MHz. All frequencies on this page are those of the transition, twice the laser frequency. The model describes the remaining width by five contributions: the lifetime of the 6S state, self-broadening by collisions between the rubidium atoms, broadening by collisions with a foreign gas that permeated the cell, the frequency noise of the laser and the short time that an atom spends in the beam (Fig. 1c).

## Recorded spectra

![The four hyperfine peaks, five repetitions of one of them and a calibration scan](examples/rubidium/3_peaks_repetitions_ruler.png)

**Figure 2.** *Spectra at 130 °C and 225 mW, each divided by its height. (a) The four hyperfine peaks, displaced vertically. The joint fit uses the peak of ⁸⁵Rb with F = 3 (orange). (b) Five repetitions of this peak against the time of the scan, displaced in the same way. (c) Calibration scan. A modulation of the laser adds sidebands, whose known distance of 12.5 MHz on the scale of the transition converts the time of the scan into a frequency.*

The four peaks of Fig. 2a are those of ⁸⁷Rb with F = 1 (993.4121 nm), of ⁸⁵Rb with F = 2 (993.4154 nm) and F = 3 (993.4192 nm), and of ⁸⁷Rb with F = 2 (993.4207 nm). These labels come from an uncalibrated wavemeter. They identify the lines and do not measure their wavelength. The 16 traces of Figs. 2 and 3 are the eight conditions of one peak, the three other peaks, four further repetitions and a calibration scan.

## Joint fit

![Eight recorded spectra with their joint fit, and the residuals of the measured and of a simulated data set](examples/rubidium/1_eight_conditions.png)

**Figure 3.** *Joint fit of eight spectra of ⁸⁵Rb (F = 3), (a) at 225 mW and four temperatures and (b) at 130 °C and five powers. The points are averages over 0.5 MHz above the fitted background with their standard errors, and the lines are the fitted model. Averages below zero cannot be shown on this scale. (c) Residuals averaged over 1 MHz, in units of their standard error, orange above the fit and blue below. (d) The same for one data set simulated from the fit.*

The function fitted to each spectrum is

> y(ν) = A s(ν − ν₀)/s(0) + B + C ν, with s(ν) = ∫ exp(−πΓ|t|) g(t) h(t) cos(2πνt) dt,

with the integral over all t, the time conjugate to ν. Here ν is twice the laser frequency, A the height, ν₀ the center and B + C ν a linear background. The full width at half maximum Γ of the Lorentzian part is the sum of the natural linewidth, of the self-broadening and of the broadening by the foreign gas. The factor g(t) = exp(−2π²σ²t²) describes the frequency noise of the laser, with the standard deviation σ on the scale of ν. The factor h(t) = 1/[1 + (ut/w₀)²] describes the transit through the Gaussian beam, averaged over the thermal velocities of the atoms, whose most probable speed is u. The natural linewidth is fixed at its value from the literature, and the self-broadening and the transit time at their theoretical values. The broadening by the foreign gas and the laser noise are fitted jointly to the eight spectra. The reduced χ² is 1.07 (Fig. 3).

## Deviation from the model

![The findings of the report on the recorded spectra and on simulated spectra](examples/rubidium/2_where_to_search.png)

**Figure 4.** *Excess E of nine of the 62 statistics of the report (a) on the recorded spectra and (b) on one data set simulated from the same model. The dashed line is the critical value, the 95th percentile of the largest excess in each of 100 simulated data sets. Each of the two reports has simulated data sets of its own, so their critical values differ. Excesses above the critical value are orange and carry their value.*

The excess of a statistic S is E = (S − m)/(q − m), where m and q are its median and its 95th percentile over the simulated data sets.

On the recorded spectra the largest excess that gives a location is a change of the core along the power, with 8.6 over a critical value of 2.8 (Fig. 4). The flanks change with the power too, with 6.9. With the default of 30 simulated data sets the flanks come first with 10.9 and the core follows with 9.3 over a critical value of 4.1. Which of the two places changes more is therefore not established. Version 0.2.7, which defined the change along a setting in another way, named the wings, with an excess of 6.5 against a critical value of 2.9. Three statistics have an excess above 8.6. The largest is the prediction of each curve from the fit of the others, with 20.1. They measure the size of the deviation and give no location. On the simulated data set no statistic exceeds the critical value.

For a noise that is independent from sample to sample, the five contributions do not describe the change of the line with the power. The recorded line becomes narrower. The light shift and the saturation of the transition together would broaden it by 0.14 MHz between 75 and 225 mW according to an integration of the optical Bloch equations along the paths of the atoms, so they are not the cause of this change.

The critical value assumes this independence. In the residuals of the spectrum at 225 mW and 130 °C, however, sums of 64 neighboring samples have 2.6 times the variance of independent ones. A drift of the laser during the scan would increase this variance. The asymmetries of the single recordings suggest that the laser frequency follows a random walk. The standard deviation of its change is 55 kHz on the scale of the transition while a scan crosses the line. With this walk in the simulated data sets neither change is significant, with excesses of 2.1 and 1.2 against a critical value of 3.0. The eight spectra alone therefore do not exclude a drift of the laser as the cause. Four statistics on the distribution of the noise still exceed the critical value and show heavy tails ([scope and limits](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/LIMITS.md#recorded-spectra)).

The joint fit uses the first of five recordings of each condition. If each of the five is fitted alone with a free Lorentzian width, their mean full width at half maximum is 5.444 ± 0.042 MHz at 25 mW, 5.491 ± 0.028 MHz at 75 mW and 5.348 ± 0.013 MHz at 225 mW. A weighted straight line through the recordings at all five powers has a slope of −0.074 ± 0.016 MHz per 100 mW. The slopes of the three other hyperfine lines are −0.086 ± 0.021, −0.035 ± 0.024 and −0.016 ± 0.018 MHz per 100 mW. A random drift differs from scan to scan and gives no common trend, so it is not the cause of the narrowing. The physical cause is open. A frequency reference in every scan and an alternating order of the powers would separate an effect of the atoms from a slow change of the apparatus.

## Values of the fit

The fitted values are the result of the package for one set of recorded spectra, and they are preliminary. The broadening by the foreign gas is 0.037 ± 0.015 MHz, and the frequency noise of the laser has a standard deviation σ of 0.369 ± 0.028 MHz on the scale of the transition. The [guide of the validation programs](https://github.com/MichelangeloDondi/twinfit/blob/main/validation/toy/README.md) gives the values of the whole model.

## Simulated spectra of the experiment

The command `python -m twinfit example rubidium DIR` writes a project with eight simulated spectra of this experiment. They have the heights of the recorded spectra and the fitted values of the joint fit, which are listed in `examples/rubidium_twin/truth.json`. The project starts from a single Lorentzian line, and the researcher writes the terms of the five contributions. With three term files the procedure takes between three and ten minutes on a laptop. `python -m twinfit guide rubidium` prints this page with the folder of its figures.
