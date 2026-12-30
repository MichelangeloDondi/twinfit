# Roadmap

Version 1.0.0 fixes the [interface](../twinfit/README.md#what-version-1-keeps). The next versions repeat the validation on the current code, improve difficult fits and test Twinfit under conditions closer to a real experiment.

## Open points of version 1.0.0

- The location of a deviation, the comparison of causes and the difference between two series of curves were tested with this version. The other rates of the [validation](VALIDATION.md) come from versions 0.1.3 and 0.2.0.
- All rates come from simulated data. No analysis by another group has been reported yet.
- A slow drift of the apparatus correlates many neighboring samples, and an absent cause is then [named more often](CAUSES.md#noise-shared-by-neighboring-samples).
- With more than twelve causes on the list the search does not examine every set. It can miss the best one, most often where several causes nearly cancel each other.
- The commands `loop`, `turn` and `scan` do not run on Windows.

## Version 1.1.0: validation of the current code

All simulated studies of the [validation](VALIDATION.md) are repeated with the installed version. Of the earlier studies only those of the location and of two series of curves were repeated with 1.0.0. The study of the comparison of causes is new in this version. The critical value of `loop` is calibrated for the number of simulated data sets. A parameter at a bound receives an interval from the profile of χ². The regression tests of the development are added to `tests/`.

The version is released when

- every table is counted on its code, that of `toy/chosen.py` on its simulated spectra alone, since the recorded ones are private
- the false-positive rate is measured with 30 and with 100 simulated data sets
- the coverage is measured for a correlated noise.

## Version 1.2.0: difficult fits

The steps of the numerical derivatives follow the response of the model. The parameters of each curve are solved again at every trial step, and the search starts from several points. The page of `turn` ranks the measurements that would distinguish the remaining causes. The version is tested on problems with known minima, against criteria that are fixed in advance.

## Tests closer to a real experiment

The [tests of the comparison of causes](CAUSES.md) end at joint fits of twenty spectra at four temperatures. The next tests use

- spectra at several powers, then at several powers and temperatures, then of four hyperfine lines together
- effects whose true sizes are drawn at random around the calculated ones
- spectra with a fault of the apparatus, such as a drift of the laser or a nonlinear detector
- spectra simulated with more detailed physics than the fitted model
- public data with a published answer that the analyst does not know.

An ordinary joint fit and the standard tests of the residuals are applied to the same data. The results state the right and the wrong names, the missed effects, the fits that fail, the coverage of the uncertainties and the computing time.

Later versions can add support for Windows and for older versions of numpy, faster joint fits, and models of a correlated detector noise and of photon counting.

## Known issues

- A search that ends at a bound can be reported as not converged, because the only step left is one that the bound forbids. This is a suitable first contribution. The function `fall_promised` in `twinfit/fit.py` has to leave out the column of a shared parameter that is held at a bound, and a test has to be added. The error appears for curves with a stated noise of 10⁻⁹ whose height, center and baseline are fitted, with a missing term and an upper bound on the width below its best value.
- In an idealized case with 30 simulated data sets, the critical value of `loop` is exceeded by 6.7% of the correct models at a nominal 5% ([limits](LIMITS.md#false-positives)). Its correction changes the published rates and is therefore planned for 1.1.0.
- If two causes together can replace a third and one of the two has an equivalent, the page of `turn` gives only one of the two groups that follow. Its list of equivalent sets contains both.
- Two causes of the same shape share one limit on their size. If both are present and one alone reaches this limit, the search does not add the other. The page of `turn` then reports a missing effect and states that the first cause ends at its largest size.
- In a few fits with many effects a value has no standard error although the data determine it. This happens if another effect ends at zero, where its derivative is known too poorly.
- Fits can fail to converge if a parameter is determined by one curve only, beside other curves that are at least 10⁴ times more precise and have a free parameter with the same effect.
- The location of a broadening of the whole line is uncertain, since the flanks and the core deviate with nearly the same excess. A statistic for such a broadening detects it in all of 100 realizations, but its false-positive rate of 30.0 ± 3.2%, measured with version 0.1.1, is too high for the report ([`broad.py`](../validation/toy/broad.py)).
- The programs that built the CO₂ and galaxy projects of the [examples](../examples/README.md) from the public data are not in the repository. The projects themselves are complete and can be run.

## Out of scope

The measurement of the two-photon line of rubidium and the coefficients that it determines are the subject of [a separate project](https://github.com/MichelangeloDondi/Rb-5S-6S-analysis).
