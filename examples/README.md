# Examples

The [notebook of the first five minutes](five_minutes.ipynb) fits one model to five simulated spectra of a clock transition. Its report states that the core and the asymmetry of the line change with the power of the probe laser, as expected for a light shift.

## [One linewidth with two causes](two-causes/README.md)

[![Linewidths of simulated spectra at one density and at three, with the fits of each cause](two-causes/causes.png)](two-causes/README.md)

Self-broadening and a foreign gas broaden the same line. At one density Twinfit reports that one of the two is needed, and at three densities it distinguishes them. If the self-broadening is not on the list, it reports a missing effect. A second test shows how a drift of the frequency axis can take the place of the self-broadening, and which order of the scans reveals it.

The next two sections analyze published data. In both cases the data had been seen before the criteria were fixed, so these analyses are exploratory.

## [Carbon dioxide spectra](co2/README.md)

[![Deviation of the broadening coefficient from the published value, for four lines and five analyses](co2/gamma0.png)](co2/README.md)

The data are four absorption lines of CO₂ in air at several temperatures and pressures. A joint fit of all the spectra misses the published broadening coefficients by 0.2 to 0.9%. The spectra fall into two series, and with the first series alone three of the four lines agree within 0.12%.

## [Rotation curves of galaxies](galaxies/README.md)

[![Twelve rotation curves with the visible matter and with the acceleration relation](galaxies/curves.png)](galaxies/README.md)

The visible matter of twelve galaxies does not account for their rotation. Twinfit retains an empirical acceleration relation as the missing term, and simulated galaxies show why this result alone does not confirm the relation.

## [Measurements that determine an interaction](probe-line/README.md)

[![Two plans of measurement of a probe line, and the uncertainty that each leaves](probe-line/lines.png)](probe-line/README.md)

This design study was calculated without Twinfit. It considers a probe atom beside a cloud that shares one excitation. With the same number of repetitions, one plan of measurement does not distinguish three parameters and another determines all of them.
