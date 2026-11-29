# A real case: the two photon line of rubidium

These figures show recorded traces of the two photon line of rubidium from 5S to 6S, measured by the author of the package. They are given as plots alone: the samples are not in the package, only the pictures and, printed on the figures, the values that the fits read from them. There are 16 traces, in six figures. They show the eight conditions of one peak, four temperatures at one power and five powers at one temperature. At one of those conditions they show the three other peaks, four further repetitions and a ruler.

![The eight conditions under a model of five terms](examples/rubidium/1_eight_conditions.png)

*Figure 1. The eight traces of the peak at 993.4192 nm (85Rb, F = 3), fitted together under a model of five terms. The terms are the natural width, collisions between the atoms, a gas that permeated the cell, the noise of the laser, and the passage of the atoms through the beam. Below each trace, the residuals divided by the noise. The values held from theory are printed on the figure without their units: the collisions between Rb atoms in MHz for 10^15 atoms per cm^3, and the transit width in MHz.*

![What the package reads on them](examples/rubidium/2_where_to_search.png)

*Figure 2. The report of where to search on those traces, beside one synthetic draw of the same model. On the recorded traces, the first answer that points to a term is a change of the wings along the power, at an excess of 6.51. The twin's line, the 95th percentile of the largest excess of each of its synthetic sets, stands at 2.92. Above it in the figure stands a family of statistics that reads the misfit by each curve predicted by the fit of the others, at an excess of 23.4. It says how the misfit is read, and points to no term.*

Something changes with the power that the five terms do not hold. The package names the change and not its cause. In this line, the light shift of the probe, a broadening by the power and saturation each vary with the power, as does the laser noise read from each trace. A term for each could be tried by the loop against its twin, and no count here tests whether that tells them apart.

![The other peaks, the repetitions and a ruler](examples/rubidium/3_peaks_repetitions_ruler.png)

*Figure 3. At 130 °C and 225 mW, the four peaks over their height, five repetitions of one peak as the oscilloscope wrote them, and a ruler. The ruler's sidebands, of a known frequency, turn the time of a sweep into a frequency. The peaks are 993.4121 nm (87Rb, F = 1), 993.4154 nm (85Rb, F = 2), 993.4192 nm (85Rb, F = 3) and 993.4207 nm (87Rb, F = 2). Their labels come from an uncalibrated wavemeter, which names a line and does not measure it.*

The three slides below come from the project's working report, which refers to the author in the third person. It sets the recorded traces beside synthetic traces drawn from a model of the five terms, whose values follow their joint fit. Each synthetic trace takes the height of its recorded trace and, for seven of the eight, its laser noise, the eighth carrying the joint value. Along the power, those traces therefore carry a change of the laser noise that the model, which holds one value, does not absorb. A blind run of the loop on them read an excess of 10.3 along the power, and on one draw of traces with one value it read none, each a reading of one draw. Since 0.1.1 the package ships the traces drawn with one laser noise for all eight, the dashed line of figure 4, and those are the project that `python -m twinfit example rubidium DIR` writes.

![The height and the laser noise of each trace](examples/rubidium/4_twin_each_trace.png)

*Figure 4. The height and the laser noise with which the author's report draws its synthetic traces, each trace's own, for each of the eight conditions. The dashed line is the one laser noise with which the project of the package draws all eight.*

![What the fit of five terms leaves](examples/rubidium/5_twin_what_the_fit_leaves.png)

*Figure 5. The residuals of the fit of the five terms on the recorded traces.*

![What the report reads, beside the twin](examples/rubidium/6_twin_what_the_report_reads.png)

*Figure 6. The statistics of the report that pass the line of the twin, the 95th percentile of the largest excess of each of its synthetic sets.*

`python -m twinfit example rubidium DIR` writes those synthetic traces as a project: the eight traces, their description and a first model of one Lorentzian line. The loop starts from that model, as a researcher would, and the terms of the five are written by its user. With three term files the loop takes between three and ten minutes on a laptop, by the terms written. The values that drew the traces are in `examples/rubidium_twin/truth.json`, outside the project.

These are readings of the package on one set of recorded traces, not measurements. Figures 1 and 2 are pages of the folder of the author's model, whose foot names the files that made them. `python -m twinfit guide rubidium` prints this page with the folder of its figures.
