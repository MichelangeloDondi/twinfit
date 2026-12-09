# Which settings make the parameters of a line identifiable

*A worked example of the repository, computed and simulated, which the package twinfit does not run. The package tests whether a fitted line of this kind misses a term. This page asks first which settings can read it. Nothing here is a recorded datum, and the program uses numpy, scipy and matplotlib.*

An atom is excited and probed on a narrow line. Near it sits an ensemble of atoms that holds one excitation, or a single partner atom. The excitation is in one atom, at a distance that differs from shot to shot, and shifts the probe's line by C / r^6. Averaged over many shots the line is a mixture of shifted lines, a distribution of shifts, and not one line at one shift. Which measurements at one number of shots tell the interaction coefficient C, the size of the cloud and the jitter of the distance?

![lines of the two plans, and the bars and the scatter of fits for the three parameters](probe_line.png)

**Fig. 1. The two plans of measurement.** *Left and middle, the probe's line at the five distances of one cloud, and at one cloud with one point-like partner. Right, for the three parameters, the first-order standard error and the scatter of 200 fits, in percent of the truth, and the share of fits whose interval of 1.96 standard errors holds the truth.*

The two plans use the same number of shots, 61 detunings and 2000 shots at each in all.

| parameter | five distances of one cloud: first-order bar | scatter of the fits | 1.96 bars hold it on | one cloud and one point: first-order bar | scatter of the fits | 1.96 bars hold it on |
|---|---|---|---|---|---|---|
| interaction coefficient C | unusable, first order | 13% | 99.5% | 1.4% | 1.3% | 94.5% |
| size of the cloud | unusable, first order | 31% | 100.0% | 3.1% | 3% | 94.5% |
| jitter of the distance | unusable, first order | 167% | 92.5% | 4.1% | 4.1% | 93.5% |

The first-order bars are the Fisher information of binomial counts at the true line, with the height and the offset of each curve free. The scatter is that of 200 fits to drawn counts for each plan, started near the truth, with wide bounds. The plan that keeps the five distances of the cloud ends 103 of 200 fits on a bound, and the other 0, so the first number is the best that the bounds leave it and not a calibrated bar.

## What it says

- **Five distances of a cloud cannot tell the size of the cloud from the jitter of the distance.** Their correlation in the five-distance plan is -0.993, and with C it is 0.97. More shots on the same plan narrow both bars and leave the two tied: at these shots the bar of the jitter stays above its value.
- **A point-like partner breaks it**, for example a single trapped atom in the state of the ensemble's atoms, because it has no size. At the same shots the coefficient C moves from 13% to 1.3% in scatter, and the recommended plan's first-order bars equal the scatter of the fits within their error and cover at the rates shown.
- **C here is in units of the width of the line and of the cloud's rms radius.** A common fractional error e of the distances enters C as 6 e. Calibrate the distance before the coefficient.
- **The point alone reads C to 0.96% and the jitter to 2.9% from its own known distance.** The cloud's line adds the cloud's size.

## What the table holds fixed

The bars above are with the center and the width of the probe's own line known, and each distance exact. The center and the width are shared by the curves and can be freed, and each distance known only to a share:

| held or free | bar of C | size of the cloud | jitter |
|---|---|---|---|
| the center and the width held | 1.4% | 3.1% | 4.1% |
| the center free | 4.5% | 4.3% | 6% |
| the center and the width free | 5.5% | 5% | 6.1% |
| the same, each distance to 1% | 7.9% | 5.7% | 6.2% |
| the same, each distance to 5% | 29% | 15% | 8.8% |

These are the bars of the plan of one cloud and one point-like partner. For the plan of five distances of one cloud, with the center and the width free, the jitter is not determined: its first-order bar is many times its value and outside the range of a first-order reading. So the conclusion holds: a cloud alone does not give the jitter.

## Units

The shift at a distance of 4 units equals one width of the line. For two rubidium atoms in the state 91P3/2, m_j = 3/2, the coefficient C6/h = 1940 GHz um^6, calculated by exact diagonalization and fitted at one angle to the axis (arXiv:2105.11050, Fig. S5 of the supplement, C6 = 2 pi x 1.94 THz um^6), and a line of 1 MHz, an assumption, one unit is 2.79 um: the cloud's rms radius is 2.8 um, the jitter 0.70 um, and the two distances of the recommended plan are 7.7 and 9.8 um. That interaction is anisotropic, its blockade radius an ellipsoid of aspect ratio 1.6 in the same figure, which is a factor of 17 in the coefficient between the angles since C goes as the sixth power of the distance, and the page takes it as isotropic, at the angle of the fit. **Exchange left out**: a pair of states of different parity has an exchange term C3/r^3 beside the C6/r^6, and for the pair that the same paper uses in its detection, 92S1/2 and 91P3/2, with C6/h = 6310 GHz um^6 and C3/h = 23.6 GHz um^3 (its Fig. S6), the exchange term is the larger one at every distance beyond 6.4 um. That pair is another mixture and is not described here.

## What it does not say

One truth, one number of shots, frozen atoms, an isotropic shift, one excitation in the ensemble, no readout error, no drift of the line. The bars of the first plan are first order and outside their range where they are large. A test of the same question on a system with exchange interaction, angle dependence or atom loss is not done.
