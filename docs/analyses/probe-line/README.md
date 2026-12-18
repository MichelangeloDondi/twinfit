# Experimental design for parameter identification

*A worked example of the repository, computed and simulated, which the package twinfit does not run. The package tests whether a fitted line of this kind misses a term. This page asks first which experimental conditions can reveal it. Nothing here is a recorded datum, and the program uses numpy, scipy and matplotlib.*

An atom is excited and probed on a narrow line. Near it sits an ensemble of atoms that holds one excitation, or a single partner atom. The excitation sits on one atom at a time, an atom of the ensemble at random or the partner, and shifts the probe's line by the van der Waals interaction C / r^6 at that atom's distance r, which differs from shot to shot. Averaged over many shots the line is a mixture of shifted lines, a distribution of shifts, and not one line at one shift. Which measurements at one number of shots tell the interaction coefficient C, the size of the cloud and the jitter of the distance?

![lines of the two plans, and the standard deviations and the scatter of fits for the three parameters](probe_line.png)

**Fig. 1. The two plans of measurement.** *Left and middle, the probe's line at the five distances of one cloud, and at one cloud with one point-like partner. Right, for the three parameters, the scatter of 200 fits of each plan and the first-order standard error of the second (diamonds), in percent of the truth, and the share of fits whose interval of 1.96 standard errors holds the truth, which for the first plan is set by the bounds and is not a coverage.*

The two plans use the same number of shots, 61 detunings from -6 to +6 widths of the line (full width at half maximum), and 2000 shots at each detuning in all: 400 for each of the five curves of the first plan and 1000 for each of the two of the second. The first puts the cloud's center at 2.5, 3.5, 4.5, 5.5 and 6.5 units from the probe, the second the cloud's center at 2.75 units and the point at 3.5. The cloud's rms size along each axis is 1 unit and the jitter of the distance 0.25 unit.

| parameter | five distances of one cloud: first-order standard deviation | scatter of the fits | truth within 1.96 standard deviations on | one cloud and one point: first-order standard deviation | scatter of the fits | truth within 1.96 standard deviations on |
|---|---|---|---|---|---|---|
| interaction coefficient C | 23% | 13% | 99.5% | 1.4% | 1.3% | 94.5% |
| size of the cloud | 41% | 31% | 100.0% | 3.1% | 3.0% | 94.5% |
| jitter of the distance | 720%, outside first order | 170% | 92.5% | 4.1% | 4.1% | 93.5% |

The first-order standard deviations come from the inverse of the Fisher information of binomial counts at the true line, with the height and the offset of each curve free. The scatter is that of 200 fits to simulated counts for each plan, started near the truth, with wide bounds. The plan with the five distances of the cloud ends 103 of 200 fits on a bound, and the other 0, so the scatter and the coverage of the first plan are set by the bounds and are not calibrated.

## Parameter sensitivity

- **In the first plan, at these shots, the size of the cloud and the jitter of the distance are not separated.** The jitter widens the cloud along the probe axis by 3.1%, and over the five distances the correlation of the size with the jitter is -0.993 and that of C with the size 0.97. The correlations do not change with the number of shots. At these shots the first-order standard deviation of the jitter is 720% of its value, where first order does not hold, and the median standard deviation of the fits is 6700%. Other jitters, other distances and other numbers of shots were not computed.
- **In this model, the second plan separates the three parameters at the same total shots.** Its first-order standard deviations are 1.4%, 3.1% and 4.1%, equal to the scatter of the fits within their error, and the fits cover at the rates shown. The scatter of C is 1.3% against 13% in the first plan, a scatter that the bounds limit. The plans differ in their distances and in their shots per curve as well as in the partner, whose distance jitters as the cloud's center does, one jitter in the fit, at a known mean distance: the page does not isolate the partner's lack of size as the cause.
- **C here is in units of the width of the line and of the cloud's rms size along each axis.** A common fractional error e of the distances enters C as 6 e. With the center and the width free and each curve's distance known independently to 1 or 5 percent, the standard deviation of C of the plan with a point-like partner is 7.9% or 29% (below).
- **The point alone, with all the shots, reads C to 0.96% and the jitter to 2.9%**, at its known distance and with the center and the width of the line fixed. The cloud's line adds the cloud's size.

## Fixed model parameters

The standard deviations above are with the center and the width of the probe's own line known, and each distance exact. The center and the width are shared by the curves and can be freed, and each distance known only to a share:

| fixed or free | standard deviation of C | size of the cloud | jitter |
|---|---|---|---|
| the center and the width fixed | 1.4% | 3.1% | 4.1% |
| the center free | 4.5% | 4.3% | 6.0% |
| the center and the width free | 5.5% | 5.0% | 6.1% |
| the same, each distance to 1% | 7.9% | 5.7% | 6.2% |
| the same, each distance to 5% | 29% | 15% | 8.8% |

These are the standard deviations of the plan of one cloud and one point-like partner. For the plan of five distances of one cloud, with the center and the width free, the jitter is not determined: its first-order standard deviation is many times its value and outside the range of a first-order reading. So at these shots, for this cloud and this jitter, the first plan does not give the jitter.

## Units

The shift at a distance of 4 units equals one width of the line, so one unit is (C/(hΓ))^(1/6)/4 for a coefficient C and a line of full width Γ at half maximum, and every result above is in these units. The page takes the shift as isotropic and as C/r^6 alone: a coefficient that depends on the angle to the quantization axis, and the exchange term C3/r^3 of a pair of states of different parity, are not modeled.

## Scope of the calculation

One truth, one number of shots, frozen atoms, the partner's distance jittering as the cloud's center does and each mean distance known, an isotropic shift, one excitation in the ensemble, which does not decay during the probe, no readout error, no drift of the line. The cloud's atoms closer than 0.4 unit to the probe are left out, the point's distance is floored at 0.3 unit, and an atom whose shift falls beyond the window of six widths adds only the tail of its line to it. The standard deviations of the first plan are first order and outside their range where they are large. A test of the same question on a system with exchange interaction, angle dependence or atom loss is not done.
