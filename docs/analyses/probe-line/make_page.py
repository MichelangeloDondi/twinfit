"""Writes README.md of this folder from first.json, fits.json and free.json: no result of it is typed, its numbers are read from those files.

    python make_page.py
"""
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
a, f, fr = (json.loads((HERE / n).read_text()) for n in ("first.json", "fits.json", "free.json"))
five, two = "five distances of one cloud", "one cloud and one point-like partner"
first = lambda v: pct(v) if v < 1 else f"{pct(v)}, outside first order"          # a first-order standard deviation above its value is outside the range of a first-order reading          # noqa: E731
pct = lambda v: f"{100 * v:.3g}%" if 99 <= 100 * v < 100 else f"{100 * v:.{max(0, 1 - math.floor(math.log10(100 * v)))}f}%" if 100 * v < 100 else f"{float(f'{100 * v:.2g}'):.0f}%"          # a size near 100 percent printed with three digits, where two print 1e+02          # noqa: E731
rows = []
for i, what in enumerate(("interaction coefficient C", "size of the cloud", "jitter of the distance")):
    rows.append(f"| {what} | {first(a['plans'][five]['bars'][i])} | {pct(f[five]['scatter'][i])} | {100 * f[five]['share_inside_1.96_bars'][i]:.1f}% | {pct(a['plans'][two]['bars'][i])} | {pct(f[two]['scatter'][i])} | {100 * f[two]['share_inside_1.96_bars'][i]:.1f}% |")
t = chr(10).join(rows)
PAGE = f"""# Experimental design for parameter identification

*A worked example of the repository, computed and simulated, which the package twinfit does not run. The package tests whether a fitted line of this kind misses a term. This page asks first which experimental conditions can reveal it. Nothing here is a recorded datum, and the program uses numpy, scipy and matplotlib.*

An atom is excited and probed on a narrow line. Near it sits an ensemble of atoms that holds one excitation, or a single partner atom. The excitation sits on one atom at a time, an atom of the ensemble at random or the partner, and shifts the probe's line by the van der Waals interaction C / r^6 at that atom's distance r, which differs from shot to shot. Averaged over many shots the line is a mixture of shifted lines, a distribution of shifts, and not one line at one shift. Which measurements at one number of shots tell the interaction coefficient C, the size of the cloud and the jitter of the distance?

![lines of the two plans, and the standard deviations and the scatter of fits for the three parameters](probe_line.png)

**Fig. 1. The two plans of measurement.** *Left and middle, the probe's line at the five distances of one cloud, and at one cloud with one point-like partner. Right, for the three parameters, the scatter of 200 fits of each plan and the first-order standard error of the second (diamonds), in percent of the truth, and the share of fits whose interval of 1.96 standard errors holds the truth, which for the first plan is set by the bounds and is not a coverage.*

The two plans use the same number of shots, {a['detunings']} detunings from -6 to +6 widths of the line (full width at half maximum), and {5 * a['shots_a_detuning_of_a_unit']} shots at each detuning in all: {a['shots_a_detuning_of_a_unit'] * a['plans'][five]['curves'][0][2]:.0f} for each of the five curves of the first plan and {a['shots_a_detuning_of_a_unit'] * a['plans'][two]['curves'][0][2]:.0f} for each of the two of the second. The first puts the cloud's center at {', '.join(f'{c[1]:g}' for c in a['plans'][five]['curves'][:-1])} and {a['plans'][five]['curves'][-1][1]:g} units from the probe, the second the cloud's center at {a['plans'][two]['curves'][0][1]:g} units and the point at {a['plans'][two]['curves'][1][1]:g}. The cloud's rms size along each axis is {a['truth']['size']:g} unit and the jitter of the distance {a['truth']['jitter']:g} unit.

| parameter | five distances of one cloud: first-order standard deviation | scatter of the fits | truth within 1.96 standard deviations on | one cloud and one point: first-order standard deviation | scatter of the fits | truth within 1.96 standard deviations on |
|---|---|---|---|---|---|---|
{t}

The first-order standard deviations come from the inverse of the Fisher information of binomial counts at the true line, with the height and the offset of each curve free. The scatter is that of {f['draws']} fits to simulated counts for each plan, started near the truth, with wide bounds. The plan with the five distances of the cloud ends {f[five]['fits_on_a_bound']} of {f['draws']} fits on a bound, and the other {f[two]['fits_on_a_bound']}, so the scatter and the coverage of the first plan are set by the bounds and are not calibrated.

## Parameter sensitivity

- **In the first plan, at these shots, the size of the cloud and the jitter of the distance are not separated.** The jitter widens the cloud along the probe axis by {pct(math.hypot(a['truth']['size'], a['truth']['jitter']) / a['truth']['size'] - 1)}, and over the five distances the correlation of the size with the jitter is {a['plans'][five]['correlation_of_size_and_jitter']:.3f} and that of C with the size {a['plans'][five]['correlation_of_C_and_size']:.2f}. The correlations do not change with the number of shots. At these shots the first-order standard deviation of the jitter is {pct(a['plans'][five]['bars'][2])} of its value, where first order does not hold, and the median standard deviation of the fits is {pct(f[five]['median_bar'][2])}. Other jitters, other distances and other numbers of shots were not computed.
- **In this model, the second plan separates the three parameters at the same total shots.** Its first-order standard deviations are {pct(a['plans'][two]['bars'][0])}, {pct(a['plans'][two]['bars'][1])} and {pct(a['plans'][two]['bars'][2])}, equal to the scatter of the fits within their error, and the fits cover at the rates shown. The scatter of C is {pct(f[two]['scatter'][0])} against {pct(f[five]['scatter'][0])} in the first plan, a scatter that the bounds limit. The plans differ in their distances and in their shots per curve as well as in the partner, whose distance jitters as the cloud's center does, one jitter in the fit, at a known mean distance: the page does not isolate the partner's lack of size as the cause.
- **C here is in units of the width of the line and of the cloud's rms size along each axis.** A common fractional error e of the distances enters C as 6 e. With the center and the width free and each curve's distance known independently to 1 or 5 percent, the standard deviation of C of the plan with a point-like partner is {pct(fr['the same, each distance to 1%']['C'])} or {pct(fr['the same, each distance to 5%']['C'])} (below).
- **The point alone, with all the shots, reads C to {pct(a['point_alone']['bars'][0])} and the jitter to {pct(a['point_alone']['bars'][1])}**, at its known distance and with the center and the width of the line fixed. The cloud's line adds the cloud's size.

## Fixed model parameters

The standard deviations above are with the center and the width of the probe's own line known, and each distance exact. The center and the width are shared by the curves and can be freed, and each distance known only to a share:

| fixed or free | standard deviation of C | size of the cloud | jitter |
|---|---|---|---|
{chr(10).join(f"| {k.replace('the width held', 'the width fixed')} | {pct(v['C'])} | {pct(v['size'])} | {pct(v['jitter'])} |" for k, v in fr.items())}

These are the standard deviations of the plan of one cloud and one point-like partner. For the plan of five distances of one cloud, with the center and the width free, the jitter is not determined: its first-order standard deviation is many times its value and outside the range of a first-order reading. So at these shots, for this cloud and this jitter, the first plan does not give the jitter.

## Units

The shift at a distance of 4 units equals one width of the line, so one unit is (C/(hΓ))^(1/6)/4 for a coefficient C and a line of full width Γ at half maximum, and every result above is in these units. The page takes the shift as isotropic and as C/r^6 alone: a coefficient that depends on the angle to the quantization axis, and the exchange term C3/r^3 of a pair of states of different parity, are not modeled.

## Scope of the calculation

One truth, one number of shots, frozen atoms, the partner's distance jittering as the cloud's center does and each mean distance known, an isotropic shift, one excitation in the ensemble, which does not decay during the probe, no readout error, no drift of the line. The cloud's atoms closer than 0.4 unit to the probe are left out, the point's distance is floored at 0.3 unit, and an atom whose shift falls beyond the window of six widths adds only the tail of its line to it. The standard deviations of the first plan are first order and outside their range where they are large. A test of the same question on a system with exchange interaction, angle dependence or atom loss is not done.
"""
(HERE / "README.md").write_text(PAGE)
print(len(PAGE.split()), "words")
