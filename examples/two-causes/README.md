# One linewidth with two causes

A spectral line in a vapor cell is wider than its natural width. Collisions between the atoms broaden it in proportion to their density, which is called self-broadening. A foreign gas that has entered the cell broadens it equally at every density of the atoms. This example shows when Twinfit can separate the two causes.

![Linewidth against density for one density and for three, and the residuals of the fits](causes.png)

**Figure 1.** *Two causes of one broadening. (a) Linewidth of three simulated spectra at one density, displaced horizontally, with the fits of self-broadening (blue) and of broadening by a foreign gas (orange, dashed). Both agree with the data. (b) Linewidth at three densities. Only the fit with both causes (black) agrees. (c) Residuals of the spectrum at the highest density after the three fits of (b), averaged over 1 MHz. The standard errors in (a) and (b) are smaller than the points.*

```bash
python two_causes.py run        # writes three projects into runs/ and compares the causes in each, about ten seconds
python two_causes.py figure     # draws the figure
python calibration.py run       # the four projects of Fig. 2, about half a minute
python calibration.py figure
```

Each project has three spectra and a first model with the natural width alone. The candidate causes are self-broadening, broadening by a foreign gas and the frequency noise of the laser, each with the size expected from the experiment. `python -m twinfit turn DIR` fits the candidates alone and together, and writes the result to `runs/*/turns/page.md`.

## One density

Either cause describes the spectra (Fig. 1a), and the report of the comparison states:

> One of self-broadening and broadening by a foreign gas is needed: if both are left out, no set of the other causes describes the curves as well. The curves do not show which one is present.

## Three densities

Both causes are needed (Fig. 1b). The fitted widths are 0.5942 ± 0.0059 MHz for the self-broadening at a density of 1 and 0.4050 ± 0.0073 MHz for the foreign gas. The true ones are 0.6 and 0.4 MHz.

## Self-broadening omitted from the list

With the foreign gas alone χ² is 11,654 for 1,493 degrees of freedom (Fig. 1c, orange), and the report states that an effect is missing:

> This χ² lies 10,200 above the noise. An effect is missing from the list, or the noise is not as stated. Any of the proposed causes can stand for a part of a missing effect.

At one density no analysis can do better than the first answer. The design of the experiment separates the two causes, here with a second density.

## A drift of the frequency axis

Twinfit takes the frequency axis as it is given. In this test a foreign gas broadens the line, and there is no self-broadening. The scale of the recorded axis drifts from 2% too small in the first of six scans to 2% too large in the last ([`calibration.py`](calibration.py)).

![Linewidth against density for two orders of the scans, and against the number of the scan](calibration.png)

**Figure 2.** *A drift of the frequency axis without self-broadening. (a) Linewidth of six simulated spectra if the density rises from scan to scan, with the joint fit of self-broadening and a foreign gas (orange). The dashed line is the true width. (b) The same spectra if the densities are taken in a balanced order. (c) The linewidths in the order of the scans, with the drift of the axis (gray).*

If the density rises from scan to scan, the error of the axis rises with it (Fig. 2a). The comparison then reports self-broadening as needed although none is present, with a width of 0.0950 ± 0.0045 MHz at a density of 1. This is 21 standard errors from zero, and the reduced χ² is 1.02. These spectra alone do not contain the information that the axis is wrong.

If the densities are taken in a balanced order, the error no longer follows the density (Fig. 2b). No set of the causes describes the spectra, and the report states that an effect is missing.

With the drift on the list of causes, the comparison identifies it in the balanced order and gives 2.07 ± 0.10% for the error of 2% in the last scan. If the density rises from scan to scan, the report states what the data leave open:

> One of self-broadening and a drift of the frequency axis is needed: if both are left out, no set of the other causes describes the curves as well. The curves do not show which one is present.

The order of the scans is therefore a part of the design of the experiment. A balanced order shows such a drift, and a frequency reference in every scan measures it. The errors of the calibration belong on the list of causes.
