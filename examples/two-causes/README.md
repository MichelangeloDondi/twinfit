# One linewidth with two causes

A spectral line in a vapor cell is wider than its natural width. Collisions between the atoms broaden it in proportion to the density, and a foreign gas that has entered the cell broadens it equally at every density. This example shows when Twinfit can separate the two causes.

![Linewidth against density for one density and for three, and the residuals of the fits](causes.png)

**Figure 1.** *Two causes of one broadening. (a) Linewidth of three simulated spectra at one density, displaced horizontally, with the fits of collisions (blue) and of a foreign gas (orange, dashed). Both agree with the data. (b) Linewidth at three densities. Only the fit with both causes (black) agrees. (c) Residuals of the spectrum at the highest density after the three fits of (b), averaged over 1 MHz. The standard errors in (a) and (b) are smaller than the points.*

```bash
python two_causes.py run        # writes three projects into runs/ and compares the causes in each, about ten seconds
python two_causes.py figure     # draws the figure
```

Each project has three spectra and a first model with the natural width alone. The candidate causes are the collisions, the foreign gas and the frequency noise of the laser, each with the size expected from the experiment. `python -m twinfit turn DIR` fits the candidates alone and together, and writes the result to `runs/*/turns/page.md`.

## One density

Either cause describes the spectra (Fig. 1a), and the page of the comparison reports this:

> One of collisions between the atoms and a foreign gas in the cell is needed: if both are left out, no set of the other causes describes the curves as well. The curves do not show which one is present.

## Three densities

Both causes are needed (Fig. 1b). The fitted widths are 0.5942 ± 0.0059 MHz for the collisions at a density of 1 and 0.4050 ± 0.0073 MHz for the gas. The true ones are 0.6 and 0.4 MHz.

## The collisions left off the list

With the gas alone χ² is 11,654 for 1493 degrees of freedom (Fig. 1c, orange), and the page reports a missing effect:

> This χ² lies 10,200 above the noise. An effect is missing from the list, or the noise is not as stated. Any of the proposed causes can stand for a part of a missing effect.

At one density no analysis can do better than the first answer. The design of the experiment separates the two causes, here with a second density.
