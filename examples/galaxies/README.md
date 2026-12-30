# Rotation curves of galaxies

Twinfit is not limited to spectra. As a test in another field I took twelve rotation curves of disk galaxies from the public SPARC database. The visible gas and stars do not account for them, a well-known case of an incomplete model.

![Twelve rotation curves with the visible matter and with the acceleration relation](curves.png)

**Figure 1.** *The twelve curves. Measured rotation velocities (gray), the visible gas and stars under Newtonian gravity (orange) and the empirical acceleration relation (blue), each fitted to the twelve galaxies at once.*

The report on the visible matter alone puts the misfit in the outer radii and finds that it changes along the size of the disk. The physics then offers two candidates: an extended dark halo, or the empirical relation between the visible and the observed acceleration found by McGaugh, Lelli and Schombert. I gave Twinfit the relation as a term.

It improves the fit greatly and is retained, with a stellar mass-to-light ratio of 0.358 ± 0.009 and an acceleration scale of (1.139 ± 0.042) × 10⁻¹⁰ m/s². The published scale is 1.20 × 10⁻¹⁰ m/s², at a ratio fixed to 0.50, so the two numbers are not one measurement. The reduced χ² of this fit is still 24, and the uncertainties are scaled by its root.

![The misfit left on simulated curves of three kinds, and on the measured ones](simulations.png)

**Figure 2.** *What the relation leaves on simulated curves. Thirty simulated sets of the twelve galaxies for each of three truths: the relation, the relation with each inclination wrong by its stated error, and a dark halo. The relation was rejected on one halo set, which is not drawn.*

If the relation and the stated errors were right, the misfit would be near one. The stated errors leave out the error in the inclination of each galaxy. That error alone produces misfits as large as the measured one, and a halo gives slightly larger ones. This test therefore does not distinguish the two. Neither does the report on the visible matter alone, whose first findings are the same for a halo and for the relation.

A term can be retained and still describe the wrong physics. The relation is retained on 29 of the 30 sets simulated with a halo, and only the remaining misfit shows the error. An error that no term describes also spoils the uncertainties. With wrong inclinations, the acceleration scale lies within two standard deviations of its true value on none of the 30 sets.

## The criteria, fixed in advance

I wrote [the criteria](KEY.md) before the simulations, and [that of the inclination](KEY_inclination.md) after the misfit of the measured curves was known, since it tests that number. They were committed on 25 November 2026 to a private repository, whose dates cannot be verified by others, and are public and unchanged since 29 November.

All were met. With the relation in the simulated curves, the report names the outer radii first on 30 of 30 sets and their change along the disk size on 29. The term is kept with its scale within two standard deviations on 29, and the mass-to-light ratio on 30. With nothing missing, the report raises a false alarm on 3 of 30 and the term is rejected on all 30. The measured misfit of 24 lies inside the range of the inclination study, from 2.4 to 48 once its lowest and highest set are left out. That range is wide, so this last test is easy to pass.

## Data and programs

The curves are in [`project/`](project/README.md), a Twinfit project that can be run as it is. They come from F. Lelli, S. S. McGaugh and J. M. Schombert, *Astron. J.* **152**, 157 (2016), [doi:10.3847/0004-6256/152/6/157](https://doi.org/10.3847/0004-6256/152/6/157), Zenodo record 16284118 (CC BY 4.0). The relation is from S. S. McGaugh, F. Lelli and J. M. Schombert, *Phys. Rev. Lett.* **117**, 201101 (2016), [doi:10.1103/PhysRevLett.117.201101](https://doi.org/10.1103/PhysRevLett.117.201101). I kept the galaxies of the best quality with an inclination above 30°, no bulge and at least 15 points, and took twelve at even steps of their luminosity.

`python make_figures.py` fits the measured curves again and draws both figures. The simulated sets of Fig. 2 are read from [`results.json`](results.json): the programs that made them read paths of my computer and are not released yet.
