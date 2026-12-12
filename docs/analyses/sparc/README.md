# Twelve galaxies of SPARC: the package against a planted relation, a negative control and a halo

The curves are in [`../sparc-12`](../sparc-12/README.md). The programs that drew the simulated realizations, ran the fits and wrote this page from their output files are in the author's private analysis repository. They read paths of the author's machine and are not yet released here, so the tables cannot yet be regenerated from this repository alone ([`ROADMAP.md`](../../ROADMAP.md)).

**The curves.** The rotation curves of twelve disk galaxies of the SPARC database, F. Lelli, S. S. McGaugh and J. M. Schombert, SPARC: Mass Models for 175 Disk Galaxies with Spitzer Photometry and Accurate Rotation Curves, Astron. J. 152 (2016) 157, doi:10.3847/0004-6256/152/6/157, its files in Zenodo record 16284118 under CC BY 4.0, chosen from its 175 by the cuts of the program that made the project: the highest quality flag, an inclination of 30 degrees at least, no bulge and 15 points at least, then twelve at even steps of their luminosity, the faintest and the brightest among them. The first model is the gas and the stellar disk by Newtonian gravity, with one mass to light ratio Υ for every galaxy. **The literature.** S. S. McGaugh, F. Lelli and J. M. Schombert, Radial Acceleration Relation in Rotationally Supported Galaxies, Phys. Rev. Lett. 117 (2016) 201101, doi:10.1103/PhysRevLett.117.201101, held in its arXiv version 1609.05917. With Υ held at 0.50, it fits the radial acceleration relation g = g_bar / (1 - exp(-sqrt(g_bar / g†))) to 153 galaxies, at g† = 1.20 ± 0.02 (random) ± 0.24 (systematic) × 10^-10 m s^-2.

The twelve galaxies, as the project numbers them in the order of their luminosity, a number in the project and not a name, so that a blind run of it finds no analysis of them: g01 NGC3741, g02 UGC05721, g03 UGC06446, g04 UGC04278, g05 NGC5585, g06 ESO116-G012, g07 NGC7793, g08 UGC00128, g09 NGC3917, g10 NGC1090, g11 NGC5055, g12 UGC11455.

**The pass mark** was committed at 15:58:46 of 2026-11-25, before any draw, as commit 3de5b05 of the repository of keys of this work, the file `KEY.md` beside this page, its SHA-256 digest beginning `4a2bd172550fd28e`. That repository is local, so the time of its commit is not attested by a third party. It names three twins of 30 draws each, on seeds that no earlier twin used, each planting only what its description states: R plants the relation at g† = 1.2 × 10^-10 m s^-2, N plants nothing, and H plants an NFW halo for each galaxy. On each draw the package runs its loop with one term file, the relation with g† free. Each least count is the largest that a package at a stated rate reaches with probability 0.95 from the binomial law of 30 draws: the rate of mark 1 is that of 59 of 60 earlier draws of the package itself, of mark 2 that of a right bar, 0.9545, and of marks 3 and 4 those of the validation page.

## The marks

| mark | what is counted | the count | the mark | |
|---|---|---|---|---|
| 1 | R, the report: the misfit first in the wings | 30 of 30, at least 0.90 at 95 percent | at least 28 | met |
| 1 | R, the report: the wings along scale_length | 29 of 30, 0.97 ± 0.03 | at least 28 | met |
| 2 | R, the term kept and g† within two bars of 1.2 | 29 of 30, 0.97 ± 0.03 | at least 27 | met |
| 2 | R, Υ within two bars of 0.5 | 30 of 30, at least 0.90 at 95 percent | at least 27 | met |
| 3 | N, an answer beyond its twin, a false alarm | 3 of 30, 0.10 ± 0.05 | at most 5 | met |
| 4 | N, the term refused | 30 of 30, at least 0.90 at 95 percent | at least 29 | met |

The four marks of the pass mark are met, in 6 of these 6 counts. Mark 1 rests on the answer of 59 of 60 draws of the earlier twins, made before this pass mark, and the inclination's own mark below was fixed after the real curves' reduced chi square was known, since it tests that number. "The wings" is the package's own place: farther than two widths from the center of a curve, both read by the package from the fitted curve, here the outer radii of each galaxy.

## The specificity control, the halo

On the first model, the halo's draws give the same first answers as the relation's: the wings on 30 of 30, at least 0.90 at 95 percent, and the wings along scale_length on 30 of 30, at least 0.90 at 95 percent. So the report's first answers on the first model do not tell a halo from the relation, and the fourth twin below shows that the misfit after the term does not tell a halo from a relation with an unmodeled inclination either. The halo and the relation both add velocity at the outer radii, and on both the package reads the excess changing most along the scale length.

The loop keeps the relation's term on 30 of 30, at least 0.90 at 95 percent of the relation's draws and on 29 of 30, 0.97 ± 0.03 of the halo's, so that a term is kept does not tell them apart either. They part on what the term leaves. The relation's draws then leave an answer beyond their twin on 2 of 30, 0.07 ± 0.05, and a reduced chi square of 0.72 to 1.15. The halo's draws keep one on 29 of 30, 0.97 ± 0.03, at a reduced chi square of 30.8 to 34.3. So with the relation's term in, the package still finds a misfit beyond the twin on 29 of the halo's 30 draws, and on 2 of the relation's own. It tests no relation itself.

![The reduced chi square left by the relation's term on each draw of three twins, and on the real curves](sparc_chi2.png)

**Fig. 1. The reduced χ² of the relation's term.** Each point is one realization: the relation alone (R), the relation with each galaxy's curve scaled by its inclination (I), and an NFW halo (H). The dashed line is the real curves.

## The real curves

On the first model the report's first answers are "the wings" and "the wings along scale_length", as on both twins. The loop keeps the relation's term, which the halo's control shows to be no evidence for it. It reads g† = 1.139 ± 0.042 × 10^-10 m s^-2 and Υ = 0.358 ± 0.009, each bar the bar of the fit times the root of the reduced chi square, 24.0. Its twin covers them on 0.90 and 0.93 of its 30 sets. That twin draws no error of inclination: twin I, which draws one, holds the truth within two bars on 0 of its 30 draws for g† and 0 for Υ, so these bars hold only where the inclinations are right. The literature holds Υ at 0.50, where here it is free and reads lower, so the two values of g† are not one measurement. A reduced chi square of 24 after the term says that the relation with one Υ does not fit these curves to their stated errors. One explanation is the inclination of each galaxy, which the stated errors leave out and which scales its whole curve. A fourth twin tests it.

## The fourth twin, the inclination

Its own pass mark, the file `KEY_inclination.md` beside this page, was committed to the author's analysis repository at 22:14:38 of 2026-11-25, before any of its draws. Twin I plants the relation of R and scales each galaxy's whole curve by sin(i_true) / sin(i), with i_true drawn about the SPARC table's inclination with its stated error, as its description states. Its test was fixed in advance: the inclination alone accounts for the real curves' misfit if their 24.0 lies between the 2nd and the 29th of the 30 draws' reduced chi squares once the term is in.

Those 30 run from 1.56 to 68.2, the 2nd at 2.40 and the 29th at 48.1. The real 24.0 lies between them, so the real curves' misfit is consistent with the inclination alone at this size. The halo of twin H leaves 30.8 to 34.3, inside the same band. So the words of the pass mark, that the inclination then accounts for the misfit, are too strong: the test does not tell the inclination from a halo, and a band this wide is passed easily, so it says only that the inclination is not excluded. One draw of 30, whose term the twin refused, gives its reduced chi square from the fall of the criterion that the loop recorded. On this twin the loop keeps the term on 29 of 30, 0.97 ± 0.03, and g† lies within two bars of the fit of its truth on 0 of 30, at most 0.10 at 95 percent: under a scale of each curve that no term holds, the bar of the fit is no bar.

## What is missing

A term of each galaxy's scale, fitted on the real curves, and a reviewer's reading.
