# SPARC rotation curves and model discrimination in twelve galaxies

The curves are in [`../sparc-12`](../sparc-12/README.md). The programs that drew the simulated realizations, ran the fits and wrote this page from their output files are in my private repository. They read paths of my machine and are not yet released here, so the tables cannot yet be regenerated from this repository alone ([`ROADMAP.md`](../../ROADMAP.md)). The twin of a fit is the fitted model with its noise model, used as a simulator, which is a parametric bootstrap.

**The curves.** The rotation curves of twelve disk galaxies of the SPARC database, F. Lelli, S. S. McGaugh and J. M. Schombert, SPARC: Mass Models for 175 Disk Galaxies with Spitzer Photometry and Accurate Rotation Curves, Astron. J. 152 (2016) 157, doi:10.3847/0004-6256/152/6/157, its files in Zenodo record 16284118 under CC BY 4.0, chosen from its 175 by the cuts of the program that made the project: the highest quality flag, an inclination of 30 degrees at least, no bulge and 15 points at least, then twelve at even steps of their luminosity, the faintest and the brightest among them. The first model is the gas and the stellar disk by Newtonian gravity, with one mass to light ratio Υ for every galaxy. **The literature.** S. S. McGaugh, F. Lelli and J. M. Schombert, Radial Acceleration Relation in Rotationally Supported Galaxies, Phys. Rev. Lett. 117 (2016) 201101, doi:10.1103/PhysRevLett.117.201101, read in its arXiv version 1609.05917. With Υ fixed at 0.50, it fits the radial acceleration relation g = g_bar / (1 - exp(-sqrt(g_bar / g†))) to 153 galaxies, at g† = 1.20 ± 0.02 (random) ± 0.24 (systematic) × 10^-10 m s^-2.

The twelve galaxies, as the project numbers them in the order of their luminosity, a number in the project and not a name, so that a blind run of it finds no analysis of them: g01 NGC3741, g02 UGC05721, g03 UGC06446, g04 UGC04278, g05 NGC5585, g06 ESO116-G012, g07 NGC7793, g08 UGC00128, g09 NGC3917, g10 NGC1090, g11 NGC5055, g12 UGC11455.

**Pre-registration.** The pass criteria, the file [`KEY.md`](KEY.md) beside this page, were committed at 15:58 on 25 November 2026, before any realization. That is the time of a private repository, which no third party attests. The file is public and unchanged since 29 November 2026, and its SHA-256 digest begins `4a2bd172550fd28e`. It names three twins of 30 realizations each, on seeds that no earlier twin used, each injecting only what its description states: R injects the relation at g† = 1.2 × 10^-10 m s^-2, N injects nothing, and H injects an NFW halo for each galaxy. On each realization the package runs its refinement procedure with one term file, the relation with g† free. Each least count is the largest that a package at a stated rate reaches with probability 0.95 from the binomial distribution of 30 realizations: the rate of pass criterion 1 is that of 59 of 60 earlier realizations of the package itself, of pass criterion 2 the coverage of an interval of two correct standard deviations, 0.9545, and of pass criteria 3 and 4 those of the validation page.

## Evaluation criteria

| pass criterion | what is counted | the count | the threshold | |
|---|---|---|---|---|
| 1 | R, the report: the lack of fit first in the wings | 30 of 30, at least 0.90 at 95 percent | at least 28 | met |
| 1 | R, the report: the wings along scale_length | 29 of 30, 0.97 ± 0.03 | at least 28 | met |
| 2 | R, the term retained and g† within two standard deviations of 1.2 | 29 of 30, 0.97 ± 0.03 | at least 27 | met |
| 2 | R, Υ within two standard deviations of 0.5 | 30 of 30, at least 0.90 at 95 percent | at least 27 | met |
| 3 | N, a finding above its critical value, a false positive | 3 of 30, 0.10 ± 0.05 | at most 5 | met |
| 4 | N, the term rejected | 30 of 30, at least 0.90 at 95 percent | at least 29 | met |

The four pass criteria are met, in 6 of these 6 counts. Pass criterion 1 rests on the finding of 59 of 60 realizations of the earlier twins, made before these pass criteria, and the inclination's own pass criterion below was fixed after the real curves' reduced chi square was known, since it tests that number. "The wings" is the package's own place: farther than two widths from the center of a curve, both read by the package from the fitted curve, here the outer radii of each galaxy.

## Halo model as a specificity control

On the first model, the halo's realizations give the same first findings as the relation's: the wings on 30 of 30, at least 0.90 at 95 percent, and the wings along scale_length on 30 of 30, at least 0.90 at 95 percent. So the report's first findings on the first model do not distinguish a halo from the relation, and the fourth twin below shows that the lack of fit after the term does not distinguish a halo from a relation with an unmodeled inclination either. The halo and the relation both add velocity at the outer radii, and on both the package reads the excess changing most along the scale length.

The refinement procedure retains the relation's term on 30 of 30, at least 0.90 at 95 percent of the relation's realizations and on 29 of 30, 0.97 ± 0.03 of the halo's, so that a term is retained does not distinguish them either. They differ in what the term leaves. The relation's realizations then leave a finding above its critical value on 2 of 30, 0.07 ± 0.05, and a reduced chi square of 0.72 to 1.15. The halo's realizations leave one on 29 of 30, 0.97 ± 0.03, at a reduced chi square of 30.8 to 34.3. So with the relation's term in, the package still finds a lack of fit above the critical value on 29 of the halo's 30 realizations, and on 2 of the relation's own. It tests no relation itself.

![The reduced chi square left by the relation's term on each realization of three twins, and on the real curves](sparc_chi2.png)

**Fig. 1. The reduced χ² of the relation's term.** Each point is one realization: the relation alone (R), the relation with each galaxy's curve scaled by its inclination (I), and an NFW halo (H). The dashed line is the real curves.

## The real curves

On the first model the report's first findings are "the wings" and "the wings along scale_length", as on both twins. The refinement procedure retains the relation's term, which the halo's control shows to be no evidence for it. It reads g† = 1.139 ± 0.042 × 10^-10 m s^-2 and Υ = 0.358 ± 0.009, each the fit's standard deviation multiplied by the root of the reduced chi square, 24.0. Its twin covers them on 0.90 and 0.93 of its 30 simulated data sets. That twin simulates no error of inclination: twin I, which simulates one, covers the truth within two standard deviations on 0 of its 30 realizations for g† and 0 for Υ, so these standard deviations hold only where the inclinations are right. The literature fixes Υ at 0.50, where here it is free and reads lower, so the two values of g† are not one measurement. A reduced chi square of 24 after the term says that the relation with one Υ does not fit these curves to their stated errors. One explanation is the inclination of each galaxy, which the stated errors leave out and which scales its whole curve. A fourth twin tests it.

## Inclination uncertainty

Its own pass criterion, the file [`KEY_inclination.md`](KEY_inclination.md) beside this page, was committed at 22:14 on 25 November 2026, before any of its realizations, in a private repository, whose time no third party attests. The file is public and unchanged since 29 November 2026. Twin I injects the relation of R and scales each galaxy's whole curve by sin(i_true) / sin(i), with i_true sampled about the SPARC table's inclination with its stated error, as its description states. Its test was fixed in advance: the inclination alone accounts for the real curves' lack of fit if their 24.0 lies between the 2nd and the 29th of the 30 realizations' reduced chi squares once the term is in.

Those 30 run from 1.56 to 68.2, the 2nd at 2.40 and the 29th at 48.1. The real 24.0 lies between them, so the real curves' lack of fit is consistent with the inclination alone at this size. The halo of twin H leaves 30.8 to 34.3, inside the same band. So the words of the pass criterion, that the inclination then accounts for the lack of fit, are too strong: the test does not distinguish the inclination from a halo, and a band this wide is passed easily, so it says only that the inclination is not excluded. One realization of 30, whose term the twin rejected, gives its reduced chi square from the decrease of the Bayesian information criterion that the refinement procedure recorded. On this twin the refinement procedure retains the term on 29 of 30, 0.97 ± 0.03, and g† lies within two fitted standard deviations of its true value on 0 of 30, at most 0.10 at 95 percent: under a scale of each curve that no term models, the standard deviation of the fit is not a valid uncertainty.

## Limitations and missing inputs

A term of each galaxy's scale, fitted on the real curves, and a reviewer's reading.
