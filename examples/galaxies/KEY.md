# The pass mark of the SPARC counts of v0.2.0

Written by `runs/pages/sparc_key_020.py` of the analysis repository at 15:58 of 2026-11-25, and committed to git before any draw of the twins it marks. Nothing on this page is changed after the draws. A mark that is failed stays failed, and the page of the results says so.

## The data and the literature

- **The curves**: the rotation curves of twelve disk galaxies of the SPARC database, F. Lelli, S. S. McGaugh and J. M. Schombert, Astron. J. 152 (2016) 157, as `runs/pages/project_sparc.py` selects them and its first model fits them: the gas and the stellar disk by Newtonian gravity, one mass to light ratio Υ for every galaxy.
- **The literature value**: S. S. McGaugh, F. Lelli and J. M. Schombert, Phys. Rev. Lett. 117 (2016) 201101, read in its arXiv version 1609.05917, whose file has the SHA-256 digest beginning `80357e5b689f1ae7`. With Υ held at 0.50, they fit g† = 1.20 ± 0.02 (random) ± 0.24 (systematic) × 10^-10 m s^-2 to 153 galaxies. That is the relation g = g_bar / (1 - exp(-sqrt(g_bar / g†))).

## The three twins

Each twin keeps the twelve galaxies, their radii and their stated errors. Each draw takes the velocity from a truth plus a normal noise of the stated error of each point. Each twin plants only what its description states, and its description says that the stated errors are the whole noise. There are 30 draws a twin, with seeds that no earlier twin used.

| twin | its truth | seeds |
|---|---|---|
| R, the relation | the relation above at g† = 1.2 × 10^-10 m s^-2 and Υ = 0.5 | 101 to 130 |
| N, the negative control | the first model itself at Υ = 0.5, nothing planted | 201 to 230 |
| H, the specificity control | an NFW halo for each galaxy beside the baryons at Υ = 0.5, its V200 = 100 km/s (L / 10^10 L☉)^(1/4) from the galaxy's luminosity at 3.6 um, its concentration 10, and r200 = V200 / (10 H0) at H0 = 70 km/s/Mpc | 301 to 330 |

On every draw, and on the real curves, the package runs its loop with one term file, the relation above with g† free. The loop is `--n 1 --sets 30`, on the frozen package of the release, through the queue. Its report on the first model is read before the term, and the term is then kept or refused by the records.

## The marks

The least counts below are the largest a right package reaches with probability 0.95 or more, from the binomial law of 30 draws.

1. **R, the report**: the first answer to where the model misses is "the wings", the package's place beyond two widths of a curve's centre, here its outer radii. The first answer to the setting along which that changes is "the wings along scale_length", the answer of 59 of the 60 draws of the earlier twins. That is at least 28 of 30 for each.
2. **R, the value**: the term is kept, and g† lies within two bars of the fit from 1.2 × 10^-10 m s^-2, on at least 27 of 30. The same is required of Υ from 0.5.
3. **N, the report**: an answer beyond its twin on at most 5 of 30, from the package's false alarm on a right model, 0.0815 of the draws of criterion C5 of its validation page.
4. **N, the term**: refused on at least 29 of 30, from criterion C6, which refused an absent term on every one of its 400 draws.
5. **H against R, no mark, measured**: the share of H's draws whose first answers equal R's most frequent ones. If they agree on more than half, the page says that these answers do not tell an NFW halo from the relation. The share of draws on which an answer stays beyond the twin once the term is in is given for both. The term was made for R, so its misfit on H is the place where the two can part.
6. **The real curves, no mark**: g† and Υ with their bars, the twin's coverage and bias beside them, and the literature value beside those. Υ is free here, while the literature holds it at 0.50, so the two are compared with that said.

Each mark is counted k of 30, with its standard error, on the page of the results.
