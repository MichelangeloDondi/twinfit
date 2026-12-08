# Changes

Each version of the package carries the digest of its code and pages in `twinfit/version.py`, which `twinfit.version.check()` verifies, with the full list of what changed.

## 0.2.3

0.2.2 was stamped and not released, and 0.2.3 is released in its place, with what 0.2.2 holds.

- The legend of the figure of a model's effects, which `twinfit/log.py` draws, placed where the curves leave room, not over their tails. No result of the Monte Carlo studies moves, and their tables are keyed to this code.
- The page `docs/analyses/two-atoms` on the pair's full fine and Zeeman structure from `pairinteraction` 2.7.0: the published constants reproduced, the page's Monte Carlo study made again on that structure, 440 realizations, and a model selection over the magnetic field that tells a 1/R³ interaction from a 1/R⁶ one without the cloud's geometry, each with its success criteria fixed before its first realization.
- The first page, `twinfit/PAGE.md`, and the two-atom page in the standard terms of statistics: simulated realizations, Monte Carlo studies, false-positive and detection rates.

## 0.2.2

- A short first page for PyPI and the repository, `twinfit/PAGE.md`, with two figures in `docs/figures` and their program: what the package reports, why a missing effect biases a fit while it hides from its residuals, the method, an example, the measured rates, the installation, the use of AI and the citation. The long page of the package stays as its manual, `twinfit/README.md`.
- The DOI of every version on Zenodo in the citation file, the manual and the project's links, and the reason for Python 3.12 on the first pages.
- The page `docs/analyses/two-atoms` written again after two readings against the published letter whose constants it uses, and the contents of the repository on a page of their own, `docs/CONTENTS.md`.
- GitHub's check runs the five-minute example on Python 3.12, 3.13, 3.14 and 3.15.
- The code of 0.2.1 otherwise, and the tables of its counts unchanged: their digests read the code, which did not move.

## 0.2.1

- The kind of each proposal for the experiment is written under the key `kind_in_words`, where 0.2.0 and earlier wrote `his_kind`, and the table of those kinds is `proposals.KINDS_IN_WORDS`. Every reader of the package takes either key, so a proposals file written by an earlier version reads as before.
- The comments, docstrings and pages are rewritten without the words of the author's working process, and three slides of `RUBIDIUM.md` name the recorded traces in place of their author. The code of the package is that of 0.2.0 but for the key above, the words of the description of its rubidium example, and the words of one warning, one error message, one sentence of the report and the version history.
- The tables of the bench are keyed again to its code as it now stands, by a declared list that changes no counted number: the key above, read in two programs of the bench too, one dead pattern taken out, thirteen strings that print words, seventeen that lose a reference (thirteen refusals of the queue, one question set aside in `toy/scoreboard.py`, the error message of `twinfit/losses.py` and one sentence of the report of `twinfit/loop.py`, in its two places), and words in the comments and the descriptive strings of six files of values, where no value that is not a string moved. Of the thirteen strings that print words: in `toy/convergence.py` the colour key and the foot of a slide say "the recorded traces" (2), in `toy/draws.py` a refusal does (1), in `toy/noiseless.py` the refusal of a blind run on the recorded traces (2), four titles of slides and one foot (5) and the physics of the transit time in `EXPECTED` (1), in a program that does not ship, the page `RUBIDIUM.md` loses its clause on the third person (1), and in `twinfit/plane.py` a warning loses the name of a file that does not ship (1). `toy/draws.json`, `pointing.json`, `power.json`, `chosen.json`, `scoreboard.json` (its two digests), `gallery.json` and the 66 kept rows of `runs/` are keyed again, and each of these tables passes its own check. `broad.json`, `convergence.json`, `matrix.json` and `grouping.json`, and four tables that do not ship, keep the digests of the code that counted them, as at 0.2.0.
- Three worked analyses on synthetic data, in `docs/analyses/`: a count of the package against seven usual checks of the same residuals, an example on a published pair of Rydberg states, and which settings make the parameters of a line identifiable, `probe-line`.

## 0.2.0

Not released on PyPI.

- One module added, opt in, `twinfit/groups.py`: a covariate that the description marks `group = true` is read even where it takes two values, a numeric code of two groups of curves, such as two series of recordings. It changes no file that four of the counts ran, and the gallery's count, which reads every file of the package, was made again on the code of 0.2.0. Its own count is in [`docs/VALIDATION.md`](docs/VALIDATION.md).
- The code of 0.1.3 otherwise, and its counts: the criteria of [`docs/VALIDATION.md`](docs/VALIDATION.md) that are read come from the tables counted on that code, and C10, whose table was made at 0.1.1, is not read.
- Two public datasets, [`docs/ANALYSES.md`](docs/ANALYSES.md), each fitted against pass marks committed to git before the fits and draws that they mark, but for the SPARC mark of the inclination, which came after the real curves' fit, and with earlier analyses of both datasets before the marks, whose times no third party attests: the cavity ring-down spectra of four lines of CO2 in air of Zenodo record 7687926, set against their authors' own Table 2, and the rotation curves of twelve galaxies of SPARC, with four twins of 30 draws each, among them a negative control and a halo.
- The first page of the package: what it does, a figure, the installation, an example in Python and on the command line, and what it cannot do.
- A citation file with the author's ORCID, and a check of the five-minute example on GitHub at each push. Once a version is archived on Zenodo, the repository's page gives its DOI.

## 0.1.3

Not released on PyPI. The code of the report, its twin's seed, its chi functions and the shape of its proposals changed, and the report reads more: the shapes of the residuals by Fourier scans in two frames and on each side, by the Hilbert transform of the fitted curve and by a scan of wavelets, each curve predicted by the fit of the others, the chi functions in windows of position and in bands of the residual's value, and a twin of a noise correlated from sample to sample. Its counts are those that 0.2.0 carries.

## 0.1.2

Not released on PyPI. 0.1.1 with its pages and tutorials written again and the help of one command repaired.

## 0.1.1

Measured on synthetic curves of the author's own experiment, the real case of `python -m twinfit guide rubidium`, and on eleven synthetic projects of other fields.

## 0.1.0 and earlier

The entries of `twinfit/version.py` list what each changed.
