# Changes

Each version records a digest of the package in `twinfit/version.py`, which `twinfit.version.check()` verifies, with the full list of its changes. The rates of [`docs/VALIDATION.md`](docs/VALIDATION.md) were estimated on the code of 0.1.3, which no later version changes in the parts that the Monte Carlo studies use.

## 0.2.7

0.2.7 includes the changes of 0.2.2 to 0.2.6, which were not released on PyPI, except the analysis of a Rydberg pair and the first page's example on it.

- The first page describes the package alone, says that its example prints the less common of two answers, and that a term is kept only when its fit ends inside its bounds.
- The analysis of a Rydberg pair, `docs/analyses/two-atoms`, which 0.2.1 included and the entries 0.2.1 and 0.2.3 to 0.2.6 describe, is not part of this version: it is under revision, to compare its second-order treatment of the pair with the exact pair basis at short distances. Its results, those of the page in 0.2.1 on PyPI included, and the claims of those entries that rest on it, such as the selection between 1/R³ and 1/R⁶ interactions, are withdrawn with it.
- The probe-line page gives the first-order bars of its first plan, states that its partner shares the jitter of the cloud's center and that its two plans differ in more than the partner, and gives its units in a general form, without a published pair.
- The first page says that the familywise critical value is set for a false-positive rate of 5 percent, measured at 5 to 9 percent on seven kinds of null simulations and at 7 to 10 percent on the five right models of a simulated vapor-cell line.

## 0.2.6

Not released on PyPI.

- The first page for PyPI, `twinfit/PAGE.md`, is the repository's README: its status, an example on a published Rydberg pair (withdrawn in 0.2.7), numbered figures with their captions, and the false-positive rates after a Bonferroni correction.
- The two-atom page gives the pair's computed C₆ beside the PRL's, and how the study was run in a last section (withdrawn in 0.2.7).

## 0.2.5

Not released on PyPI.

- The first page states how the location rate is scored and its chance level, and the manual gives the range of the coverage readings.

## 0.2.4

Not released on PyPI.

- The manual, the hand-over page and the first page rewritten with each result and its limits first, and the public pages of the repository with them: the roadmap, the design decisions, the analyses, the validation, the comparison with standard residual tests and the bus test.
- Everything listed under 0.2.3: the two-atom page on the full structure of a published Rydberg pair, with its Monte Carlo study and its model selection (withdrawn in 0.2.7), and the first page for PyPI.
- The code of 0.2.3, and the tables of the Monte Carlo studies unchanged.

## 0.2.3

Not released on PyPI. It includes the changes of 0.2.2, which was not released either.

- A short first page for PyPI and the repository, `twinfit/PAGE.md`, with its two figures in `docs/figures`. The long page stays as the manual, `twinfit/README.md`.
- The first page and the analysis pages written in the standard terms of statistics: realizations, Monte Carlo studies, false-positive and detection rates.
- `docs/analyses/two-atoms` computed on the full fine and Zeeman structure of a published pair of Rydberg states with `pairinteraction` 2.7.0, with a Monte Carlo study of 440 realizations and a model selection between 1/R³ and 1/R⁶ interactions over the magnetic field, each with criteria fixed before its first realization (withdrawn in 0.2.7).
- The legend of the figure of a model's effects, drawn by `twinfit/log.py`, no longer covers the curves.
- The concept DOI, which covers every version, in the citation file, and GitHub's check of the five-minute example on Python 3.12, 3.13, 3.14 and 3.15.

## 0.2.2

Not released on PyPI. Its changes are listed under 0.2.3.

## 0.2.1

- The kind of each proposal for the experiment is written under the key `kind_in_words`, formerly `his_kind`. Files written by earlier versions are read as before.
- Pages no longer refer to the author's working notes. Some comments in the code and in `twinfit/version.py` still cite them by number, as [`DECISIONS.md`](docs/DECISIONS.md) says. No estimated rate changed.
- Three worked analyses on synthetic data in `docs/analyses/`: a comparison with seven standard residual tests, an example on a published pair of Rydberg states (withdrawn in 0.2.7), and the identifiability of the parameters of a probe line.

## 0.2.0

Not released on PyPI.

- An optional module, `twinfit/groups.py`, reads a covariate marked `group = true` even where it takes two values, for instance two series of recordings.
- Two public datasets in [`docs/ANALYSES.md`](docs/ANALYSES.md): cavity ring-down spectra of four lines of CO2 and the rotation curves of twelve galaxies.
- A citation file and a check of the five-minute example on GitHub at each push.

## 0.1.3 and earlier

0.1.3, not released on PyPI, is the code on which the rates were estimated. It added to the report Fourier scans of the residuals in two frames, the Hilbert transform of the fitted curve, a wavelet scan, the prediction of each curve by a fit of the others, χ functions in windows of position and in bands of the residual's value, and a bootstrap with noise correlated between samples, and it drew the bootstrap's seed from the data. 0.1.1 was the first version measured on synthetic curves of the author's experiment and on eleven projects of other fields. 0.1.2 was not released on PyPI. The entries of `twinfit/version.py` list what each version changed.
