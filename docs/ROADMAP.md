# Roadmap

The current release is 0.2.6. The parts of its code that the Monte Carlo studies use are those of 0.1.3, on which the rates of [`VALIDATION.md`](VALIDATION.md) were estimated, and 0.2.0 added an optional reading of grouping covariates. Commands are run from the root of the repository, with Python 3.12 or later.

## Next versions

| version | content | acceptance criteria |
|---|---|---|
| 0.3.0 | Recorded data without the toy model: a model written as a formula where one line suffices, any number of curves, bootstrap realizations drawn with the noise of real detectors (correlated samples, counted events), a run of seconds on ten curves, installation on Windows | the clock example of [`EXAMPLES.md`](../twinfit/EXAMPLES.md) with twenty curves in under a minute on a laptop, the coverage of the standard errors (criterion C7) held under correlated and under counted noise, and two public datasets of other fields analyzed from their files alone |
| 0.4.0 | Bounds on the global parameters before the missing term is identified, within a declared class of terms, and an AI agent in the researcher's place, validated by blind runs | a criterion on the coverage of the bound (C12), fixed in advance and met, and blind runs scored on realizations of known truth |
| 1.0 | Stable files, commands and pages, a paper, a documentation site | a paper submitted and three analyses by other researchers |

## Open technical work

**A statistic for a broadening of the whole line.** For a global parameter $p$, let $a_k$ be the whitened derivative of the mean with respect to $p$ on curve $k$, with the curve's own parameters projected out, and $r_k$ its whitened residuals. Then $w_k = a_k \cdot a_k$, and $e_k = a_k \cdot r_k / w_k$ is the change of $p$ that curve $k$ asks on its own. Along a numeric control parameter $s$, with $z_k = s_k - \bar{s}$:

$$S_{p,s} = \frac{\left|\sum_k z_k w_k e_k\right|}{\sqrt{\sum_k z_k^2 w_k}}, \qquad C_p = \sum_k w_k \left(e_k - \bar{e}\right)^2, \qquad \bar{e} = \frac{\sum_k w_k e_k}{\sum_k w_k}.$$

At first order $S_{p,s}$ is a standard normal variable and $C_p$ a χ² variable with one degree of freedom fewer than the curves, and each is compared with its 95th percentile over the bootstrap. In the study of `toy/broad.py`, table `toy/broad.json`, $S$ along the temperature and $C$ of the width each detect the collisional term on 100 of 100 realizations, but on true models one of them or the report exceeds its critical value on 0.300 ± 0.032 of 200 realizations, above the bound of 0.12 of criterion C5c. The statistic is therefore not part of the report.

**The number of bootstrap realizations.** The default is 30. At version 0.1.0, before the bootstrap drew its seed from the data, the false-positive rate on 250 true models was 0.188 ± 0.025 at 30 bootstrap realizations and 0.076 ± 0.017 at 100, with the same location rate on 50 realizations. Since 0.1.3 the rate at 30 is 0.080 ± 0.017. A different default makes the tables of the studies stale.

## Known issues

- `python -m twinfit terms` omits `exponential_width` from its table of terms, although the term exists. The repair, about an hour of work and the first step for a successor: add its entry to the docstring of `twinfit/mechanisms.py`, between `lorentzian_width` and `pedestal(stretch)`, add a test that every named term is in the table, move the version number by rule 1 below, run `python -m twinfit.tutorial --write` and `--check`, and stamp the version with `python -m twinfit.version --stamp`. The gallery's study then reports its table as made from other files and is run again on the same seeds, by rule 2.
- The programs that built the CO2 and SPARC projects of [`ANALYSES.md`](ANALYSES.md) from the public data, ran their fits and wrote their pages are in the author's private analysis repository, and read paths of the author's machine. Released here with a test run, they would make those tables reproducible from this repository.
- The criteria C6 and C7 are rates on synthetic data, but the study that estimates them, `toy/chosen.py`, also runs on the author's recorded traces, which are not public. At a new version it cannot be run again outside the author's machine, and `tools/met.py` then reports C6 and C7 as not met. A version that reads them from the last estimate made with the traces, or estimates them on the synthetic project of `python -m twinfit example rubidium DIR`, removes this limit.

## Rules for a new version

1. Every change under `twinfit/` is a new version number: `twinfit/version.py` records a digest of every `.py`, `.md`, `.json`, `.toml`, `.txt` and `.csv` file of the package but itself, and `twinfit.version.check()` refuses a package whose digest differs. A repair of pages or a small change of code is a new patch version, as 0.2.2 to 0.2.5 were, and a change of the method a new minor version.
2. A Monte Carlo study is run again after a change of the code it uses, by `python toy/count.py PROGRAM`. `toy/gallery_count.py` hashes the bytes of the package, so any change makes its table stale. The other studies ignore comments and docstrings. Their checks compare syntax trees, which differ between Python versions, so they pass on Python 3.14 only.
3. A version closes when every table is estimated again, `release` in `toy/thresholds.toml` names it, and `python docs/validation.py` has written [`VALIDATION.md`](VALIDATION.md): `tools/met.py` reads a table made at another version as meeting no criterion.

## Out of scope

- The author's measurement on the two-photon line of rubidium from 5S to 6S, whose traces are private, and the quantities it determines: the self-broadening coefficient, the differential polarizability of the two levels, the beam waist and the efficiency of the retroreflection.
- A claim that twinfit outperforms standard practice. The size-matched comparison with seven standard residual tests, [`analyses/checks`](analyses/checks/README.md), met two of its four criteria, partly met a third, and licenses no such claim.
