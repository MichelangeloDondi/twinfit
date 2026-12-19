# Changes

Each version records a digest of the package in `twinfit/version.py`, which `twinfit.version.check()` verifies, with the full list of its changes. The rates of [`docs/VALIDATION.md`](docs/VALIDATION.md) were estimated on the code of 0.1.3, and those of the comparison with the standard tests on the code of 0.2.0. 0.2.8 changed the fit, which the Monte Carlo studies use, in the cases that its entry describes, and the studies were not run again on it.

## 0.2.12

0.2.12 changes the fit where the data leave a direction of the parameters unfixed.

- A shared parameter that such a direction moves, at first order or through the curvature of the model, gets no standard deviation, whatever the origin of the parameter values. In y = (a + b) x + c + 0.01 b with a and b near zero, and in y = (a + b) x + c + k b² at b = 0, versions 0.2.8 to 0.2.11 gave c the standard deviation of the combination that the data fix. [`docs/NUMERICS.md`](docs/NUMERICS.md) describes the repair, and two tests of `tests/test_fit.py` check both cases and their controls.
- The first page says more plainly what the inference rests on.
- [`docs/LIMITS.md`](docs/LIMITS.md) gives the share of false positives that the number of simulated data sets alone produces, computed by [`docs/threshold_size.py`](docs/threshold_size.py).
- The tables of the Monte Carlo studies are those of 0.2.8, and the number of the release that they carry is 0.2.12.

## 0.2.11

0.2.11 has the fit of 0.2.8. It changes pages and a few printed words.

- The first page opens on what Twinfit is for: where a fitted model falls short, read from the data, and tests of the physical terms proposed to fix it. The page that PyPI shows follows it.
- PyPI, the citation file and the manual describe the package in the same words.
- The pages of the bus test are back in [`docs/BUS_TEST.md`](docs/BUS_TEST.md) and [`docs/BUS_TEST_BRIEF.md`](docs/BUS_TEST_BRIEF.md).
- The tutorial's section on agents says that it needs a coding agent, and a printed table and a figure no longer call an uncertainty honest.
- The tables of the Monte Carlo studies are those of 0.2.8, and the number of the release that they carry is 0.2.11.

## 0.2.10

0.2.10 has the code of 0.2.8. It changes pages.

- The first page gives the critical value of the report on the recorded spectra as the 95th percentile of the largest statistic over the simulated data sets, which is how it is computed.
- It links the design study of [`docs/analyses/probe-line`](docs/analyses/probe-line/README.md), whose page now names the van der Waals interaction and states that the stored excitation does not decay during the probe.
- Its long sentences are split, and its line on the hollow-core fiber says that the conveyor belt was built to transport the atoms into the fiber.
- The pages of the bus test, whose runs were made on 0.1.0 and 0.1.1rc1, are no longer in the repository. The tag v0.2.9 holds them.
- The second line of `toy/DERIVATION.md` says that the page is an independent derivation, made to check the code of the model.
- A comment of `pyproject.toml` spells license as the pages do.
- The tables of the Monte Carlo studies are those of 0.2.8, and the number of the release that they carry is 0.2.10.

## 0.2.9

0.2.9 has the code of 0.2.8. It changes pages, and one line of a test that reads the first page.

- The first page is shorter. It opens on eight recorded spectra and on what the report finds in them, then gives the method, one example and three results on simulated data. The page that PyPI shows follows it.
- The conditions under which those results hold, what is not validated and the known weak points of the fit are on [`docs/LIMITS.md`](docs/LIMITS.md), and the numerical checks of the fit are in full on [`docs/NUMERICS.md`](docs/NUMERICS.md). Both stood on the first page of 0.2.8.
- Step 7 of the protocol of the agent asks a subagent to challenge the refinement. The step is the same, in plainer words.
- In `tests/test_fit.py`, the test of the example of the first page finds it wherever its section stands, and one step of the continuous integration has a new name. No test of the fit changed.
- The tables of the Monte Carlo studies are those of 0.2.8, and the number of the release that they carry is 0.2.9.

## 0.2.8

0.2.8 changes the fit. It gives no standard deviation to a parameter that the data do not determine, and it does not report convergence where the search has not reached a minimum. The first fault is in each version from 0.0.7 to 0.2.7, among them the 0.0.7, 0.1.1 and 0.2.1 that PyPI holds. PyPI also holds 0.1.0, which was not run. Use 0.2.8 in the place of each. Several of the cases below were found with test problems built to be ill-conditioned.

**Parameters that the data do not determine**

- A shared parameter has no standard deviation when a change of it is compensated by the parameters fitted separately for each curve, or by a parameter that stands at a bound and may move inward. On three simulated Lorentzian lines of half width w + b_k, with w shared, each b_k bounded below by zero, and a noise of 0.01, the fit returned w = 0.99713 ± 0.00326 with one b_k at zero, while lowering w by 0.8 and raising every b_k by 0.8 changes χ² by about 1e-13. The fit now reports that w is not told apart from the b of each curve, `Fit.no_bar` gives the reason and `Fit.interchangeable` names those parameters. `Fit.unchanged_between` gives the interval of w over which χ² was evaluated unchanged, a set of evaluated values and not a confidence interval. The value returned for such a parameter is the point at which the search stopped, which can be its starting value. It is not an estimate.
- Shared parameters that enter the model only through their sum, as a1 and a2 in (a1 + a2) x, have no standard deviation, where the inverse of a singular matrix gave them a finite one, and `Fit.aliased` names each such pair. On three curves of 100 + (a1 + a2) x + h/(1 + x²), a1 and a2 are named in each of the 171 fits that converge, with the degrees of freedom of the problem and the standard deviation of h to 1%.
- A parameter has no standard deviation where a change of the parameters that raises χ² by at most 1/4 moves it farther than half of that standard deviation, however small its share of the change. In y = (a + b) x + εb + c, the curve is unchanged by (a, b, c) → (a + t, b - t, c + εt), so the data determine a + b and c + εb, and c only where ε = 0. The fit moves along each combination that the data do not determine, by up to 4096 times the size of its parameters or to the first bound, fits the other parameters again, and withholds the standard deviation of a parameter that moves farther than half of it while χ² stays within 1/4 of its minimum. With ε from 1e-10 to 1e-7 it withholds the standard deviation of c in 128 fits of 128, and at ε = 0 it keeps it. A parameter that the largest move takes less far keeps its standard deviation: at ε = 1e-10 and a noise of 1e-5, the move takes c by at most 0.33 of it, in 12 fits of 12.
- Each combination of the parameters is compared with the rounding error of the finite-difference derivatives of the parameters that enter it. For two Lorentzian heights whose widths differ by 1e-6 to 3e-5, beside a slope that a slope of each curve compensates, 148 of the 151 fits that converge give a height the standard deviation of the linear least-squares problem, to 1%, and 3 give none. `Fit.unresolved` names a parameter whose standard deviation is withheld because a combination that the data do not determine holds a share of it.
- The degrees of freedom of a fit, `Fit.dof`, are the number of samples less the rank of the derivatives with respect to the fitted parameters. The Bayesian information criterion by which the model-refinement loop retains a term uses this count, and so does the χ² that the report gives.
- When a parameter stands at a bound, the standard deviations of the other parameters are those of the fit with it fixed there. `Fit.sd_released` gives each once more with every parameter at a bound free, and is infinite where the parameter is then not determined. The example: a width that a reference curve determines to 0.0033, beside two curves 1000 times more precise whose extra widths are zero in truth and bounded below by zero. On noise seeds 0 to 19, 12 fits end with the extra widths above zero and return 0.0033, and 8 end with an extra width at zero and return 3.3e-6, with 0.0033 in `Fit.sd_released`.
- The parametric bootstrap, `twin.admission`, counts the simulated data sets on which a parameter has no standard deviation because the data do not determine it, in `without_a_bar_off_a_bound_on`, apart from those on which it is held at a bound, in `held_at_a_bound_on`, and names each cause.

**The search**

- The finite-difference step of a derivative stays inside the bounds of its parameter, in `fit` and in `plane_fit`, and a fit with bounds does not evaluate the model outside them. A step whose two evaluations differ by rounding alone is enlarged by factors of 100, at most six times and inside the bounds, and the larger step is used only where its derivative agrees with that of the step before. `plane_fit` under a law of the variance does not enlarge its step.
- Before it reports convergence, the fit moves the parameters along each combination that the rank of its derivatives left out, by 1/256 to 4096 times their size and both ways, and goes on from a lower point where it finds one. It takes the derivatives again with a doubled step, and reports nonconvergence where they change by more than a tenth of their length. The fit of y = (a + b) x from a = b = 0.5 on 30 points had stopped at a χ² of 407 530, against 17.27 at the least-squares minimum.
- The fit of a model with a compensation converges. On 200 noise seeds of the example of the three lines it converges each time and reports each time that w is not determined, and so on 20 seeds in each of 14 units of the abscissa and of the widths, from 1e-9 to 1e15. On 108 exact compensations, a shared parameter that adds to a parameter of each curve inside an offset, a slope or an exponent, it converges on the 108, with no standard deviation and the right degrees of freedom. On 240 and on 200 simulated problems in which the parameters of each curve nearly replace a shared one, it converges on 198 and on 143.
- A parameter of a curve at a bound is held there by the slope of χ², as the shared parameters already were, where the sign of the whole unconstrained step had held it.
- A fit refused at its start names its cause: the model gives no number one derivative step away, or the step is wider than the region where the parameter acts.

**Noise**

- A record refuses an infinite standard deviation and a noise correlation that is not a real number in 0 ≤ φ < 1. `Fit.correlated` and the report state when a curve declares a correlated noise. The declared correlation enters the simulations and not the fit, so the standard deviations are those of independent samples: 0.100 for the mean of 100 samples of unit noise at φ = 0.9, where the mean scatters by 0.415.

**Pages and examples**

- The pages of the package are in the terms of the statistical literature and in the first person. The twin is defined once on each page as a parametric bootstrap. The words that the reports print and the names of the API did not change. The five pre-registered pages of `docs/analyses`, its files `KEY*.md`, are unchanged byte for byte.
- [`twinfit/EXAMPLES.md`](twinfit/EXAMPLES.md) is made again from a run of its eleven examples on the code of 16 December 2026, before the last changes of the fit. 30 of its 81 critical values are larger than the page gave, by a factor of 1.36 at most, and no finding above a critical value, no retained model and no term of the page changes.
- The first page shows which parameters the data determine on one example, states the rule by which the loop retains a term, and installs with `python -m pip install twinfit==0.2.8`, which cannot give an older version. Its citation and `CITATION.cff` name the repository and the version.
- The manual, [`twinfit/README.md`](twinfit/README.md), gives a term file for the first model of `python -m twinfit example clock` whose line names the shared parameter `centre`, as that model does. From 0.2.0 to 0.2.7 the line read `center`, which the package refuses.

**Limits that remain**

- The check of a compensation is one of derivatives, and a finite difference gives the derivative of a parameter near zero to about 1e-7 of its norm. A curve that alone determines a parameter is not told from that rounding when it carries too small a share of the whitened derivative: in the example of the reference curve, at a ratio of 1e6 between the precisions of the curves, 13 fits of 20 report that the width is not determined.
- The search can still stall, and then reports nonconvergence: in the same example, on no fit of 20 at ratios of 1e2 and 1e3, on 1 at 1e4, 4 at 1e5 and 4 at 1e6. The [roadmap](docs/ROADMAP.md) assigns a search that solves the parameters of each curve again at every trial to 0.5.0.
- A fit finds a local minimum, and `converged` says that the search has ended there, not that the model fits. From a poor starting point it can end where the model does not fit: read χ² against its degrees of freedom.
- Where a compensation exists, the derivatives of all parameters are read together, at a cost that grows faster than their number. Measured on the code of 16 December 2026, on a model of six shared parameters and four of each curve, the fit took 0.85 to 2.4 times the processor time that it took before this reading was added for 60 curves, 1.5 to 4.6 times for 240 and 5.1 to 6.8 times for 600, and 0.92 to 1.2 times where no compensation exists. The changes of the fit made after that day moved its processor time on the same model by a factor of 0.86 to 1.16 and then of 0.98 to 1.15.
- The tables of the linearized model, `linear.Linear`, which `identify` and `propose` read, still count a shared parameter that the parameters of each curve replace as a fitted parameter where none of those parameters stands at a bound, so their degrees of freedom are then one fewer than `Fit.dof`. The summary of the best model, `best.uncertainty`, gives such a parameter a standard deviation that is not a number and names no other parameter: `Fit.no_bar` and the report give the reason.
- The check of an enlarged finite-difference step compares its derivative with that of the step before. Where the step before shows no digit at all, nothing contradicts the enlarged one, and a kink of the model within its reach is read as a slope.
- The interval of `Fit.unchanged_between` follows a straight line found from finite differences. For some noise seeds it stops before the bound, where an evaluated value changed χ².
- `noise.with_law` and `noise.settle` return a problem whose curves declare no correlation, whatever they declared. Declare it again on the curves of the problem that they return. The [roadmap](docs/ROADMAP.md) assigns the repair to 0.4.0.
- The critical value of the residual tests was not changed. Its rejection rate on exact null cases is above the nominal 5% with 30 simulated sets: the [roadmap](docs/ROADMAP.md) gives the rates and assigns the calibration to 0.4.0.
- The Monte Carlo studies were not run again on these changes. Their tables and kept rows stay as they were at 0.2.7, with the digests that the code of 0.2.7 computes, and `toy/carried.json` names the files that 0.2.8 changed. A sample was made again on the code of 0.2.8 as it stood on 16 December 2026, before the last changes of its fit: 33 rows of one study, every row equal to the kept one, and 800 fits of another, of which 701 are equal and 99, in which a parameter stands at a bound during the search, move by at most 2.8e-5 in relative terms with every outcome unchanged.

**Tests**

- `tests/test_fit.py` holds 35 tests of these cases, which GitHub runs on Python 3.12 to 3.15.

## 0.2.7

Not released on PyPI.

0.2.7 includes the changes of 0.2.2 to 0.2.6, which were not released on PyPI, except the analysis of a Rydberg pair and the first page's example on it.

- The first page describes the package alone, says that its example prints the less common of two answers, and that a term is kept only when its fit ends inside its bounds.
- The analysis of a Rydberg pair, `docs/analyses/two-atoms`, which 0.2.1 included and the entries 0.2.1 and 0.2.3 to 0.2.6 describe, is not part of this version: its second-order treatment of the pair was not compared with the exact pair basis at short distances. Its results, those of the page in 0.2.1 on PyPI included, and the claims of those entries that rest on it, such as the selection between 1/R³ and 1/R⁶ interactions, are withdrawn with it.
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
