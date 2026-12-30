# Design decisions

This page gives the reasons for the main choices of the package and the part of the code that contains each of them.

## The report names no physical cause

Twinfit is a general tool. Its report states where and how a fit deviates, and the researcher finds the physical cause. A list of generic terms exists and is read only with the option `--dictionary` (`twinfit/loop.py`). Results obtained with this option count for no validation criterion.

## Joint fits only

The quantities of interest are the shared parameters, so there is no mode that fits the curves one by one (`twinfit/fit.py`). The researcher writes each new term in a file of its own, with a reason of at least six words.

## Theoretical values

A value from theory enters with its uncertainty and is fixed in the fit. It can be released as a test. The report gives the effect of its uncertainty on the other parameters (`theory_moves` in `twinfit/best.py`). Fixing the transit width at its theoretical value changed the fitted laser noise of the recorded spectra from 0.455 ± 0.039 to 0.369 ± 0.028 MHz. These spectra are private, so this comparison cannot be repeated from the repository.

## Which uncertainties are reported

First-order uncertainties are reported if they agree with a second fit within half a standard error on 95% of the simulated data sets (`twinfit/unsuspected.py`). A parameter that is correlated with another beyond 0.999 gets none (`TOLD_APART` in `twinfit/best.py`). A lower limit would exclude strongly correlated parameters that the data still determine, and a higher one would report uncertainties that the data do not support.

## Equal locations

Two locations are reported as equal if their statistics differ by less than 1.96 standard deviations of the difference (`TIE` in `twinfit/where.py`). This choice affects the validation. In an earlier table the right location was ranked first alone in 43.2 ± 2.5% of 400 realizations and first or equal in 78.0 ± 2.1%.

## Conditions for the retention of a term

The three conditions are given in the [method](METHOD.md#selection-of-a-term) and implemented in `twinfit/loop.py`. The file of a term can override the information criterion with `keep = True`. A change of these conditions requires every simulated study to be repeated.

## Two conditions for a needed cause

The search for the best set of causes charges every cause, so it would prefer one absent cause to several present ones that have the same form together (`twinfit/together.py`). The second condition, a comparison with the fit of the whole list, contains no such charge. Its error rate is known for linear terms and independent normal noise ([tests](CAUSES.md#error-probability-of-the-two-conditions)).

## A digest for every version

`twinfit/version.py` stores a digest of the package, and an uploaded version is never replaced. The oldest supported version of numpy is 2.5 because of its speed on one computer. The newest function that the code uses is `numpy.trapezoid`, of numpy 2.0.

## Thresholds set after results were seen

The criteria of the validation were written before the first study and revised once. Some of them were set or changed after tables had been read, so they are not independent tests. These are the thresholds of C6, C7 and C10 with the range of C7, and the smallest number of realizations of C2, which was raised from 30 to 36. The bound of 0.12 of C5c was set when an earlier estimate was 0.188 ± 0.025. C3 and C8 were withdrawn together with the list of terms, and C9 has no threshold.

## Open question

A missing self-broadening is hard to locate, and the reason is only partly known. Version 0.1.3 finds the right location in 44.8 ± 2.5% of 400 realizations, below the 60% required. In spectra without noise version 1.0.0 finds an excess of 5.1 in the flanks and of 4.6 in the core, so the noise decides between them. The flanks are ranked first in 58.2 ± 2.5% of the same realizations, the core in 34.5 ± 2.4%, and one of the two in 92.8 ± 1.3%.

With an effect two and three times as large the rate increased to 61% and 91% in an earlier study of 100 realizations, but the transit time and the laser noise were then located wrongly. A statistic for a broadening of the whole line (`validation/toy/broad.py`) detects the effect in all of 100 realizations without locating it. Its false-positive rate of 30.0 ± 3.2% in 200 correct models exceeds the limit of 12%, so it is not part of the report ([roadmap](ROADMAP.md#known-issues)).
