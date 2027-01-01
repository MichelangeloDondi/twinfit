# Changelog

The rates of the [validation](docs/VALIDATION.md) name the version on which they were measured. The full notes of the earlier versions are in the [releases](https://github.com/MichelangeloDondi/twinfit/releases).

## 1.0.1

Corrections of the pages and of the search for causes. The interface is that of 1.0.0.

**Fixed**

- The first page named the light shift and the saturation as possible causes of the change of the recorded spectra with the power. The recorded line becomes narrower by 0.14 MHz between 75 and 225 mW. Calculated for this experiment, the two effects together broaden it by 0.14 MHz. The repeated recordings show the narrowing too and exclude a random drift of the laser as the cause ([recorded spectra](docs/LIMITS.md#recorded-spectra)).
- With a declared correlation of the noise and seven to twelve causes, `turn` could call a cause needed although another set can replace it. This happened for 2 of 1,426 needed causes in 1,000 random problems, and for none with the repair ([comparison with the exact answer](docs/CAUSES.md#search-against-the-exact-answer)).
- With more than twelve causes, the search of `turn` read a size at its bound as if it could still change. It could then miss a set that describes the curves equally well, and the cause that can replace another one was not named. No absent cause was called needed because of this. Of the 600 stored answers 30 change, and of the 965 visible effects 774 are identified uniquely and 148 as members of a group, where 1.0.0 had 775 and 144 ([tests](docs/CAUSES.md#every-cause-on-the-list)).
- The rate of a random choice in the study of the location was given as 25 to 50%. It is 42%, since a report names up to three of the four locations if it cannot distinguish them ([validation](docs/VALIDATION.md#the-location-study-on-version-100)).
- The first page stated that no absent effect is named. An absent effect can stand in a group beside a present one.
- The report on the recorded spectra is made with 100 simulated data sets, and so is its check with a drift of the laser. Version 1.0.0 compared 30 with 100. Its drift was also too small. The asymmetries of the recordings suggest a random walk of the laser frequency. With this walk the eight spectra alone do not establish the change, where 1.0.0 stated that a change of the core remains. With 100 the change with the power is larger in the core of the line than in its flanks, where 30 gave the opposite order ([rubidium](twinfit/RUBIDIUM.md)).
- Five of the 600 stored answers of the comparison of causes in 1.0.0 were those of an earlier version. All answers are now calculated with 1.0.1.
- All tests pass in the source distribution on PyPI.

**Added**

- An [example](examples/two-causes/README.md#a-drift-of-the-frequency-axis) in which a drift of the frequency axis takes the place of self-broadening, with the order of the scans that reveals it.
- Two controls in the [design study of a probe line](examples/probe-line/README.md): a second cloud in the place of the single atom, and a jitter of its own for the cloud.
- Eight figures: the definition of the [excess and the critical value](docs/METHOD.md#statistics-of-the-residuals), the effect of a [drift of the laser](docs/LIMITS.md#recorded-spectra), a [parameter that the data do not determine](docs/NUMERICS.md#dependence-through-the-curvature), the effect of [each term](docs/INTERFACE.md#terms) on a line, the [rubidium experiment](twinfit/RUBIDIUM.md#experiment), the [contributions](validation/toy/README.md#the-model-of-the-line) to its line with their [derivation](validation/toy/DERIVATION.md), and the spectra of the [tutorial](twinfit/TUTORIAL.md#1-terms-used).
- The page on PyPI links to the files of its own version.
- The first page compares the rate of the right location also with a constant answer, and gives the rate of the location listed first and that of the right setting.

## 1.0.0

The interface is fixed, and several causes of a deviation can be compared at once.

**Added**

- `python -m twinfit turn DIR` compares candidate terms one by one and in combination. With up to six terms it fits every set. With up to twelve it ranks every set to first order and fits the best ones. It reports which causes are needed, which cannot be separated, and whether no set describes the curves ([tests](docs/CAUSES.md)).
- `loop` writes its result on one page, `report.md`, with a figure.
- The visual logs of `loop` and `turnlog` consist of figures with captions, and the detailed pages contain figures in place of tables.
- `try DIR FILE --alone` fits a term in seconds.
- `CENTER`, `center` and `neighbors` are accepted beside the other spellings.
- The report names a retained term that later terms make superfluous, and a rejected term that fits better in the place of a retained one.
- New pages: the [method](docs/METHOD.md), the [Python interface](docs/INTERFACE.md) and [contributing](CONTRIBUTING.md). The other pages are rewritten and shorter.

**Changed**

- The search for a new term also starts from its theoretical size, and a fit ends if further steps promise less than a tenth of a standard deviation.
- A misfit that is the same share of every curve is not reported as a change with a setting.
- A setting with two values is tested like every other one. The key `group = true` is still accepted and has no effect.
- `init` writes the instructions for an AI agent only with `--agent`.
- The tests of the noise remove a smooth deviation of the curves first.
- `correlated = true` requires a stated size of the noise, and the correlation can be given as a number.
- A declared correlation of the noise enters the standard errors, the information criterion and the limit for a needed cause.
- The pages of a run and of `turn`, the help and the output of the command line use the terms of the statistical literature. The numbers in the JSON files have the same names as before.

**Fixed**

- A declared correlation of the noise was lost by `noise.with_law`, `noise.settle`, `plane.columns` and `matched.match` (versions 0.1.3 to 0.2.12).
- The noise of a curve of 7 to 54 samples was read from the longer curves beside it.
- A file with a byte order mark, as spreadsheets write it, was refused. A refusal of a file now names its line.

The names, commands and files that [every version 1.x keeps](twinfit/README.md#names-kept-in-version-1) are listed in `tests/interface.json`. The study of the location was repeated on this version ([results](docs/VALIDATION.md#the-location-study-on-version-100)).

## 0.2.12

- A shared parameter that the data determine only in combination with others gets no standard deviation, independent of the origin of the parameter values ([numerical notes](docs/NUMERICS.md)).
- The limits give the share of false positives that the number of simulated data sets causes.

## 0.2.9 to 0.2.11

- These versions have the code of 0.2.8. The first page is shorter, and the limits and the numerical notes have pages of their own.

## 0.2.8

- A parameter that the data do not determine gets no standard deviation. All versions from 0.0.7 to 0.2.7 returned one.
- The fit does not report convergence before it has reached a minimum along every combination of the parameters.
- Finite-difference steps stay inside the bounds of the parameters.
- `Fit.dof` counts the combinations that the data determine, and `Fit.sd_released` gives the standard deviations with the bounds released.
- A curve refuses an infinite standard deviation and a correlation ρ of the noise outside 0 ≤ ρ < 1.

Known limits: some nearly degenerate problems do not converge, and a fit finds a local minimum.

## 0.2.0 to 0.2.7

- An optional module compares two series of curves (`twinfit/groups.py`).
- The examples on published CO₂ spectra and galaxy rotation curves and the comparison with seven standard residual tests were added.
- An analysis of a pair of Rydberg states, published with 0.2.1, was withdrawn in 0.2.7, since its second-order treatment had not been checked at short distances.

Of these versions only 0.2.1 is on PyPI.

## 0.1.3 and earlier

- The report gained Fourier scans, the Hilbert transform of the curve, a wavelet scan, cross-validation between curves and simulations with a correlated noise.
- The rates of the validation were measured on 0.1.3.
