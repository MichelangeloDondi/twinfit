# Changelog

The rates of the [validation](docs/VALIDATION.md) name the version on which they were measured. The full notes of the earlier versions are in the [releases](https://github.com/MichelangeloDondi/twinfit/releases).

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

The names, commands and files that [every version 1.x keeps](twinfit/README.md#what-version-1-keeps) are listed in `tests/interface.json`. The study of the location was repeated on this version ([results](docs/VALIDATION.md#the-location-study-on-version-100)).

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
