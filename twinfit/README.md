# Manual

This page is the reference for the commands, the files of a project, the results and the Python interface of Twinfit. The [tutorial](TUTORIAL.md) introduces them with an example, and the [method](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/METHOD.md) defines the quantities. The page on [maintenance](CONTINUING.md) describes the program for a developer.

## Installation

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install "twinfit[log]"
```

Twinfit needs Python 3.12 or later, numpy 2.5 or later and scipy 1.16 or later. The option `log` adds matplotlib, which draws the figures of the reports and the visual log. Linux and macOS are supported. The loop locks its files with `fcntl`, so on Windows it runs only in the Windows Subsystem for Linux.

## Commands

Each command is called as `python -m twinfit COMMAND`, where `DIR` is the folder of a project.

### Projects

- `example NAME DIR` writes a simulated project: `nmr`, `chromatography` or one of the [worked examples](EXAMPLES.md). `--noise L` multiplies the noise of a worked example by L, and `--kind correlated` or `--kind white` changes its kind.
- `init DIR` writes the files of a new project, with comments that explain each entry. With `--agent` it also writes instructions for an AI agent.

### Analysis

- `loop DIR` fits the first model and then each term file in `DIR/terms/`, and writes the results to `DIR/loop/`. `--sets S` sets the number of simulated data sets (30 by default), `--n N` the largest number of term files (10), `--workers W` the number of processor cores, and `--max-seconds T` a time limit.
- `turn DIR` compares several candidate terms in `DIR/candidates/01/`, one by one and in combination. `--alone` runs it without the expected sizes and the two independent checks that an AI agent has to provide.
- `try DIR FILE --alone` fits the model with one term file, or with several joined by `+`, without a report. Without `--alone` it asks for the expected sizes first, as `turn` does.
- `scan DIR TERM X ...` fits a term at several values of its position, width or period.
- `matrix DIR` shows which statistics respond to which kind of noise.
- `traces DIR NAME=ERROR` estimates how many repetitions of each curve give the parameter NAME the standard error ERROR.

### Noise

- `counts DIR` writes a copy of the project with the noise of a photon counter.
- `thin DIR N` writes copies that keep one sample in every N, for a noise that is correlated over N samples.

### Output and help

- `log DIR` and `turnlog DIR` draw the visual log of a `loop` or of a series of `turn`.
- `terms` lists the terms of the package, and `card` explains how a term file is written.
- `guide PAGE` prints a page of the documentation, for example `guide tutorial` or `guide examples`. `guide` alone prints the instructions for an AI agent.
- `--version` prints the version.
- `literature DIR` and `wait DIR` serve an AI agent. They prepare a search of the literature and wait for the end of a run. `walk` shows one step of an older procedure on simulated data.

`python -m twinfit` prints all commands with all their options.

## Files of a project

### `description.toml`

```toml
[problem]
name = "my spectra"
what = "one line at four powers"
abscissa = "frequency"
abscissa_unit = "Hz"
value = "signal"
value_unit = "V"

[covariates.power]            # one table for each setting of the experiment
unit = "mW"

[[trace]]                     # one table for each curve
file = "traces/one.csv"
columns = ["frequency", "signal"]
power = 25

[noise]
from = "value"                # or "column", "neighbors", "residuals", "model"
value = 0.01                  # the standard deviation of one sample

[addenda]
model = "model.py"
```

Each curve is a comma-separated text file whose first line names the columns. The noise has five sources:

- `value` is one standard deviation for every sample
- `column` names a column of the data files
- `neighbors`, the default, estimates the noise from the second differences of neighboring samples
- `residuals` estimates it in the same way from the residuals of the first fit
- `model` calls a function `variance(mean, record, own)` of `model.py`.

The entry `correlated` describes a noise whose neighboring samples are correlated, for example behind a filter. A number from 0 to below 1 states the correlation of two neighboring samples, which falls by the same factor from each sample to the next. With `correlated = true` it is estimated from the residuals, which gives too small a value on average. The simulations and the standard errors contain it. The size of the noise then has to be stated by `value`, `column` or `model`. `[addenda.ansatz.NAME]` gives a constant with its uncertainty, `[addenda.lever.NAME]` a possible change of the experiment, and `[setup.NAME]` a property of the apparatus in words.

### `model.py`

- `SHARED` and `OWN` name the shared parameters and those of each curve.
- `START_SHARED` and `start_own(record)` give the starting values.
- `BOUNDS_SHARED` limits the shared parameters.
- `model(x, shared, own, design)` returns the curve, where `design` contains the settings of the curve.
- `CENTER` and `center(shared, own, design)` give the center of a curve. The report needs it to separate the core from the wings.
- `NAME`, `EQUATION` and `LETTERS` describe the model in the reports and in the log.
- `HELD` contains constants with their values from the description.

### `terms/01.py`, `terms/02.py`, ...

- `term` is a term of `twinfit.mechanisms` or a `Mechanism` of your own.
- `why` gives its physical reason in at least six words.
- `keep = True` retains the term even if the information criterion rejects it.
- `hold = True` fixes a term with `theory=(value, uncertainty)` at its theoretical value.

## Results

The folder `DIR/loop/` contains the results of the last run.

- `report.md` gives the result on one page, with its figure as `report.png` and `report.pdf`.
- `model_K.md` and `model_K.json` contain all the statistics of the model with K terms.
- `best.md` and `best.json` contain the parameters of the best model and the terms that were rejected.
- `residuals_K.csv` contains the residuals of each model.
- `log.pdf` is the visual log. Its slides are also in `log/`, and `log.md` shows them with their captions.

The uncertainty of a parameter has three parts, which are given separately. The first is the standard error of the fit. The second is propagated from the constants that are fixed at theoretical values. The third is half the range of the parameter over the models that the data do not distinguish. The coverage and the bias of the fit on simulated data test the first part.

A program should read the JSON files, since the text can change in any version.

## Python interface

```python
from twinfit import loop
from twinfit.examples import gallery

gallery.write("clock", "clock")  # a simulated project
result = loop.run("clock", n=0, sets=30)  # the first model and its report
print(result["best"], result["terms"])
```

`fit`, `Problem` and `Record` fit a model without a project folder:

```python
import numpy as np
from twinfit import Problem, Record, fit


def model(x, shared, own, design):
    return own[0] / (1.0 + (x / shared[0]) ** 2)


x = np.linspace(-5.0, 5.0, 201)
rng = np.random.default_rng(1)
curves = [
    Record(x, a / (1.0 + x**2) + 0.01 * rng.normal(size=x.size), 0.01, {"power": a}, f"{a} mW")
    for a in (1.0, 2.0)
]
problem = Problem(
    curves, model, ("half width",), ("height",), [0.8], lambda record: [record.y.max()]
)
result = fit(problem)
print(f"{result.shared[0]:.4f} ± {result.sd[0]:.4f}")
```

`result` contains the parameters `shared` and `own`, the standard errors `sd`, `chi2`, the degrees of freedom `dof`, the covariance matrix `cov` and `converged`. The [Python interface](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/INTERFACE.md) lists every function with its arguments.

## Safety

The loop stores intermediate results in the project folder with `pickle`, and it runs the Python files of the project. Run it only on a project from a source that you trust.

## Names kept in version 1

The following names and files stay the same in every version 1.x:

- the commands of this page with their options
- the entries of `description.toml`, the names in `model.py`, and `term`, `why`, `keep` and `hold` in a term file
- `fit`, `Problem`, `Record` and `even` of `twinfit`, `loop.run`, `turns.run`, `turns.attempt`, `description.read`, `gallery.write` and the terms of `twinfit.mechanisms`, with their arguments in the same order
- the fields of `best.json` and `model_K.json` that `tests/interface.json` of the repository lists.

A test compares every version with that list, and a change that breaks it requires version 2. Numbers can change if a method is improved or an error is corrected, and the changelog then says so. The pages for an AI agent are experimental.
