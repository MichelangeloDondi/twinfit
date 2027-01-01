# twinfit for an agent: the tutorial in commands

This page gives the commands and the files of its worked projects. It builds on the card, `agent/AGENT.md`. The files that `example` writes stand in the folders that it makes. `TUTORIAL.md`, the tutorial for people, explains the steps with outputs and pictures on the first of these projects.

> Section 1 of `TUTORIAL.md` defines the statistical terms that this page uses.

The rules that decide each iteration:

- The output of the refinement procedure for an agent is `DIR/loop/brief_K.md`, one page a model K, with `[output] for` holding "agents",
  as it does by default. `model_K.md` is the page for people and `model_K.json` holds every number.
- The brief and the JSON files print the words of the package: `answer` for a finding, `beyond the twin` for a finding
  above its critical value, `kept` and `refused` for a term retained and rejected, `bar` for a standard deviation, `own` for a
  local parameter, `setting` for an experimental condition, `record` for a curve and `sets` for the simulated data sets.
- A term is asked only where a finding of the report exceeds its critical value. The critical value is set so that a correct
  model exceeds it on 5 simulated data sets of 100, and at the default of 30 simulated data sets a run of a model that lacks
  nothing shows a finding above it more often, as section 14 of `TUTORIAL.md` measures: one finding just above it is weak evidence.
- A gain in chi square ranks the directions of the report and is no forecast of what a term brings. The refinement procedure asks for
  no term in four cases, which the line "Next: stop" of the last brief names: a kind of the noise leads, one finding
  alone stands just above its critical value, the last term file was rejected and no proposal above the critical value gains what a term
  costs, or no finding exceeds its critical value.
- After each run, read in this order: its exit code, 1 where a term file was rejected before any fit, with
  no new `best.md`, and `DIR/loop/REFUSED.md` beside the files of the run before it where one stood. Then its line `Final model: ...`, the lines `Answers beyond the twin` and "Next"
  of the last `brief_K.md`, whether the simulated fits of its `model_K.md` return every parameter within the limits, whether the mean square of the residuals there agrees with 1,
  and whether `best.md` calls the values provisional or the standard errors not reliable: a value with neither note may be quoted.
- Of the five parts, the standard deviation of the fit, the propagated standard deviation and the half range over the models are the uncertainty,
  added in quadrature where one number is asked. The coverage and the bias on the twin are checks of the standard deviation of the fit.
- A local value that moves with an experimental condition is read first as what a missing shared term leaves. Write the shared term
  that the report asks first: a local value that still moves after it is a term of its own.
- `loop` takes `--n N`, `--sets S`, `--max-seconds T`, `--workers W` and `--dictionary`. A run that names no `--sets`
  simulates 30 data sets: the run whose numbers you quote is the last, at the number of simulated data sets that you quote it at. A change of the noise,
  of `model.py`, or a retained term taken out, is made in a copy made without the runs, `rsync -a --exclude loop --exclude
  loop.before --exclude loop.reuse --exclude loop.costs.tsv --exclude agent --exclude .twinfit.lock --exclude
  .twinfit.command DIR/ COPY/`. `example` writes no `agent/`: make it with `mkdir -p DIR/agent`.
- The refinement procedure retains a fitted term when its fit converges inside its bounds, the Bayesian information criterion falls by more than 2 and the
  twin admits the larger model, and best.md gives the reason of a rejection.
- A term that the physics asks and the curves cannot show is fixed at its theory, with hold = True in its file.
- Quote a value only from a model that its twin admits, with the parts of its uncertainty that best.md gives.
- `python -m twinfit wait DIR` waits for a running loop within ten minutes and prints the last brief: never poll a run
  in another way, and never start two in one folder.

## 1. Purpose and vocabulary of the package

You give it curves recorded across a design, such as spectra at several temperatures, and the model that should describe them.

| the term of this page | its name in the literature |
|---|---|
| a shared parameter, a local parameter | a global parameter of a joint fit, a parameter of one curve, a nuisance parameter where the analysis is not after it |
| a standard deviation, first order | the standard error from the inverse of the curvature matrix of the chi square, under the linearization of the model about the best fit |
| the twin | a parametric bootstrap from the fitted model (Efron and Tibshirani 1993) |
| a scatter, the bias on the twin | the bootstrap standard deviation of an estimator, and its bootstrap estimate of the bias |
| the coverage on the twin | the coverage probability of the interval of 1.96 standard errors, read on the parametric bootstrap |
| a generalized moment, its kernel, a window | a moment of the residuals under a weight function, read here as a diagnostic, the weight function, a sum truncated to a range of the abscissa or of the fitted value |
| the excess, the critical value | a statistic standardized on its bootstrap distribution by its median and its 95th percentile, and the 95th percentile, over the bootstrap replicates, of the largest standardized statistic of each replicate over every finding of the report, a familywise critical value of the maximum statistic with the whole report as its family (Westfall and Young 1993) |
| the information criterion | the Bayesian information criterion of Schwarz (1978), a fall of more than 2 being positive evidence on the scale of Kass and Raftery (1995) |
| the gain in chi square | the likelihood ratio statistic of the model extended by one parameter along the shape that the residuals hold, for a normal noise of known variance |
| a profile | the profile of the information criterion over a parameter fixed at each of its values, the values within 1 of its minimum giving one standard deviation for a normal noise (Wilks 1938) |
| an ansatz, its propagated standard deviation | a parameter fixed at a value from outside the curves, and its uncertainty carried as a systematic one, by the move of each value across that uncertainty |
| a chi function | the loss function of an M estimator (Huber 1964) |
| glitches, a noise correlated from sample to sample | outliers, a serially correlated noise |
| the shapes of the residuals: a periodic structure about each center, fixed to the abscissa or on one side | the periodogram of the residuals by least squares on cosines and sines (Lomb 1976, Scargle 1982), in the frame of each curve, in the frame of the abscissa and on half of each curve |
| a part in quadrature with the line | the Hilbert transform of the fitted curve, the imaginary part of its analytic signal (Bracewell 2000) |
| a structure in one place and at one scale | the continuous wavelet transform of the residuals, with a wavelet of the kind of Morlet's (Torrence and Compo 1998) |
| each curve predicted by the fit of the others | the leave one out cross validation of the joint fit, read at first order (Stone 1974) |
| the chi functions in windows of position, of the value | a scan statistic over windows of position (Kulldorff 1997), and a test of the distribution of the noise by bands of its values, as the chi square test of fit (Pearson 1900), each calibrated by the parametric bootstrap |
| a correlated twin | a parametric bootstrap with a first order autoregressive noise, its coefficient read on the differences of the residuals |
| a stage | one model of a nested sequence, each term reducing to the model before it at an amplitude of zero: a term that replaces the line, as the tail of section 11, is not nested |
| the rule of the twin | bands of acceptance for the bootstrap coverage and bias of each parameter |
| a chance | a p value read by Monte Carlo simulation |
| the five parts of the uncertainty | the standard error, its two bootstrap checks, a systematic by displacement and a systematic of the choice of model |
| the report as a whole | a test of the specification by weighted moments of the residuals, of the family of the conditional moment tests (Bierens 1990), calibrated by the parametric bootstrap |

Every statistical tool of the package, what it reads and where its finding stands:

| the tool | what it reads | where it stands |
|---|---|---|
| the twin | synthetic curves simulated from the fitted model with the noise model of the curves, fitted and read as the curves are | beside every finding of the report and every standard deviation of `best.md` |
| every sample | the chi square of the fit, the lack of fit as a whole | the finding "seen by" |
| the generalized moments, of the curve, of its derivative and of its running integral, and their ratios | the residuals under powers, fractional powers, inverse and logarithmic kernels, cosines and sines and Hermite functions | the finding "seen by" |
| the windows along the abscissa and along the value, the two sides added and subtracted, the crossings | the residuals in pairs of intervals about the center, and in bands of the fitted value | the findings "where" and "seen by" |
| the transformations of the value | the same families on the logarithm and other transformations of the value | the finding "seen by" |
| the curves together | every curve added in bins of the abscissa | the finding "seen by" |
| the chi functions over all the residuals, and the plane of position and residual value | the cost of each residual under eight chi functions, and the table of position against value | the finding "seen by" |
| the chi functions in windows of position and in bands of the value | thirteen costs, the square or the count beside the twelve of the chi functions in windows, under smooth windows about each center or fixed to the abscissa, and in bands of the residual's value | the finding "seen by" |
| the chi functions in cells of position and of the level or of the value | every cost of the residual in each cell of a smooth window of position times a window of the curve's level or of the residual's value, on a ladder of scales | the finding "seen by" |
| the fit under every chi function | the model fitted again under seven costs, and each shared parameter's move from the fit by the square in the dispersion that a correct model gives it | the finding "seen by" |
| the running sum | the largest excursion of each curve's running sum of its residuals | the finding "seen by" |
| the Fourier transform and the differences of the residuals | every cost of the residuals' Fourier coefficients in windows of frequency, and of their steps from sample to sample, `where.fourier_chi` and `where.difference_chi`, beside the report | a researcher's call |
| each curve predicted by the fit of the others | the rise of each curve's chi square when the shared parameters are fitted without it | the finding "seen by" |
| the shapes of the residuals | a slow trend, periodic structures in two frames and on each side, a part in quadrature with the line and a wavelet | the finding "shape" and the proposals |
| the shape of the noise | skewness, heavy tails, glitches, a noise that grows with the signal and a noise correlated from sample to sample | the findings "what" and "noise" |
| what changes along an experimental condition | each place of the residuals read against each experimental condition of the design | the finding "changes along" |
| the noise matrix | the chance that each statistic reports each of five noise models on your curves | `python -m twinfit matrix DIR` |
| the proposals | three directions for the model, each with its gain in chi square and its cost on the twin, and three for the experiment | the report of each model |
| the known parameters before the term is named | the estimates of each shared parameter that a term of the class that leads does not spoil | the report of each model |
| the Bayesian information criterion and the profile | whether a term is retained, and a number that you choose | `best.md`, the brief of each model and the log, and the profile by `python -m twinfit scan DIR FILE VALUES` |
| the five parts of the uncertainty | the standard deviation of the fit, its coverage and its bias on the twin, the propagated standard deviation and the half range over the models | `best.md` |
| the combined estimate | each shared parameter estimated by every family that gives one, beside the fit, a check of the model | `best.md` |
| what the curves distinguish | the combinations of parameters correlated beyond 0.9 that the curves hold, each with the standard deviation to quote | `best.md` |
| the values in windows | each value read in windows about the center and off the peak | `best.md` |
| the local values along an experimental condition | a local parameter that moves from curve to curve along an experimental condition of the design | `best.md` |
| a correlated twin | the twin drawing each curve's noise with the correlation that its residuals give | `correlated = true` under `[noise]` |
| the traces for a target standard deviation | how many times each curve is taken so that a parameter's standard deviation reaches a target, checked on the twin | `python -m twinfit traces DIR name=bar` |

## 2. Requirements and installation

Python 3.12 or later, with numpy 2.5 or later and scipy 1.16 or later, and matplotlib for the visual log of a run.

```bash
pip install "twinfit[log]"
```

```bash
python -c "import twinfit; print(twinfit.__version__)"
```

Its first line, on this project: `1.0.1`

## 3. A worked project

This writes a project of nuclear magnetic resonance into a new folder, `my_nmr`:

```bash
python -m twinfit example nmr my_nmr
```

Its first line, on this project: `Written to my_nmr: description.toml, model.py, terms/ and 4 curves in traces/.`

`my_nmr/description.toml`:

```toml
[problem]
name = "nmr"
what = "one resonance of a sample measured at four temperatures. Each spectrum has its own height, frequency and baseline. The first model is one Lorentzian line of one width for all four"
abscissa = "frequency"
abscissa_unit = "Hz"
value = "intensity"
value_unit = "a.u."

[covariates.temperature]
unit = "K"

[[trace]]
file = "traces/temperature_290.csv"
columns = ["frequency", "intensity"]
temperature = 290

[[trace]]
file = "traces/temperature_300.csv"
columns = ["frequency", "intensity"]
temperature = 300

[[trace]]
file = "traces/temperature_310.csv"
columns = ["frequency", "intensity"]
temperature = 310

[[trace]]
file = "traces/temperature_320.csv"
columns = ["frequency", "intensity"]
temperature = 320

[noise]
from = "value"
value = 0.01

[addenda]
model = "model.py"

[addenda.lever.quieter]
kind = "noise"
factor = 0.5
words = "a quieter detector, which halves the noise of each sample"

[addenda.lever.repeats]
kind = "repeats"
factor = 3
words = "three recordings of each curve"

[addenda.lever.slower]
kind = "samples"
factor = 2
words = "twice the samples over the same span"
```

`my_nmr/model.py`:

```python
"""The first model of the spectra: one Lorentzian line of one width, on its own height, place and
baseline."""

import numpy as np

# the full width of the line at half its height, in Hz, the same for every spectrum
SHARED = ("width",)
OWN = ("height", "center", "baseline")  # of each spectrum
START_SHARED = [2.0]
BOUNDS_SHARED = ([0.05], [20.0])
CENTER = "center"
NAME = "one Lorentzian line of one width"
# the model in mathtext, which the visual log writes at each turn
EQUATION = r"$\frac{h}{1 + (2\,(x - x_0)/w)^2} + b$"
# each letter of EQUATION, which the visual log writes under it
LETTERS = {
    "h": "the height",
    "x_0": "the center",
    "w": "the full width at half height",
    "b": "the baseline",
}


def model(x, shared, own, design):
    return own[0] / (1.0 + (2.0 * (x - own[1]) / shared[0]) ** 2) + own[2]


def start_own(record):
    return [
        float(record.y.max() - record.y.min()),
        float(record.x[np.argmax(record.y)]),
        float(np.median(record.y)),
    ]


def center(shared, own, design):
    return own[1]
```

## 4. The first run

The refinement procedure runs here in the foreground, since each run of this section takes about a minute.

```bash
python -m twinfit loop my_nmr
```

Its first line, on this project: `Final model: model 0, "one Lorentzian line of one width".`

```bash
python -m twinfit matrix my_nmr
```

## 5. A term

A term is a file in `terms/`, `01.py`, then `02.py`, and so on, which you write. This prints the terms that a term file can name, each with the one parameter that it adds, and the form of a term file:

```bash
python -m twinfit terms
```

Its first line: `The terms of the package. Each adds one parameter a to the model:`

Save this as `my_nmr/terms/01.py`:

```python
from twinfit import mechanisms

term = mechanisms.along("width", "temperature")
why = "the report: the core and the flanks change along temperature, and the width of a resonance changes with the temperature of the sample"
```

## 6. The second run

```bash
python -m twinfit loop my_nmr
```

Its first line, on this project: `Final model: model 1, "one Lorentzian line of one width" with "width changes with temperature".`

The run's output uses two words: your list, `list_of_terms.py`, the terms that you suspect, which `init` writes empty and section 9 shows, and which a project of `example` does not hold, so that its list is empty, and matched, the question of the report that reads the residuals against each term of that list.

```bash
python -m twinfit loop my_nmr --sets 100
```

Its first line, on this project: `Final model: model 1, "one Lorentzian line of one width" with "width changes with temperature".`

```bash
python -m twinfit log my_nmr
```

Its first line, on this project: `Visual log: my_nmr/loop/log.pdf, 17 slides for 2 models. The figures are in my_nmr/loop/log.`

`loop/log.md` holds every figure with its caption. These are the steps of each model, and the files with their numbers:

1. **The curves** as they were measured, `value` in `loop/residuals_K.csv`, and for a later model what its new term changes, `loop/effects_K.npz`.
2. **The model**: its equation, `loop/equations.json`, and the change of the curves by one standard error of each parameter, `parameters` of the step `identify`.
3. **The simulations**: `bias_over_spread`, `spread_over_bound` and `coverage` of each shared parameter against the `bands` of the rule, under `admission` of the step `twin`.
4. **The fit**: `chi_square` over `degrees_of_freedom` of `loop/model_K.json`, for a complete model 1 within twice `reduced_chi_square_sd`.
5. **The residuals** by position and curve, and the mean square of each curve's `residual` over its `noise` in `loop/residuals_K.csv`, for a complete model 1.
6. **The statistics**: `where.first_of_each_question` of `loop/model_K.json` names the first finding of each question. Its excess is `excess` of the same finding in `where.answers`, against `where.largest_excess_on_the_twin`. Where `where.where_read_along` names a place along a setting, as on model 0 here, the deviation was found through its change with that setting.
7. **The directions** for a further term and the changes of the experiment, `proposals` of `loop/model_K.json`.
8. **The decision**: `gain` of the step `candidate on the twin`, `on_the_records` beside its `mean` and `scatter` on simulated data, and the `criterion` of each model.

## 7. A term not asked for by the curves

The refinement procedure rejects a term that the curves do not ask for. Here is a term that no finding of the report points to, a ripple along the abscissa:

Save this as `my_nmr/terms/02.py`:

```python
from twinfit import mechanisms

term = mechanisms.periodic(3.0, "cosine")
why = "a test: no answer of the report points to a periodic function"
```

```bash
python -m twinfit loop my_nmr
```

Its first line, on this project: `Final model: model 1, "one Lorentzian line of one width" with "width changes with temperature".` Its second line: `Rejected: "a cosine of period 3" (02.py).`

## 8. The proposals for the experiment

Each report ends with three proposals for the experiment, each of one of three kinds: a better setup, a better characterization of the setup, or a better data collection.

```bash
python -m twinfit traces my_nmr width=0.0025
```

Its first line, on this project: `Model: the first model with 01.py, fitted to 4 curves.`

## 9. The researcher's own curves

This writes the starting files of a project into a new folder:

```bash
python -m twinfit init my_project --agent
```

Its first line, on this project: `written: my_project/description.toml`

`my_project/description.toml`:

```toml
# The description of the data collection, which `python -m twinfit loop` reads. Fill the places marked `TO FILL`.

[problem]
name = "my problem"                      # `TO FILL`: a short name
what = "TO FILL: the physical problem in words: what was measured, how, and what the first model holds"
abscissa = "x"                           # `TO FILL`: the name of the abscissa of the curves, and its unit below
abscissa_unit = "s"                      # `TO FILL`: the unit of the abscissa
# abscissa_offset = 587.6                # optional: taken from the abscissa of every curve, where the curves sit far from zero against their span
value = "signal"                         # `TO FILL`: the name of what was measured, and its unit below
value_unit = "V"                         # `TO FILL`: the unit of the value, or "1" where it has none

[covariates.setting]                     # `TO FILL`: each setting under which a curve was taken, with its unit, one table each
unit = "none"                            # `TO FILL`

[[trace]]                                # `TO FILL`: one table a curve: its file in traces/, its two columns, its settings
file = "traces/one.csv"
columns = ["x", "signal"]
setting = 1

[noise]                                  # the standard deviation of the noise of each sample, given in one of five ways:
from = "neighbors"                      # "neighbors", the default where [noise] is left out: a law in the height of the curve above its foot, a + b h + c h^2, read from the second differences of neighboring samples before any fit
                                         # "residuals": the same law, read from what the first model leaves, for a curve sharper than three samples, whose second differences hold the curve
                                         # "value", with a line value = 0.01: one number for every sample, in the unit of the value, where you know it
                                         # "column", with a line column = "sd": a third column of each file
                                         # "model": a law of yours, a function variance(mean, record, own) in model.py that gives the variance of each sample

# [setup.detector]                       # optional, one table each: an instrument or a setting of the data collection, in words, with its value,
# words = "the gain of the detector"     # its uncertainty and its unit where they are known, and how it is known: "measured", "set", "from its
# value = 1e6                            # maker", "assumed" or "not recorded". The package reads no physics in it: whoever chooses the terms
# unit = "V/A"                           # starts from it, and a lever of kind "setup" names one of them
# known = "set"

[addenda]                                # all optional: with no model the loop starts from the package's generic model
model = "model.py"                       # the first model
list_of_terms = "list_of_terms.py"       # optional: the terms that you suspect, which the report sets against the residuals. Empty at the start

[addenda.lever.quieter]                  # optional: a change of the experiment, which the three proposals for the experiment weigh against the others
kind = "noise"
factor = 0.5
words = "a quieter detector, which halves the noise of each sample"
```

`my_project/model.py`:

```python
"""The first model of this project, which `python -m twinfit loop` reads. Fill the places marked TO
FILL.

Start with the small model that is understood in every part. The loop fits it to every curve at
once, reads what it leaves against its twin, and says where a term is missing: each term that you
then write in terms/ is fitted beside it."""

import numpy as np

SHARED = ("width",)  # TO FILL: the parameters that every curve shares, which the analysis is after
OWN = ("height", "center", "baseline")  # TO FILL: the parameters of each curve alone
START_SHARED = [1.0]  # TO FILL: a start for each shared parameter, in the order of SHARED
# optional: the lower bounds and the upper bounds of the shared parameters, a width above zero since
# a curve divides by it
BOUNDS_SHARED = ([1e-9], [1e6])
# an own parameter, which `center` below goes with: the report reads the core and the wings of a
# curve about the place that `center` returns. Where the place is shared, as one that a setting
# moves, name any own parameter here, as the height, and let `center` return the place from `shared`
CENTER = "center"
NAME = "one peak of one width"  # TO FILL: the model in a few words, as the report names it
# the model in LaTeX between dollar signs, as r"$h\,e^{-(x - x_0)^2/(2 w^2)} + b$", which the visual
# log typesets at each turn, `python -m twinfit log`. Left empty, the log writes the Python line
# that `model` returns
EQUATION = ""
# each letter of EQUATION with its meaning, as {"h": "the height", "x_0": "the center", "w": "the
# width", "b": "the baseline"}, which the log writes under it
LETTERS = {}


def model(x, shared, own, design):
    """TO FILL: the mean of one curve. `x` is its abscissa, `shared` and `own` hold the parameters
    in the order of SHARED and OWN, and `design` the settings of the curve, as the description gives
    them."""
    return own[0] * np.exp(-0.5 * ((x - own[1]) / shared[0]) ** 2) + own[2]


def start_own(record):
    """TO FILL: a start for the own parameters of one curve, read from its values, in the order of
    OWN. This one reads a peak or a dip on a baseline that may slope: the baseline as a straight
    line through the means of the first and the last twentieth of the curve, the place as the first
    sample from the left whose distance from that line reaches four fifths of the largest, that
    distance as the height, negative for a dip, and the line there as the baseline. So every curve
    of a doublet starts on its lower line, and a dip on a slope is not taken for an end of the
    slope, where the median as a baseline took the end of a slope as steep as the dip. A curve
    started away from its peak or its dip is moved by no shared parameter, and the first fit is then
    refused."""
    order = np.argsort(record.x)
    x, y = np.asarray(record.x, dtype=float)[order], np.asarray(record.y, dtype=float)[order]
    n = max(len(y) // 20, 1)
    left, right = float(np.mean(y[:n])), float(np.mean(y[-n:]))
    line = left + (right - left) * (x - x[0]) / ((x[-1] - x[0]) or 1.0)
    up = np.abs(y - line)
    top = int(np.flatnonzero(up >= 0.8 * up.max())[0])
    return [float(y[top] - line[top]), float(x[top]), float(line[top])]


def start_shared(records):
    """optional, and where it is defined it takes the place of START_SHARED: a start for each shared
    parameter, read from the curves. This one reads the width of the peak or the dip of each curve
    where its distance from the straight line through its ends is half the largest, and gives their
    mean as a standard deviation. Change it or remove it when SHARED changes."""
    widths = []
    for record in records:
        order = np.argsort(record.x)
        x, y = np.asarray(record.x, dtype=float)[order], np.asarray(record.y, dtype=float)[order]
        n = max(len(y) // 20, 1)
        left, right = float(np.mean(y[:n])), float(np.mean(y[-n:]))
        line = left + (right - left) * (x - x[0]) / ((x[-1] - x[0]) or 1.0)
        up = np.abs(y - line)
        above = x[up >= 0.5 * up.max()] if up.max() > 0 else x
        widths.append(
            (above.max() - above.min()) / 2.3548
            if above.size > 1 and above.max() > above.min()
            else float(np.ptp(x)) / 10.0
        )
    return [float(np.mean(widths))]


def center(shared, own, design):
    return own[1]
```

`my_project/list_of_terms.py`:

```python
"""Your list of terms: the terms that you suspect, which the report sets against the residuals, each
against its twin, in the question matched. It is empty at the start, and the package names none:
with it empty the report reads the residuals alone. A term is written here as a term file writes it,
a term of the package that `python -m twinfit terms` lists or a Mechanism of your own, and the names
of model.py are read here as a term file reads them."""

from twinfit import mechanisms  # noqa: F401

TERMS = []
```

A `model.py` whose place moves along the temperature, written again whole for `my_nmr_place/`, a copy of `my_nmr`:

```python
import numpy as np

SHARED = (
    "width",
    "place_at_300",
    "shift_per_kelvin",
)  # the place at 300 K, and its change for each kelvin
OWN = ("height", "baseline")  # of each spectrum
START_SHARED = [2.0, 0.0, 0.0]
CENTER = "height"  # a name and no more: `center` below gives the place
NAME = "one Lorentzian line of one width, its place along the temperature"


def place(shared, design):
    return shared[1] + shared[2] * (design["temperature"] - 300.0)


def model(x, shared, own, design):
    return own[0] / (1.0 + (2.0 * (x - place(shared, design)) / shared[0]) ** 2) + own[1]


def start_own(record):
    return [float(record.y.max() - record.y.min()), float(np.median(record.y))]


def center(shared, own, design):
    return place(shared, design)
```

The keys of `description.toml`, each table with its form:

```toml
[noise]                          # one of five ways
from = "value"                   # one standard deviation for every sample
value = 0.02
# from = "column"                # or a column of the curves that gives the standard deviation of each sample
# column = "sd"
# from = "neighbors"            # or the default, a law in the height of the curve, read from the differences of neighboring samples before any fit
# from = "residuals"             # or the same law, read from what the first model leaves, for a curve sharper than three samples
# from = "model"                 # or a law of yours: variance(mean, record, own) in model.py, the variance of each sample
# correlated = true              # with any of them, where the instrument joins neighboring samples: the twin draws each curve's noise correlated as its residuals' differences say. A ripple of a few samples reads as such a correlation, so seek it first

[output]                         # who reads the output of the loop: both by default
for = ["people", "agents"]       # people: the visual log and model_K.md, agents: brief_K.md, one page a model

[literature]                     # a search of the literature by an agent, which `python -m twinfit literature DIR` briefs
search = "none"                  # none, local, online or both
folder = "papers"                # the papers held, for a local search
# model = "NAME"                # optional: the model of the agent that searches, and its effort
# effort = "LEVEL"

[addenda.ansatz.resolution]      # a key of the dictionary HELD of model.py, or a setting that every curve gives at this value
value = 0.5
uncertainty = 0.05

[addenda.lever.quieter]          # noise, samples, span or repeats: with a factor
kind = "noise"
factor = 0.5
words = "a detector of half the noise"

[addenda.lever.hotter]           # covariate: new values of one setting
kind = "covariate"
covariate = "temperature"
values = [330.0, 340.0]
words = "two spectra at higher temperatures"

[addenda.lever.resolution]       # characterization: an ansatz measured better, its uncertainty times the factor
kind = "characterization"
of = "resolution"
factor = 0.5
words = "the resolution measured before the run"
```

A `model.py` that reads a fixed value, its `HELD` and its model:

```python
HELD = {"resolution": 0.5}  # the values that the model reads and does not fit, which an ansatz sets


def model(x, shared, own, design):
    width = (
        shared[0] + HELD["resolution"]
    )  # a Lorentzian seen through a Lorentzian resolution: their widths add, where a Gaussian resolution makes a Voigt line
    return own[0] / (1.0 + (2.0 * (x - own[1]) / width) ** 2) + own[2]
```

## 10. A term of unknown distance or period

Some terms carry a number that you choose: the distance of a second component, the stretch of a tail, the period of a ripple. The worked project of chromatography has one. Its lack of fit is small, so it is read on 100 simulated data sets, on which the critical value scatters less than on 30:

```bash
python -m twinfit example chromatography my_chrom
```

Its first line, on this project: `Written to my_chrom: description.toml, model.py, terms/ and 4 curves in traces/.`

```bash
python -m twinfit loop my_chrom --sets 100
```

Its first line, on this project: `Final model: model 0, "one Gaussian peak of one width".`

```bash
python -m twinfit scan my_chrom "second(x)" 0.6 0.8 1 1.2 1.4 1.6 1.8 2 2.4
```

```bash
python -m twinfit scan my_chrom "second(x)" 1 1.05 1.1 1.15 1.2 1.25 1.3 1.35 1.4 1.45 1.5 1.55 1.6 1.65 1.7 1.75 1.8 1.85 1.9
```

Save this as `my_chrom/terms/01.py`:

```python
from twinfit import mechanisms

term = mechanisms.second(1.45)
why = "the report: a second component in the asymmetry. An impurity that elutes later, at the distance that the scan gives"
```

```bash
python -m twinfit loop my_chrom --sets 100
```

Its first line, on this project: `Final model: model 1, "one Gaussian peak of one width" with "a second component 1.45 away".`

Add at the end of `my_chrom/model.py`:

```python
HELD = {"distance": 1.45}  # the distance of the impurity, held by the ansatz of the description
```

Add at the end of `my_chrom/description.toml`:

```toml
[addenda.ansatz.distance]
value = 1.45
uncertainty = 0.25
```

Save this as `my_chrom/terms/01.py`:

```python
from twinfit import held, mechanisms

term = held.reading(lambda: mechanisms.second(HELD["distance"]))
why = "the report: a second component in the asymmetry, at the distance that the scan gives and that the ansatz holds"
```

```bash
python -m twinfit loop my_chrom --sets 100
```

Its first line, on this project: `Final model: model 1, "one Gaussian peak of one width" with "a second component 1.45 away".`

A part of a `model.py` of your own for spectra of galaxies in km/s, which no example holds:

```python
SHARED = (
    "width",
    "share",
    "distance",
    "width_of_the_second",
)  # the share is the area of the second over that of the first
OWN = ("height", "center", "baseline")
START_SHARED = [50.0, 0.1, -50.0, 100.0]  # in the unit of the abscissa, here km/s
BOUNDS_SHARED = ([1.0, 0.0, -500.0, 1.0], [500.0, 2.0, 500.0, 1000.0])


def model(x, shared, own, design):
    width, share, distance, second = shared
    first = np.exp(-0.5 * ((x - own[1]) / width) ** 2)
    other = share * (width / second) * np.exp(-0.5 * ((x - own[1] - distance) / second) ** 2)
    return own[0] * (first + other) + own[2]
```

## 11. A term written by the researcher

When the term that the report points to is not among those of `python -m twinfit terms`, write it: `python -m twinfit card` gives its form, and section 11 of `TUTORIAL.md` an example.

1. **The term.** A term is a `Mechanism(name, family, parameter, start, wrap, lower, upper, formula=...)`: a name, a word for its family, any word, as `baseline`, which the package stores with the term and reads in no result, the name of the one parameter that it adds, where the search of that parameter starts, `wrap`, the bounds of the parameter, none where `lower` and `upper` are not given, and `formula`, the term in LaTeX between dollar signs with `f` the model before it and `a` its parameter, as `r"$f(x) + a\,x$"`, which the visual log typesets: without it the log says that its formula is not written. `python -m twinfit card` prints a term file of each kind in one page. The name of the parameter is printed as it is written, so it carries its unit, as "shift of the center per microwatt, in Hz per microwatt".
2. **Its wrap.** `wrap(model, problem, n)` takes the model as it stands, the problem, which holds every curve, and the number of shared parameters before the term. It returns the model with the term, a function `new(x, shared, own, design)`, where `shared[n]` is the new parameter and `shared[:n]` the parameters before it. The refinement procedure rejects a `wrap` that does not take these three arguments. `design` holds the experimental conditions of the curve, as the description names them, `own[k]` and `shared[k]` the parameters of the model in the order of `OWN` and `SHARED` of `model.py`, and `x`, `shared` and `own` are arrays of numpy. A term that moves the abscissa calls the model at a moved `x`, as `model(x - shared[n] * design["power"], shared[:n], own, design)`, which moves each curve by `shared[n]` times its power. A fixed number is read inside `new` as `HELD["name"]`, since the refinement procedure gives every term file the `HELD` of `model.py`. A term that moves the place leaves `center` where `model.py` puts it, so a place that moves is written in `model.py`, as the `model.py` of section 9 whose place moves along the temperature does.
3. **One of three forms.** `new` may add a term to the model, as a step under a peak whose size is a share of its height, `model(x, shared[:n], own, design) + shared[n] * own[0] * 0.5 * (1.0 + erf((x - own[1]) / (2.0 ** 0.5 * shared[0])))`, with `erf` of `scipy.special`. It may multiply the model, as a gain of the detector that changes along the abscissa, `model(x, shared[:n], own, design) * (1.0 + shared[n] * (x - middle))`. That multiplies the terms retained before it too, about a middle that you choose as the zero of the change. Or it may replace the line and return a curve of its own, with no call of `model`: then it returns the whole curve, its baseline too, since what it does not add again is gone. The refinement procedure rejects such a term where its curve no longer reads a local parameter that the model read, and says which.

4. **A curve that replaces the line**, written out whole, as `01.py` of a fresh project of chromatography, `my_chrom_tail`, which holds no other term file. It is a Gaussian with an exponential tail, for the chromatograms of section 10, whose model holds the width `s = shared[0]`, the height `own[0]`, the place `own[1]` and the baseline `own[2]`. It is the other form of the asymmetry that section 10 read, a tail of the column where section 10 wrote an impurity, and it is run here beside it:

```bash
python -m twinfit example chromatography my_chrom_tail
```

Its first line, on this project: `Written to my_chrom_tail: description.toml, model.py, terms/ and 4 curves in traces/.`

Save this as `my_chrom_tail/terms/01.py`:

```python
import numpy as np
from scipy.special import erfc, erfcx
from twinfit.mechanisms import Mechanism


def wrap(model, problem, n):
    def new(x, shared, own, design):
        s, t = shared[0], shared[n]  # the width and the time constant of the tail
        d = (
            x - own[1]
        )  # the distance from the place: own[1] - x turns the tail toward smaller abscissa
        z = (s / t - d / s) / np.sqrt(2.0)
        tail = (
            own[0]
            * (s / t)
            * np.sqrt(np.pi / 2.0)
            * np.where(
                z > 0,
                np.exp(-0.5 * (d / s) ** 2) * erfcx(np.maximum(z, 0.0)),
                np.exp(0.5 * (s / t) ** 2 - d / t) * erfc(np.minimum(z, 0.0)),
            )
        )
        return tail + own[2]  # the line is replaced, so its baseline is added again

    return new


term = Mechanism("an exponential tail of the line", "tail", "time constant", 1.0, wrap, 1e-3, 100.0)
why = "the report: the asymmetry of the chromatograms, and a detector that answers with a time constant"
```

```bash
python -m twinfit loop my_chrom_tail --sets 100
```

Its first line, on this project: `Final model: model 1, "one Gaussian peak of one width" with "an exponential tail of the line".`

5. **Its start and its place among the files.** Start the new parameter at a size that the residuals give, and a parameter that the curve divides by, as `t`, near the width of the curve and away from zero. A term reads the shared parameters as the terms before it leave them: a tail in `02.py` after `along("width", ...)` in `01.py` reads the width that `along` makes at each experimental condition. A term that replaces the line drops the terms retained before it, so it goes first, as `01.py`.

Save this as `my_nmr/terms/03.py`:

```python
import numpy as np
from twinfit.mechanisms import Mechanism


def wrap(model, problem, n):
    def new(x, shared, own, design):
        middle = 0.5 * (x[0] + x[-1])
        slope = shared[n] * (design["temperature"] - 305.0)
        return model(x, shared[:n], own, design) + slope * (x - middle)

    return new


term = Mechanism(
    "a slope of the baseline that grows with the temperature",
    "baseline",
    "slope per kelvin",
    0.0,
    wrap,
)
why = "a test of a term of my own: a drift of the baseline that a warmer probe could leave"
```

```bash
python -m twinfit loop my_nmr
```

Its first line, on this project: `Final model: model 1, "one Lorentzian line of one width" with "width changes with temperature".` Its second line: `Rejected: "a cosine of period 3" (02.py), "a slope of the baseline that grows with the temperature" (03.py).`

Save this as `my_nmr/terms/04.py`:

```python
import numpy as np
from twinfit.mechanisms import Mechanism


def term_at(period):
    def wrap(model, problem, n):
        def new(x, shared, own, design):
            return model(x, shared[:n], own, design) + shared[n] * np.cos(2.0 * np.pi * x / period)

        return new

    return Mechanism(
        f"a fringe fixed to the abscissa, of period {period:g}",
        "periodic",
        f"fringe of period {period:g}",
        0.0,
        wrap,
    )


term = term_at(3.0)
why = "a test of a term of my own with a chosen number: a fringe that the optics could leave"
```

```bash
python -m twinfit scan my_nmr terms/04.py 2 3 4
```

## 12. With an agent

The protocol of an agent's turn is `agent/AGENT.md`, which `python -m twinfit guide` prints.

## 13. More examples, of other fields

`python -m twinfit guide examples` prints the worked examples, `twinfit/EXAMPLES.md`: projects of other fields, each written by `python -m twinfit example NAME DIR` with a truth that its folder does not hold.

```bash
python -m twinfit example satellite my_satellite
```

Its first line, on this project: `Written to my_satellite, with white noise: description.toml, model.py, terms/ and the curves in traces/. twinfit/EXAMPLES.md gives the simulated values and the result.`

```bash
python -m twinfit loop my_satellite --n 0
```

Its first line, on this project: `Final model: model 0, "one Gaussian line of one width".`

## 14. Limits of the package

- It names a place, a kind and an experimental condition of what is missing, never its cause.
- The twin simulates its synthetic curves at the noise that the description gives, so it takes that noise as right.
- With 30 simulated data sets, the default, a finding can exceed all of them and no more: its chance is then the smallest that 30 simulated data sets give.
- A critical value estimated on 30 simulated data sets, the default, is exceeded by about 7.6% of the models that lack nothing.
- A term much smaller than the noise can be missing while no finding exceeds its critical value.
- Glitches and a noise that grows with the signal are kinds of the report that no term of the mean fills.
- A proposal for the experiment is estimated on the data sets that the twin simulates, so its ratio moves from run to run: the page says within how much, about one over the root of their number.
- A term in the wrong frame leaves a lack of fit of its own.
- Two forms of one effect, as a Lorentzian added to a line and a Voigt line in its place, are not set side by side by one run of the refinement procedure, which fits each term file on top of the ones before it.
- One lack of fit can light several findings at once: a slope of the baseline lights a slow trend over the span of each curve and a periodic structure along the abscissa together.
- The standard deviations of the local parameters of each curve count what the shared ones leave uncertain, but no twin reads them, as it reads the shared ones.
- `along` multiplies a parameter by one plus its coefficient times the experimental condition, so it cannot move a parameter that sits near zero, as a place read less the offset of its abscissa can.
- `second` takes one distance and copies the curve there, at its own width: a second line whose distance or share follows an experimental condition is written in `model.py`, as a function of the experimental conditions, as a place is.
- A lever along an experimental condition reads the model at experimental conditions past those of the curves, and holds as far as the model holds there.
- The refinement procedure can end in words that the runs above do not show.
