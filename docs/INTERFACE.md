# Python interface

This page lists the functions and classes that every version 1 keeps, with their parameters. It is written from the documentation in the code by [`make_interface.py`](make_interface.py). The [manual](../twinfit/README.md#python-interface) shows how to use them, and `help(twinfit.fit)` prints the same text in Python.

## Curves, model and fit

### `twinfit.fit`

```python
twinfit.fit(problem, shared0=None, own0=None, max_iter=80, tol=0.0001)
```

Fit every curve of a problem jointly by weighted least squares.

Parameters:

- `problem` (Problem): The curves, the model and its parameters.
- `shared0` (sequence of float, optional): The starting values of the shared parameters. By default those of the problem.
- `own0` (sequence of sequences of float, optional): The starting values of the parameters of each curve, one row for each curve. By default those of the problem.
- `max_iter` (int): The largest number of steps.
- `tol` (float): The search has ended when the next step would change every parameter by less than this share of its standard deviation.

Returns (Fit): `shared` and `own` are the fitted values, `sd` and `cov` the standard deviations and the covariance matrix of the shared parameters, `chi2` and `dof` the chi square and the degrees of freedom, and `converged` whether the search has ended. The standard deviations contain a correlation of the noise that a curve declares, and `correlated` says so. `at_bound` lists the places of the shared parameters at a bound, and `sd_released` the standard deviations with these parameters free. A parameter that the data determine only together with others has no standard deviation, and `no_bar(j)` says why.

Raises `FloatingPointError`: The model does not give a number at the starting values.

Raises `numpy.linalg.LinAlgError`: A parameter changes no curve at the starting values.

The search also ends if a full step would lower chi square by less than the rounding of the arithmetic. It ends as well if the search lowers chi square no further and a full step would lower it by less than 1% of its value per degree of freedom. Before the end it changes the combinations of parameters that the derivatives leave undetermined, and it goes on if chi square decreases along one of them. The fit has not converged if its derivatives, which are central differences, change by more than 10% when their step is doubled. This share is `doubled_step` of the result.

### `twinfit.Problem`

```python
twinfit.Problem(
    records,
    model,
    shared,
    own,
    start_shared,
    start_own,
    centre=None,
    name="the working model",
    bounds_shared=None,
    bounds_own=None,
    center=None,
)
```

Curves, a model of all of them, and the names and starting values of its parameters.

Parameters:

- `records` (sequence of Record): The curves.
- `model` (callable): `model(x, shared, own, design)` returns one value for each position of `x`. `shared` and `own` are arrays of the parameters in the order of their names, and `design` holds the settings of the curve.
- `shared` (sequence of str): The names of the parameters that all the curves share.
- `own` (sequence of str): The names of the parameters that each curve has of its own, such as its height.
- `start_shared` (sequence of float): The starting values of the shared parameters.
- `start_own` (callable or sequence): `start_own(record)` returns the starting values of the parameters of one curve. A sequence gives one row for each curve.
- `centre`, `center` (callable, optional): `center(shared, own, design)` returns the position of the center of a curve, in either spelling of the argument. The report needs it to separate the core, the flanks and the wings.
- `name` (str): The name of the model in the reports.
- `bounds_shared` (pair of sequences, optional): The lower and the upper bounds of the shared parameters.
- `bounds_own` (callable or pair of sequences, optional): The bounds of the parameters of each curve, or a function that returns them for a record.

### `twinfit.Record`

```python
twinfit.Record(x, y, sd, design={}, name="", correlation=0.0)
```

One recorded curve. `dataclasses.replace(record, sd=...)` makes another one that keeps all the rest.

Parameters:

- `x` (sequence of float): The abscissa. Its values rise from the first to the last.
- `y` (sequence of float): The measured values, one for each position.
- `sd` (float or sequence of float): The standard deviation of the noise, one number or one for each sample.
- `design` (dict): The settings of the experiment under which the curve was measured, as {"temperature": 300.0}.
- `name` (str): The name of the curve in the reports.
- `correlation` (float): The correlation of the noise of two neighboring samples, from 0 for independent samples to below 1. It falls by this factor from each sample to the next, as in a first-order autoregressive process. The simulated data sets contain it. The fit weights the samples as independent, and its standard deviations contain it.

### `twinfit.even`

```python
twinfit.even(x, within=0.05)
```

Return an abscissa in exactly equal steps, from its first value to its last.

Parameters:

- `x` (array of float): An abscissa whose steps differ only by the rounding of the file that it comes from.
- `within` (float): The largest distance of a value from its place in equal steps, as a share of a step.

Returns (array of float): The values in equal steps. The terms that apply a kernel need them.

Raises `ValueError`: A value is further away. Such a curve has to be put on equal steps by the researcher, who knows how it was taken.

## Runs and projects

### `twinfit.loop.run`

```python
twinfit.loop.run(
    folder, n=10, sets=30, report=True, max_seconds=None, workers=None, dictionary=False
)
```

Fit the model of a project, test its term files one after the other and write the reports.

Parameters:

- `folder` (str or Path): The folder of the project.
- `n` (int): The largest number of term files that are tested.
- `sets` (int): The number of simulated data sets for each model.
- `report` (bool): Whether the statistics of the residuals and the proposed changes of the experiment are calculated for each model. Without them the run is shorter.
- `max_seconds` (float, optional): The run ends between two of its steps once so many seconds have passed.
- `workers` (int, optional): The number of processes. By default every core, or the number in TWINFIT_WORKERS. The numbers of the run do not depend on it.
- `dictionary` (bool): Whether the reports name typical physical causes of each kind of deviation.

Returns (dict): `best` and `terms` are the name of the final model and its terms, `kept` and `refused` the term files with their results, `write_next` the next term file, `noise` the check of the noise, and `output["parameters"]` the values with their uncertainties. The files `loop/best.json` and `loop/model_K.json` hold all the numbers.

The output of the last run is kept until this one ends, and a run that stops on an error or is killed leaves it as it was. A lock allows one run at a time in a folder.

### `twinfit.turns.run`

```python
twinfit.turns.run(folder, sets=30, most=40, reviews=True, sizes=True)
```

Make one iteration in a project: compare the candidate terms alone and in combination.

Parameters:

- `folder` (str or Path): The folder of the project.
- `sets` (int): The number of simulated data sets for each model.
- `most` (int): The largest number of iterations that a project can have.
- `reviews` (bool): Whether the reviews of the last choice have to be written before the next iteration.
- `sizes` (bool): Whether the expected size of an effect has to be written before its candidate is fitted.

Returns (dict): The models up to this iteration (`path`), the rejected terms (`refused`), the number of the iteration (`turn`), the term file to write next (`write_next`) and what the comparison says (`candidates`). The page is `turns/page.md`.

Every model of the project is read from the last run or calculated, up to the first term file that does not exist yet.

### `twinfit.turns.attempt`

```python
twinfit.turns.attempt(folder, trials, sizes=True)
```

Fit the model with further terms, with no simulation and no report.

Parameters:

- `folder` (str or Path): The folder of the project.
- `trials` (list of lists of str): The term files of each trial. The files of one trial are fitted together.
- `sizes` (bool): Whether the expected size of an effect has to be written before its term is fitted, as for `run`.

Returns (list of dict): One row for each trial, with its chi square, the decrease of the Bayesian information criterion and the fitted values, or the reason why its fit has not converged.

Every fit is added to `turns/tries.json`, and the visual log shows it beside the iteration in which it was made.

### `twinfit.description.read`

```python
twinfit.description.read(path)
```

Read and check the description of a project.

Parameters:

- `path` (str or Path): The file `description.toml`.

Returns (Description): The curves with their settings and units, the noise and the further entries.

Raises `ValueError`: An entry is missing or wrong, such as a file that does not exist, a setting without a value or a unit, or a constant without an uncertainty. The message names it.

### `twinfit.examples.gallery.write`

```python
twinfit.examples.gallery.write(name, folder, level=1.0, kind=None)
```

Write a worked example as a project.

Parameters:

- `name` (str): The name of the example, such as "clock". EXAMPLES.md describes the eleven examples.
- `folder` (str or Path): A folder that does not contain a project.
- `level` (float): The noise is multiplied by this number.
- `kind` (str, optional): The kind of the noise, such as `correlated` or `counts`. By default that of the example.

Returns (str): The missing effect and the true values in words.

### `twinfit.version.check`

```python
twinfit.version.check(root=None)
```

Return the version of the package after a comparison of its files with the digest of this version.

Parameters:

- `root` (Path, optional): The folder of the package. By default the one that is imported.

Returns (str): The version, as "1.0.0".

Raises `ValueError`: A file differs from that of the released version. A change of the package needs a new version, with its digest in `VERSIONS`.

## Terms

![The effect of twelve terms on one line](figures/terms.png)

**Figure 1.** *Effect of each term on a calculated Lorentzian line of width 1, before (dashed) and after (blue). The sizes are chosen large to be visible. For `bent` the line stands away from the middle of the abscissa. For `along` the line is shown at the lowest (light) and at the highest (dark) of three settings.*

A file in `terms/` assigns one of these terms to `term`. The functions return a `Mechanism`. Their parameters `ground` and `theory` are those of `Mechanism` and are not repeated below.

### `twinfit.mechanisms.Mechanism`

```python
twinfit.mechanisms.Mechanism(
    name, family, parameter, start, wrap, lower=-inf, upper=inf, ground="", theory=None, formula=""
)
```

A term: a change of the model that adds one shared parameter.

Parameters:

- `name` (str): The name of the term in the reports.
- `family` (str): A free word for the kind of term, such as "kernel".
- `parameter` (str): The name of the new shared parameter.
- `start` (float): The size from which a search of its value begins.
- `wrap` (callable): `wrap(model, problem, n)` returns the extended model. Its new parameter is `shared[n]`, and `model` takes the parameters `shared[:n]`.
- `lower`, `upper` (float): The bounds of the parameter.
- `ground` (str): The theory on which the term rests, in one sentence. Without it the term is a guess.
- `theory` (tuple of float, optional): The theoretical value of the parameter and its standard deviation.
- `formula` (str): What the term does to the model f, in the mathematical notation of matplotlib. The visual log shows it.

### `twinfit.mechanisms.widened`

```python
twinfit.mechanisms.widened(
    size=lambda design: 1.0,
    name="a kernel with exponential wings",
    parameter="kernel variance",
    start=1.0,
    ground="",
    theory=None,
)
```

The curve convolved with exp(-|u| / b) / (2 b), a kernel with exponential wings.

Parameters:

- `size` (callable or float): The expected scale of the kernel in the unit of the abscissa, a number or a function of the settings. The scale is b = sqrt(a) size(design), with the new parameter a.
- `name`, `parameter` (str): The names of the term and of its parameter.
- `start` (float): The starting value of a. The value 1 is the scale that `size` gives.

The parameter is a variance over the variance that `size` gives. The curve then changes in proportion to it near zero, and a search can end at a = 0, where the term is absent. Each curve gains a variance of 2 b^2. The model is calculated on steps of at most a 64th of the width of the tallest curve. Where another term bends the abscissa, the curve is calculated on equal steps that do not move with the bend and is taken back to the bent points by a cubic with a continuous slope. A line between neighbors would give the chi square a corner at every point.

### `twinfit.mechanisms.displaced`

```python
twinfit.mechanisms.displaced(
    reach=lambda design: 1.0,
    name="a displacement of linear density",
    parameter="depth squared",
    start=1.0,
    ground="",
    theory=None,
)
```

A mixture of copies of the curve that are displaced toward larger abscissas by d v, where v has the density 2 v between 0 and 1.

Parameters:

- `reach` (callable or float): The expected largest displacement in the unit of the abscissa, a number or a function of the settings. The displacement is d = sqrt(a) reach(design), with the new parameter a.
- `name`, `parameter` (str): The names of the term and of its parameter.
- `start` (float): The starting value of a. The value 1 is the displacement that `reach` gives.

The mixture is taken about its mean, so the center of a curve does not move when the term enters. The copy that is not displaced lies 2 d / 3 below that center. The term adds a variance of d^2 / 18, in proportion to a, and an asymmetry toward smaller abscissas, with a third central moment of -d^3 / 135, since most copies are displaced nearly as far as d.

### `twinfit.mechanisms.along`

```python
twinfit.mechanisms.along(
    parameter, key, power=1, ground="", theory=None, lower=-np.inf, upper=np.inf
)
```

A shared parameter that changes with a setting, p (1 + a z).

Parameters:

- `parameter` (str): The name of the shared parameter p.
- `key` (str): The name of the setting. z is the setting minus its mean over the curves, divided by its standard deviation over them.
- `power` (int): With 2, z is replaced by its square minus the mean of the square. Other values are refused.
- `lower`, `upper` (float): The bounds of a. With `lower=0.0` the parameter can only grow with the setting.

### `twinfit.mechanisms.gaussian_width`

```python
twinfit.mechanisms.gaussian_width(
    along=None, name=None, parameter=None, ground="", theory=None, start=None
)
```

The curve convolved with a Gaussian, whose standard deviation a is the new parameter, in the unit of the abscissa.

Parameters:

- `along` (str or callable, optional): A setting in proportion to which the width changes, or a function of the settings by which it is multiplied. With the name of a setting, a is the width at the mean of this setting.
- `name`, `parameter` (str, optional): The names of the term and of its parameter.
- `start` (float, optional): The starting value of a, 0.3 by default. At zero a search would not begin, since the change of the curve grows with the square of a.

### `twinfit.mechanisms.lorentzian_width`

```python
twinfit.mechanisms.lorentzian_width(
    along=None, name=None, parameter=None, ground="", theory=None, start=None
)
```

The curve convolved with a Lorentzian, whose full width a at half maximum is the new parameter, in the unit of the abscissa.

Parameters:

- `along` (str or callable, optional): A setting in proportion to which the width changes, or a function of the settings by which it is multiplied. With the name of a setting, a is the width at the mean of this setting.
- `name`, `parameter` (str, optional): The names of the term and of its parameter.
- `start` (float, optional): The starting value of a, 0.1 by default.

### `twinfit.mechanisms.exponential_width`

```python
twinfit.mechanisms.exponential_width(
    along=None, name=None, parameter=None, ground="", theory=None, start=None
)
```

The curve convolved with exp(-|u| / b) / (2 b), whose decay length b is the new parameter, in the unit of the abscissa.

Parameters:

- `along` (str or callable, optional): A setting in proportion to which the width changes, or a function of the settings by which it is multiplied. With the name of a setting, b is the decay length at the mean of this setting.
- `name`, `parameter` (str, optional): The names of the term and of its parameter.
- `start` (float, optional): The starting value of b, 0.3 by default. At zero a search would not begin, since the change of the curve grows with the square of b.

The kernel is the Fourier transform of a coherence that falls as 1 / (1 + (2 pi b t)^2).

### `twinfit.mechanisms.pedestal`

```python
twinfit.mechanisms.pedestal(stretch=8.0, ground="", theory=None, lower=0.0, upper=np.inf)
```

A copy of the curve that is wider about its center, of area a times the area of the curve.

Parameters:

- `stretch` (float): How many times wider the copy is.
- `lower`, `upper` (float): The bounds of the area. A negative `lower` also allows a copy that takes away.

The area is not negative by default. With no bound a fit can return a negative pedestal where the model draws its wings too high, and this changes the width of the curve.

### `twinfit.mechanisms.bent`

```python
twinfit.mechanisms.bent(ground="", theory=None)
```

A nonlinear abscissa: the model is calculated at x + a (x - middle)^2 / half, with the middle and the half span of the abscissa of the first curve.

### `twinfit.mechanisms.second`

```python
twinfit.mechanisms.second(distance, ground="", theory=None, lower=0.0, upper=np.inf)
```

A second copy of the curve, a times as large, such as an impurity or a line of another species.

Parameters:

- `distance` (float): The distance of the copy in the unit of the abscissa. With a negative one it lies before the curve.
- `lower`, `upper` (float): The bounds of the relative size, which is not negative by default.

The copy is taken without the straight line that the model has far from the curve, so that it adds nothing to the offset or the slope of the curve.

### `twinfit.mechanisms.tail`

```python
twinfit.mechanisms.tail(stretch=2.0, side="upper", ground="", theory=None, lower=0.0, upper=np.inf)
```

A copy of the curve that is wider, taken on one side of its center, such as the slow release of a chromatographic column or the decay of a detector. The whole copy has the relative area a, and its side adds a / 2.

Parameters:

- `stretch` (float): How many times wider the copy is.
- `side` (str): "upper" for the side of larger abscissas or "lower" for the other.
- `lower`, `upper` (float): The bounds of a. A negative `lower` also allows a copy that takes away.

The copy is taken without the baseline that the model has far from the curve, so that the tail adds no step. It rises at the center over one sample, since an edge that jumps from sample to sample would stop the search of the center.

### `twinfit.mechanisms.level`

```python
twinfit.mechanisms.level(power=2, ground="", theory=None)
```

A power of the abscissa in the background, a ((x - middle) / half)^power, of one size a for all the curves. The middle and the half span are those of all the abscissas together.

Parameters:

- `power` (int): 1 for a slope, 2 for a curvature, or 3.

### `twinfit.mechanisms.periodic`

```python
twinfit.mechanisms.periodic(period, part="cosine", ground="", theory=None)
```

A cosine or a sine of the abscissa about the center of each curve, of one amplitude a for all the curves, such as the fringe of an etalon.

Parameters:

- `period` (float): The period in the unit of the abscissa.
- `part` (str): "cosine" or "sine". A periodic function of unknown phase is the sum of both terms.
