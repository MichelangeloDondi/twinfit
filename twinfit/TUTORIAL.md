# Tutorial

This tutorial leads from a set of simulated spectra to a model whose terms are tested. The commands take about five minutes on a laptop. The numbers and figures below are their output with version 1.0.1.

## 1. Terms used

![Four simulated spectra at four temperatures, and the parts of a curve](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/twinfit/examples/figures/tutorial_0.png)

**Figure 1.** *The simulated spectra of this tutorial. (a) Four spectra of one resonance at four temperatures, displaced vertically. (b) The parts of a curve, on the spectrum at 290 K. The width is that of the joint fit of section 4.*

Each spectrum of Fig. 1 is a curve. A **shared parameter** has one value for all the curves, and an **own parameter** has one value for each curve. A **setting** is a condition of the experiment that changes from curve to curve, here the temperature.

The **simulated data sets** are drawn from the fitted model with the stated noise and are fitted in the same way as the data. This is a parametric bootstrap (Efron and Tibshirani, *An Introduction to the Bootstrap*, 1993). Twinfit calls them the twin of the fit.

The **excess** of a statistic S of the residuals is E = (S − m)/(q − m), where m and q are its median and its 95th percentile over the simulated data sets. A report contains many statistics. Its **critical value** is the 95th percentile, over the simulated data sets, of the largest excess of the whole report, which accounts for their number (Westfall and Young, *Resampling-Based Multiple Testing*, 1993).

The **core** of a curve ends at half a width from its center, the **flanks** at two widths and the **wings** at eight (Fig. 1b). The **asymmetry** is the difference between the two sides.

A **term** adds one effect and one parameter to the model. The **Bayesian information criterion** is χ² plus the number of parameters times the logarithm of the number of samples.

## 2. Installation

```bash
python -m pip install "twinfit[log]"
```

Twinfit needs Python 3.12 or later on Linux or macOS, with numpy and scipy. The option `log` installs matplotlib for the figures. On Windows it runs in the Windows Subsystem for Linux.

## 3. A project folder

```bash
python -m twinfit example nmr my_nmr
```

This command writes a project with four simulated spectra of one nuclear magnetic resonance, taken at 290, 300, 310 and 320 K. A project has four parts. The folder `traces/` contains one text file for each curve. The file `description.toml` states what was measured, each curve with its settings, and the noise:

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

# three more curves

[noise]
from = "value"
value = 0.01

[addenda]
model = "model.py"
```

The file `model.py` contains the first model, here a Lorentzian line with one width for all spectra and with a height, a center and a baseline for each:

```python
"""The first model of the spectra: one Lorentzian line of one width, with a height, a center and a
baseline for each."""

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

The folder `terms/` is empty. It will contain the terms that you add.

## 4. The first fit

```bash
python -m twinfit loop my_nmr
```

The four spectra are fitted jointly, and 30 data sets are simulated from the fit and fitted again. The result is in `my_nmr/loop/report.md`, a page with this figure:

![The residuals of the first model at four temperatures, and the excess of their statistics](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/twinfit/examples/figures/tutorial_1.png)

**Figure 2.** *Report of the first model. (a) Residuals averaged over 25 intervals, with their standard errors. (b) Excess of each statistic of the residuals. The dashed line is the critical value.*

The report says, with its figure numbered as on this page:

> The four curves were jointly fitted with the model "one Lorentzian line of one width". The curves share the parameter width, and each has its own height, center and baseline. The fit gives χ² = 1923.0 for 1591 degrees of freedom. The reduced χ² of 1.21 lies 6 standard deviations above one, so the model is incomplete or the noise is underestimated.

> The residuals in the flanks and core of the curves change with temperature, with excesses of 37.0 and 25.6 (Fig. 2b). In the flanks they are negative at 290 K and positive at 320 K, and in the core the signs are reversed. Other statistics exceed the critical value of 4.0 as well, since one deviation affects many of them. What is missing from the model therefore changes the flanks and core of the curves with temperature. Its physical origin is to be proposed by the researcher.

The report gives the part of the line and the setting along which the residuals change. It names no physical cause.

## 5. A physical term

A change of the core and the flanks together is a change of the width. A proton that exchanges with the water of the solvent has the additional width k/π, and the exchange rate k grows with the temperature. Write this as the file `my_nmr/terms/01.py`:

```python
from twinfit import mechanisms

term = mechanisms.along("width", "temperature")
why = "the proton exchanges with the water of the solvent, and its exchange rate, which adds to the width, grows with the temperature"
```

`along` multiplies the shared parameter `width` by 1 + a z, where z is the deviation of the temperature from its mean over the curves, in units of its standard deviation, and a is the new parameter. `why` states the physical reason and appears in every report. `python -m twinfit terms` lists the terms of the package, among them a second component, a pedestal, a tail, a periodic structure and three kinds of broadening.

An effect that is the same in all curves can also appear as a change with a setting, if a shared parameter of the model takes over its mean. A constant term is then worth a test too.

## 6. The second fit

Run the same command again:

```bash
python -m twinfit loop my_nmr
```

![The residuals of the second model at four temperatures, and the excess of their statistics](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/twinfit/examples/figures/tutorial_2.png)

**Figure 3.** *Report of the second model, as in Fig. 2. No statistic exceeds the critical value.*

> The four curves were jointly fitted with the model "one Lorentzian line of one width", extended by "width changes with temperature". The curves share the parameters width and width along temperature, and each has its own height, center and baseline. The fit gives χ² = 1587.4 for 1590 degrees of freedom. The reduced χ² of 1.00 is consistent with one, which is expected with a standard deviation of 0.035. The term "width changes with temperature" reduces χ² from 1923.0 to 1587.4 and the Bayesian information criterion by 328.2.

> No statistic of the position, the shape or the noise exceeds the critical value of 3.8 (Fig. 3b). The data give no evidence for a further term. A term much smaller than the noise can still be missing.

> The fit gives width = 2.1182 ± 0.0050 and width along temperature = 0.0433 ± 0.0024, where the uncertainties are standard errors of the fit. The width changes by 0.00820 ± 0.00044 per K. Fits of 30 simulated data sets recover them without a significant bias, and 97% of their 95% confidence intervals contain them. The variance of the residuals agrees with the stated noise at every height of the curves.

A term is retained if its fit converges inside its bounds, the Bayesian information criterion decreases by more than 2, and fits of data simulated from the new model return its parameters. The visual log `my_nmr/loop/log.pdf` shows each step of the procedure in figures with captions, on 17 slides.

## 7. A term that the data do not require

A term that no statistic suggests is rejected. With a periodic structure as `my_nmr/terms/02.py`,

```python
from twinfit import mechanisms

term = mechanisms.periodic(3.0, "cosine")
why = "a test of the selection, since no statistic gives a periodic structure of 3 Hz"
```

the criterion increases by 7.2, and the model stays as it was. A rejected file can remain in the folder.

Some effects are known from theory but are too small for the data to determine. Give such a term its theoretical value and uncertainty, and fix it:

```python
term = mechanisms.pedestal(4.0, theory=(0.01, 0.005))
hold = True
```

It then adds no free parameter, and its uncertainty is propagated to the other parameters.

## 8. The next measurement

The report also estimates how much a change of the experiment would reduce the uncertainties. The description of the project lists the changes that are possible, for example

```toml
[addenda.lever.quieter]
kind = "noise"
factor = 0.5
words = "a quieter detector, which halves the noise of each sample"
```

The kinds are `noise`, `repeats`, `samples`, `span`, `covariate` for new values of a setting, `characterization` for a better known constant, and `setup`. Each change is applied to the simulated data sets, which are then fitted, and the report gives those that reduce the error most.

## 9. Your own data

```bash
python -m twinfit init my_project
```

This writes a `description.toml` and a `model.py` with comments. Fill them in this order.

1. Write one text file for each curve, with the abscissa and the value in two columns.
2. Describe the curves, their settings and their units in `description.toml`.
3. Write the model in `model.py`. The function `model(x, shared, own, design)` returns the curve, where `design` contains its settings. `SHARED` and `OWN` name the parameters, `START_SHARED` and `start_own(record)` give their starting values, and `BOUNDS_SHARED` limits them.
4. State the noise.

The noise can be one standard deviation (`from = "value"`), a column of the data files (`"column"`), a law of your own (`"model"`), or an estimate from the differences of neighboring samples (`"neighbors"`, the default) or from the residuals of the first fit (`"residuals"`). If a detector filters the signal, the noise of neighboring samples is correlated. State the size of the noise in this case and add `correlated = true`, or the correlation of two neighboring samples as a number. For photon counts use `python -m twinfit counts DIR`.

If the physics gives the functional form of an effect, write it into `model.py` with its constants as shared parameters. The [worked examples](EXAMPLES.md) contain five such models.

## 10. A term with an unknown position

A second component needs the distance at which it stands. `scan` fits it at several distances:

```bash
python -m twinfit example satellite cells
python -m twinfit scan cells "second(x)" 6 8 10 12 14 16 18
```

Of these distances the criterion is smallest at 12. The output then asks for smaller steps, down to about 0.02:

```bash
python -m twinfit scan cells "second(x)" 11.96 11.98 12 12.02 12.04
```

The minimum is at 12.015 ± 0.016 in the unit of the abscissa, where the simulated distance is 12. The result is written as a term, `term = mechanisms.second(12.015)`.

## 11. A term of your own

A term that is not in the list is written as a `Mechanism`. The function `wrap` receives the model before the term and the number n of its shared parameters, and returns the model with the new parameter `shared[n]`:

```python
from twinfit.mechanisms import Mechanism


def wrap(model, problem, n):
    """The model with a slope of the baseline that is proportional to the temperature."""

    def new(x, shared, own, design):
        slope = shared[n] * (design["temperature"] - 305.0)
        return model(x, shared[:n], own, design) + slope * (x - x.mean())

    return new


term = Mechanism("a slope of the baseline", "baseline", "slope per kelvin", 1e-5, wrap)
why = "a drift of the electronics with the temperature would tilt the baseline"
```

As `my_nmr/terms/02.py` this term increases the criterion by 7.3 and is rejected. The arguments of `Mechanism` are the name of the term, its family, the name of the new parameter, its starting value and `wrap`. Bounds and a formula for the log can be added.

## 12. Several possible causes

If several effects could cause the same deviation, write a term file for each of them, as in section 5, into the folder `candidates/01/` and run

```bash
python -m twinfit turn DIR --alone
```

Twinfit fits the candidates one by one and in combination. It reports the smallest set that describes the data, the causes that no other can replace, and the groups that the data cannot separate. The [example of two causes](https://github.com/MichelangeloDondi/twinfit/blob/main/examples/two-causes/README.md) shows this on simulated spectra. An AI agent can propose the candidates, and `python -m twinfit guide` prints its instructions.

## 13. More examples

The [worked examples](EXAMPLES.md) show eleven simulated experiments from different fields. [Published CO₂ spectra and galaxy rotation curves](https://github.com/MichelangeloDondi/twinfit/blob/main/examples/README.md) are analyzed in the repository, and `python -m twinfit guide rubidium` shows spectra that I recorded.

## 14. Limits

The report gives the location, the shape and the setting of a deviation, and the physical cause remains your proposal. A retained term improves the description of the data, which does not prove that its physical reason is right.

The simulations use the stated noise. If it is wrong, the uncertainties are wrong too, so read the sentence of the report on the variance of the residuals first.

With 30 simulated data sets a correct model shows an excess above the critical value in 4 to 9% of the cases. Repeat a run with a statistic close to the critical value with `--sets 100`. A term much smaller than the noise cannot be detected, and a term that the other parameters absorb completely leaves no residual at all.

[Scope and limits](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/LIMITS.md) gives the conditions under which these numbers were measured.
