# Worked examples

Eleven simulated experiments from different fields show what Twinfit reports when a model is incomplete. In each of them the first model lacks one effect, or the noise differs from the stated one. `python -m twinfit example NAME DIR` writes the data, the first model and the description of an example into the folder DIR, without the true values.

![The residuals of the first model of each of the eleven examples](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/examples/all.png)

**Figure 1.** *Residuals of the first model of each simulated example, with one curve in each row and the lowest setting at the bottom. The scale of each panel is given by its largest residual.*

![The deviation of every fitted parameter from its true value, with the first model and with the corrected model](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/examples/recovered.png)

**Figure 2.** *Deviation of the fitted parameters from their true values in units of their standard errors, with the first model (orange) and with the corrected model (blue). The gray band marks two standard errors. The axis is linear inside the band and logarithmic outside.*

Fig. 1 shows the residuals of the first models. In the corrected models every fitted parameter agrees with its true value within two standard errors, while the first models are wrong by up to 200 (Fig. 2). The excess, the critical value and the other terms are defined in the [tutorial](TUTORIAL.md).

The program below each title writes the example. Panels (a) to (c) of each figure show the curves with the first model, its residuals in units of their standard error, and the residuals of the corrected model.

## Broad pedestal of lines from a gas cell

`python -m twinfit example pedestal DIR`

![Broad pedestal of lines from a gas cell: the curves, the residuals of the first model and those with the missing term](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/examples/pedestal.png)

Absorption lines at five pressures were simulated with a pedestal six times wider than the Gaussian line and with 4% of its area. The residuals of the Gaussian model deviate in the wings and the flanks of the line. A scan of the width of a pedestal gives the lowest χ² at a factor of 6, and the reduced χ² decreases from 1.124 to 0.9936. The fitted area is 0.0418 ± 0.0018. A line width that changes with the pressure is rejected.

## Weak satellites of lines from a gas cell

`python -m twinfit example satellite DIR`

![Weak satellites of lines from a gas cell: the curves, the residuals of the first model and those with the missing term](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/examples/satellite.png)

Each line has a second component 12 MHz above it, with 8% of its area. The residuals of the single Gaussian line deviate most in the asymmetry. A scan of the distance gives a component at 12.0 MHz, and the reduced χ² decreases from 38.05 to 0.9948. The fitted area is 0.08004 ± 0.00021. A line broadened by a kernel with exponential wings leaves a reduced χ² of 28.6 and a width that is wrong by 29%.

## Saturated transition in fluorescence

`python -m twinfit example saturation DIR`

![Saturated transition in fluorescence: the curves, the residuals of the first model and those with the missing term](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/examples/saturation.png)

The width of the line grows with the power P as w₀(1 + P/Pₛ)^½, with w₀ = 1 MHz and Pₛ = 50 mW. With one common width the residuals in the core and the flanks change with the power. This law, with both constants as shared parameters, decreases the reduced χ² from 12.57 to 1.15 and gives w₀ = 0.9969 ± 0.0028 MHz and Pₛ = 49.36 ± 0.42 mW. The report of this model then finds the three outliers that were simulated in one of the curves. A width proportional to the power leaves 1.217, and the flanks still change with the power.

<details>
<summary>The model with the missing term, <code>model.py</code></summary>

```python
"""A model of one's own: the width of the line grows with the power by the law of saturation, its
two numbers shared."""

import numpy as np

# the full width at half maximum at no power, in MHz, and the power of saturation, in mW
SHARED = ("width at no power", "saturation power")
OWN = ("height", "center", "background")  # of each record
START_SHARED = [1.5, 30.0]
BOUNDS_SHARED = ([0.05, 1.0], [20.0, 1000.0])
CENTER = "center"
NAME = "one Lorentzian line whose width saturates with the power"
# the model in LaTeX, which the visual log typesets
EQUATION = r"$\frac{h}{1 + (2\,(x - x_0)/w)^2} + b,\quad w = w_0\,\sqrt{1 + P/P_s}$"
# each letter of EQUATION, which the visual log writes under it
LETTERS = {
    "h": "the height",
    "x_0": "the center",
    "w_0": "the width at no power",
    "P": "the power",
    "P_s": "the power of saturation",
    "b": "the background",
}


def model(x, shared, own, design):
    width = shared[0] * np.sqrt(1.0 + design["power"] / shared[1])
    return own[0] / (1.0 + (2.0 * (x - own[1]) / width) ** 2) + own[2]


def start_own(record):
    base = float(np.median(record.y))
    return [float(record.y.max() - base), float(record.x[np.argmax(record.y)]), base]


def center(shared, own, design):
    return own[1]
```

</details>

## Detector with a low-pass filter

`python -m twinfit example filter DIR`

![Detector with a low-pass filter: the curves, the residuals of the first model and those with the missing term](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/examples/filter.png)

The model of these absorption dips is complete, and the filter correlates the noise of neighboring samples by 0.8. The report gives the correlated noise as the largest deviation, before the flanks and the wings. With one sample in 15 (`python -m twinfit thin`) no deviation is left. The width is 1.2007 ± 0.0013 pm for a true value of 1.2 pm, with a standard error four times larger than the one that ignores the correlation. A pedestal under the dips is rejected.

## Autoionizing resonance

`python -m twinfit example fano DIR`

![Autoionizing resonance: the curves, the residuals of the first model and those with the missing term](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/examples/fano.png)

The simulated line is a Fano profile with q = 3 and a half width of 2 meV, and the first model is a Lorentzian line. Its residuals deviate most in the asymmetry. The Fano profile decreases the reduced χ² from 475.4 to 1.001 and gives q = 2.9971 ± 0.0017 and a half width of 1.99966 ± 0.00088 meV. A tail on one side of the Lorentzian line is rejected.

<details>
<summary>The model with the missing term, <code>model.py</code></summary>

```python
"""A model of one's own: a Fano profile, the line of a discrete state that interferes with a
continuum, its half width and its asymmetry q shared."""

import numpy as np

# the half width of the resonance, in meV, and the asymmetry of the profile
SHARED = ("half_width", "q")
OWN = ("height", "center", "background")  # of each record
START_SHARED = [1.5, 2.0]
BOUNDS_SHARED = ([0.05, 0.1], [20.0, 50.0])
CENTER = "center"
NAME = "one Fano profile"
# the model in LaTeX, which the visual log typesets
EQUATION = (
    r"$h\,\frac{(q + \epsilon)^2}{(1 + \epsilon^2)(1 + q^2)} + b,\quad \epsilon "
    r"= (x - x_0)/\Gamma$"
)
# each letter of EQUATION, which the visual log writes under it
LETTERS = {
    "h": "the height",
    "q": "the asymmetry",
    "x_0": "the center",
    r"\Gamma": "the half width",
    "b": "the background",
}


def model(x, shared, own, design):
    e = (x - own[1]) / shared[0]
    q = shared[1]
    return own[0] * ((q + e) ** 2 / (1.0 + e**2)) / (q * q + 1.0) + own[2]


def start_own(record):
    base = float(np.median(record.y))
    top = int(np.argmax(np.abs(record.y - base)))
    return [float(record.y[top] - base), float(record.x[top]), base]


def center(shared, own, design):
    return own[1]
```

</details>

## Photon counting

`python -m twinfit example counts DIR`

![Photon counting: the curves, the residuals of the first model and those with the missing term](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/examples/counts.png)

The model of these emission lines is complete, and the noise is the square root of the counts. With a constant noise the report gives a noise that increases with the signal as the largest deviation. With the noise of a counter (`python -m twinfit counts`) the reduced χ² decreases from 4.509 to 0.9841. The half width is 1.5009 ± 0.0032 GHz for a true value of 1.5 GHz. A pedestal under the lines is rejected.

## Light shift of an atomic clock

`python -m twinfit example clock DIR`

![Light shift of an atomic clock: the curves, the residuals of the first model and those with the missing term](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/examples/clock.png)

The center of the resonance shifts by 0.025 Hz per microwatt of probe power, from 0.12 Hz at zero power. With one common center the residuals in the core and the asymmetry change with the power. A center proportional to the power decreases the reduced χ² from 31.81 to 0.9721. The frequency at zero power is 0.12000 ± 0.00038 Hz and the shift 0.025051 ± 0.000058 Hz/µW, to which the calibration of the power adds 0.00050 Hz/µW. A free center for each curve fits equally well, but no parameter then gives the frequency at zero power.

<details>
<summary>The model with the missing term, <code>model.py</code></summary>

```python
"""A model of one's own: the center of the line moves with the power of the probe, the light shift,
from the frequency of the clock at no power, which the model then measures."""

import numpy as np

# the full width, in Hz, the center at no power less the nominal frequency, in Hz, and its shift, in
# Hz for each microwatt
SHARED = ("width", "clock frequency", "light shift")
OWN = ("height", "background")  # of each record
START_SHARED = [1.0, 0.0, 0.0]
BOUNDS_SHARED = ([0.05, -3.0, -1.0], [10.0, 3.0, 1.0])
# the powers read times this, calibrated within 2 per cent, which description.toml holds
HELD = {"power scale": 1.0}
NAME = "one Lorentzian line whose center moves with the power"
# the model in LaTeX, which the visual log typesets
EQUATION = r"$\frac{h}{1 + (2\,(x - \nu_0 - \delta\,P)/w)^2} + b$"
# each letter of EQUATION, which the visual log writes under it
LETTERS = {
    "h": "the height",
    r"\nu_0": "the clock frequency",
    r"\delta": "the light shift for each microwatt",
    "P": "the power",
    "w": "the width",
    "b": "the background",
}


def model(x, shared, own, design):
    center = shared[1] + shared[2] * design["power"] * HELD["power scale"]
    return own[0] / (1.0 + (2.0 * (x - center) / shared[0]) ** 2) + own[1]


def start_own(record):
    base = float(np.median(record.y))
    return [float(record.y.max() - base), base]
```

</details>

## Tail of the bands in gel electrophoresis

`python -m twinfit example gel DIR`

![Tail of the bands in gel electrophoresis: the curves, the residuals of the first model and those with the missing term](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/examples/gel.png)

Each band has a tail on the side of slower migration, three times wider than the band and of relative size 0.15. The residuals of the Gaussian band deviate in the asymmetry and the flanks. A scan of the width of the tail gives a factor of 3.03, and the reduced χ² decreases from 7.304 to 0.9994. The fitted size is 0.14918 ± 0.00086. A pedestal on both sides leaves a reduced χ² of 5.371 and the asymmetry.

## Transit of an exoplanet

`python -m twinfit example transit DIR`

![Transit of an exoplanet: the curves, the residuals of the first model and those with the missing term](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/examples/transit.png)

The limb darkening of the star is missing from the first model. Its residuals deviate in the core, and this deviation changes with the wavelength. A linear limb darkening that falls with the wavelength decreases the reduced χ² from 2.397 to 0.9842. The half duration is 1.1997 ± 0.0011 h for a true value of 1.2 h, and the coefficient at 450 nm is 0.5967 ± 0.0072 for 0.6. A curved baseline leaves a reduced χ² of 2.342.

<details>
<summary>The model with the missing term, <code>model.py</code></summary>

```python
"""A model of one's own: the dip of a star darker at its limb, by a coefficient that falls in
proportion to the wavelength."""

import numpy as np

# hours, and the coefficient u of the limb and its fall from 450 to 800 nm
SHARED = ("half_duration", "limb darkening at 450 nm", "its fall to 800 nm")
OWN = ("depth", "center", "baseline")  # of each record
START_SHARED = [1.0, 0.4, 0.1]
BOUNDS_SHARED = ([0.2, -1.0, -1.0], [2.5, 1.5, 1.5])
CENTER = "center"
NAME = "the dip of a star darker at its limb"
# the model in LaTeX, which the visual log typesets
EQUATION = (
    r"$b - d\,\frac{1 - u\,(1 - \mu)}{1 - u/3},\quad u = u_{450} - \Delta "
    r"u\,\frac{\lambda - 450}{350}$"
)
# each letter of EQUATION, which the visual log writes under it
LETTERS = {
    "b": "the baseline",
    "d": "the depth",
    "u": "the darkening of the limb",
    r"\mu": "the cosine at the limb",
    r"\lambda": "the wavelength, nm",
}
EDGE = 0.05  # the time over which the planet enters the disc of the star, in hours


def model(x, shared, own, design):
    u = shared[1] - shared[2] * (design["wavelength"] - 450.0) / 350.0
    t = x - own[1]
    inside = 1.0 / (1.0 + np.exp(-(shared[0] - np.abs(t)) / EDGE))
    rim = 1.0 - (t / shared[0]) ** 2
    # the cosine of the angle at the limb, smooth at the edge of the star, where a root clipped at
    # zero has a corner that a search cannot cross
    mu = np.sqrt(0.5 * (rim + np.sqrt(rim**2 + 1e-4)))
    return own[2] - own[0] * inside * (1.0 - u * (1.0 - mu)) / (1.0 - u / 3.0)


def start_own(record):
    base = float(np.median(record.y))
    return [float(base - record.y.min()), float(record.x[np.argmin(record.y)]), base]


def center(shared, own, design):
    return own[1]
```

</details>

## Nonlinear scan of an interferometer

`python -m twinfit example fringes DIR`

![Nonlinear scan of an interferometer: the curves, the residuals of the first model and those with the missing term](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/examples/fringes.png)

The displacement of the mirror has a quadratic term of 0.003, so the phase of the fringes drifts from the model. The report gives a correlation between neighboring samples and the asymmetry, the signature of a smooth ripple. The quadratic term decreases the reduced χ² from 2.425 to 1.008 and is fitted as 0.003001 ± 0.000057. A scale of the displacement that changes with the wavelength is rejected.

<details>
<summary>The model with the missing term, <code>model.py</code></summary>

```python
"""A model of one's own: a cosine fringe whose mirror displacement is the scan times a calibration
of the piezo, bent by a square of the position."""

import numpy as np

# the displacement of the mirror for each nm of the scan, and the bend of the response: the
# displacement is scale (x + bend x^2 / HALF)
SHARED = ("piezo scale", "scan bend")
OWN = ("mean", "visibility", "phase")  # of each record
START_SHARED = [1.0, 0.0]
BOUNDS_SHARED = ([0.9, -0.05], [1.1, 0.05])
NAME = "one cosine fringe of period half the wavelength, the scan bent"
# the model in LaTeX, which the visual log typesets
EQUATION = r"$m\,(1 + v\cos(4\pi d/\lambda + \phi)),\quad d = k\,(x + c\,x^2/H)$"
# each letter of EQUATION, which the visual log writes under it
LETTERS = {
    "m": "the mean",
    "v": "the visibility",
    "d": "the displacement",
    r"\lambda": "the wavelength",
    r"\phi": "the phase",
    "k": "the scale of the piezo",
    "c": "the bend",
    "H": "half the scan",
}
HALF = 2000.0  # half the span of the scan, in nm


def model(x, shared, own, design):
    displacement = shared[0] * (x + shared[1] * x**2 / HALF)
    return own[0] * (
        1.0 + own[1] * np.cos(4.0 * np.pi * displacement / design["wavelength"] + own[2])
    )


def start_own(record):
    k = 4.0 * np.pi / record.design["wavelength"]
    basis = np.column_stack([np.ones_like(record.x), np.cos(k * record.x), np.sin(k * record.x)])
    a, b, c = np.linalg.lstsq(basis, record.y, rcond=None)[0]
    return [float(a), float(np.hypot(b, c) / a), float(np.arctan2(-c, b))]
```

</details>

## Daily returns of a stock index

`python -m twinfit example returns DIR`

![Daily returns of a stock index: the curves, the residuals of the first model and those with the missing term](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/examples/returns.png)

The returns follow a Student t distribution with four degrees of freedom, and the first model is a normal distribution. Its residuals deviate in the wings and the core. The t distribution decreases the reduced χ² from 3.723 to 0.8369 and gives 4.03 ± 0.14 degrees of freedom. It is below 1, because the variance of the nearly empty bins is set to one count. A width that changes with the volatility is rejected.

<details>
<summary>The model with the missing term, <code>model.py</code></summary>

```python
"""A model of one's own: a Student t distribution of the daily returns, the fat tails of a market,
its standard deviation a fraction of the quoted volatility and its tail index shared by all the
periods."""

import numpy as np
from scipy.special import gammaln

# the standard deviation of the returns over the volatility that the options quoted, and the tail
# index of the law, its degrees of freedom: the fewer, the fatter the tails
SHARED = ("volatility ratio", "tail index")
OWN = ("returns", "mean")  # of each record
START_SHARED = [0.9, 8.0]
BOUNDS_SHARED = ([0.2, 2.5], [3.0, 200.0])
CENTER = "mean"
NAME = "a Student t distribution of the returns"
# the model in LaTeX, which the visual log typesets
EQUATION = (
    r"$N\,\frac{\Gamma((\nu + 1)/2)}{\Gamma(\nu/2)\,\sqrt{\nu\pi}\,s}\,(1 + "
    r"t^2/\nu)^{-(\nu + 1)/2},\quad t = (x - m)/s$"
)
# each letter of EQUATION, which the visual log writes under it
LETTERS = {"N": "the count", r"\nu": "the tail index", "s": "the scale", "m": "the mean"}
BIN = 0.2  # the width of a bin of the histogram, in per cent


def model(x, shared, own, design):
    nu = shared[1]
    # the scale that gives the law the standard deviation of the model
    scale = shared[0] * design["volatility"] / np.sqrt(nu / (nu - 2.0))
    t = (x - own[1]) / scale
    log = (
        gammaln(0.5 * (nu + 1.0))
        - gammaln(0.5 * nu)
        - 0.5 * np.log(nu * np.pi)
        - 0.5 * (nu + 1.0) * np.log1p(t**2 / nu)
    )
    return own[0] * BIN * np.exp(log) / scale


def start_own(record):
    return [float(record.y.sum()), float(np.average(record.x, weights=np.maximum(record.y, 0.0)))]


def center(shared, own, design):
    return own[1]
```

</details>

## Other levels of noise

`--noise L` writes an example with L times its noise, and `--kind correlated` or `--kind white` with another kind of noise. The results of all runs, also with three times the noise, without noise and with the second kind of noise, are stored in [`gallery.json`](examples/gallery.json), and `python -m twinfit.examples.gallery --write` makes them again.
