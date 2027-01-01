"""The examples of the package: a few synthetic projects of different fields, for a researcher and
for an agent that starts with nothing, to see what to do, what not to do, and what outcome to
expect.

Projects of other fields, each a folder that `python -m twinfit example NAME DIR` writes. Its truth
is known and the folder does not hold it. Six are the projects that a fresh agent worked with no
hint, their curves as that agent saw them, with the setup of their data collection added, and the
others were written for the gallery, so that no agent has worked them: `source` of each says which.
For each, the gallery runs the loop as a researcher would: the first model alone and what its report
says first; then what to do, the move that the report asks for; then, in a copy, what not to do, the
move that the report does not ask for. What each run gave is kept beside the truth
in gallery.json, and the page twinfit/EXAMPLES.md is drawn from it, so that no number of the page is
written by hand.

    python -m twinfit.examples.gallery --write    runs every example and writes gallery.json and
                                                  EXAMPLES.md
    python -m twinfit.examples.gallery --check    says whether EXAMPLES.md is the page that
                                                  gallery.json gives
    python -m twinfit.examples.gallery NAME DIR   runs one example in DIR and prints what it gave
"""

from __future__ import annotations

import json
import math
import shutil
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROJECTS = HERE / "projects"
KEPT = HERE / "gallery.json"
PAGE = HERE.parent / "EXAMPLES.md"
SETS = 30  # the synthetic sets of each twin of a run of the gallery
# a figure of each example, drawn by docs/figures/make_examples.py of the repository: the wheel
# holds none
FIGURES = "https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/examples/"
# each project at its own noise, at three times it, and with no noise drawn
LEVELS = (1.0, 3.0, 0.0)
# the correlation of neighboring samples of a noise of the kind "correlated", as the filter of a
# detector gives it
RHO = 0.8
# the kinds of noise that a project draws: independent and normal, normal and correlated over
# neighboring samples, or that of a counter
KINDS = ("white", "correlated", "counts")
WORKERS = 6  # the examples run side by side by --write

SATURATION_MODEL = '''"""A model of one's own: the width of the line grows with the power by the law of saturation, its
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
EQUATION = r"$\\frac{h}{1 + (2\\,(x - x_0)/w)^2} + b,\\quad w = w_0\\,\\sqrt{1 + P/P_s}$"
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
'''

FANO_MODEL = '''"""A model of one's own: a Fano profile, the line of a discrete state that interferes with a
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
    r"$h\\,\\frac{(q + \\epsilon)^2}{(1 + \\epsilon^2)(1 + q^2)} + b,\\quad \\epsilon "
    r"= (x - x_0)/\\Gamma$"
)
# each letter of EQUATION, which the visual log writes under it
LETTERS = {
    "h": "the height",
    "q": "the asymmetry",
    "x_0": "the center",
    r"\\Gamma": "the half width",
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
'''

CLOCK_MODEL = '''"""A model of one's own: the center of the line moves with the power of the probe, the light shift,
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
EQUATION = r"$\\frac{h}{1 + (2\\,(x - \\nu_0 - \\delta\\,P)/w)^2} + b$"
# each letter of EQUATION, which the visual log writes under it
LETTERS = {
    "h": "the height",
    r"\\nu_0": "the clock frequency",
    r"\\delta": "the light shift for each microwatt",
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
'''

OWN_CENTRE_MODEL = '''"""A center of its own for each curve: each line fitted where it stands."""

import numpy as np

SHARED = ("width",)  # the full width at half maximum, in Hz
OWN = ("height", "center", "background")  # of each record
START_SHARED = [1.0]
BOUNDS_SHARED = ([0.05], [10.0])
HELD = {"power scale": 1.0}  # held by description.toml, and read by no line of this model
CENTER = "center"
NAME = "one Lorentzian line of one width, its center its own in each curve"
# the model in LaTeX, which the visual log typesets
EQUATION = r"$\\frac{h}{1 + (2\\,(x - x_0)/w)^2} + b$"
# each letter of EQUATION, which the visual log writes under it
LETTERS = {
    "h": "the height",
    "x_0": "the center of each curve",
    "w": "the width",
    "b": "the background",
}


def model(x, shared, own, design):
    return own[0] / (1.0 + (2.0 * (x - own[1]) / shared[0]) ** 2) + own[2]


def start_own(record):
    base = float(np.median(record.y))
    return [float(record.y.max() - base), float(record.x[np.argmax(record.y)]), base]


def center(shared, own, design):
    return own[1]
'''

TRANSIT_MODEL = '''"""A model of one's own: the dip of a star darker at its limb, by a coefficient that falls in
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
    r"$b - d\\,\\frac{1 - u\\,(1 - \\mu)}{1 - u/3},\\quad u = u_{450} - \\Delta "
    r"u\\,\\frac{\\lambda - 450}{350}$"
)
# each letter of EQUATION, which the visual log writes under it
LETTERS = {
    "b": "the baseline",
    "d": "the depth",
    "u": "the darkening of the limb",
    r"\\mu": "the cosine at the limb",
    r"\\lambda": "the wavelength, nm",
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
'''

RETURNS_MODEL = '''"""A model of one's own: a Student t distribution of the daily returns, the fat tails of a market,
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
    r"$N\\,\\frac{\\Gamma((\\nu + 1)/2)}{\\Gamma(\\nu/2)\\,\\sqrt{\\nu\\pi}\\,s}\\,(1 + "
    r"t^2/\\nu)^{-(\\nu + 1)/2},\\quad t = (x - m)/s$"
)
# each letter of EQUATION, which the visual log writes under it
LETTERS = {"N": "the count", r"\\nu": "the tail index", "s": "the scale", "m": "the mean"}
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
'''

FRINGES_MODEL = '''"""A model of one's own: a cosine fringe whose mirror displacement is the scan times a calibration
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
EQUATION = r"$m\\,(1 + v\\cos(4\\pi d/\\lambda + \\phi)),\\quad d = k\\,(x + c\\,x^2/H)$"
# each letter of EQUATION, which the visual log writes under it
LETTERS = {
    "m": "the mean",
    "v": "the visibility",
    "d": "the displacement",
    r"\\lambda": "the wavelength",
    r"\\phi": "the phase",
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
'''

EXAMPLES = {
    "pedestal": {
        "source": "cold",
        "field": "gas cell absorption lines at five pressures",
        "truth": {"width": 4.0, "pedestal 6": 0.04},
        "do": {
            "words": "the report puts the lack of fit in the wings and the flanks: in a gas "
            "cell, wings that the line lacks are a wider component under it, a "
            "pedestal, so scan its stretch and write the term at the top of the scan",
            "scan": ("pedestal(x)", [3.0, 4.0, 6.0, 8.0, 12.0]),
        },
        "dont": {
            "words": "make the width change along the pressure, an experimental condition that "
            "the report does not name",
            "term": 'term = mechanisms.along("width", "pressure")',
        },
    },
    "satellite": {
        "source": "cold",
        "field": "gas cell absorption lines with weak satellites",
        "truth": {"width": 4.0, "second component at 12": 0.08},
        "do": {
            "words": "the report puts the lack of fit in the asymmetry: in a gas cell, a weak "
            "line beside each line is a second component, so scan its distance, `python "
            '-m twinfit scan DIR "second(x)" ...`, and write the term at the top of '
            "the scan",
            "scan": ("second(x)", [6.0, 8.0, 10.0, 12.0, 14.0, 16.0, 18.0]),
        },
        "dont": {
            "words": "widen the line with a kernel, as if the satellite were wings of the line",
            "term": "term = mechanisms.widened(lambda design: 1.0)",
        },
    },
    "saturation": {
        "source": "cold",
        "field": "laser-driven resonance fluorescence at five powers",
        "truth": {"width at no power": 1.0, "saturation power": 50.0},
        "do": {
            "words": "write the relation that the physics gives, the width saturating with the "
            "power, as shared parameters that read the power, in model.py",
            "model": SATURATION_MODEL,
        },
        "dont": {
            "words": "a width that grows in proportion to the power, the generic term where the "
            "physics gives a relation",
            "term": 'term = mechanisms.along("width", "power")',
        },
    },
    "filter": {
        "source": "cold",
        "kinds": ("correlated", "white"),
        "white truth": "truth: the model is whole, width 1.2 pm, and the noise is white: nothing "
        "is missing",
        "field": "absorption dips behind a detector's low-pass filter",
        "truth": {"width": 1.2},
        "do": {
            "words": "read the correlated noise as noise: keep one sample in every few with "
            "`python -m twinfit thin DIR N`, at the span that the report gives, and run "
            "the refinement procedure on the copy",
            "thin": 15,
        },
        "dont": {
            "words": "hold the correlation with a term of the curve, a pedestal",
            "term": "term = mechanisms.pedestal(6.0)",
        },
    },
    "fano": {
        "source": "cold",
        "field": "photoionization across an autoionizing resonance at four pressures",
        "truth": {"half_width": 2.0, "q": 3.0},
        "do": {
            "words": "the asymmetry is the line's own shape, which no term of the package holds: "
            "write the profile that the physics gives, a Fano profile, as the model",
            "model": FANO_MODEL,
        },
        "dont": {
            "words": "a tail on one side, the generic term of an asymmetry",
            "term": "term = mechanisms.tail(2.0, 'upper')",
        },
    },
    "counts": {
        "source": "cold",
        "kinds": ("counts", "white"),
        "white truth": "truth: the model is whole, half width 1.5 GHz, and the noise white, 6.3 at "
        "every sample as stated: nothing is missing",
        "field": "emission-line photon counts at four pump powers",
        "truth": {"half_width": 1.5},
        "do": {
            "words": "give each sample the noise of a counter, the root of the fitted counts, "
            "with `python -m twinfit counts DIR`, and run the refinement procedure on "
            "the copy",
            "counts": True,
        },
        "dont": {
            "words": "hold the lack of fit at the top of the lines with a term of the curve, a "
            "pedestal",
            "term": "term = mechanisms.pedestal(6.0)",
        },
    },
    "clock": {
        "source": "gallery",
        "field": "atomic clock resonance at five probe powers",
        "truth": {"width": 1.5, "clock frequency": 0.12, "light shift": 0.025},
        "do": {
            "words": "write the light shift that the physics gives, the center moving in "
            "proportion to the power read through its calibration, which the "
            "description holds within 2 per cent, so that the model measures the "
            "frequency at no power and the light shift carries the standard deviation "
            "of that calibration",
            "model": CLOCK_MODEL,
        },
        "dont": {
            "words": "stop at the center of each curve freed: the fit is right, but the "
            "frequency of the clock is then in no parameter until a line through the "
            "five centers against the power, a second step, gives it",
            "model": OWN_CENTRE_MODEL,
        },
    },
    "gel": {
        "source": "gallery",
        "field": "gel electrophoresis band at four voltages",
        "truth": {"width": 1.0, "tail lower 3": 0.15},
        "do": {
            "words": "the report puts the lack of fit in the flanks and the asymmetry: in a gel "
            "a band trails on the side of slower migration, a tail, so scan its stretch "
            "and write the term at the top of the scan",
            "scan": ("tail(x, 'lower')", [2.0, 3.0, 4.0, 5.0, 6.0]),
        },
        "dont": {
            "words": "a pedestal under the band, wider on both sides alike",
            "term": "term = mechanisms.pedestal(3.0)",
        },
    },
    "transit": {
        "source": "gallery",
        "field": "transit of an exoplanet in four filters",
        "truth": {"half_duration": 1.2, "limb darkening at 450 nm": 0.6, "its fall to 800 nm": 0.3},
        "do": {
            "words": "write the darkening of the limb of the star that the physics gives, its "
            "coefficient falling with the wavelength, as the model",
            "model": TRANSIT_MODEL,
        },
        "dont": {
            "words": "a curvature of the baseline under every curve, the generic term of a round "
            "bottom",
            "term": "term = mechanisms.level(2)",
        },
    },
    "fringes": {
        "source": "gallery",
        "field": "piezo-scanned Michelson interferometer at five wavelengths",
        "truth": {"piezo scale": 1.012, "scan bend": 0.003},
        "do": {
            "words": "read the first findings, a noise correlated from sample to sample with the "
            "asymmetry, as the smooth ripple that a fringe leaves where its phase "
            "drifts, and write the physics of the instrument that makes it drift, a "
            "piezo that does not move the mirror in proportion to the scan: its "
            "displacement bent by a square of the position, as the model",
            "model": FRINGES_MODEL,
        },
        "dont": {
            "words": "let the calibration of the piezo change with the wavelength, an "
            "experimental condition that the report does not name",
            "term": 'term = mechanisms.along("piezo scale", "wavelength")',
        },
    },
    "returns": {
        "source": "gallery",
        "kinds": ("counts", "white"),
        "white truth": "truth: the returns follow a Student t distribution whose tail index, its "
        "degrees of freedom, is 4: fat tails, with a standard deviation 0.9 of the "
        "quoted volatility of the period, and the noise is normal, of the standard "
        "deviation that the description states for each bin, the root of the counts "
        "expected there, one at least",
        "field": "daily stock index returns in five volatility periods",
        "truth": {"volatility ratio": 0.9, "tail index": 4.0},
        "do": {
            "words": "write the distribution that the market gives for returns, a Student t "
            "distribution whose tail index, its degrees of freedom, is shared by the "
            "periods and whose standard deviation stays a fraction of the quoted "
            "volatility, as the model",
            "model": RETURNS_MODEL,
        },
        "dont": {
            "words": "let the ratio of the standard deviation to the quoted volatility change "
            "along the volatility, the generic term where the distribution of the "
            "market gives the shape of every period",
            "term": 'term = mechanisms.along("volatility ratio", "volatility")',
        },
    },
}


def kinds_of(name: str) -> tuple:
    """The two kinds of noise of a project: its own, then a second."""
    return EXAMPLES[name].get("kinds", ("white", "correlated"))


def drawing(level: float = 1.0, kind: str | None = None) -> dict:
    """What a project draws its noise with: two levels and two kinds of noise at least, and none.
    `level` multiplies the project's own noise, 0 draws none, and `kind`, where given, takes the
    place of the project's own kind. At level 1 and its own kind a project draws the very numbers
    that it drew before: the normal numbers are drawn whatever the level, and scaled. The
    description states the noise at its level, and with no noise drawn the noise of level 1, since a
    noise is stated above zero."""
    # nan and inf wrote traces of nan and a noise of inf
    if not math.isfinite(level) or level < 0 or (kind is not None and kind not in KINDS):
        # "1.0, counter" read as one value
        raise ValueError(
            "--noise takes a multiple of the example's own noise, 0 or more, and --kind "
            f"one of {', '.join(KINDS)}, and they were given {level:g} and {kind}"
        )

    def noise(rng, sd, size, own="white"):
        made = kind or own
        if made == "white":
            return level * sd * rng.standard_normal(size)
        if made == "correlated":  # each sample keeps RHO of the last, its spread that of one sample
            e = np.empty(size)
            e[0] = rng.normal(0.0, sd)
            for i in range(1, size):
                e[i] = RHO * e[i - 1] + rng.normal(0.0, sd * (1.0 - RHO**2) ** 0.5)
            return level * e
        raise ValueError(
            f"a noise of the kind {made!r} is drawn by counted, on the counts themselves"
        )

    # the counts of a counter at the level: a variance of level squared times the counts
    def counted(rng, mean, sd):
        if kind in (None, "counts"):
            return (
                np.array(mean, dtype=float)
                if level == 0
                else level**2 * rng.poisson(np.asarray(mean) / level**2).astype(float)
            )
        return np.asarray(mean, dtype=float) + noise(rng, sd, np.size(mean), "white")

    def stated(sd):
        return level * sd if level > 0 else sd

    return {"noise": noise, "counted": counted, "stated": stated}


def told_of(name: str, level: float, kind: str | None, truth: str) -> str:
    """The truth of a project at a level and a kind of noise, in words."""
    own = kinds_of(name)[0]
    if kind is not None and kind != own:
        truth = (
            EXAMPLES[name].get(f"{kind} truth")
            or f"{truth}, and the noise is correlated, {RHO} from one sample to the next, "
            "which its description does not say"
        )
    return truth + (
        "" if level == 1 else ", with no noise" if level == 0 else f", at {level:g} times its noise"
    )


def write(name: str, folder, level: float = 1.0, kind: str | None = None) -> str:
    """Write a worked example as a project.

    Parameters
    ----------
    name : str
        The name of the example, such as "clock". EXAMPLES.md describes the eleven examples.
    folder : str or Path
        A folder that does not contain a project.
    level : float
        The noise is multiplied by this number.
    kind : str, optional
        The kind of the noise, such as `correlated` or `counts`. By default that of the example.

    Returns
    -------
    str
        The missing effect and the true values in words.
    """
    if name not in EXAMPLES:
        raise ValueError(f"no example {name!r}: the examples are {', '.join(EXAMPLES)}")
    folder = Path(folder)
    if (folder / "description.toml").exists():
        raise ValueError(f"{folder} holds a project already")
    # refused before the folder is made: a kind the example does not draw left an empty folder
    # behind
    if kind is not None and kind not in kinds_of(name):
        raise ValueError(
            f"the example {name!r} draws a noise of the kind "
            f"{' or '.join(kinds_of(name))}, not {kind!r}: counts are the noise of the "
            "examples of a counter alone"
        )
    space = dict(drawing(level, kind), home=folder, __name__=f"twinfit.examples.projects.{name}")
    exec(
        compile((PROJECTS / f"{name}.py").read_text(), str(PROJECTS / f"{name}.py"), "exec"), space
    )
    return told_of(name, level, kind, space["TRUTH"])


def _act(home: Path, act: dict) -> Path:
    """Applies a move to the project in `home` and returns the folder that the loop then runs on: a
    term file, a model of one's own, a scan whose top is written as a term, or the copy that thin or
    counts writes."""
    from .. import loop
    from ..__main__ import counts, thin

    if "term" in act:
        act["typed"] = act["term"]
        (home / "terms" / "01.py").write_text(
            f"from twinfit import mechanisms\n{act['term']}\nwhy = "
            f"{json.dumps(act.get('words', 'the move of the worked example'))}\n"
        )
        return home
    if "model" in act:
        act["typed"] = "the model.py of the example"
        (home / "model.py").write_text(act["model"])
        return home
    # as the command of the scan says: its top through three neighbors, and a finer scan about it
    # where it asks for one. The best value of the grid was once written, which no researcher is
    # told to write
    if "scan" in act:
        expression, values = act["scan"]
        got = loop.scan(home, expression, values)
        said = [
            f'`python -m twinfit scan DIR "{expression}" '
            f"{' '.join(format(v, 'g') for v in values)}` puts its top at "
            f"{got['best']['x']:.4g}"
        ]
        lo, hi = got["within_one"]
        # the spacing of the range that the command gives, kept: a spacing that shrank at each scan
        # walked down an edge and never reached the top
        step = hi - lo if hi > lo else 0.5 * min(abs(b - a) for a, b in zip(values, values[1:]))
        # finer about the top, until the top stands inside the values scanned, as the command asks
        for _ in range(4):
            if not got.get("from_a_parabola") and not got.get("at_the_edge"):
                break
            values = [round(got["best"]["x"] + k * step, 6) for k in (-3, -2, -1, 0, 1, 2, 3)]
            got = loop.scan(home, expression, values)
            said.append(
                f"a finer scan about it, at {' '.join(format(v, 'g') for v in values)}, at "
                f"{got['best']['x']:.4g}"
            )
            if not got.get("at_the_edge"):
                break
        act["done"] = ", and ".join(said) + f": the term file holds `{got['best']['line']}`"
        # the term of each row and the range of its scan, which the page did not carry
        act["typed"], act["range"] = got["best"]["line"], tuple(float(v) for v in got["within_one"])
        (home / "terms" / "01.py").write_text(
            f"from twinfit import mechanisms\n{got['best']['line']}\nwhy = "
            f"{json.dumps(act.get('words', 'the top of the scan'))}\n"
        )
        return home
    if "thin" in act:
        copies = thin(home, act["thin"])
        act["typed"] = f"python -m twinfit thin DIR {act['thin']}"
        # which N and which copy: a newcomer could not tell
        act["done"] = (
            f"`python -m twinfit thin DIR {act['thin']}` writes {len(copies)} copies, "
            f"and the refinement procedure runs on the first, {Path(copies[0]).name}"
        )
        return copies[0]
    if "counts" in act:
        act["typed"] = "python -m twinfit counts DIR"
        act["done"] = (
            "`python -m twinfit counts DIR` writes the copy, and the refinement "
            "procedure runs on it"
        )
        return counts(home)
    raise ValueError(f"no move {act}")


def _read(folder: Path, truth: dict) -> dict:
    """What a run of the loop in `folder` gave: the best model, its terms, the chi square for each
    degree of freedom, the first answers of the last report that stand beyond its twin, and each
    parameter of the truth with its bar."""
    best = json.loads((folder / "loop" / "best.json").read_text())
    reports = sorted(
        (folder / "loop").glob("model_*.json"), key=lambda p: int(p.stem.split("_")[1])
    )
    last = json.loads(reports[-1].read_text())["where"] if reports else {"answers": []}
    beyond = [
        f"{a['question']}: {a['answer']}"
        + (f", excess {a['excess']:.3g}" if a.get("excess") is not None else "")
        # names alone, where a newcomer asked how far each stood past its line
        for a in last.get("answers", [])
        if a.get("beyond_the_twin") and a["question"] in ("where", "what", "along", "changes along")
    ][:3]
    if beyond and last.get("largest_excess_on_the_twin") is not None:
        beyond.append(f"critical value {last['largest_excess_on_the_twin']:.3g}")
    found = {}
    params = best.get("parameters") or {}
    for name in truth:
        # a term written at the top of a scan, "pedestal 6.7" for the truth's "pedestal 6"
        key = (
            name
            if name in params
            else next(
                (
                    k
                    for k in params
                    if k.split(" ")[:-1] == name.split(" ")[:-1] and name.split(" ")[:-1]
                ),
                None,
            )
        )
        c = params.get(key) if key else None
        found[name] = (
            None
            if c is None
            else {
                "value": c["value"],
                "bar": c["bar_of_the_fit"],
                "coverage": c.get("coverage_on_the_twin"),
                "as": key,
                "quotable": (best.get("quotable") or {}).get(key),
                # the bar that a value held by an ansatz puts on it, as the clock's calibration of
                # the power
                # the output's own verdict beside the value: with a correlated noise it refuses the
                # bars that the page showed bare
                "theory": ((c.get("bar_of_theory") or {}).get("together") or None)
                if isinstance(c.get("bar_of_theory"), dict)
                else None,
            }
        )
    first = (json.loads(reports[0].read_text()).get("proposals") or {}) if reports else {}
    model = [
        f"{m['term']}" + (f", `{m['as_a_term_file']}`" if m.get("as_a_term_file") else "")
        for m in (first.get("for_the_model") or [])[:3]
    ]
    experiment = [
        f"{e['lever']}, {(e.get('kind_in_words') or e.get('his_kind', ''))}"
        + (
            ": the error of the known parameters times "
            f"{e['error_over_that_under_the_records']:.2f}"
            if e.get("error_over_that_under_the_records") is not None
            else ""
        )
        for e in (first.get("for_the_experiment") or [])[:3]
    ]
    return {
        "best": best.get("best"),
        "terms": best.get("terms", []),
        "chi_square_per_degree": best.get("chi_square_per_degree"),
        "beyond": beyond,
        "parameters": found,
        "refused": [r.get("term") for r in best.get("tried_and_refused", [])],
        "by_a_hair": any(r.get("by_a_hair") for r in best.get("tried_and_refused", [])),
        "proposals": {"model": model, "experiment": experiment},
    }


def run(name: str, folder, sets: int = SETS) -> dict:
    """One example as a researcher runs it, in `folder`: the first model, then what to do, then in a
    copy what not to do."""
    from .. import loop

    began = time.time()
    folder = Path(folder)
    spec = EXAMPLES[name]
    truth = write(name, folder / "first")
    loop.run(folder / "first", n=0, sets=sets)
    out = {
        "field": spec["field"],
        "truth_in_words": truth,
        "truth": spec["truth"],
        "first": _read(folder / "first", spec["truth"]),
    }
    for move in ("do", "dont"):
        act = dict(spec[move])
        # counts reads the fitted values of the last run, so it writes its copy beside the folder
        # that the first model ran in
        if spec[move].get("counts"):
            there = _act(folder / "first", act)
        else:
            home = folder / move
            shutil.copytree(
                folder / "first",
                home,
                ignore=shutil.ignore_patterns(
                    "loop", "loop.before", ".twinfit.lock", ".twinfit.command"
                ),
            )
            there = _act(home, act)
        loop.run(there, n=1, sets=sets)
        out[move] = dict(
            _read(there, spec["truth"]), words=spec[move]["words"], done=act.get("done"), sets=sets
        )
    out["variants"] = [
        variant(name, folder, level, kind, sets) for level, kind in variants_of(name)
    ]
    out["minutes"] = round((time.time() - began) / 60.0, 1)
    return out


def variants_of(name: str) -> list:
    """The other noises of a project: three times its own, none drawn, and its second kind at its
    level and at three times it."""
    second = kinds_of(name)[1]
    return [(3.0, None), (0.0, None), (1.0, second), (3.0, second)]


def variant(name: str, folder: Path, level: float, kind: str | None, sets: int = SETS) -> dict:
    """The project at another noise, in a folder of its own: the first model alone, then what to do,
    as the main run makes them, so that a researcher reads how the first report and the outcome move
    with the noise."""
    from .. import loop

    spec = EXAMPLES[name]
    here = Path(folder) / f"noise_{level:g}_{kind or kinds_of(name)[0]}"
    truth = write(name, here / "first", level, kind)
    loop.run(here / "first", n=0, sets=sets)
    act = dict(spec["do"])
    if act.get("counts"):
        there = _act(here / "first", act)
    else:
        shutil.copytree(
            here / "first",
            here / "do",
            ignore=shutil.ignore_patterns(
                "loop", "loop.before", ".twinfit.lock", ".twinfit.command"
            ),
        )
        there = _act(here / "do", act)
    loop.run(there, n=1, sets=sets)
    return {
        "level": level,
        "kind": kind or kinds_of(name)[0],
        "truth_in_words": truth,
        "first": _read(here / "first", spec["truth"]),
        "do": dict(
            _read(there, spec["truth"]),
            done=act.get("done"),
            typed=act.get("typed"),
            range=act.get("range"),
        ),
    }


# printed by `example --kind`: the program's words keep their spelling
KIND_WORDS = {
    "white": "white",
    "correlated": "correlated over neighboring samples",
    "counts": "that of a counter",
}


def said_noise(level: float, kind: str) -> str:
    """A level and a kind of noise in words."""
    # "its level" read as the baseline, which every report calls the level of a curve
    return (
        "no noise"
        if level == 0
        else f"{KIND_WORDS[kind]}, "
        + (
            "as large as its own noise"
            if level == 1
            else f"{level:g} times as large as its own noise"
        )
    )


def _pair(value: float, bar: float) -> tuple:
    """A value and its bar as the page prints them, the bar at two significant digits and the value
    at its decimals. The bar is rounded first: `loop._pm` takes the decimals from the bar before it
    rounds, so a bar of 0.00998 read 0.0100, three digits."""
    from ..loop import _pm

    return _pm(value, float(f"{bar:.2g}") if bar > 0.0 and math.isfinite(bar) else bar)


def _value(cell, name: str = "") -> str:
    if not cell:
        return "not in the model"
    # the parameter of a term written at a scanned value, beside the truth's name, and the output's
    # verdict
    named = (f", as {cell['as']}" if cell.get("as") and cell["as"] != name else "") + (
        ", not yet to be quoted" if cell.get("quotable") is False else ""
    )
    if not cell.get("bar"):
        return f"{cell['value']:.4g}{named}"
    # the bar of a held value beside that of the fit, as best.md quotes them, where it is not lost
    # in the bar of the fit: the clock frequency at no power read 7e-9 from the calibration of the
    # power
    theory = (
        f" ± {_pair(cell['value'], cell['theory'])[1]} of theory"
        if (cell.get("theory") or 0.0) >= 0.01 * cell["bar"]
        else ""
    )
    return " ± ".join(_pair(cell["value"], cell["bar"])) + theory + named


def told(cold: list, written: list) -> str:
    """Which projects a fresh agent worked first, blind, and which were written for the gallery and
    worked by no agent: until the gallery held nine, its head said that six were, each worked by an
    agent."""
    names = lambda some: (
        ", ".join(some[:-1]) + " and " + some[-1] if len(some) > 1 else "".join(some)
    )  # noqa: E731
    said = (
        [
            f"{names(cold)} were each first worked by an AI agent that was not told the "
            "truth, before they joined the worked examples"
        ]
        if cold
        else []
    ) + (
        [f"{names(written)} were written for the worked examples and worked by no agent yet"]
        if written
        else []
    )
    return ("The projects " + ", and ".join(said) + ".") if said else ""


# what the page says of each example: its title, what was simulated and what the report of the first
# model finds, the term that repairs it, and one that does not. {first}, {do} and {dont} are the
# reduced chi squares, {scan} the value at the top of the scan and {NAME} a value with its standard
# error, all from gallery.json
SAID = {
    "pedestal": (
        "Broad pedestal of lines from a gas cell",
        "Absorption lines at five pressures were simulated with a pedestal six times wider than the "
        "Gaussian line and with 4% of its area. The residuals of the Gaussian model deviate in the "
        "wings and the flanks of the line. A scan of the width of a pedestal gives the lowest χ² at a "
        "factor of 6, and the reduced χ² decreases from {first} to {do}. The fitted area is "
        "{pedestal 6}.",
        "A line width that changes with the pressure is rejected.",
    ),
    "satellite": (
        "Weak satellites of lines from a gas cell",
        "Each line has a second component 12 MHz above it, with 8% of its area. The residuals of the "
        "single Gaussian line deviate most in the asymmetry. A scan of the distance gives a component "
        "at 12.0 MHz, and the reduced χ² decreases from {first} to {do}. The fitted area is "
        "{second component at 12}.",
        "A line broadened by a kernel with exponential wings leaves a reduced χ² of {dont} and a "
        "width that is wrong by 29%.",
    ),
    "saturation": (
        "Saturated transition in fluorescence",
        "The width of the line grows with the power P as w₀(1 + P/Pₛ)^½, with w₀ = 1 MHz and "
        "Pₛ = 50 mW. With one common width the residuals in the core and the flanks change with the "
        "power. This law, with both constants as shared parameters, decreases the reduced χ² from "
        "{first} to {do} and gives w₀ = {width at no power} MHz and Pₛ = {saturation power} mW. The "
        "report of this model then finds the three outliers that were simulated in one of the curves.",
        "A width proportional to the power leaves {dont}, and the flanks still change with the power.",
    ),
    "filter": (
        "Detector with a low-pass filter",
        "The model of these absorption dips is complete, and the filter correlates the noise of "
        "neighboring samples by 0.8. The report gives the correlated noise as the largest deviation, "
        "before the flanks and the wings. With one sample in 15 (`python -m twinfit thin`) no "
        "deviation is left. The width is {width} pm for a true value of 1.2 pm, with a standard error "
        "four times larger than the one that ignores the correlation.",
        "A pedestal under the dips is rejected.",
    ),
    "fano": (
        "Autoionizing resonance",
        "The simulated line is a Fano profile with q = 3 and a half width of 2 meV, and the first "
        "model is a Lorentzian line. Its residuals deviate most in the asymmetry. The Fano profile "
        "decreases the reduced χ² from {first} to {do} and gives q = {q} and a half width of "
        "{half_width} meV.",
        "A tail on one side of the Lorentzian line is rejected.",
    ),
    "counts": (
        "Photon counting",
        "The model of these emission lines is complete, and the noise is the square root of the "
        "counts. With a constant noise the report gives a noise that increases with the signal as the "
        "largest deviation. With the noise of a counter (`python -m twinfit counts`) the reduced χ² "
        "decreases from {first} to {do}. The half width is {half_width} GHz for a true value of "
        "1.5 GHz.",
        "A pedestal under the lines is rejected.",
    ),
    "clock": (
        "Light shift of an atomic clock",
        "The center of the resonance shifts by 0.025 Hz per microwatt of probe power, from 0.12 Hz at "
        "zero power. With one common center the residuals in the core and the asymmetry change with "
        "the power. A center proportional to the power decreases the reduced χ² from {first} to {do}. "
        "The frequency at zero power is {clock frequency} Hz and the shift {light shift} Hz/µW, to "
        "which the calibration of the power adds 0.00050 Hz/µW.",
        "A free center for each curve fits equally well, but no parameter then gives the frequency at "
        "zero power.",
    ),
    "gel": (
        "Tail of the bands in gel electrophoresis",
        "Each band has a tail on the side of slower migration, three times wider than the band and of "
        "relative size 0.15. The residuals of the Gaussian band deviate in the asymmetry and the "
        "flanks. A scan of the width of the tail gives a factor of 3.03, and the reduced χ² decreases "
        "from {first} to {do}. The fitted size is {tail lower 3}.",
        "A pedestal on both sides leaves a reduced χ² of {dont} and the asymmetry.",
    ),
    "transit": (
        "Transit of an exoplanet",
        "The limb darkening of the star is missing from the first model. Its residuals deviate in the "
        "core, and this deviation changes with the wavelength. A linear limb darkening that falls "
        "with the wavelength decreases the reduced χ² from {first} to {do}. The half duration is "
        "{half_duration} h for a true value of 1.2 h, and the coefficient at 450 nm is "
        "{limb darkening at 450 nm} for 0.6.",
        "A curved baseline leaves a reduced χ² of {dont}.",
    ),
    "fringes": (
        "Nonlinear scan of an interferometer",
        "The displacement of the mirror has a quadratic term of 0.003, so the phase of the fringes "
        "drifts from the model. The report gives a correlation between neighboring samples and the "
        "asymmetry, the signature of a smooth ripple. The quadratic term decreases the reduced χ² "
        "from {first} to {do} and is fitted as {scan bend}.",
        "A scale of the displacement that changes with the wavelength is rejected.",
    ),
    "returns": (
        "Daily returns of a stock index",
        "The returns follow a Student t distribution with four degrees of freedom, and the first model "
        "is a normal distribution. Its residuals deviate in the wings and the core. The t distribution "
        "decreases the reduced χ² from {first} to {do} and gives {tail index} degrees of freedom. It is below "
        "1, because the variance of the nearly empty bins is set to one count.",
        "A width that changes with the volatility is rejected.",
    ),
}


def page(kept: dict) -> str:
    """The page twinfit/EXAMPLES.md, drawn from what the runs gave."""
    lines = [
        "# Worked examples",
        "",
        f"{'Eleven' if len(kept) == 11 else len(kept)} simulated experiments from different fields show what Twinfit reports when a "
        "model is incomplete. In each of them the first model lacks one effect, or the noise differs "
        "from the stated one. `python -m twinfit example NAME DIR` writes the data, the first model "
        "and the description of an example into the folder DIR, without the true values.",
        "",
        f"![The residuals of the first model of each of the eleven examples]({FIGURES}all.png)",
        "",
        "**Figure 1.** *Residuals of the first model of each simulated example, with one curve in each row and the "
        "lowest setting at the bottom. The scale of each panel is given by its largest residual.*",
        "",
        "![The deviation of every fitted parameter from its true value, with the first model and with "
        f"the corrected model]({FIGURES}recovered.png)",
        "",
        "**Figure 2.** *Deviation of the fitted parameters from their true values in units of their "
        "standard errors, with the first model (orange) and with the corrected model (blue). The gray band "
        "marks two standard errors. The axis is linear inside the band and logarithmic outside.*",
        "",
        "Fig. 1 shows the residuals of the first models. In the corrected models every fitted parameter "
        "agrees with its true value within two standard errors, while the first models are wrong by "
        "up to 200 (Fig. 2). The excess, the critical value and the other terms are defined in the "
        "[tutorial](TUTORIAL.md).",
        "",
        "The program below each title writes the example. Panels (a) to (c) of each figure show the "
        "curves with the first model, its residuals in units of their standard error, and the residuals "
        "of the corrected model.",
    ]
    for name, e in kept.items():
        title, said, other = SAID[name]
        values = {
            k: " ± ".join(_pair(v["value"], v["bar"]))
            for k, v in e["do"]["parameters"].items()
            if v is not None
        }
        chi = {k: f"{e[k]['chi_square_per_degree']:.4g}" for k in ("first", "do", "dont")}
        lines += [
            "",
            f"## {title}",
            "",
            f"`python -m twinfit example {name} DIR`",
            "",
            f"![{title}: the curves, the residuals of the first model and those with the missing "
            f"term]({FIGURES}{name}.png)",
            "",
            " ".join((said + " " + other).format(**chi, **values).split()),
        ]
        model = EXAMPLES.get(name, {}).get("do", {}).get("model")
        if model:
            lines += [
                "",
                "<details>",
                "<summary>The model with the missing term, <code>model.py</code></summary>",
                "",
                "```python",
                model.rstrip("\n"),
                "```",
                "",
                "</details>",
            ]
    lines += [
        "",
        "## Other levels of noise",
        "",
        "`--noise L` writes an example with L times its noise, and `--kind correlated` or `--kind "
        "white` with another kind of noise. The results of all runs, also with three times the noise, "
        "without noise and with the second kind of noise, are stored in "
        "[`gallery.json`](examples/gallery.json), and `python -m twinfit.examples.gallery --write` "
        "makes them again.",
    ]
    return "\n".join(lines) + "\n"


def main(argv: list) -> int:
    if argv[1:] == ["--check"]:
        same = (
            KEPT.exists()
            and PAGE.exists()
            and PAGE.read_text() == page(json.loads(KEPT.read_text()))
        )
        print(
            "twinfit/EXAMPLES.md is the page that gallery.json gives"
            if same
            else "REFUSED: twinfit/EXAMPLES.md is not the page that gallery.json gives: "
            "python -m twinfit.examples.gallery --write"
        )
        return 0 if same else 1
    if argv[1:] == ["--write"]:
        import tempfile
        from concurrent.futures import ProcessPoolExecutor

        # the examples side by side, one process each
        with (
            tempfile.TemporaryDirectory() as tmp,
            ProcessPoolExecutor(min(WORKERS, len(EXAMPLES))) as pool,
        ):
            got = dict(
                zip(
                    EXAMPLES, pool.map(run, list(EXAMPLES), [Path(tmp) / name for name in EXAMPLES])
                )
            )
        kept = {name: got[name] for name in EXAMPLES}
        for name, e in kept.items():
            print(f"{name}: {e['minutes']} minutes")
        KEPT.write_text(json.dumps(kept, indent=1) + "\n")
        PAGE.write_text(page(kept))
        print(f"written: {KEPT} and {PAGE}")
        return 0
    if len(argv) == 3 and argv[1] in EXAMPLES:
        print(json.dumps(run(argv[1], Path(argv[2])), indent=1))
        return 0
    print(__doc__)
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
