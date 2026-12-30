"""Cases of a cold-atom laboratory, each a set of curves at four settings, a first model of a few
lines that a researcher would start from, and an effect that the model leaves out. Four of them,
time of flight, trap loss, Ramsey fringes and Rabi flopping, are read by `confirm.py` against two
cases of its own. The file holds the cases and the models, and no count."""

import hashlib
import json
import math
import os
import shutil
import sys
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True
import numpy as np  # noqa: E402


def lor(x, c, w):
    return 1.0 / (1.0 + (2.0 * (x - c) / w) ** 2)


def mean_ramsey(t, s, size):
    # rad per microsecond of mean light shift, proportional to the trap's depth
    th = 0.10 * (s / 100.0) * size
    z = np.exp(1j * 2 * np.pi * 0.20 * t) / (1.0 - 1j * th * t) * np.exp(-((t / 14.0) ** 2))
    return 0.5 + 0.40 * np.real(z)


def mean_flop(t, s, size):
    om = 0.50 * math.sqrt(s)
    spread = 0.022 * size * om
    return (
        0.5
        + 0.0
        - 0.45
        * np.cos(2 * np.pi * om * t)
        * np.exp(-t / 40.0)
        * np.exp(-0.5 * (2 * np.pi * spread * t) ** 2)
    )


def mean_tof(x, s, size):
    sig = math.sqrt(0.30**2 + (0.18 * s) ** 2)
    hot = math.sqrt(0.30**2 + (0.45 * s) ** 2)
    f = 0.12 * size
    g = lambda w: np.exp(-0.5 * (x / w) ** 2) / w  # noqa: E731
    return 0.02 + 0.45 * ((1 - f) * g(sig) + f * g(hot))


def mean_loss(t, s, size):
    tau, k = 3.0, 0.014 * size * s
    e = np.exp(-t / tau)
    return 0.05 + 0.90 * e / (1.0 + k * tau * (1.0 - e))


MODEL = {}
MODEL[
    "ramsey"
] = '''"""The first model: a fringe of a shared frequency under a Gaussian envelope of a shared decay time, its contrast, phase and level for each curve."""
import numpy as np

SHARED = ("frequency", "T2")
OWN = ("contrast", "phase", "level")
START_SHARED = [0.20, 12.0]
BOUNDS_SHARED = ([0.15, 3.0], [0.25, 80.0])
CENTRE = "phase"
NAME = "a fringe under a Gaussian envelope"


def model(x, shared, own, design):
    return np.clip(own[2] + 0.5 * own[0] * np.exp(-(x / shared[1]) ** 2) * np.cos(2 * np.pi * shared[0] * x + own[1]), 1e-4, 1 - 1e-4)


def start_own(record):
    return [0.8, 0.0, 0.5]


def centre(shared, own, design):
    return float(np.mean([0.0, 1.0]))
'''
MODEL[
    "flop"
] = '''"""The first model: a flop at a Rabi frequency that goes as the square root of the power, one shared amplitude damping time, its depth and level for each curve."""
import numpy as np

SHARED = ("rabi", "tau")
OWN = ("depth", "level")
START_SHARED = [0.50, 20.0]
BOUNDS_SHARED = ([0.3, 1.0], [0.8, 400.0])
CENTRE = "depth"
NAME = "a flop under one damping time"


def model(x, shared, own, design):
    om = shared[0] * np.sqrt(design["power"])
    return np.clip(own[1] - own[0] * np.exp(-x / shared[1]) * np.cos(2 * np.pi * om * x), 1e-4, 1 - 1e-4)


def start_own(record):
    return [0.45, 0.5]


def centre(shared, own, design):
    return 0.0
'''
MODEL[
    "tof"
] = '''"""The first model: a Gaussian cloud whose width grows ballistically, one shared initial size and expansion, its height, center and floor for each curve."""
import numpy as np

SHARED = ("size", "expansion")
OWN = ("height", "center", "floor")
START_SHARED = [0.30, 0.18]
BOUNDS_SHARED = ([0.02, 0.02], [2.0, 2.0])
CENTRE = "center"
NAME = "a Gaussian cloud of one temperature"


def model(x, shared, own, design):
    w2 = shared[0] ** 2 + (shared[1] * design["time"]) ** 2
    return own[2] + own[0] * np.exp(-0.5 * (x - own[1]) ** 2 / w2)


def start_own(record):
    base = float(np.median(np.sort(record.y)[:20]))
    return [float(record.y.max() - base), float(record.x[int(np.argmax(record.y))]), base]


def centre(shared, own, design):
    return own[1]
'''
MODEL[
    "loss"
] = '''"""The first model: an exponential loss of one shared lifetime, its amplitude and floor for each curve."""
import numpy as np

SHARED = ("lifetime",)
OWN = ("amplitude", "floor")
START_SHARED = [3.0]
BOUNDS_SHARED = ([0.3], [60.0])
CENTRE = "amplitude"
NAME = "an exponential loss of one lifetime"


def model(x, shared, own, design):
    return own[1] + own[0] * np.exp(-x / shared[0])


def start_own(record):
    return [float(record.y[0] - record.y[-1]), float(record.y[-1])]


def centre(shared, own, design):
    return float(record_mid)


record_mid = 0.0
'''
X_RAM = np.linspace(0.0, 20.0, 81)
X_FLOP = np.linspace(0.0, 8.0, 81)
X_TOF = np.linspace(-4.0, 4.0, 81)
X_LOSS = np.linspace(0.0, 12.0, 61)

CASES = {
    "ramsey": {
        "words": "a Ramsey fringe of trapped atoms against the free time, at four trap depths",
        "x": X_RAM,
        "abscissa": ("time", "us"),
        "value": ("probability", "a fraction"),
        "covariate": ("depth", "uK", (25, 50, 100, 200)),
        "mean": mean_ramsey,
        "noise": ("counts", 100),
        "place": None,
        "along": "depth",
    },
    "flop": {
        "words": "a Rabi flop against the pulse length, at four drive powers",
        "x": X_FLOP,
        "abscissa": ("pulse", "us"),
        "value": ("probability", "a fraction"),
        "covariate": ("power", "mW", (1, 2, 4, 8)),
        "mean": mean_flop,
        "noise": ("counts", 100),
        "place": None,
        "along": "power",
    },
    "tof": {
        "words": "the column density of a cloud against position, at four times of flight",
        "x": X_TOF,
        "abscissa": ("position", "mm"),
        "value": ("optical depth", "1"),
        "covariate": ("time", "ms", (2, 4, 6, 8)),
        "mean": mean_tof,
        "noise": ("value", 0.006),
        "place": "the wings",
        "along": "time",
    },
    "loss": {
        "words": "the number of trapped atoms against the hold time, at four starting densities",
        "x": X_LOSS,
        "abscissa": ("hold", "s"),
        "value": ("number", "a fraction"),
        "covariate": ("density", "1e11 cm^-3", (1, 2, 4, 8)),
        "mean": mean_loss,
        "noise": ("value", 0.012),
        "place": None,
        "along": "density",
    },
}
