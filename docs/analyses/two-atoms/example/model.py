"""The first model: the line of a probe beside one partner in the same Gaussian cloud, the shift C6 / R^6 with one shared coefficient, one shared width and one shared center, and a height and a floor for each curve."""
import numpy as np
from scipy.special import erf

SHARED = ("log_C6", "width", "center")
OWN = ("height", "floor")
START_SHARED = [np.log(6310.0e3), 1.0, 0.0]
BOUNDS_SHARED = ([np.log(1.0e3), 0.1, -10.0], [np.log(1.0e9), 8.0, 10.0])
NAME = "a shift of C6 over R^6"


def cdf(r, s):
    t = r / (2.0 * s)
    return erf(t) - 2.0 / np.sqrt(np.pi) * t * np.exp(-t ** 2)


KEPT = {}


def grid_of(s, n=80):
    """For the rms `s` of the cloud: the edges of `n` bins of equal probability of the distance, to the power of minus six, and the bins' probabilities, by inverting the distribution on a fine grid. Kept once made."""
    if s not in KEPT:
        r = np.linspace(2.0, 12.0 * s, 20001)
        c = cdf(r, s)
        edges = np.interp(np.linspace(c[0], c[-1], n + 1), c, r)
        p = np.diff(cdf(edges, s))
        KEPT[s] = (edges ** -6.0, p / p.sum())
    return KEPT[s]


def model(x, shared, own, design):
    w = shared[1]
    inverse, p = grid_of(design["cloud"])
    v = np.exp(min(max(shared[0], 5.0), 21.0)) * inverse          # a search that leaves the bounds is asked of a finite shift
    span = 2.0 * np.diff(v) / w          # the width of the bin in half widths, negative: the shift falls with the distance
    u = 2.0 * (np.asarray(x, float)[:, None] - shared[2] - v[None, :-1]) / w
    g = np.arctan2(span[None, :], 1.0 + u * (u - span[None, :])) / span[None, :]
    return own[1] + own[0] * (g @ p)


def start_own(record):
    base = float(np.median(np.sort(record.y)[:15]))
    return [float(record.y.max() - base), base]


def variance(mean, record, own):
    p = np.clip(mean, 0.5 / 1031, 1.0 - 0.5 / 1031)
    return p * (1.0 - p) / 1031
