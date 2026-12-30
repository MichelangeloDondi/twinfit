"""The first model of the project. Fill in the entries marked TO FILL.

Start with a simple model. `python -m twinfit loop` fits it jointly to all curves and reports where it
deviates from them. Further effects are then added as term files in terms/."""

import numpy as np

SHARED = ("width",)  # TO FILL: the parameters with one value for all curves
OWN = ("height", "center", "baseline")  # TO FILL: the parameters with a value for each curve
START_SHARED = [1.0]  # TO FILL: the starting values of the shared parameters
BOUNDS_SHARED = ([1e-9], [1e6])  # optional: their lower and upper bounds
# optional: the parameter that gives the center of a curve. If the center follows from the shared
# parameters, name any parameter of OWN here and calculate it in the function `center` below
CENTER = "center"
NAME = "one peak of one width"  # TO FILL: a short name of the model for the reports
# optional: the model in LaTeX for the figures, as r"$h\,e^{-(x - x_0)^2/(2 w^2)} + b$"
EQUATION = ""
# optional: the meaning of each symbol, as {"h": "the height", "x_0": "the center"}
LETTERS = {}


def model(x, shared, own, design):
    """TO FILL: the mean of one curve at the positions `x`. `shared` and `own` hold the parameters in
    the order of SHARED and OWN, and `design` holds the settings of the curve."""
    return own[0] * np.exp(-0.5 * ((x - own[1]) / shared[0]) ** 2) + own[2]


def start_own(record):
    """TO FILL: the starting values of the parameters of one curve, in the order of OWN.

    This function finds a peak or a dip on a background that can have a slope. The background is the
    straight line through the means of the first and the last twentieth of the samples. The center is
    the first sample whose distance from this line reaches 80% of the largest distance."""
    order = np.argsort(record.x)
    x, y = np.asarray(record.x, dtype=float)[order], np.asarray(record.y, dtype=float)[order]
    n = max(len(y) // 20, 1)
    left, right = float(np.mean(y[:n])), float(np.mean(y[-n:]))
    line = left + (right - left) * (x - x[0]) / ((x[-1] - x[0]) or 1.0)
    up = np.abs(y - line)
    top = int(np.flatnonzero(up >= 0.8 * up.max())[0])
    return [float(y[top] - line[top]), float(x[top]), float(line[top])]


def start_shared(records):
    """Optional: starting values of the shared parameters, used in place of START_SHARED.

    This function takes the mean width of the curves at half of their largest distance from the
    background, as a standard deviation. Change or remove it if SHARED changes."""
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
    """The center of a curve."""
    return own[1]
