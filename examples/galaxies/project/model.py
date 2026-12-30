"""The first model of this project, which `python -m twinfit loop` reads: the Newtonian gravity of the gas and of the
stellar disk. The squared circular velocity is that of the gas plus that of the stellar disk, each read from baryons.csv
at the radius of the galaxy of that luminosity, the disk's scaled by the mass to light ratio, one for every galaxy. A velocity in baryons.csv is the signed root
of its share, so its share of the square is V times |V|.
"""

import csv
from pathlib import Path

import numpy as np

SHARED = (
    "mass to light ratio",
)  # of the stellar disk at 3.6 um, in solar units, the same in every galaxy
OWN = ()  # nothing of its own: each galaxy is fixed by its photometry and its gas
START_SHARED = [0.5]
BOUNDS_SHARED = ([0.05], [5.0])
NAME = "the gas and the stellar disk, by Newtonian gravity"
EQUATION = r"$V^2 = V_g |V_g| + \Upsilon\, V_d |V_d|$"
LETTERS = {
    "V": "the circular velocity",
    "V_g": "the velocity of the gas alone",
    "V_d": "that of the disk alone at a ratio of one",
    r"\Upsilon": "the mass to light ratio of the disk",
}

_ROWS = {}
with (Path(__file__).resolve().parent / "baryons.csv").open(newline="") as fh:
    for r in csv.DictReader(fh):
        _ROWS.setdefault(float(r["luminosity"]), []).append(
            (float(r["radius"]), float(r["gas"]), float(r["disk"]))
        )
BARYONS = {k: tuple(np.array(c) for c in zip(*sorted(v))) for k, v in _ROWS.items()}
LUMINOSITIES = np.array(sorted(BARYONS))


def model(x, shared, own, design):
    nearest = LUMINOSITIES[
        np.argmin(np.abs(np.log(LUMINOSITIES / design["luminosity"])))
    ]  # the galaxy of this luminosity, each galaxy its own
    radius, gas, disk = BARYONS[float(nearest)]
    x = np.asarray(x, dtype=float)
    square = np.interp(x, radius, gas * np.abs(gas)) + shared[0] * np.interp(
        x, radius, disk * np.abs(disk)
    )
    return np.sign(square) * np.sqrt(np.abs(square))


def start_own(record):
    return []
