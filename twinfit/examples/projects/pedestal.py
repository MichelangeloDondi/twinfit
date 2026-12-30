"""An example of the package: absorption lines of a gas cell at five pressures, each a Gaussian of
one width on its own depth, center and baseline, with a pedestal under each line six times wider, of
4 per cent of its area, which the first model lacks. Writes DIR with description.toml, model.py,
traces/ and terms/. Its truth is TRUTH, written nowhere in DIR."""

from pathlib import Path

import numpy as np

# the instruments and settings of the data collection, a table of the description
SETUP = [
    "[setup.laser]",
    'words = "a diode laser swept across the line, its power steady over the sweep"',
    'known = "measured"',
    "",
    "[setup.cell]",
    'words = "a cell of the gas at five pressures, read by a gauge"',
    'known = "measured"',
    "",
]

home = Path(home)  # noqa: F821  the folder of the project, given by twinfit.examples.gallery
(home / "traces").mkdir(parents=True)
(home / "terms").mkdir()
rng = np.random.default_rng(20261016)
x = np.round(np.arange(-40.0, 40.0001, 0.1), 4)  # detuning, MHz
pressures = (10.0, 20.0, 30.0, 40.0, 50.0)
text = [
    "[problem]",
    'name = "gas cell"',
    'what = "the absorption of one line of a gas in a cell, measured at five '
    "pressures by a laser swept across it. Each record has its own depth, "
    "center and baseline. The first model is one Gaussian line of one width for "
    'all five"',
    'abscissa = "detuning"',
    'abscissa_unit = "MHz"',
    'value = "absorbance"',
    'value_unit = "a.u."',
    "",
    "[covariates.pressure]",
    'unit = "Pa"',
    "",
]
for k, p in enumerate(pressures):
    depth, place, base, width = 0.5 + 0.05 * k, rng.uniform(-1.0, 1.0), 0.02, 4.0
    core = np.exp(-0.5 * ((x - place) / width) ** 2)
    wide = np.exp(-0.5 * ((x - place) / (6.0 * width)) ** 2) / 6.0
    # the noise at the level and of the kind that the gallery gives
    y = depth * (core + 0.04 * wide) + base + noise(rng, 0.002, x.size)  # noqa: F821
    name = f"traces/p{int(p)}.csv"
    (home / name).write_text(
        "detuning,absorbance\n" + "".join(f"{a:g},{b:.6f}\n" for a, b in zip(x, y))
    )
    text += [
        "[[trace]]",
        f'file = "{name}"',
        'columns = ["detuning", "absorbance"]',
        f"pressure = {p:g}",
        "",
    ]
text += SETUP + [
    "[noise]",
    'from = "value"',
    f"value = {stated(0.002):g}",  # noqa: F821
    "",
    "[addenda]",
    'model = "model.py"',
    "",
]
(home / "description.toml").write_text("\n".join(text))
(
    home / "model.py"
).write_text('''"""The first model: one Gaussian line of one width, on its own depth, center and baseline."""

import numpy as np

SHARED = ("width",)  # the standard deviation of the line, in MHz, the same at every pressure
OWN = ("depth", "center", "baseline")  # of each record
START_SHARED = [3.0]
BOUNDS_SHARED = ([0.1], [30.0])
CENTER = "center"
NAME = "one Gaussian line of one width"


def model(x, shared, own, design):
    return own[0] * np.exp(-0.5 * ((x - own[1]) / shared[0]) ** 2) + own[2]


def start_own(record):
    return [
        float(record.y.max() - record.y.min()),
        float(record.x[np.argmax(record.y)]),
        float(np.median(record.y)),
    ]


def center(shared, own, design):
    return own[1]
''')
TRUTH = "truth: a pedestal 6 times wider, of relative area 0.04, under a Gaussian of width 4 MHz"
