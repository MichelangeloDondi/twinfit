"""One linewidth with two causes: self-broadening by collisions between the atoms, which grows with
the density, and broadening by a foreign gas, which does not.

Simulated spectra, three projects and one turn of Twinfit on each:

    one-density              three spectra at one density, three causes on the list
    three-densities          three spectra at three densities, the same list
    without-self-broadening  the spectra of three-densities, with the self-broadening omitted from
                             the list

    python two_causes.py run       writes the projects into runs/ and makes the turns, ten seconds
    python two_causes.py figure    draws causes.png, the widths and what each fit leaves

calibration.py makes the same comparison with a frequency axis that drifts.
"""

import json
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RUNS = HERE / "runs"
# MHz, MHz at the density 1, MHz, and over the height of the line
NATURAL, COLLISIONS, GAS, NOISE = 3.5, 0.6, 0.4, 0.004
X = np.linspace(-25.0, 25.0, 501)
PLANS = {"one-density": (1.0, 1.0, 1.0), "three-densities": (0.3, 1.0, 2.0)}

DESCRIPTION = """[problem]
name = "{name}"
what = "simulated spectra of one atomic line in a vapor cell, at the densities given. The first model holds the natural linewidth"
abscissa = "detuning"
abscissa_unit = "MHz"
value = "signal"
value_unit = "1"

[covariates.density]
unit = "1"
{others}{traces}
[noise]
from = "value"
value = {noise}

[addenda]
model = "model.py"
"""

MODEL = '''"""The first model: the natural line, with a height, a center and a background for each spectrum."""
SHARED, OWN = (), ("height", "center", "background")
START_SHARED = []
CENTRE = "center"
NAME = "the natural line"
NATURAL = 3.5          # MHz


def lorentzian(x, width):
    return (width / 2.0) ** 2 / (x ** 2 + (width / 2.0) ** 2)


def model(x, shared, own, design):
    return own[0] * lorentzian(x - own[1], NATURAL) + own[2]


def start_own(record):
    i = int(record.y.argmax())
    return [float(record.y.max() - record.y.min()), float(record.x[i]), float(record.y.min())]


def centre(shared, own, design):
    return own[1]
'''

TERM = '''"""{words}"""
import numpy as np
from scipy.special import voigt_profile

from twinfit.mechanisms import Mechanism


def wrap(model, problem, n):
    def new(x, shared, own, design):
        return line(x, own, {{**held(model, shared, design), {key!r}: shared[n]}}, design)
    new.adds = lambda shared, design: {{**held(model, shared, design), {key!r}: shared[n]}}
    return new


def held(model, shared, design):
    """The widths that the terms before this one hold."""
    return model.adds(shared, design) if hasattr(model, "adds") else {{}}


def line(x, own, widths, design):
    """A Voigt profile at unit height: the natural width with those of the two causes, and the noise of the laser."""
    width = 3.5 + widths.get("collisions", 0.0) * design["density"] + widths.get("gas", 0.0)
    noise = max(abs(widths.get("laser", 0.0)), 1e-6)
    return own[0] * voigt_profile(x - own[1], noise, width / 2.0) / voigt_profile(0.0, noise, width / 2.0) + own[2]


term = Mechanism({name!r}, "width", {parameter!r}, {start}, wrap, lower=0.0, upper=5.0)
effect = {name!r}
why = {why!r}
'''

CAUSES = {
    "collisions": (
        "a.py",
        "self-broadening",
        "width by self-broadening at the density 1",
        0.5,
        "MHz",
        "collisions between the atoms interrupt their phase, and the rate grows with the density",
        "a cross section of the usual size at the density of the cell",
    ),
    "gas": (
        "b.py",
        "broadening by a foreign gas",
        "width by the foreign gas",
        0.3,
        "MHz",
        "collisions with a gas that entered through the glass, at any density of the atoms",
        "a few tenths of a millibar after some years",
    ),
    "laser": (
        "c.py",
        "the frequency noise of the laser",
        "standard deviation of the laser frequency",
        0.3,
        "MHz",
        "the frequency of the laser wanders during the scan, which adds a Gaussian width",
        "the width that its maker gives",
    ),
}


def profile(x, width):
    return (width / 2.0) ** 2 / (x**2 + (width / 2.0) ** 2)


def write(name, densities, causes, seed, collisions=COLLISIONS, drift=None):
    """One project of Twinfit, with everything that a researcher would write. `drift`: the error of
    the scale of the frequency axis in the last scan, in percent. It rises evenly from the opposite
    error in the first scan, and the time of each scan, from -1 to 1, is then a setting."""
    home, rng, table = RUNS / name, np.random.default_rng(seed), ""
    for sub in ("traces", "candidates/01", "terms", "notes"):
        (home / sub).mkdir(parents=True, exist_ok=True)
    for i, (n, time) in enumerate(zip(densities, np.linspace(-1.0, 1.0, len(densities))), 1):
        true = X / (1.0 + (drift or 0.0) * time / 100.0)  # the detuning where the axis reads X
        y = 0.1 + profile(true, NATURAL + collisions * n + GAS)
        y += NOISE * rng.standard_normal(X.size)
        np.savetxt(
            home / f"traces/{i}.csv",
            np.column_stack([X, y]),
            delimiter=",",
            header="detuning,signal",
            comments="",
            fmt="%.6f",
        )
        table += (
            f'\n[[trace]]\nfile = "traces/{i}.csv"\ncolumns = ["detuning", '
            f'"signal"]\ndensity = {n}\n' + (f"time = {time:.1f}\n" if drift is not None else "")
        )
    (home / "description.toml").write_text(
        DESCRIPTION.format(
            name=name.replace("-", " "),
            others='\n[covariates.time]\nunit = "1"\n' if drift is not None else "",
            traces=table,
            noise=NOISE,
        )
    )
    (home / "model.py").write_text(MODEL)
    notes = ""
    for key in causes:
        file, words, parameter, start, unit, physics, estimate = CAUSES[key]
        (home / "candidates/01" / file).write_text(
            TERM.format(
                words=physics[0].upper() + physics[1:] + ".",
                key=key,
                name=words,
                parameter=parameter,
                start=start,
                why=physics,
            )
        )
        notes += (
            f'[[effects]]\nname = "{words}"\nphysics = "{physics}"\nsource = "any '
            f'textbook of spectroscopy"\nsize = {start}\nunit = "{unit}"\nestimate = '
            f'"{estimate}"\n\n'
        )
    (home / "notes/01.toml").write_text(notes)
    return home


def run():
    for name, densities, causes in (
        ("one-density", PLANS["one-density"], ("collisions", "gas", "laser")),
        ("three-densities", PLANS["three-densities"], ("collisions", "gas", "laser")),
        ("without-self-broadening", PLANS["three-densities"], ("gas", "laser")),
    ):
        home = write(name, densities, causes, seed=3 if name == "one-density" else 4)
        subprocess.run(
            [sys.executable, "-m", "twinfit", "turn", str(home), "--alone"],
            check=True,
            stdout=subprocess.DEVNULL,
        )
        print(f"\n{name}\n" + (home / "turns/page.md").read_text())


def fitted(home, causes):
    """The spectra of a project fitted with some of its candidates, by the functions of the package:
    the residuals of each spectrum over the height of its line, and what the fit gives."""
    from importlib.util import module_from_spec, spec_from_file_location

    from twinfit import fit
    from twinfit.problem import Problem, Record

    def load(path):
        spec = spec_from_file_location(path.stem, path)
        module = module_from_spec(spec)
        spec.loader.exec_module(module)
        return module

    m, records = load(home / "model.py"), []
    for path, n in zip(
        sorted((home / "traces").glob("*.csv")),
        PLANS["one-density" if home.name == "one-density" else "three-densities"],
    ):
        x, y = np.loadtxt(path, delimiter=",", skiprows=1).T
        records.append(Record(x, y, np.full(x.size, NOISE), {"density": n}, path.stem))
    problem = Problem(records, m.model, m.SHARED, m.OWN, m.START_SHARED, m.start_own)
    for key in causes:
        problem = load(home / "candidates/01" / CAUSES[key][0]).term.extend(problem)
    out = fit(problem)
    return [
        (r.y - problem.predict(i, out.shared, out.own[i])) / out.own[i][0]
        for i, r in enumerate(records)
    ], out


def listed(values) -> list:
    """The values for a JSON file, with null for an uncertainty that the data do not determine."""
    return [float(v) if np.isfinite(v) else None for v in values]


def widths(home) -> tuple:
    """The linewidth of each spectrum of a project fitted alone, and its standard error."""
    from twinfit import Problem, Record, fit

    found = []
    for path in sorted((home / "traces").glob("*.csv")):
        x, y = np.loadtxt(path, delimiter=",", skiprows=1).T
        problem = Problem(
            [Record(x, y, NOISE, {}, path.stem)],
            lambda x, shared, own, design: own[0] * profile(x - own[1], shared[0]) + own[2],
            ("width",),
            ("height", "center", "background"),
            [NATURAL],
            lambda record: [record.y.max() - record.y.min(), 0.0, record.y.min()],
        )
        out = fit(problem)
        found.append((float(out.shared[0]), float(out.sd[0])))
    return tuple(np.array(found).T)


def figure():
    sys.path.insert(0, str(HERE.parents[1] / "docs/figures"))
    import matplotlib.pyplot as plt
    import style

    fits = (
        (("collisions",), "self-broadening", style.BLUE, "-"),
        (("gas",), "foreign gas", style.ORANGE, (0, (5, 2))),
        (("collisions", "gas"), "both", style.INK, "-"),
    )
    numbers, density = {}, np.linspace(0.0, 2.3, 50)
    fig, (a, b, c) = plt.subplots(
        1, 3, figsize=(style.WIDE, 4.0), gridspec_kw={"width_ratios": [1.0, 1.0, 1.35]}
    )
    for ax, name in ((a, "one-density"), (b, "three-densities")):
        for causes, words, color, dashes in fits:
            left, out = fitted(RUNS / name, causes)
            numbers[f"{name}, {words}"] = {
                "chi_square": out.chi2,
                "degrees_of_freedom": out.dof,
                "widths": out.shared.tolist(),
                "uncertainties": listed(out.sd),
            }
            if name == "one-density" and words == "both":
                continue  # any mixture of the two passes through the points
            slope = out.shared[0] if "collisions" in causes else 0.0
            level = NATURAL + (out.shared[-1] if "gas" in causes else 0.0)
            ax.plot(density, level + slope * density, color=color, lw=2.0, ls=dashes)
            if name == "three-densities":
                bins = np.array_split(np.arange(X.size), 50)
                c.plot(
                    [X[q].mean() for q in bins],
                    [100 * left[-1][q].mean() for q in bins],
                    color=color,
                    lw=2.0,
                    ls=dashes,
                )
        width, error = widths(RUNS / name)
        at = np.array(PLANS[name], dtype=float)
        at = at + (np.array([-0.05, 0.0, 0.05]) if name == "one-density" else 0.0)
        ax.errorbar(at, width, error, fmt="o", color=style.INK, ms=7, zorder=4)
        numbers[f"{name}, each alone"] = {
            "widths": width.tolist(),
            "uncertainties": error.tolist(),
        }
        ax.set(xlim=(0.0, 2.3), ylim=(3.4, 5.6), xticks=[0, 1, 2], yticks=[3.5, 4, 4.5, 5, 5.5])
        ax.set_xlabel("density (arb. units)")
    left, out = fitted(RUNS / "without-self-broadening", ("gas",))
    numbers["without-self-broadening, foreign gas"] = {
        "chi_square": out.chi2,
        "degrees_of_freedom": out.dof,
        "widths": out.shared.tolist(),
        "uncertainties": listed(out.sd),
    }
    a.set_ylabel("linewidth (MHz)")
    b.set_yticklabels([])
    a.text(1.55, 5.33, "self-broadening", color=style.BLUE, ha="right", va="center")
    a.text(2.22, 4.62, "foreign gas", color=style.ORANGE, ha="right", va="bottom")
    b.text(2.02, 4.83, "both", color=style.INK, ha="center", va="center")
    c.set(xlim=(-25, 25), ylim=(-4.3, 4.3), xticks=[-20, 0, 20], yticks=[-4, -2, 0, 2, 4])
    c.set_xlabel("detuning (MHz)")
    c.set_ylabel("residual (% of the height)")
    for ax, n in ((a, "a"), (b, "b"), (c, "c")):
        style.letter(ax, n, y=1.04)
    fig.subplots_adjust(left=0.075, right=0.99, top=0.9, bottom=0.16, wspace=0.12)
    box = c.get_position()
    c.set_position([box.x0 + 0.055, box.y0, box.width - 0.055, box.height])
    style.save(fig, HERE / "causes.png")
    (HERE / "causes.json").write_text(json.dumps(numbers, indent=1) + "\n")
    print(json.dumps(numbers, indent=1))


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else ""
    if what == "run":
        run()
    elif what == "figure":
        figure()
    else:
        print(__doc__)
