"""A frequency axis whose scale drifts during the scans, and what Twinfit makes of it.

The spectra are those of two_causes.py, six of them at six densities. A foreign gas broadens the
line, and there is no self-broadening. The scale of the recorded frequency axis is 2% too small in the
first scan and rises evenly to 2% too large in the last one. Four projects, one turn of Twinfit on
each:

    rising            the density rises from scan to scan, and so does the error of the axis
    balanced          the same six spectra, with the densities in an order that hardly correlates
                      with the time
    rising-drift      as rising, with the drift of the axis on the list of causes
    balanced-drift    as balanced, with the drift on the list

    python calibration.py run       writes the projects into runs/ and makes the turns, half a minute
    python calibration.py figure    draws calibration.png, the widths against the density and the time
"""

import json
import subprocess
import sys

import numpy as np

import two_causes as example

DENSITIES = np.array([0.3, 0.64, 0.98, 1.32, 1.66, 2.0])
ORDERS = {"rising": DENSITIES, "balanced": DENSITIES[[1, 4, 2, 3, 5, 0]]}
DRIFT, SEED = 2.0, 11  # percent of the scale of the axis on either side of the middle scan
WORDS = "a drift of the frequency axis"

TERM = '''"""The scale of the frequency axis changes evenly with the time of the scan."""
from twinfit.mechanisms import Mechanism


def wrap(model, problem, n):
    def new(x, shared, own, design):
        return model(x / (1.0 + shared[n] * design["time"] / 100.0), shared, own, design)
    if hasattr(model, "adds"):
        new.adds = model.adds          # the widths of the terms before this one
    return new


term = Mechanism("a drift of the frequency axis", "width", "error of the axis in the last scan (%)", 1.0, wrap, lower=-10.0, upper=10.0)
effect = "a drift of the frequency axis"
why = "the scan of the laser changes while the laser warms up"
'''

NOTE = """[[effects]]
name = "a drift of the frequency axis"
physics = "the scan of the laser changes while the laser warms up"
source = "the calibration of the scan"
size = 1.0
unit = "%"
estimate = "the difference of two calibrations on one day"
"""


def write(name, order, listed):
    home = example.write(
        name, ORDERS[order], ("collisions", "gas", "laser"), SEED, collisions=0.0, drift=DRIFT
    )
    if listed:
        (home / "candidates/01/d.py").write_text(TERM)
        with (home / "notes/01.toml").open("a") as notes:
            notes.write(NOTE)
    return home


def run():
    for order in ORDERS:
        for listed in (False, True):
            home = write(order + ("-drift" if listed else ""), order, listed)
            subprocess.run(
                [sys.executable, "-m", "twinfit", "turn", str(home), "--alone"],
                check=True,
                stdout=subprocess.DEVNULL,
            )
            print(f"\n{home.name}\n" + (home / "turns/page.md").read_text())


def answer(name) -> dict:
    """What the turn on a project gives: the best set with its values, chi square, and what is
    called needed."""
    t = json.loads((example.RUNS / name / "turns/candidates_0.json").read_text())["together"]
    names = {k: r["name"] for k, r in t["rows"].items()}
    return {
        "chi_square": t["chi_square"],
        "degrees_of_freedom": t["degrees_of_freedom"],
        "describes_the_spectra": t["whole"],
        "values": {
            r["name"]: [r["value"], r["bar"]] for r in t["rows"].values() if r["state"] == "needed"
        },
        "called_needed": [r["name"] for r in t["rows"].values() if r["called_needed"]],
        "one_of": [[names[k] for k in g["keys"]] for g in t["one_of"]],
    }


def figure():
    sys.path.insert(0, str(example.HERE.parents[1] / "docs/figures"))
    import matplotlib.pyplot as plt
    import style

    numbers = {n: answer(n) for n in ("rising", "rising-drift", "balanced", "balanced-drift")}
    true, times = example.NATURAL + example.GAS, np.linspace(-1.0, 1.0, DENSITIES.size)
    fig, axes = plt.subplots(1, 3, figsize=(style.WIDE, 4.0), sharey=True)
    density = np.linspace(0.0, 2.3, 50)
    for ax, order in zip(axes, ORDERS):
        width, error = example.widths(example.RUNS / order)
        numbers[f"{order}, each alone"] = {
            "widths": width.tolist(),
            "uncertainties": error.tolist(),
        }
        ax.axhline(true, color=style.GRAY, lw=1.2, ls=(0, (5, 3)))
        found = numbers[order]["values"]
        slope = found.get("self-broadening", [0.0])[0]
        level = example.NATURAL + found["broadening by a foreign gas"][0]
        if slope:
            ax.plot(density, level + slope * density, color=style.ORANGE)
            words = "self-broadening\nand foreign gas"
            ax.text(1.28, 3.985, words, color=style.ORANGE, ha="right", va="center")
        ax.errorbar(ORDERS[order], width, error, fmt="o", ms=8, color=style.BLUE, zorder=4)
        ax.set(xlim=(0.0, 2.3), xticks=[0, 1, 2], xlabel="density (arb. units)")
    # the spectra are the same in both orders, and so are their widths
    axes[2].errorbar(1.0 + 2.5 * (times + 1.0), width, error, fmt="o", ms=8, color=style.BLUE)
    axes[1].text(0.12, true + 0.012, "true width", color="#555555", va="bottom")
    scan = np.linspace(0.6, 6.4, 20)
    drift = true * (1.0 + DRIFT * ((scan - 1.0) / 2.5 - 1.0) / 100.0)
    axes[2].plot(scan, drift, color=style.GRAY, lw=2.0, zorder=1)
    axes[2].text(3.3, 3.955, "drift of\nthe axis", color="#555555", ha="right", va="center")
    axes[2].axhline(true, color=style.GRAY, lw=1.2, ls=(0, (5, 3)))
    axes[2].set(xlim=(0.6, 6.4), xticks=range(1, 7), xlabel="number of the scan")
    axes[0].set(ylim=(3.77, 4.03), yticks=[3.8, 3.9, 4.0], ylabel="linewidth (MHz)")
    for ax, letter in zip(axes, "abc"):
        style.letter(ax, letter, y=1.04)
    fig.subplots_adjust(left=0.075, right=0.99, top=0.9, bottom=0.16, wspace=0.1)
    style.save(fig, example.HERE / "calibration.png")
    (example.HERE / "calibration.json").write_text(json.dumps(numbers, indent=1) + "\n")
    print(json.dumps(numbers, indent=1))


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else ""
    if what == "run":
        run()
    elif what == "figure":
        figure()
    else:
        print(__doc__)
