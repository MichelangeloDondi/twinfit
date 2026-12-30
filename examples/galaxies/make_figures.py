"""Draws curves.png and simulations.png of this folder: the twelve rotation curves of project/ with
the visible matter and with the acceleration relation, both fitted here to all the curves at once,
and the misfit left on simulated curves, from results.json.

    python make_figures.py
"""

import csv
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1] / "docs" / "figures"), str(HERE / "project")]
import style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import model as newton  # noqa: E402  project/model.py, the visible matter alone
import numpy as np  # noqa: E402
from scipy.optimize import least_squares  # noqa: E402

NAMES = (
    "NGC 3741",
    "UGC 5721",
    "UGC 6446",
    "UGC 4278",
    "NGC 5585",
    "ESO 116-G012",
    "NGC 7793",
    "UGC 128",
    "NGC 3917",
    "NGC 1090",
    "NGC 5055",
    "UGC 11455",
)
UNIT = 1e6 / 3.0856775814913673e19 / 1e-10  # (km/s)^2 / kpc, in 1e-10 m/s^2


def curves():
    data = []
    for k, luminosity in enumerate(newton.LUMINOSITIES, 1):
        with (HERE / "project" / "traces" / f"g{k:02d}.csv").open(newline="") as fh:
            rows = [[float(v) for v in r.values()] for r in csv.DictReader(fh)]
        data.append((luminosity, *np.array(rows).T))

    def relation(x, p, luminosity):
        v = newton.model(x, p[:1], [], {"luminosity": luminosity})
        g = np.maximum(v * np.abs(v), 1e-6) / x * UNIT
        return np.sqrt(g / -np.expm1(-np.sqrt(g / p[1])) * x / UNIT)

    left = lambda f, p: np.concatenate([(v - f(r, p, lum)) / e for lum, r, v, e in data])  # noqa: E731
    seen = lambda r, p, lum: newton.model(r, p, [], {"luminosity": lum})  # noqa: E731
    n = sum(r.size for _, r, _, _ in data)
    a, b = (
        least_squares(lambda p: left(seen, p), [0.5]),
        least_squares(lambda p: left(relation, p), [0.5, 1.2]),
    )
    fig, axes = plt.subplots(
        2, 6, figsize=(style.WIDE, 4.9), gridspec_kw={"hspace": 0.42, "wspace": 0.32}
    )
    for k, (ax, (lum, r, v, e)) in enumerate(zip(axes.flat, data)):
        fine = np.linspace(r.min(), r.max(), 200)
        ax.errorbar(r, v, yerr=e, fmt="o", color=style.GRAY, ms=3.2, lw=1, mew=0, zorder=1)
        ax.plot(fine, seen(fine, a.x, lum), color=style.ORANGE, lw=2)
        ax.plot(fine, relation(fine, b.x, lum), color=style.BLUE, lw=2)
        ax.set(
            xlim=(0, None),
            ylim=(
                0,
                max(
                    1.18 * v.max(),
                    1.04 * seen(fine, a.x, lum).max(),
                    1.04 * relation(fine, b.x, lum).max(),
                ),
            ),
        )
        ax.set_title(NAMES[k], fontsize=12.5, loc="center", pad=4)
        ax.locator_params(nbins=3)
        ax.tick_params(labelsize=11.5, length=3, pad=2)
    fig.supxlabel("radius (kpc)", fontsize=14, y=0.005)
    fig.supylabel("rotation velocity (km/s)", fontsize=14, x=0.065)
    for x, color, words in (
        (0.28, style.GRAY, "measured"),
        (0.43, style.ORANGE, "visible matter"),
        (0.62, style.BLUE, "acceleration relation"),
    ):
        fig.text(x, 0.965, words, color="#666666" if color == style.GRAY else color, fontsize=14.5)
    style.save(fig, HERE / "curves.png")
    return {
        "mass to light ratio alone": float(a.x[0]),
        "reduced chi square alone": 2 * a.cost / (n - 1),
        "mass to light ratio": float(b.x[0]),
        "acceleration scale": float(b.x[1]),
        "reduced chi square": 2 * b.cost / (n - 2),
    }


def simulations():
    held = json.loads((HERE / "results.json").read_text())
    fig, ax = plt.subplots(figsize=(style.WIDE * 0.86, 3.1))
    draw = np.random.default_rng(1)
    for y, (key, color, words) in enumerate(
        (
            ("H", style.ORANGE, "dark halo"),
            ("I", style.GREEN, "relation, with errors\nof inclination"),
            ("R", style.BLUE, "relation"),
        )
    ):
        x = np.array(held[key])
        ax.plot(x, y + draw.uniform(-0.2, 0.2, x.size), "o", color=color, ms=7, alpha=0.75, mew=0)
        ax.text(0.52, y, words, color=color, va="center", ha="right", fontsize=14)
    ax.axvline(held["recorded"], color=style.INK, lw=1.6, ls=(0, (4, 3)))
    ax.text(
        held["recorded"] * 0.95, 2.42, "measured curves", ha="right", va="center", fontsize=13.5
    )
    ax.set_xscale("log")
    ax.set(
        xlim=(0.6, 100),
        ylim=(-0.5, 2.6),
        yticks=[],
        xticks=[1, 10, 100],
        xticklabels=["1", "10", "100"],
        xlabel="reduced χ² left after the relation is fitted",
    )
    ax.spines["left"].set_visible(False)
    style.save(fig, HERE / "simulations.png")


if __name__ == "__main__":
    print(json.dumps(curves(), indent=1))
    simulations()
