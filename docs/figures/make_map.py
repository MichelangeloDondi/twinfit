"""Draws repository.png, the map of the repository, and bus_test.png, the marks of the runs of the
bus test, read from docs/bus_test.json.

    python docs/figures/make_map.py
"""

import json
import sys
from pathlib import Path

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT))
import style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402


def repository():
    fig = plt.figure(figsize=(style.WIDE, 3.5))
    cards = (
        ("Use it", "twinfit/", "the package,\nmanual and tutorial", style.BLUE),
        (
            "See it at work",
            "examples/",
            "a first notebook,\nan example, three analyses",
            style.ORANGE,
        ),
        (
            "Check the numbers",
            "validation/",
            "simulated studies,\ntables and programs",
            style.GREEN,
        ),
        ("Understand it", "docs/", "method, results,\nlimits and plans", style.INK),
    )
    draw = np.random.default_rng(3)
    for k, (want, folder, what, color) in enumerate(cards):
        x0 = 0.008 + 0.25 * k
        fig.add_artist(
            plt.matplotlib.patches.FancyBboxPatch(
                (x0, 0.03),
                0.234,
                0.94,
                boxstyle="round,pad=0,rounding_size=0.012",
                transform=fig.transFigure,
                fc="white",
                ec=style.SOFT,
                lw=1.2,
                mutation_aspect=style.WIDE / 3.5,
                zorder=-5,
            )
        )
        fig.text(x0 + 0.017, 0.885, want, fontsize=17, va="center")
        fig.text(
            x0 + 0.017, 0.305, folder, fontsize=16, family="monospace", color=color, va="center"
        )
        fig.text(
            x0 + 0.017, 0.155, what, fontsize=14, color="#555555", va="center", linespacing=1.35
        )
        ax = fig.add_axes([x0 + 0.02, 0.42, 0.194, 0.37])
        ax.axis("off")
        t = np.linspace(-4, 4, 90)
        if k == 0:
            line = 1 / (1 + t**2)
            ax.plot(t, line + 0.045 * draw.normal(size=t.size), ".", color=style.SOFT, ms=5, mew=0)
            ax.plot(t, line, color=color, lw=2.6)
        elif k == 1:
            r = np.linspace(0.05, 6, 24)
            ax.errorbar(
                r,
                np.tanh(r) + 0.03 * draw.normal(size=r.size),
                yerr=0.05,
                fmt="o",
                color=style.SOFT,
                ms=5,
                lw=1.4,
            )
            ax.plot(np.linspace(0, 6, 90), np.tanh(np.linspace(0, 6, 90)), color=color, lw=2.6)
            ax.set(xlim=(-0.2, 6.3), ylim=(0, 1.2))
        elif k == 2:
            for y, (low, v, ok) in enumerate(
                ((0.35, 0.7, 1), (0.5, 0.42, 0), (0.45, 0.85, 1), (0.3, 0.6, 1))
            ):
                ax.barh(y, 1 - low, 0.62, left=low, color="#D9EFE7", lw=0)
                ax.errorbar(
                    v,
                    y,
                    xerr=0.06,
                    fmt="o",
                    color=color,
                    mfc=color if ok else "white",
                    mew=2,
                    ms=9,
                    lw=2,
                )
            ax.set(xlim=(0.2, 1.02), ylim=(-0.6, 3.6))
        else:
            for y, w in enumerate((0.6, 0.95, 0.88, 0.97, 0.45)):
                ax.plot(
                    [0.02, w],
                    [-y, -y],
                    color=style.SOFT if y else color,
                    lw=5 if y else 7,
                    solid_capstyle="round",
                )
            ax.set(xlim=(0, 1), ylim=(-4.6, 0.7))
    style.save(fig, OUT / "repository.png")


def bus_test():
    runs = json.loads((OUT.parent / "bus_test.json").read_text())["runs"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(style.WIDE, 3.7), gridspec_kw={"wspace": 0.24})
    x = np.arange(1, len(runs) + 1)
    a.axhline(60, color=style.GREEN, lw=1.6, ls=(0, (4, 3)))
    a.text(10.45, 58.6, "required", color=style.GREEN, ha="right", va="top", fontsize=14.5)
    marks = [r["mark"] for r in runs]
    a.plot(x[1:8], marks[1:8], "o-", color=style.BLUE, lw=2, ms=8)
    a.plot(x[8:], marks[8:], "D-", color=style.ORANGE, lw=2, ms=9)
    a.text(10.35, 40.0, "version 1.0.0", color=style.ORANGE, ha="right", va="top", fontsize=14.5)
    a.plot(1, 4, "x", color=style.GRAY, ms=9, mew=2)
    a.text(1.25, 4, "no marks given", color="#555555", fontsize=14.5, va="center")
    a.set(
        xlim=(0.5, 10.5),
        ylim=(0, 64),
        xticks=x,
        yticks=[0, 20, 40, 60],
        xlabel="run",
        ylabel="sum of the marks",
    )
    style.letter(a, "a")
    low = np.zeros(len(runs))
    for key, color, words in (
        ("blocks", style.INK, "stops the work"),
        ("misleads", style.ORANGE, "misleads"),
        ("slows", style.SKY, "takes time"),
        ("polish", "#D8D8D8", "wording"),
    ):
        v = np.array([r[key] for r in runs])
        b.bar(x, v, 0.66, bottom=low, color=color, edgecolor="white", lw=1.2, label=words)
        low = low + v
    b.set(
        xlim=(0.4, 10.6),
        ylim=(0, 29),
        xticks=x,
        yticks=[0, 10, 20],
        xlabel="run",
        ylabel="number of obstacles",
    )
    b.legend(
        ncol=2,
        loc="upper left",
        fontsize=14,
        handlelength=0.9,
        handletextpad=0.4,
        columnspacing=1.0,
    )
    style.letter(b, "b")
    style.save(fig, OUT / "bus_test.png")


if __name__ == "__main__":
    repository()
    bus_test()
    print("written repository.png and bus_test.png")
