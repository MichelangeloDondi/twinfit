"""The figure of docs/CAUSES.md on a noise that neighboring samples share: the counts of
validation/causes/correlated.py and the ratios of the recorded spectra, both in correlated.json
beside this file.

python docs/figures/make_correlated.py      writes correlated.png beside this file
"""

import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

OUT = Path(__file__).resolve().parent
DATA = json.loads((OUT / "correlated.json").read_text())
CASES = {
    (r["noise"], r["one sample in"], r["curves"]): r for r in DATA["cases"]
}  # {(noise, one sample in, curves): the counts}
ROWS = [
    (("0", 1, "1"), "independent samples"),
    (("0.15", 1, "1"), "correlation 0.15"),
    (("0.55", 1, "1"), "correlation 0.55"),
    (("0.9", 1, "1"), "correlation 0.9"),
    (("slow", 1, "1"), "weak slow noise, one curve"),
    (("slow", 1, "5"), "weak slow noise, five curves"),
    (("slow", 1, "line"), "weak slow noise, one line"),
    (("slow", 1, "lines"), "the same slow noise in five scans"),
]


def share(count: int, n: int) -> tuple:
    """A share in percent with its standard error, for no case out of N that of one case."""
    p = count / n
    return 100 * p, 100 * math.sqrt(max(p * (1 - p), 1 / n) / n)


def ratio(rho: float, count: np.ndarray, part: float = 1.0) -> np.ndarray:
    """The variance of the sum of so many neighbors over that of independent samples, for a noise
    whose correlation falls by the factor rho a sample and which holds a part of the variance."""
    slow = (1 + rho) / (1 - rho) - 2 * rho * (1 - rho**count) / (count * (1 - rho) ** 2)
    return 1 - part + part * slow


fig, (ax, bx) = plt.subplots(
    1, 2, figsize=(style.WIDE, 4.6), gridspec_kw={"width_ratios": [1.0, 1.0], "wspace": 0.24}
)
for y, (key, _) in enumerate(reversed(ROWS)):
    row = CASES[key]
    for field, color, face, up, words in (
        ("an absent cause named", style.ORANGE, style.ORANGE, 0.12, "limit c"),
        ("still named at the higher limit", style.BLUE, "white", -0.12, "raised limit"),
    ):
        p, e = share(row[field], row["draws"])
        ax.errorbar(
            p,
            y + up,
            xerr=e,
            fmt="o",
            color=color,
            mfc=face,
            mew=1.8,
            ms=7.5,
            lw=1.6,
            capsize=3,
            label=words if y == 0 else None,
        )
ax.axvline(2.0, color=style.INK, lw=1.0, ls="--")
ax.set(
    yticks=range(len(ROWS)),
    yticklabels=[words for _, words in reversed(ROWS)],
    ylim=(-0.6, len(ROWS) - 0.4),
    xlim=(-2.5, 72),
    xlabel="an absent cause named (%)",
)
style.names(ax)
ax.legend(loc="upper right", bbox_to_anchor=(1.0, 0.99), handletextpad=0.3)

many = np.geomspace(2, 128, 80)
near, slow = DATA["slow noise"]["correlation of neighbors"], DATA["slow noise"]["of its slow part"]
bx.plot(many, ratio(slow, many, near / slow), color=style.ORANGE, label="weak slow noise")
bx.plot(many, ratio(near, many), color=style.BLUE, label="correlation 0.15")
for name, values in DATA["recorded spectra"]["ratios"].items():
    marked = name == DATA["recorded spectra"]["marked"]
    bx.plot(
        DATA["recorded spectra"]["samples in a sum"],
        values,
        color=style.INK if marked else style.GRAY,
        lw=1.6 if marked else 0.9,
        marker="s" if marked else None,
        ms=5.5,
        label="225 mW, 130 °C" if marked else None,
        zorder=3 if marked else 1,
    )
bx.plot([], [], color=style.GRAY, lw=0.9, label="other recorded spectra")
bx.axhline(DATA["the page warns above"], color=style.INK, lw=1.0, ls="--")
bx.set_xscale("log", base=2)
bx.set(
    xlim=(1.85, 138),
    ylim=(0, 7.4),
    xticks=[2, 4, 8, 16, 32, 64, 128],
    xticklabels=["2", "4", "8", "16", "32", "64", "128"],
    xlabel="neighboring samples in a sum",
    ylabel="variance of the sums (ratio)",
)
bx.xaxis.set_minor_locator(plt.NullLocator())
bx.legend(loc="upper left", fontsize=13.5, labelspacing=0.35)
style.letter(ax, "a")
style.letter(bx, "b")
style.save(fig, OUT / "correlated.png")
print("correlated.png")
