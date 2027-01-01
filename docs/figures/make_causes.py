"""The figure of docs/CAUSES.md, from causes_tests.json beside it: how often Twinfit names the right
cause of a misfit in simulated spectra, and what it says where the right cause is not on its list.

python docs/figures/make_causes.py      writes causes_tests.png beside this file
"""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

OUT = Path(__file__).resolve().parent
DATA = json.loads((OUT / "causes_tests.json").read_text())
NOISES, LABELS = ("0.0001", "0.01", "0.1", "1"), ("0.01", "1", "10", "100")
GREEN, LIGHT, RED, PALE = style.GREEN, "#9AD9C3", style.ORANGE, "#D9D9D9"


def stacked(ax, x, parts, colors, total, width=0.72):
    low = 0.0
    for n, c in zip(parts, colors):
        if n:
            ax.bar(
                x,
                100 * n / total,
                bottom=low,
                color=c,
                width=width,
                edgecolor="white",
                linewidth=1.2,
                hatch="//" if c == RED else None,  # told apart in gray too
            )
            if n / total > 0.055:
                ax.text(
                    x,
                    low + 50 * n / total,
                    str(n),
                    ha="center",
                    va="center",
                    fontsize=14,
                    color="white" if c in (GREEN, RED) else style.INK,
                    bbox={"fc": c, "ec": "none", "pad": 1.5} if c == RED else None,
                )
            low += 100 * n / total


fig, (a, b) = plt.subplots(
    1,
    2,
    figsize=(style.WIDE, 4.9),
    gridspec_kw={"width_ratios": [1, 2.35], "wspace": 0.12},
    sharey=True,
)
for i, v in enumerate(NOISES):
    r = DATA["on the list"][v]
    shown, alone, group = (
        r[k] for k in ("effects that the spectrum shows", "named alone", "one of a group")
    )
    stacked(a, i, (alone, group, shown - alone - group), (GREEN, LIGHT, PALE), shown)
a.set(
    xticks=range(4),
    xticklabels=LABELS,
    ylim=(0, 100),
    yticks=[0, 50, 100],
    ylabel="share (%)",
    xlim=(-0.6, 3.6),
)
style.letter(a, "a")
place, middle = 0.0, []
for name, said in zip(
    DATA["off the list"], ("one spectrum", "five equal spectra", "four temperatures")
):
    for i, v in enumerate(NOISES):
        r = DATA["off the list"][name][v]
        stacked(
            b,
            place + i,
            (r["says that an effect is missing"], r["neither"], r["names a wrong effect"]),
            (GREEN, PALE, RED),
            r["fits"],
        )
    middle.append((place + 1.5, said))
    place += 5.0
b.set(
    xticks=[x + i for x in (0.0, 5.0, 10.0) for i in range(4)],
    xticklabels=LABELS * 3,
    xlim=(-0.6, 13.6),
)
b.tick_params(axis="y", length=0)
b.tick_params(axis="x", labelsize=13)
for ax in (a, b):
    ax.tick_params(axis="x", length=0)
for x, said in middle:
    b.text(x, -10.5, said, ha="center", va="top", fontsize=15)
style.letter(b, "b")
a.text(1.5, -10.5, "one spectrum", ha="center", va="top", fontsize=15)
fig.text(
    0.51,
    -0.05,
    "noise (% of that of the recorded spectra)",
    ha="center",
    va="top",
    fontsize=16,
)
for x, y, c, said in (
    (0.137, 1.145, GREEN, "identified uniquely"),
    (0.137, 1.085, LIGHT, "member of a group"),
    (0.137, 1.025, PALE, "not named"),
    (0.436, 1.085, GREEN, "missing effect reported"),
    (0.436, 1.025, RED, "wrong effect named"),
    (0.690, 1.085, PALE, "neither"),
):
    fig.patches.append(
        plt.Rectangle(
            (x - 0.021, y - 0.015),
            0.015,
            0.033,
            transform=fig.transFigure,
            fc=c,
            ec="white",
            lw=0.0,
            hatch="///" if c == RED else None,
            clip_on=False,
        )
    )
    fig.text(x, y, said, fontsize=14, va="center")
style.save(fig, OUT / "causes_tests.png")
