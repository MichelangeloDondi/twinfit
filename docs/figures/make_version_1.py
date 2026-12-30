"""The study of the location on the first version and on 1.0.0, from
validation/version-1.0/rates.json.

python docs/figures/make_version_1.py      writes version_1.png beside this file
"""

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

RATES = HERE.parents[1] / "validation" / "version-1.0" / "rates.json"
TERMS = {
    "collisions": "self-broadening",
    "gas_width": "foreign gas",
    "laser_noise": "laser noise",
    "transit": "transit time",
}


def drawn(rates: list):
    hidden = [
        next((r for r in rates if r["term"] == t and not r["half size"]), None) for t in TERMS
    ]
    right = [r for r in rates if r["against its own simulations"]]
    fig, axes = plt.subplots(
        1,
        4,
        figsize=(style.WIDE, 4.0),
        gridspec_kw={"width_ratios": [1, 1, 0.16, 0.62], "wspace": 0.12},
    )
    axes[2].axis("off")
    axes = [axes[0], axes[1], axes[3]]
    for ax, question in zip(axes[:2], ("place", "setting")):
        for i, r in enumerate(hidden):
            if r is None:
                continue
            for label, dy, face in (("0.1.3", -0.15, "white"), ("1.0.0", 0.15, style.BLUE)):
                s, e = (100 * v for v in r[label][question])
                ax.errorbar(
                    s,
                    i + dy,
                    xerr=[[min(1.96 * e, s)], [min(1.96 * e, 100 - s)]],
                    fmt="o",
                    ms=8,
                    color=style.BLUE if face != "white" else style.GRAY,
                    mfc=face,
                    mew=1.6,
                    lw=1.6,
                    zorder=3,
                )
        ax.set(
            xlim=(0, 104),
            ylim=(3.6, -0.6),
            yticks=range(4),
            xlabel=f"right {'location' if question == 'place' else question} first (%)",
        )
        style.names(ax)
        ax.grid(axis="x", color=style.PALE)
        ax.set_axisbelow(True)
    # one place of four, or one of two where two tie
    axes[0].axvspan(25, 50, color=style.PALE, lw=0, zorder=0)
    axes[0].text(37.5, 3.42, "random", color="#555555", fontsize=14.5, ha="center", va="center")
    axes[0].set_yticklabels(list(TERMS.values()))
    axes[1].set_yticklabels([])
    n = sum(r["realizations"] for r in right)
    for label, x, face in (("0.1.3", 0, "white"), ("1.0.0", 1, style.BLUE)):
        if n:
            s = sum(r[label]["something_beyond_the_twin"][0] * r["realizations"] for r in right) / n
            axes[2].errorbar(
                x,
                100 * s,
                yerr=196 * (s * (1 - s) / n) ** 0.5,
                fmt="o",
                ms=8,
                color=style.BLUE if face != "white" else style.GRAY,
                mfc=face,
                mew=1.6,
                lw=1.6,
            )
    axes[2].axhline(5, color=style.INK, lw=1.0, ls=(0, (5, 3)))
    axes[2].set(
        xlim=(-0.6, 1.6),
        ylim=(0, 16),
        yticks=(0, 5, 10, 15),
        xticks=(0, 1),
        xticklabels=("0.1.3", "1.0.0"),
        xlabel="version",
    )
    for x, face, said in ((0.33, "white", "version 0.1.3"), (0.52, style.BLUE, "version 1.0.0")):
        fig.text(
            x,
            1.075,
            "\u25cf" if face != "white" else "\u25cb",
            color=style.BLUE if face != "white" else style.GRAY,
            fontsize=17,
            va="center",
            fontfamily="DejaVu Sans",
        )
        fig.text(x + 0.022, 1.075, said, fontsize=14.5, va="center")
    axes[2].set_ylabel("false positives (%)")
    for ax, letter in zip(axes, "abc"):
        style.letter(ax, letter)
    return fig


if __name__ == "__main__":
    style.save(drawn(json.loads(RATES.read_text())), HERE / "version_1.png")
    print(HERE / "version_1.png")
