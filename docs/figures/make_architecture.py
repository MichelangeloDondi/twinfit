"""Draws the figure of the page on maintenance, twinfit/CONTINUING.md: the modules of the package in the
order in which a run uses them, and which of them the two procedures call.

python docs/figures/make_architecture.py          writes docs/figures/architecture.png
"""

import sys
from pathlib import Path

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT))
import style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402

STEPS = (
    ("Description", ("description", "problem", "noise")),
    ("Fit", ("fit", "linear", "identify", "apart")),
    ("Simulation", ("twin", "seeds", "pool")),
    ("Statistics", ("where", "families", "losses", "report")),
    ("Terms", ("mechanisms", "refine", "criteria", "candidates")),
    ("Causes", ("compare", "together", "matters")),
    ("Output", ("summary, best", "details", "log, turnlog", "slides, panels")),
)
# the two procedures and the steps that each of them calls
CALLS = (
    ("loop.py", style.BLUE, (0, 1, 2, 3, 4, 6)),
    ("turns.py", style.ORANGE, (0, 1, 2, 3, 5, 6)),
)


def main() -> None:
    fig = plt.figure(figsize=(style.WIDE, 4.5))
    ax = fig.add_axes((0.0, 0.0, 1.0, 1.0))
    ax.set(xlim=(0.0, 11.0), ylim=(0.0, 4.5))
    ax.axis("off")
    left, wide, step = 0.93, 1.3, 1.435
    for k, (name, modules) in enumerate(STEPS):
        x = left + k * step
        ax.add_patch(
            FancyBboxPatch(
                (x, 0.2),
                wide,
                2.35,
                boxstyle="round,pad=0,rounding_size=0.08",
                fc="#F4F6F8",
                ec=style.INK,
                lw=1.0,
            )
        )
        ax.text(x + wide / 2, 2.27, name, ha="center", va="center", fontsize=14.5)
        ax.plot([x + 0.12, x + wide - 0.12], [2.02, 2.02], color=style.GRAY, lw=0.8)
        for i, module in enumerate(modules):
            ax.text(x + wide / 2, 1.74 - 0.4 * i, module, ha="center", va="center", fontsize=13)
        if k:
            ax.annotate(
                "",
                (x - 0.01, 1.35),
                (x - (step - wide) + 0.01, 1.35),
                arrowprops={
                    "arrowstyle": "-|>",
                    "color": style.INK,
                    "lw": 1.0,
                    "mutation_scale": 9,
                },
            )
    for i, (name, color, steps) in enumerate(CALLS):
        y = 3.95 - 0.55 * i
        ax.text(0.82, y, name, ha="right", va="center", fontsize=14.5, color=color)
        at = [left + k * step + wide / 2 + (0.09 if i else -0.09) for k in steps]
        ax.plot([left, at[-1]], [y, y], color=color, lw=2.0)
        for x in at:
            ax.annotate(
                "",
                (x, 2.56),
                (x, y),
                arrowprops={
                    "arrowstyle": "-|>",
                    "color": color,
                    "lw": 1.6,
                    "shrinkA": 0,
                    "shrinkB": 0,
                },
            )
    style.save(fig, OUT / "architecture.png")


if __name__ == "__main__":
    main()
    print("written architecture.png")
