"""The style of the figures of this repository, for every program that draws a figure of a page: the
typeface of a text set by LaTeX, a closed frame with the ticks inside, panels named (a), (b), (c),
and the palette of Okabe and Ito. What a panel shows is said by the caption, and no title stands in
the figure.

    sys.path.insert(0, "docs/figures"); import style
"""

import os
import shutil
import subprocess
from pathlib import Path

os.environ.setdefault("MPLBACKEND", "Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

# the palette of Okabe and Ito, told apart by readers with a color vision deficiency
BLUE, ORANGE, GREEN, SKY, AMBER, PINK = (
    "#0072B2",
    "#D55E00",
    "#009E73",
    "#56B4E9",
    "#E69F00",
    "#CC79A7",
)
INK, GRAY, SOFT, PALE = "#000000", "#808080", "#C4C4C4", "#E9E9E9"
# the width of a figure, in inches: at 200 dots per inch it is drawn at twice the width of a page of
# GitHub
WIDE = 11.0


def typeface() -> list:
    """Latin Modern, the typeface of LaTeX, where a TeX installation has it. Without one, a serif
    typeface that comes with matplotlib."""
    first = (
        subprocess.run(
            ["kpsewhich", "lmroman10-regular.otf"], capture_output=True, text=True, check=False
        ).stdout.strip()
        if shutil.which("kpsewhich")
        else ""
    )
    if first:
        for name in ("regular", "italic", "bold", "bolditalic"):
            font_manager.fontManager.addfont(Path(first).with_name(f"lmroman10-{name}.otf"))
    return (["Latin Modern Roman"] if first else []) + ["STIXGeneral", "DejaVu Serif"]


LOOK = {
    "font.family": typeface(),
    "font.size": 16,
    "mathtext.fontset": "cm",
    "axes.formatter.use_mathtext": True,
    "axes.unicode_minus": True,
    "axes.linewidth": 1.0,
    "axes.edgecolor": INK,
    "axes.labelcolor": INK,
    "axes.labelsize": 16,
    "axes.titlesize": 16,
    "text.color": INK,
    "xtick.color": INK,
    "ytick.color": INK,
    "xtick.labelsize": 14.5,
    "ytick.labelsize": 14.5,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "xtick.major.size": 5.5,
    "ytick.major.size": 5.5,
    "xtick.minor.size": 3.0,
    "ytick.minor.size": 3.0,
    "xtick.major.width": 1.0,
    "ytick.major.width": 1.0,
    "xtick.minor.width": 0.8,
    "ytick.minor.width": 0.8,
    "legend.frameon": False,
    "legend.fontsize": 14.5,
    "legend.handlelength": 1.8,
    "lines.linewidth": 2.0,
    "figure.dpi": 100,
    "savefig.dpi": 200,
    "savefig.facecolor": "white",
}
plt.rcParams.update(LOOK)


def letter(ax, text: str, x: float = 0.0, y: float = 1.025) -> None:
    """The letter of a panel, (a), above the upper left corner of its frame."""
    ax.text(x, y, f"({text})", transform=ax.transAxes, fontsize=16, va="bottom", ha="left")


def names(ax, axis: str = "y") -> None:
    """An axis of names has no ticks."""
    ax.tick_params(axis=axis, length=0)


def save(fig, path, dpi: int = 200, vector: bool = True) -> None:
    """The figure as a PNG for the page and, with `vector`, as a PDF in the folder `vector` beside
    it. Neither carries the date nor the program, so that the same numbers give the same files on one
    machine."""
    path = Path(path)
    box = {"bbox_inches": "tight", "pad_inches": 0.12}
    fig.savefig(path, metadata={"Software": None}, dpi=dpi, **box)
    if vector:
        lines = path.parent / "vector" / f"{path.stem}.pdf"
        lines.parent.mkdir(exist_ok=True)
        none = dict.fromkeys(("Creator", "Producer", "CreationDate"))
        with plt.rc_context({"pdf.fonttype": 42}):
            fig.savefig(lines, metadata=none, **box)
    plt.close(fig)
