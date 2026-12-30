"""The look of every figure that the package draws, that of a text set by LaTeX: its typeface, a
closed frame with the ticks inside on all four sides, and a title that stays inside its slide."""

from __future__ import annotations

import shutil
import subprocess
from functools import lru_cache, wraps
from pathlib import Path


@lru_cache(maxsize=1)
def typeface() -> dict:
    """The typeface of the text and of the formulas: Latin Modern, that of LaTeX, where a TeX
    installation has it, else the STIX fonts that come with matplotlib."""
    import logging

    from matplotlib import font_manager

    # the dates inside the font files, of which every figure in PDF would print a warning
    logging.getLogger("fontTools").setLevel(logging.ERROR)
    asks, first = shutil.which("kpsewhich"), ""
    if asks:
        try:
            first = subprocess.run(
                [asks, "lmroman10-regular.otf"],
                capture_output=True,
                text=True,
                timeout=20,
                check=False,
            ).stdout.strip()
        except (OSError, subprocess.SubprocessError):
            first = ""
    files = [f"lmroman10-{s}.otf" for s in ("regular", "italic", "bold", "bolditalic")]
    found = [Path(first).with_name(f) for f in [*files, "lmmono10-regular.otf"]] if first else []
    if not found or not all(f.is_file() for f in found):
        return {"font.family": ["STIXGeneral", "DejaVu Serif"], "mathtext.fontset": "stix"}
    for f in found:
        font_manager.fontManager.addfont(f)
    return {
        "font.family": ["Latin Modern Roman", "STIXGeneral", "DejaVu Serif"],
        "font.monospace": ["Latin Modern Mono", "DejaVu Sans Mono"],
        "mathtext.fontset": "cm",
    }


def look(size: float, small: float) -> dict:
    """The settings of matplotlib for a figure whose names are `size` points high and whose numbers
    are `small`."""
    ticks = {}
    for axis in ("xtick", "ytick"):
        ticks |= {
            f"{axis}.direction": "in",
            f"{axis}.labelsize": small,
            f"{axis}.major.size": 6.0,
            f"{axis}.minor.size": 3.0,
            f"{axis}.major.width": 1.0,
            f"{axis}.minor.width": 0.8,
        }
    return {
        **typeface(),
        **ticks,
        "xtick.top": True,
        "ytick.right": True,
        "font.size": size,
        "axes.titlesize": size,
        "axes.labelsize": size,
        "axes.linewidth": 1.0,
        "axes.formatter.use_mathtext": True,
        "legend.fontsize": small,
        "legend.frameon": False,
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
    }


def own_look(function):
    """`function`, which draws in the look of the package. The settings of matplotlib are put back
    after it, so the figures that a user draws after a run keep their own look."""

    @wraps(function)
    def drawn(*args, **kwargs):
        try:
            from matplotlib import rc_context
        except ImportError:  # the function itself says what it leaves out
            return function(*args, **kwargs)
        with rc_context():
            return function(*args, **kwargs)

    return drawn


def sheet(width: float, height: float):
    """An empty figure, its size in inches. It is made without pyplot, so the open figures and the
    backend of the user stay as they are."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    fig = Figure(figsize=(width, height))
    FigureCanvasAgg(fig)
    return fig


def headline(fig, said: str, size: float, y: float = 0.95, room: float = 0.93):
    """The title of a slide on one line, in smaller letters where it would leave the slide."""
    title = fig.text(0.035, y, said, fontsize=size, fontweight="bold", va="top")
    wide = title.get_window_extent(fig.canvas.get_renderer()).width / fig.bbox.width
    if wide > room:
        title.set_fontsize(max(size * room / wide, 15.0))
    return title
