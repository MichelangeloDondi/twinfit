"""The slides of a visual log: one figure with its caption on each, in the look of a paper.

A slide has a title, the step that it belongs to, the figure, and under it the caption, `Figure 3.`
and what its panels show. An equation or a text takes the place of the figure only where nothing can
be drawn. `Book` numbers the figures and writes them as pictures, as one PDF and as a page."""

from __future__ import annotations

import math
import re
from pathlib import Path

from .look import look, sheet

SIZE = (13.33, 7.5)  # a slide of 16 by 9, in inches
TEXT, SMALL, TITLE = 17.5, 15.5, 25.0  # no letter under 15 points
LEFT, RIGHT = 0.045, 0.965
# the room of the figure, over the caption and under the title
BOTTOM, TOP = 0.285, 0.845
WORDS = 60  # of a slide at most, its title and its caption
BLUE, ORANGE, GREEN, AMBER, INK, GRAY, PALE = (
    "#0072B2",
    "#D55E00",
    "#009E73",
    "#E69F00",
    "#1a1a1a",
    "#6b6b6b",
    "#e8eaed",
)
# from the lowest value of a setting to the highest
SCALE = ("#0072B2", "#56B4E9", "#E69F00", "#D55E00")


def dressed() -> None:
    """The settings of matplotlib for a slide. The functions that draw put them back, `own_look`."""
    from matplotlib import rcParams

    rcParams.update(look(TEXT, SMALL) | {"axes.titlesize": TEXT, "pdf.fonttype": 42})


def colors(n: int) -> list:
    """`n` colors from the first of `SCALE` to its last."""
    from matplotlib.colors import LinearSegmentedColormap, to_hex

    if n <= 1:
        return [SCALE[0]]
    if n <= len(SCALE):
        return [SCALE[round(i * (len(SCALE) - 1) / (n - 1))] for i in range(n)]
    scale = LinearSegmentedColormap.from_list("setting", SCALE)
    return [to_hex(scale(i / (n - 1))) for i in range(n)]


def upper(text: str) -> str:
    """The text with a capital letter at its start."""
    return text[:1].upper() + text[1:]


def broken(fig, text: str, width: float, size: float, first: float = 0.0, weight="normal") -> list:
    """The lines of a text that is `width` of the slide wide, the first one shorter by `first`. The
    width of each word is measured, since the letters of a serif typeface differ much."""
    from matplotlib.text import Text

    draws, wide = fig.canvas.get_renderer(), {}

    def of(word: str) -> float:
        if word not in wide:
            t = Text(0, 0, word, fontsize=size, fontweight=weight)
            t.set_figure(fig)
            wide[word] = t.get_window_extent(draws).width / fig.bbox.width
        return wide[word]

    space, lines, line, used = of("n") * 0.62, [], [], first
    # a formula between dollar signs is one word
    for word in re.findall(r"\$[^$]+\$[^\s]*|\S+", str(text)):
        need = of(word) + (space if line else 0.0)
        if line and used + need > width:
            lines.append(" ".join(line))
            line, used, need = [], 0.0, of(word)
        line.append(word)
        used += need
    return [*lines, " ".join(line)] if line else lines


def write(
    fig, x: float, y: float, text: str, width: float, size: float = TEXT, lines: int = 99, **kw
) -> float:
    """A text from its upper left corner, and the height at which it ends. A text of more than
    `lines` lines is cut there, as the points say."""
    got = broken(fig, text, width, size, weight=kw.get("fontweight", "normal"))
    if len(got) > lines:
        got = [*got[: lines - 1], got[lines - 1].rsplit(" ", 1)[0].rstrip(",;:.") + " …"]
    fig.text(x, y, "\n".join(got), fontsize=size, va="top", linespacing=1.32, **kw)
    return y - len(got) * 1.32 * size / 72.0 / SIZE[1]


def portions(rows: list, most: int) -> list:
    """The rows in portions of nearly equal length, none longer than `most`."""
    n = -(-len(rows) // most)
    cuts = [round(i * len(rows) / n) for i in range(n + 1)] if n else [0]
    return [rows[a:b] for a, b in zip(cuts, cuts[1:])]


def panel(fig, x0: float, x1: float, y0: float = 0.0, y1: float = 1.0):
    """An axes in the room of the figure, its corners as shares of that room."""
    w, h = RIGHT - LEFT, TOP - BOTTOM
    return fig.add_axes((LEFT + x0 * w, BOTTOM + y0 * h, (x1 - x0) * w, (y1 - y0) * h))


def letter(ax, which: str) -> None:
    """The letter of a panel over its upper left corner, as the caption names it."""
    ax.annotate(
        f"({which})",
        (0.0, 1.0),
        xytext=(0, 7),
        xycoords="axes fraction",
        textcoords="offset points",
        ha="left",
        va="bottom",
        fontsize=TEXT,
    )


class Book:
    """The slides of one log, in their order."""

    def __init__(self, name: str = ""):
        dressed()
        self.name, self.slides = name, []

    def slide(self, title: str, step: str = ""):
        """A new slide with its title and, at the right, the step that it belongs to."""
        fig = sheet(*SIZE)
        head = fig.text(
            LEFT, 0.945, title, fontsize=TITLE, fontweight="bold", color=INK, va="center"
        )
        if step:
            fig.text(RIGHT, 0.947, step, fontsize=16, color=GRAY, va="center", ha="right")
        wide = head.get_window_extent(fig.canvas.get_renderer()).width / fig.bbox.width
        room = RIGHT - LEFT - (0.2 if step else 0.0)
        if wide > room:
            head.set_fontsize(max(TITLE * room / wide, 17.0))
        return fig

    def add(self, fig, title: str, caption: str) -> None:
        """The slide with its caption under the figure."""
        n = len(self.slides) + 1
        mark = fig.text(
            LEFT, 0.178, f"Figure {n}.", fontsize=TEXT, fontweight="bold", color=INK, va="top"
        )
        wide = mark.get_window_extent(fig.canvas.get_renderer()).width / fig.bbox.width + 0.008
        lines = broken(fig, caption, RIGHT - LEFT, TEXT, first=wide)
        if lines:
            fig.text(LEFT + wide, 0.178, lines[0], fontsize=TEXT, color=INK, va="top")
        if lines[1:]:
            fig.text(
                LEFT,
                0.178 - 1.32 * TEXT / 72.0 / SIZE[1],
                "\n".join(lines[1:]),
                fontsize=TEXT,
                color=INK,
                va="top",
                linespacing=1.32,
            )
        self.slides.append((fig, title, caption))

    def save(self, folder: Path, pdf: Path, page: Path | None = None, dpi: int = 110) -> list:
        """The pictures 01.png, 02.png and so on in `folder`, all slides in `pdf`, and a page with
        every picture and its caption. Pictures of an earlier log leave the folder."""
        from matplotlib.backends.backend_pdf import PdfPages

        folder.mkdir(parents=True, exist_ok=True)
        for old in folder.glob("*.png"):
            old.unlink()
        paths = []
        with PdfPages(pdf) as book:
            for n, (fig, _, _) in enumerate(self.slides, 1):
                paths.append(folder / f"{n:02d}.png")
                fig.savefig(paths[-1], dpi=dpi)
                book.savefig(fig)
        if page is not None:
            lines = [f"# Visual log of {self.name}" if self.name else "# Visual log", ""]
            for n, ((_, title, caption), path) in enumerate(zip(self.slides, paths), 1):
                at = path.relative_to(page.parent).as_posix()
                lines += [f"![{title}]({at})", "", f"**Figure {n}.** *{plain(caption)}*", ""]
            page.write_text("\n".join(lines), encoding="utf-8")
        return paths


def plain(caption: str) -> str:
    """A caption for a page of text, its formulas between dollar signs in plain letters."""
    raised = str.maketrans("0123456789-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻")
    out = re.sub(r"\$([^$]*)\$", r"\1", caption)
    out = re.sub(r"\\times 10\^\{(-?\d+)\}", lambda m: "× 10" + m[1].translate(raised), out)
    for a, b in (
        (r"\chi^2", "χ²"),
        (r"\sigma", "σ"),
        (r"\Delta", "Δ"),
        (r"\ln", "ln"),
        (r"\,", " "),
        ("*", ""),
    ):
        out = out.replace(a, b)
    return out


def rounded(value: float, digits: int = 2) -> str:
    """A number with so many significant digits, without an exponent where that is short."""
    if value is None or not math.isfinite(value):
        return ""
    if value == 0:
        return "0"
    size = int(math.floor(math.log10(abs(value))))
    if not -4 <= size < 6:
        return rf"${value / 10.0**size:.{digits - 1}f} \times 10^{{{size}}}$"
    d = digits - 1 - size
    return f"{round(value, d):,.0f}" if d <= 0 else f"{value:.{d}f}"
