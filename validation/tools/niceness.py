"""Gives every process of the simulated studies a low scheduling priority, so that they do not slow
down other programs of the computer. The package `twinfit/` does not use it."""

from __future__ import annotations

import os

TEN = 10  # the niceness of every process of the studies
# the programs of a LaTeX build, which are not counted as other work
LATEX = (
    "latex",
    "pdflatex",
    "xelatex",
    "lualatex",
    "latexmk",
    "biber",
    "bibtex",
    "bibtex8",
    "makeindex",
    "xindy",
    "tectonic",
    "dvipdfmx",
    "dvips",
    "mpost",
    "makeglossaries",
    "texindy",
    "kpsewhich",
)


def to_ten(nice=os.nice, read=lambda: os.getpriority(os.PRIO_PROCESS, 0)) -> int:
    """Raises the niceness of this process to TEN if it is lower, and returns it. macOS refuses
    `nice(0)` to a process that already has a raised niceness, and `read` is used in this case."""
    try:
        now = nice(0)
    except PermissionError:
        now = read()
    if now < TEN:
        now = nice(TEN - now)
    return now


def latex(command: str) -> bool:
    """Whether a command belongs to a LaTeX build, by the name of its program or of its script."""
    words = command.strip().split()
    return any(os.path.basename(word) in LATEX for word in words[:2])
