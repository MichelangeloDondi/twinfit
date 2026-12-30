"""The visual log of a run of `loop`: eight slides for each model, from the curves to the selection of
the model, and the result at the end. A slide is one figure with its caption.

    python -m twinfit log DIR

It draws what the run stored in DIR/loop and fits nothing. It writes DIR/loop/log.pdf, the pictures
DIR/loop/log/01.png, 02.png and so on, and DIR/loop/log.md with all of them.

    1  curves        the measured curves, and for a later model what its new term changes
    2  model         the equation and how well the data determine each parameter
    3  simulations   whether fits of simulated data return the parameters
    4  fit           the curves with the joint fit and their residuals
    5  residuals     by position and curve, for each curve, and by height
    6  statistics    the part of the curves and the setting of the deviation
    7  directions    the largest deviations as directions for a term, and changes of the experiment
    8  decision      the new term on the data and on simulated data, and the comparison of the models

A step without data has no slide."""

from __future__ import annotations

from pathlib import Path

from .look import own_look
from .slides import Book
from .steps import SLIDES, STEPS, read_run, slide_result, slide_term


@own_look
def log(folder, dpi: int = 110) -> list:
    """Draws the log of a run and returns the paths of its pictures."""
    run = read_run(folder)
    if not run["phases"]:
        raise ValueError(f"{run['loop']} holds no step of a model: run the loop again")
    book = Book(str(run["problem"].get("name") or Path(folder).resolve().name))
    for k in sorted(run["phases"]):
        for i, draw in enumerate(SLIDES, 1):
            if i == 1 and k:
                draw = slide_term
            draw(book, run, k, f"model {k}, step {i} of {STEPS}")
    slide_result(book, run)
    return book.save(run["loop"] / "log", run["loop"] / "log.pdf", run["loop"] / "log.md", dpi)
