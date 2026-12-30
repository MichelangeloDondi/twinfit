"""Twinfit fits one model jointly to curves that were measured at several settings of an experiment.
It compares the residuals with those of data simulated from the fit and reports where the model
deviates, with which shape and with which setting the deviation changes. The researcher proposes a
physical term, and Twinfit tests it on the data and on simulations.

    python -m twinfit                 all commands
    python -m twinfit guide tutorial  an example from the first fit to the final model
    python -m twinfit guide readme    the manual

From Python, `fit`, `Problem` and `Record` fit a model, and `twinfit.loop.run` runs the procedure.

Commands and their results:

    __main__.py    the command line
    description.py the description of the data, the settings and the noise
    loop.py        the fit of each model, its report, and the selection of the terms
    summary.py     the result of a run on one page, report.md
    details.py     the pages with the numbers of a run, model_K.md and best.md
    turns.py       one iteration: the report, the candidate terms and changes of the experiment
    compare.py     each candidate term fitted alone
    together.py    the smallest set of causes that describes the curves
    matters.py     the fit without each term of the model in turn
    best.py        the final model and the uncertainty of each parameter
    log.py         the visual log of a run
    turnlog.py     the visual log of a series of iterations
    steps.py       the slides of the steps of a model
    slides.py      the slides of a visual log
    panels.py      the plots of the slides
    figures.py     the figures of the pages with the numbers
    look.py        the style of the figures
    tutorial.py    the program that writes the tutorial
    examples/      simulated projects from different fields
    agent/         the instructions for an AI agent

The fit:

    problem.py     curves, settings and a model with shared parameters and parameters of each curve
    fit.py         weighted least squares for all curves jointly, with bounds
    linear.py      the linearized model at the fit
    uncertainty.py standard errors for any design and for a correlated noise
    apart.py       combinations of strongly correlated parameters that the data determine
    identify.py    which parameters a design determines, and with which uncertainty
    noise.py       the size of the noise as a function of the signal
    shapes.py      curves that are calculated from a characteristic function
    mechanisms.py  terms with one parameter each
    held.py        a term with a fixed theoretical value and its uncertainty

The statistics of the residuals:

    where.py       the location, the shape and the setting of a deviation
    twin.py        data simulated from the fit
    seeds.py       the random numbers of the simulations
    families.py    moments and windows of the residuals
    readings.py    sums of the residuals at two positions
    losses.py      robust functions of the residuals
    plane.py       windows in position and value together
    matched.py     statistics that depend on the noise, matched to simulated data
    standard.py    standard tests of residuals
    groups.py      kept for older programs, without effect
    unsuspected.py the effect of an unknown missing term on the parameters
    ledger.py      the bias of the parameters by a missing term, at first order

Proposals and selection:

    proposals.py   directions for the model and changes of the experiment
    propose.py     the ranking of candidate terms
    candidates.py  the form of a candidate term
    refine.py      the fits of the candidate terms
    criteria.py    information criteria
    traces.py      the number of repetitions for a required standard error
    dictionary.py  a list of generic terms, read only with the option `--dictionary`

Records of a run:

    reuse.py       stored steps of an earlier run
    report.py      the report of a stage
    notebook.py    the steps and predictions of an analysis
    pool.py        parallel processes
    version.py     the version and the digest of the package
"""

import os
import sys


def _no_fft_threads() -> None:
    """scipy's FFT keeps no thread of its own: the twins run side by side in forked workers, and a
    fork after an FFT hung for ever, waiting in the library's fork handler to join a thread that was
    never woken. Set before any FFT, which reads it once, and
    left as the researcher sets it."""
    os.environ.setdefault("DUCC0_NUM_THREADS", "1")


_no_fft_threads()

if sys.version_info < (3, 11):  # the description is read with tomllib, of Python 3.11
    raise ImportError(
        "twinfit needs Python 3.11 or later, and this is Python "
        f"{sys.version_info.major}.{sys.version_info.minor}"
    )
try:
    import numpy  # noqa: F401
    import scipy  # noqa: F401
except ImportError as missing:  # said in plain words, before any module of the package fails on it
    raise ImportError(
        f"twinfit needs numpy and scipy, and this Python lacks {missing.name}: pip "
        "install numpy scipy"
    ) from None

from .fit import Fit, fit  # noqa: F401,E402
from .ledger import Ledger  # noqa: F401,E402
from .linear import Linear  # noqa: F401,E402
from .plane import PlaneFit, columns, plane_fit  # noqa: F401,E402
from .problem import Problem, Record, even  # noqa: F401,E402

from .version import __version__  # noqa: E402,F401
