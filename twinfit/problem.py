"""The description of a problem: recorded curves across a design, and a working model with shared
and own parameters.

A record is one curve: its abscissa, its values, the standard deviation of each value, and the
covariates of the design under which it was recorded (a block, a level of a factor, an order of
acquisition). The working model gives the mean of a record from two sets of parameters: the shared
ones, which are the same for every record and are what the analysis is after, and the own ones,
which belong to one record (an area, a location, an offset) and are nuisances.

    def model(x, shared, own, design):          # arrays in, the mean of the record out
        ...
    problem = Problem(records, model, shared=("k", "g", "s"), own=("area", "centre", "offset",
    "slope"),
                      start_shared=[...], start_own=lambda record: [...], centre=lambda shared, own,
                      design: own[1])

`centre` is optional: where it is given, slices of the abscissa are taken in pairs about it and a
curve can be stretched about it. Bounds are optional too: `bounds_shared=(lower, upper)` and
`bounds_own=(lower, upper)`, or a function of a record that returns such a pair, keep a search
inside the values that have a meaning, for instance an area that is not negative and a centre inside
the abscissa. A record that holds almost no signal needs them: without them its own parameters
wander and the fit of every record fails with it. Nothing here fits or draws anything."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable

from contextlib import contextmanager

import numpy as np


def even(x, within: float = 0.05) -> np.ndarray:
    """Return an abscissa in exactly equal steps, from its first value to its last.

    Parameters
    ----------
    x : array of float
        An abscissa whose steps differ only by the rounding of the file that it comes from.
    within : float
        The largest distance of a value from its place in equal steps, as a share of a step.

    Returns
    -------
    array of float
        The values in equal steps. The terms that apply a kernel need them.

    Raises
    ------
    ValueError
        A value is further away. Such a curve has to be put on equal steps by the researcher, who
        knows how it was taken.
    """
    x = np.asarray(x, dtype=float)
    if x.ndim != 1 or x.size < 2:
        raise ValueError("an abscissa of at least two values")
    out = np.linspace(x[0], x[-1], x.size)
    step = (x[-1] - x[0]) / (x.size - 1)
    off = float(np.max(np.abs(x - out)) / step) if step > 0 else np.inf
    if not off <= within:
        raise ValueError(
            f"REFUSED: the abscissa lies up to {off:.2g} of a step from equal steps, "
            f"more than the {within:g} that the rounding of a file explains"
        )
    return out


@dataclass
class Record:
    """One recorded curve. `dataclasses.replace(record, sd=...)` makes another one that keeps all the
    rest.

    Parameters
    ----------
    x : sequence of float
        The abscissa. Its values rise from the first to the last.
    y : sequence of float
        The measured values, one for each position.
    sd : float or sequence of float
        The standard deviation of the noise, one number or one for each sample.
    design : dict
        The settings of the experiment under which the curve was measured, as {"temperature": 300.0}.
    name : str
        The name of the curve in the reports.
    correlation : float
        The correlation of the noise of two neighboring samples, from 0 for independent samples to
        below 1. It falls by this factor from each sample to the next, as in a first-order
        autoregressive process. The simulated data sets contain it. The fit weights the samples as
        independent, and its standard deviations contain it.
    """

    x: np.ndarray
    y: np.ndarray
    sd: np.ndarray
    design: dict = field(default_factory=dict)
    name: str = ""
    # the AR(1) coefficient of its noise along the abscissa, from 0, where it is white, to under 1.
    # The twin draws it. The fit weighs the samples as independent, and its bars hold the correlation
    correlation: float = 0.0

    def __post_init__(self):
        self.x = np.asarray(self.x, dtype=float)
        self.y = np.asarray(self.y, dtype=float)
        self.sd = np.broadcast_to(np.asarray(self.sd, dtype=float), self.x.shape).copy()
        if self.x.shape != self.y.shape or self.x.ndim != 1:
            raise ValueError(
                f"record {self.name!r}: the abscissa and the values must be two arrays of "
                "one length"
            )
        if not np.all(np.isfinite(self.x)) or not np.all(np.isfinite(self.y)):
            raise ValueError(f"record {self.name!r}: a value or an abscissa is not a number")
        if not (np.all(np.isfinite(self.sd)) and np.all(self.sd > 0)):
            raise ValueError(
                f"record {self.name!r}: every standard deviation must be positive, and a number"
            )
        phi = 0.0 if self.correlation is None else self.correlation
        # refused here: 1 or more, a negative correlation and one that is not a number
        if isinstance(phi, (bool, np.bool_, complex, np.complexfloating)) or not (
            np.isscalar(phi) and np.isreal(phi) and np.isfinite(phi) and 0.0 <= phi < 1.0
        ):
            raise ValueError(
                f"record {self.name!r}: the correlation of its noise is "
                f"{self.correlation!r}. The twin draws an AR(1) noise of a coefficient from "
                "0 to under 1 along the abscissa. A negative coefficient is not drawn, and "
                "1 or more gives no stationary noise"
            )
        if self.correlation is not None:
            self.correlation = float(phi)
        if self.x.size > 1 and not np.all(np.diff(self.x) > 0):
            raise ValueError(
                f"record {self.name!r}: the abscissa must rise strictly from its first value "
                "to its last. Reverse or sort the record before it is read: the widths, the "
                "periods and the bounds of a centre are counted from the ends and the steps "
                "of the abscissa"
            )


class Problem:
    """Curves, a model of all of them, and the names and starting values of its parameters.

    Parameters
    ----------
    records : sequence of Record
        The curves.
    model : callable
        `model(x, shared, own, design)` returns one value for each position of `x`. `shared` and
        `own` are arrays of the parameters in the order of their names, and `design` holds the
        settings of the curve.
    shared : sequence of str
        The names of the parameters that all the curves share.
    own : sequence of str
        The names of the parameters that each curve has of its own, such as its height.
    start_shared : sequence of float
        The starting values of the shared parameters.
    start_own : callable or sequence
        `start_own(record)` returns the starting values of the parameters of one curve. A sequence
        gives one row for each curve.
    centre, center : callable, optional
        `center(shared, own, design)` returns the position of the center of a curve, in either
        spelling of the argument. The report needs it to separate the core, the flanks and the wings.
    name : str
        The name of the model in the reports.
    bounds_shared : pair of sequences, optional
        The lower and the upper bounds of the shared parameters.
    bounds_own : callable or pair of sequences, optional
        The bounds of the parameters of each curve, or a function that returns them for a record.
    """

    def __init__(
        self,
        records,
        model: Callable,
        shared,
        own,
        start_shared,
        start_own,
        centre: Callable | None = None,
        name: str = "the working model",
        bounds_shared=None,
        bounds_own=None,
        center: Callable | None = None,
    ):
        """`center`: the other spelling of `centre`."""
        if center is not None and centre is not None:
            raise ValueError("centre and center are one argument: give one of them")
        centre = center if centre is None else centre
        self.records = list(records)
        if not self.records:
            raise ValueError("a problem needs at least one record")
        self.model = model
        self.shared, self.own = tuple(shared), tuple(own)
        self.start_shared = np.asarray(start_shared, dtype=float)
        if self.start_shared.shape != (len(self.shared),):
            raise ValueError("one start for each shared parameter")
        self._start_own = start_own
        self.centre = centre
        self.name = name
        self._kept = None  # the curves already computed, inside `remembering` alone
        self._bounds_shared, self._bounds_own = bounds_shared, bounds_own
        self.bounded = bounds_shared is not None or bounds_own is not None
        self.bounds_shared = self._box(bounds_shared, len(self.shared), "the shared parameters")
        if bounds_own is not None and not callable(bounds_own):
            # read once here, so that a pair that cannot be one is refused at the start
            self._box(bounds_own, len(self.own), "the own parameters")

    @staticmethod
    def _box(bounds, n: int, what: str) -> tuple:
        if bounds is None:
            return np.full(n, -np.inf), np.full(n, np.inf)
        lo, hi = (np.asarray(b, dtype=float) for b in bounds)
        if lo.shape != (n,) or hi.shape != (n,) or not np.all(lo < hi):
            raise ValueError(
                f"the bounds of {what}: one lower and one upper value for each, the lower "
                "under the upper"
            )
        return lo, hi

    def own_bounds(self, k: int) -> tuple:
        """(lower, upper) for the own parameters of record k. Without bounds: no limit either
        side."""
        b = self._bounds_own(self.records[k]) if callable(self._bounds_own) else self._bounds_own
        return self._box(b, len(self.own), f"the own parameters of record {k}")

    def own_start(self, k: int) -> np.ndarray:
        start = (
            self._start_own(self.records[k]) if callable(self._start_own) else self._start_own[k]
        )
        start = np.asarray(start, dtype=float)
        if start.shape != (len(self.own),):
            raise ValueError(f"record {k}: one start for each own parameter")
        return start

    @contextmanager
    def remembering(self):
        """Inside it a curve asked twice at the same values is computed once. A report reads some
        thirty statistics at one fit, each of which asked the model and its derivatives again, 293
        calls for about 20 curves: a model that takes 50 milliseconds made a report of an hour. Only
        for what reads one fit: a model may read a value that is held outside it, and that value may
        change between two fits."""
        before, self._kept = self._kept, {} if self._kept is None else self._kept
        try:
            yield
        finally:
            self._kept = before

    def predict(self, k: int, shared, own, x=None) -> np.ndarray:
        rec, shared, own = (
            self.records[k],
            np.asarray(shared, dtype=float),
            np.asarray(own, dtype=float),
        )
        if self._kept is None or x is not None:
            return np.asarray(
                self.model(rec.x if x is None else x, shared, own, rec.design), dtype=float
            )
        key = (k, shared.tobytes(), own.tobytes())
        if key not in self._kept:
            self._kept[key] = np.array(self.model(rec.x, shared, own, rec.design), dtype=float)
        return self._kept[key].copy()

    def whitened(self, k: int, shared, own) -> np.ndarray:
        rec = self.records[k]
        return (rec.y - self.predict(k, shared, own)) / rec.sd

    def centre_of(self, k: int, shared, own):
        return (
            None
            if self.centre is None
            else float(
                self.centre(
                    np.asarray(shared, dtype=float),
                    np.asarray(own, dtype=float),
                    self.records[k].design,
                )
            )
        )

    def blocks(self, key: str) -> dict:
        """The records grouped by one covariate of the design: value -> the places of its
        records."""
        out = {}
        for k, rec in enumerate(self.records):
            out.setdefault(rec.design.get(key), []).append(k)
        return out

    def with_model(
        self,
        model: Callable,
        shared,
        own,
        start_shared,
        start_own,
        centre: Callable | None = None,
        name: str = "the next model",
        bounds_shared=None,
        bounds_own=None,
    ) -> "Problem":
        """The same records under another working model: the next rung of a ladder. Its bounds are
        its own."""
        return Problem(
            self.records,
            model,
            shared,
            own,
            start_shared,
            start_own,
            self.centre if centre is None else centre,
            name,
            bounds_shared,
            bounds_own,
        )

    def with_records(self, records) -> "Problem":
        """The same working model on other records: synthetic ones, or a subset."""
        return Problem(
            records,
            self.model,
            self.shared,
            self.own,
            self.start_shared,
            self._start_own,
            self.centre,
            self.name,
            self._bounds_shared,
            self._bounds_own,
        )

    @property
    def samples(self) -> int:
        return int(sum(rec.x.size for rec in self.records))
