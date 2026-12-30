"""The canonical fit: weighted least squares of every record at once, the shared parameters common
to all.

The method is the separable form of the Gauss and Newton iteration with the damping of Levenberg and
Marquardt. For each record the columns of its own parameters are taken out of its whitened residual
and of the columns of the shared parameters, the shared step is solved on what is left, and each
record then takes its own step. The derivatives of the model are central finite differences, so a
model is any function of its parameters.

    result = fit(problem)                       from the starts of the problem
    result = fit(problem, shared0, own0)        from other starts, for instance the values that a
                                                researcher brings

The covariance of the shared parameters is the inverse of the reduced normal matrix at the end, the
first order bound, except in the case that the paragraph on `_interchangeable` describes below. A
fit that did not end says so, and nothing downstream takes it as one that did.

Two things keep a record with almost no signal from stopping the fit of all the others. A problem
may give bounds: a step is then cut at them, and an own parameter that sits at a bound where the chi
square falls only beyond it is held, a number and no longer a parameter, until the slope of the chi
square turns back in. And the own columns of a record that the record does not tell apart, such as
the centre of a curve whose area is zero, are left out of its basis. With no bounds and no such
record the search is what it was.

Three things that a fit now says of itself, since a search that ends is not all that a reader needs.
`held`: how many own parameters sit at a bound. `undetermined`: how many own parameters their record
does not fix, with or without bounds: such a parameter stays where the search left it and means
nothing. `at_bound`: which shared parameters are held at a bound at the end, that is, sit at it
while the chi square falls only beyond it. Such a parameter has no bar, its row of the covariance is
not a number, and the bars of the other parameters are those of a fit with it held. Shared
parameters along a direction that the records do not fix, such as two that enter the model only by
their sum, have no bar either: the normal matrix, scaled by its diagonal, is singular along that
direction to the machine's precision, and the whitened derivatives, each scaled to unit length,
leave that direction under the larger of `RANK` of the largest singular value and `TRUST` times the
rounding of their noisiest column, measured by doubling the step. A parameter that the records fix
only weakly keeps its bar, however large, and the bars of the other parameters are those of the fit
with that direction left out. The degrees of freedom, except in that same case, count the parameters
that are free: not an own parameter that is held or that its record does not fix, not a shared one
that is held at a bound, and one parameter fewer, so one degree of freedom more, for each direction
that the records do not fix. The linear picture of such a fit (linear.py) still treats a held shared
parameter as free: its tables then say what a move of that parameter could take, which the bound
forbids.

The same question is asked of a shared parameter against the own parameters of the records, and
against every parameter that stands at a bound (`_interchangeable`). The bars are read
with the own parameters taken out and with the parameters at a bound held, and both readings can
hide a direction that the records do not fix: a shared width beside a width of each record, which
the own parameters replace, and a parameter at a bound that can still move inward while others
follow. Such a shared parameter has no bar, `Fit.interchangeable` names the own parameters that it
is not told apart from, `Fit.unchanged_between` gives the values between which chi square was
evaluated unchanged, and the degrees of freedom of the fit, `Fit.dof`, are the samples less the rank
of the columns of the parameters that are fitted. The linear picture (linear.py) still counts such a
parameter where no own parameter stands at a bound: its `dof`, which the tables of `identify` and
`propose` give, is then one under that of the fit. The search holds such a parameter for a step,
since the damped step of a column that is rounding is rounding (`_replaced`): the fit of three lines
of half width w + b_k ends on 200 of 200 seeds. From the first step at which no damped trial lowers
chi square while a whole step still promises a fall (`_worth`), the trials of that step and of every
step after it are made with the own parameters following the shared step in full (`_own_follow`),
and a trial is then taken only where chi square falls: of 240 problems in which the own parameters
nearly replace a shared one, 198 end. The other shared parameters keep a bar, that of the fit in
which every fitted parameter is free on the directions that the records fix. Where an own parameter
is held at a bound and no such direction exists, the bars stay those of the fit with it held: under
a true value at the bound the estimates are a mixture of two cases, which no single bar describes,
and the count of `twin.admission` on synthetic sets is the measure of what the bar covers.
`Fit.sd_released` gives each bar once more with every parameter at a bound free: a width that a
reference curve fixes to 0.0033, beside two curves 1000 times more precise whose extra widths are
zero in truth, has 3.3e-6 with one extra width held at zero and 0.0033 with it free, and the report
gives both where the second is more than ten times the first.

The fit weighs the samples as independent. A record may declare the AR(1) coefficient of its noise.
The estimate then stays, and its covariance is C V C, with C the covariance for independent samples
and V that of the sums that the fit solves for, `under_the_noise`. Without V the bar of a mean is too
small by up to the root of (1 + phi) / (1 - phi), 4.1 times for 100 samples at phi = 0.9.
`Fit.correlated` says that the bars hold a declared correlation."""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np

STEP = 1e-5  # the relative step of a central difference
RANK = 1e-10  # an own column under this share of the largest is not told apart by its record
# a direction of the columns is told apart from their rounding where its singular value stands above
# this many times the rounding of the noisiest column
TRUST = 10.0
# the widest step of a column, in steps: the fit reads the rounding of its columns at twice their
# step
WIDEST = 2.0
# a central difference that fits beside a bound only under this share of its step gives way to two
# points going inward
STARVED = 1e-2
# the two samples of a difference that differ by less than this many times the machine's epsilon of
# their size keep under six digits: the difference is rounding (`_rounded`)
ROUNDED = 1e6
CLIMB = 6  # how many times the step of such a difference grows by a factor of 100 (`_slope`)
# the rounding of a derivative, in machine epsilons of the size of the model over its step: two
# derivatives that differ by more are not the same within rounding
ULPS = 8.0
# with each direction cut at the rounding of its own columns, a parameter with more than this share
# of a direction that the records do not fix is named with it at once, and one with less is named
# only where a move along the direction takes it farther than half its bar (`_bars_along`). Beside a
# weak direction of two heights, the rounding gave them a share of 1.0e-6 to 2.8e-3 in the alias of
# two slopes, and named them with it
PART = 0.1
# a direction that the records do not fix takes a shared parameter with it, and its bar is read
# again (`_interchangeable`), where it holds more than this share of it: the rounding alone gives it
# 1e-7 to 1e-6
SHARE = 1e-3
# a parameter with at least this share of a direction that the records do not fix, in the columns
# scaled to unit length, is moved along it by one of its own bars (`_bars_along`): under it, the
# share is the rounding of the singular vectors
AIM = 1e-6
# a move of a parameter along such a direction that reaches this share of its bar is read as a move
# and not as rounding, and carried to one bar along the power of the amplitude that its two farthest
# moves give (`_bars_along`)
FOLLOW = 1e-6
# a shared column is read against the own columns and the parameters at a bound (`_interchangeable`)
# only where they leave less than this share of it
SCREEN = 1e-4


@dataclass
class Fit:
    shared: np.ndarray
    own: np.ndarray  # one row a record
    cov: np.ndarray  # of the shared parameters
    chi2: float
    dof: int
    converged: bool
    iterations: int
    held: int = 0  # own parameters that sit at a bound of the problem at the end
    # own parameters that their record does not fix: columns left out of a basis
    undetermined: int = 0
    at_bound: tuple = ()  # the places of the shared parameters that sit at a bound at the end
    # the search with bounds stopped, and this is the end of a second search that holds no shared
    # parameter at a bound and takes no step across one
    finished_without_bounds: bool = False
    # where the last steps lowered chi square no more: the step that first order still asked there,
    # in standard deviations, those of the misfit where the model leaves more than the noise. Up to
    # the root of `NEAR` the search has ended. Above it the curve of the model is too coarse for
    # these records
    still_asks: float = 0.0
    # the search stopped short of its test of an end, where a whole step promised a fall of chi
    # square under `ARITHMETIC` of it
    ended_by_the_arithmetic: bool = False
    # (a, b, sign): two shared parameters along a direction that the records do not fix, and the
    # sign of their correlation along it
    aliased: tuple = ()
    # where the search had ended, a move along a direction that the rank of the columns left out
    # lowered chi square by this much: the search went on from the lower point, and this stays only
    # where it did not end again (`_check_end`)
    left_out_fall: float = 0.0
    # the largest share of its length by which a whitened column of the derivatives at the end moved
    # when the step of its central difference was doubled: above 1/TRUST the columns are not
    # derivatives, and the fit says that it has not ended
    doubled_step: float = 0.0
    # directions that the rank of the columns left out at the end along which no move of `LADDER`
    # changed chi square beyond what the end test leaves: an alias to the precision of the model, or
    # one weaker than the moves reach
    left_out_flat: int = 0
    # (j, names): shared parameter j is not told apart from the own parameters named, which every
    # record fits for itself, so it has no bar (`_interchangeable`)
    interchangeable: tuple = ()
    # (j, low, high): chi square was evaluated at up to four values of shared parameter j each way,
    # the parameters it is not told apart from following it on a straight line to the first bound,
    # or to twice the size of j where there is none, and was unchanged from low to high. A range
    # that stops before a bound is where a value tried changed chi square or the model gave no
    # number: the search had not ended, or the line bends
    unchanged_between: tuple = ()
    # where a parameter sits at a bound: the standard deviation of each shared parameter with every
    # parameter at a bound free, never under `sd`, which holds them there. Empty where none sits at
    # a bound
    sd_released: tuple = ()
    # the places of shared parameters whose bar is withheld: what the other fitted columns leave of
    # their own column is not told apart from the rounding of the derivatives, or the two readings
    # of their bar disagree
    unresolved: tuple = ()
    # a record declares a correlated noise, and the bars are those that this fit has under it. With
    # `cov_white`, the covariance for independent samples
    correlated: bool = False
    cov_white: np.ndarray | None = None

    @property
    def sd(self) -> np.ndarray:
        """The standard deviations of the shared parameters at first order, for samples of the
        standard deviations and of the correlation that the records give. Not a number for a
        parameter that the fit gives no bar (`no_bar`)."""
        return np.sqrt(np.diag(self.cov))

    def no_bar(self, j: int, names=None) -> str | None:
        """Why shared parameter j has no bar, None where it has one: held at its bound, not told
        apart from the parameters named, shared or fitted by every record for itself, or moving no
        curve where the search ended."""
        if np.isfinite(self.sd[j]):
            return None
        if j in self.at_bound:
            return "held at its bound"
        if j in getattr(self, "unresolved", ()):
            return (
                "not fixed by the records beyond the rounding of the derivatives, with the "
                "other parameters free"
            )
        partners = [
            str(names[k]) if names is not None else str(k)
            for k in (b if a == j else a for a, b, _ in self.aliased if j in (a, b))
        ]
        partners += [
            f"the {name} of each record"
            for a, own in self.interchangeable
            if a == j
            for name in own
        ]
        if partners:
            flat = next(
                (
                    f", with chi square unchanged at the values tried from {low:.5g} to {high:.5g}"
                    for a, low, high in self.unchanged_between
                    if a == j
                ),
                "",
            )
            return "not told apart from " + ", ".join(partners) + flat
        return "it moves no curve where the search ended"


class _NoRoom(ValueError):
    """The bounds of a parameter hold no two values apart for the step of its derivative."""


def _size(vec: np.ndarray, j: int, lo: float = -np.inf, hi: float = np.inf) -> tuple:
    """(the size of parameter j of `vec`, of which a step is `STEP`, and whether the widest step has
    room inside the bounds `lo` and `hi`). With room, or at a point that its caller set outside the
    bounds, the size is that of every version: the parameter's own, or a thousandth of the largest.
    Without room it is read from the bounds, so that a fit with no bound near gives the digits it
    always gave (read from the bounds everywhere, the size moved the last digits of a rate in [0, 2]
    beside a scale of 1e4)."""
    x = vec[j]
    big = np.max(np.abs(vec)) or 1.0
    size = max(abs(x), 1e-3 * big, 1e-9)
    below, above = x - lo, hi - x
    if min(below, above) >= WIDEST * STEP * size or below < 0.0 or above < 0.0:
        return size, True
    width = hi - lo
    return min(max(abs(x), 1e-3 * min(big, width), min(1e-9, width)), 100.0 * width), False


def _rounded(difference, top: float, wider: float) -> bool:
    """Whether the difference of two samples of the model is rounding: under `ROUNDED` times the
    machine's epsilon of `top`, the largest value of the model, at one step whatever `wider` is, so
    the same step is chosen when the rounding of a column is measured by doubling it. A difference
    that is not a number is not rounding: it is left to the caller."""
    return (
        top > 0.0 and float(np.abs(difference).max()) / wider < ROUNDED * np.finfo(float).eps * top
    )


def _slope(
    sample,
    f0,
    vec: np.ndarray,
    j: int,
    wider: float = 1.0,
    lo: float = -np.inf,
    hi: float = np.inf,
    top: float | None = None,
):
    """The derivative of `sample` by parameter j of `vec`, read at points that all lie inside the
    bounds `lo` and `hi` of that parameter: `sample(t)` is what the model gives with the parameter
    at t, and `f0` what it gives at `vec`.

    The step is `wider * STEP` of the size of the parameter, `_size`: its own, or a thousandth of
    the largest parameter where it is smaller than that. With room on both sides for the widest step
    that the fit takes, `WIDEST` steps, the derivative is the central difference of every version,
    to the last digit. Where that step has no such room the size is read from the bounds: from the
    largest parameter only up to their width, and a thousandth of that width at most, since a width
    of 6e-8 bounded to 5e-7 beside a parameter of 2.4e5 was stepped by 2.4e-3. The central
    difference is then squeezed between the point and the bound, down to the share `STARVED` of its
    step. At the bound, or nearer to it than that, the derivative is read from two points going
    inward, one and two steps away, by the formula that is exact for a parabola. A
    central difference would step across the bound, where a model can give no number, as a line of
    negative width does.

    The step itself is checked. Where the samples that it read differ by rounding alone
    (`_rounded`), the step grows by factors of 100, `CLIMB` times at most and never past the bounds,
    while they still do. A larger step is kept only where its derivative agrees with that of the
    step before it within the rounding of that one, `ULPS` machine epsilons of the size of the model
    over the step: a model that is not smooth near the point, as the root of a parameter near zero
    beside a level of 1e4, keeps the smaller step, and so does one that gives no number or raises at
    the larger one. An extra width of 1.7e-13 in [0, 2], alone in its vector beside a width of 1,
    was stepped by 1e-14 and its column was wrong by one part in a hundred, so the fit kept a bar of
    0.35 for a width that the records do not fix, and an extra width at zero beside a width of 1e9
    was stepped by 1e-8 and its column was rounding. A step whose samples differ by more than
    rounding is the derivative of every version, by the same arithmetic.

    Two limits. Where the step before is rounding and nothing else, nothing contradicts the larger
    one: a kink within its reach, as at 1e-4 for a parameter at 1e-9 beside a level of 1e5, is then
    read as a slope of 2e-5 where the model is flat at the point. And `top` is the size of the model
    against which a difference is rounding, the largest value of `f0` unless the caller gives it: a
    caller whose array has no one size, as the plane with a mean above the logarithm of a variance,
    gives zero, and its step is not enlarged."""
    if wider > WIDEST:
        raise ValueError(f"a step of {wider} steps: the bounds are kept for {WIDEST} at most")
    x = vec[j]
    size, roomy = _size(vec, j, lo, hi)
    below, above = x - lo, hi - x

    def at(size: float, roomy: bool) -> tuple:
        """(the derivative read with the step of `size`, the difference of samples that it rests on,
        its step)"""
        if roomy:
            h = wider * STEP * size
            up = sample(x + h)
            difference = up - sample(x - h)
            return difference / (2.0 * h), difference, h
        room = WIDEST * STEP * size
        near, far = min(below, above), max(below, above)
        if near >= STARVED * room:
            h = wider * min(STEP * size, near / WIDEST)
            up, down = x + h, x - h
            if lo <= down < x < up <= hi:
                difference = sample(up) - sample(down)
                return difference / (up - down), difference, h
        h = (1.0 if above >= below else -1.0) * wider * min(STEP * size, far / (2.0 * WIDEST))
        x1, x2 = x + h, x + 2.0 * h
        if not (lo <= x1 <= hi and lo <= x2 <= hi and x1 != x and x2 != x1):
            raise _NoRoom
        a, b = x1 - x, x2 - x
        first = sample(x1) - f0
        second = sample(x2) - f0
        return ((b / a) * first - (a / b) * second) / (b - a), second, abs(h)

    slope, difference, h = at(size, roomy)
    if top is None:
        top = float(np.max(np.abs(f0))) if np.size(f0) else 0.0
    if not _rounded(difference, top, wider):
        return slope
    outside = below < 0.0 or above < 0.0
    with np.errstate(all="ignore"):
        for level in range(1, CLIMB + 1):
            larger = size * 100.0**level
            try:
                wide, moved, step = at(
                    larger, roomy and (outside or min(below, above) >= WIDEST * STEP * larger)
                )
            except Exception:  # noqa: BLE001
                # no room, or a model that refuses its arguments at the larger step, with whatever
                # error it raises: the smaller step stands
                break
            if not step > h or not np.all(np.isfinite(wide)):
                break
            if (
                np.all(np.isfinite(slope))
                and float(np.max(np.abs(wide - slope))) > ULPS * np.finfo(float).eps * top / h
            ):
                break  # the smaller step had digits, and the larger one contradicts them
            slope, difference, h = wide, moved, step
            if not _rounded(difference, top, wider):
                break
    return slope


def derivatives(problem, k: int, shared: np.ndarray, own: np.ndarray, wider: float = 1.0) -> tuple:
    """(whitened residual, whitened derivatives of the mean by the shared parameters, by the own
    parameters) of record k. `wider` multiplies the step of the central differences, which
    `_rounding` reads."""
    rec = problem.records[k]
    f0 = problem.predict(k, shared, own)
    # the size of the model, against which the difference of two samples is rounding or not
    # (`_rounded`): taken once a record
    top = float(np.max(np.abs(f0))) if np.size(f0) else 0.0
    boxes = (problem.bounds_shared, problem.own_bounds(k)) if problem.bounded else None

    def column(vec: np.ndarray, j: int, is_shared: bool) -> np.ndarray:
        def sample(t: float) -> np.ndarray:
            v = vec.copy()
            v[j] = t
            return problem.predict(k, v, own) if is_shared else problem.predict(k, shared, v)

        lo, hi = (
            (boxes[0 if is_shared else 1][0][j], boxes[0 if is_shared else 1][1][j])
            if boxes
            else (-np.inf, np.inf)
        )
        try:
            return _slope(sample, f0, vec, j, wider, lo, hi, top) / rec.sd
        except _NoRoom:
            name = (problem.shared if is_shared else problem.own)[j]
            raise ValueError(
                f"the bounds of {name}, {lo!r} and {hi!r}, leave no room at {vec[j]!r} for "
                "the step of its derivative: two values apart inside them"
            ) from None

    A = (
        np.column_stack([column(shared, j, True) for j in range(shared.size)])
        if shared.size
        else np.zeros((rec.x.size, 0))
    )
    B = (
        np.column_stack([column(own, j, False) for j in range(own.size)])
        if own.size
        else np.zeros((rec.x.size, 0))
    )
    return (rec.y - f0) / rec.sd, A, B


def cost(problem, shared: np.ndarray, own: np.ndarray) -> float:
    return float(
        sum(np.sum(problem.whitened(k, shared, own[k]) ** 2) for k in range(len(problem.records)))
    )


def basis(B: np.ndarray) -> np.ndarray:
    """An orthonormal basis of what the columns of B span. A column that is zero, or a combination
    of the others to rounding, adds nothing to it."""
    if not B.shape[1]:
        return np.zeros((B.shape[0], 0))
    Q, R = np.linalg.qr(B)
    norms = np.linalg.norm(B, axis=0)
    # each column against its own size: the units of the parameters do not enter
    if norms.min() > 0.0 and np.all(np.abs(np.diag(R)) > RANK * norms):
        return Q
    scaled = B[:, norms > 0.0] / norms[norms > 0.0]
    if not scaled.shape[1]:
        return np.zeros((B.shape[0], 0))
    U, s, _ = np.linalg.svd(scaled, full_matrices=False)
    return U[:, s > RANK * s.max()]


def reduced(problem, shared: np.ndarray, own: np.ndarray, release: bool = False) -> list:
    """For every record: its whitened residual, its shared columns, the columns of its own
    parameters that are free, an orthonormal basis of those, and which own parameters are held. An
    own parameter is held when it sits at a bound of the problem. With `release`, one whose chi
    square falls toward the inside is free again: the search uses that. The test is the slope of the
    chi square, as for the shared parameters (`_held`), and not the sign of the step that the whole
    solve asks: with columns that trade, that step can point out of a bound while the slope points
    in, and to hold the parameter then ends the search at a corner that is not the best point."""
    parts = []
    for k in range(len(problem.records)):
        r, A, B = derivatives(problem, k, shared, own[k])
        hold = np.zeros(B.shape[1], dtype=bool)
        if problem.bounded and B.shape[1]:
            lo, hi = problem.own_bounds(k)
            low, high = own[k] <= lo, own[k] >= hi
            if (low | high).any():
                if release:
                    # half of minus the slope of the chi square: positive where a larger value
                    # lowers it
                    slope = B.T @ r
                    hold = (low & (slope <= 0.0)) | (high & (slope >= 0.0))
                else:
                    hold = low | high
                B = B[:, ~hold]
        parts.append((r, A, B, basis(B), hold))
    return parts


def correlated_sums(A: np.ndarray, phi: float) -> np.ndarray:
    """The correlation matrix of an AR(1) noise, phi to the power of the distance of two samples,
    times the columns of A."""
    if not phi:
        return A
    from scipy.signal import lfilter

    after = lfilter([1.0], [1.0, -phi], A, axis=0)
    before = lfilter([1.0], [1.0, -phi], A[::-1], axis=0)[::-1]
    return after + before - A


def under_the_noise(problem, result):
    """The same fit with the covariance that it has under the correlation that the records declare.
    The fit weighs the samples as independent, so the values stay. Their covariance is C V C, with C
    the covariance for independent samples and V that of the sums that the fit solves for."""
    phis = [float(getattr(rec, "correlation", 0.0) or 0.0) for rec in problem.records]
    white = result.cov if result.cov_white is None else result.cov_white
    if not any(phis) or not len(result.shared):
        return replace(result, cov=white, cov_white=None, correlated=any(phis))
    varies = np.zeros(white.shape)
    parts = reduced(
        problem, np.asarray(result.shared, dtype=float), np.asarray(result.own, dtype=float)
    )
    for rec, phi, (_, A, _, Q, _) in zip(problem.records, phis, parts, strict=True):
        A = (A - Q @ (Q.T @ A))[np.argsort(rec.x, kind="stable")]
        varies += A.T @ correlated_sums(A, phi)
    ok = np.isfinite(np.diag(white))
    of, cov = np.ix_(ok, ok), np.full(white.shape, np.nan)
    cov[of] = white[of] @ varies[of] @ white[of]
    with np.errstate(all="ignore"):
        wider = np.sqrt(np.diag(cov) / np.diag(white))
    released = tuple(
        float(v * w) if np.isfinite(v) and np.isfinite(w) else float(v)
        for v, w in zip(result.sd_released, wider)
    )
    if result.cov_white is not None:  # they held the correlation that was declared before
        with np.errstate(all="ignore"):
            before = np.sqrt(np.diag(result.cov) / np.diag(white))
        released = tuple(
            float(v / w) if np.isfinite(v) and np.isfinite(w) else float(v)
            for v, w in zip(released, before)
        )
    return replace(result, cov=cov, cov_white=white, correlated=True, sd_released=released)


def _asked_of(B: np.ndarray, r: np.ndarray, rounding=None) -> float:
    """The largest step that a record asks of one of its free own parameters, in standard deviations
    of that parameter. `rounding`, a function, gives the rounding of each column where the normal
    matrix is singular (`_not_fixed`)."""
    M = B.T @ B
    if M.shape[0] > 1 and np.all(np.diag(M) > 0) and _aliased(M)[1]:
        # the normal matrix is singular to the machine's precision: the columns say which directions
        # the record fixes
        Minv = _not_fixed(B, rounding() if rounding is not None else None)[2]
        d = np.diag(Minv)
        ok = np.isfinite(d) & (d > 0.0)
        return (
            float(np.max(np.abs(Minv[np.ix_(ok, ok)] @ (B[:, ok].T @ r)) / np.sqrt(d[ok])))
            if ok.any()
            else 0.0
        )
    try:
        Minv = np.linalg.inv(M)
        d = np.diag(Minv)
        if not (np.all(np.isfinite(Minv)) and np.all(d > 0.0)):
            raise np.linalg.LinAlgError
    except np.linalg.LinAlgError:
        # the record does not tell its own parameters apart: ask of those that it fixes
        Minv = np.linalg.pinv(M, rcond=RANK, hermitian=True)
        d = np.diag(Minv)
    ok = d > 0.0
    return float(np.max(np.abs(Minv @ (B.T @ r))[ok] / np.sqrt(d[ok]))) if ok.any() else 0.0


# the fall of chi square that a whole step may still promise where the search lowers it no more, in
# what a degree of freedom leaves where the model leaves more than the noise: the values then stand
# within a tenth of a standard deviation of the minimum. A curve read from a table between its
# points has a derivative that jumps at each point, and two searches that met at one minimum both
# said that they had not ended
NEAR = 1e-2
STILL = 3  # the last steps over which chi square may have fallen by no more than that
# the share of chi square under which the fall that a whole step promises is set by the arithmetic
# and not by the records
ARITHMETIC = 1e-12
# the moves by which an end is checked along a direction that the rank of the columns left out, in
# units of the size of its parameters: 1/256 to 4096
LADDER = 16.0 ** np.arange(-2, 4)
# the farthest that the search follows such a direction from there, in the same units
REACH = 16.0**12


def _columns_of(S: np.ndarray) -> tuple:
    """(the columns of S that move a curve, the singular values and right singular vectors of those
    columns each scaled to unit length, the scale of each column). A matrix with fewer rows than
    columns is completed by rows of zeros, so that every direction has its singular value."""
    norms = np.linalg.norm(S, axis=0)
    ok = norms > 0.0
    C = S[:, ok] / norms[ok]
    if C.shape[0] < C.shape[1]:
        C = np.vstack([C, np.zeros((C.shape[1] - C.shape[0], C.shape[1]))])
    U, sv, Vt = np.linalg.svd(C, full_matrices=False)
    return ok, U, sv, Vt, norms


def _rounding(
    problem,
    k: int,
    shared: np.ndarray,
    own: np.ndarray,
    A: np.ndarray,
    B: np.ndarray,
    hold: np.ndarray,
) -> tuple:
    """(the rounding of each whitened column of record k, of its shared and of its free own
    parameters): how far its central difference moves when the step is doubled. Where the model is
    smooth that is set by the rounding of the model, about its size times the machine's epsilon over
    the step, and it is not the same for every column: a parameter much smaller than the others
    takes a step of 1e-3 of theirs, and its column is rounded to 1e-8 of its size where theirs are
    rounded to 1e-11."""
    _, A2, B2 = derivatives(problem, k, shared, own, wider=2.0)
    return np.linalg.norm(A - A2, axis=0), np.linalg.norm(B - B2[:, ~hold], axis=0)


def _shared_columns(problem, parts: list, shared: np.ndarray, own: np.ndarray) -> tuple:
    """(the whitened columns of the shared parameters, each record's own taken out, stacked over the
    records, and the rounding of each)."""
    wobble = np.zeros(shared.size)
    for k, (r, A, B, Q, hold) in enumerate(parts):
        wobble += _rounding(problem, k, shared, own[k], A, B, hold)[0] ** 2
    return np.vstack([A - Q @ (Q.T @ A) for r, A, B, Q, hold in parts]), np.sqrt(wobble)


def _cut(sv: np.ndarray, norms: np.ndarray, ok: np.ndarray, rounding, Vt=None):
    """The singular value of the columns, each scaled to unit length, under which a direction is not
    told apart from their rounding: `RANK` of the largest, or `TRUST` times the rounding of the
    noisiest column where that is given. Given the directions `Vt`, one value for each: `TRUST`
    times the rounding of the columns that take part in it, in their shares (for the bars at the end
    of the fit)."""
    cut = RANK * sv.max()
    if rounding is not None and ok.any():
        share = np.asarray(rounding)[ok] / norms[ok]
        if Vt is not None:
            return np.maximum(cut, TRUST * (np.abs(Vt) @ share))
        cut = max(cut, TRUST * float(np.max(share)))
    return cut


def _fall_on(S: np.ndarray, r: np.ndarray, rounding) -> float:
    """The square of r projected on the directions of the columns S that they tell apart from their
    rounding. A fall that is not a number is infinite."""
    if not (np.all(np.isfinite(S)) and np.all(np.isfinite(r))):
        return float("inf")
    ok, U, sv, _, norms = _columns_of(S)
    if not ok.any() or not sv.max() > 0.0:
        return 0.0
    keep = sv > _cut(sv, norms, ok, rounding)
    return float(np.sum((U[: r.size, keep].T @ r) ** 2))


def _worth(problem, shared: np.ndarray, own: np.ndarray, chi2: float) -> bool:
    """Whether a whole step still promises a fall of chi square above its arithmetic, at a point
    where no damped trial lowered it: the search then tries the same steps with the own parameters
    following in full. Where it does not, the fit ends as it always did, by its second test."""
    try:
        return bool(
            np.isfinite(chi2)
            and fall_promised(problem, shared, own) >= ARITHMETIC * max(chi2, 1e-300)
        )
    except (ValueError, ArithmeticError):
        return False


def fall_promised(problem, shared: np.ndarray, own: np.ndarray) -> float:
    """The fall of chi square that a whole step of every parameter promises at first order, from a
    point of the search: the square of the whitened residual projected on what the columns of the
    parameters span, those of each record's own parameters and then those of the shared parameters
    with the own taken out, on the directions that the columns tell apart from their rounding
    (`_cut`). Where it is a share of chi square that the arithmetic sets, no step can lower chi
    square by the records any more. It is read in the space of the records and not from the normal
    matrix, whose precision is the square of theirs: solved there with a cut at 1e-10 of its
    eigenvalues, the test left out a direction that the columns fix to one part in 1e7, and the fit
    of y = (a + b) x + 1e-7 b x^2 said that it had ended at a chi square of 34 124 against 56.55 at
    the least squares minimum. A fall that is not a number is infinite: it certifies nothing."""
    parts = reduced(problem, shared, own, release=True)
    fall, rest = 0.0, []
    for k, (r, A, B, Q, hold) in enumerate(parts):
        if B.shape[1]:
            fall += _fall_on(B, r, _rounding(problem, k, shared, own[k], A, B, hold)[1])
        rest.append(r - Q @ (Q.T @ r))
    if shared.size:
        S, wobble = _shared_columns(problem, parts, shared, own)
        fall += _fall_on(S, np.concatenate(rest), wobble)
    return fall if np.isfinite(fall) else float("inf")


def _aliased(H: np.ndarray) -> tuple:
    """(which parameters lie along a direction that the normal matrix `H` does not fix, how many
    such directions, and the inverse of `H` on the directions that it fixes, or None when it fixes
    them all). The matrix is scaled by its diagonal first, so the units of the parameters do not
    enter, and a direction is not fixed where its eigenvalue is under the tolerance of
    numpy.linalg.matrix_rank: the size of the matrix times the machine's epsilon, of the largest. An
    exact alias sits there, at about 1e-16 of the largest, and a parameter that the records fix
    weakly sits above it, a near alias of one part in a million or monomials to the ninth degree at
    1e-13. The inverse on the fixed directions gives the other parameters the bars of the fit in
    which the aliased direction is left out. A parameter that moves no curve is left to the caller.
    The pairs are those that share such a direction, each with the sign of their correlation along
    it."""
    out = np.zeros(H.shape[0], dtype=bool)
    ok = np.diag(H) > 0
    if ok.sum() < 2:
        return out, 0, None, ()
    s = 1.0 / np.sqrt(np.diag(H)[ok])
    w, V = np.linalg.eigh(H[np.ix_(ok, ok)] * np.outer(s, s))
    null = w <= ok.sum() * np.finfo(float).eps * w.max()
    if not null.any():
        return out, 0, None, ()
    out[np.where(ok)[0]] = np.max(np.abs(V[:, null]), axis=1) > 1e-6
    inverse = np.full(H.shape, np.nan)
    inverse[np.ix_(ok, ok)] = (V[:, ~null] / w[~null]) @ V[:, ~null].T * np.outer(s, s)
    # the projector on what the records do not fix: a pair with a share of it in common moves
    # together there
    place, P = np.where(ok)[0], V[:, null] @ V[:, null].T
    pairs = tuple(
        (int(place[a]), int(place[b]), float(np.sign(P[a, b])))
        for a in range(len(place))
        for b in range(a + 1, len(place))
        if out[place[a]] and out[place[b]] and abs(P[a, b]) > 1e-6 * np.sqrt(P[a, a] * P[b, b])
    )
    return out, int(null.sum()), inverse, pairs


def _not_fixed(S: np.ndarray, rounding=None, each: bool = False) -> tuple:
    """As `_aliased`, read from the whitened columns S of the parameters and not from their normal
    matrix: a direction is not fixed where the columns, each scaled to unit length, leave it under
    `_cut`, `TRUST` times the rounding of the noisiest column where `rounding` gives it, and `RANK`
    of the largest singular value. An exact alias sits under the cut, and a near alias sits above it
    where the records fix it beyond the rounding of the central differences: y = (a + b) x + eps b
    x^2 down to eps = 1e-8, where the normal matrix, singular to the machine's precision at 2e-8 of
    the columns, had called it an alias. The inverse is given on the directions that are fixed, and
    on all of them when every one is. With `each`, each direction is cut at the rounding of its own
    columns (`_cut`): the bars at the end of the fit read them so. Cut at the noisiest column of
    all, a weak direction of two heights that it took no part in was left out, and the two were said
    not told apart while the records fixed each to 7 per cent."""
    m = S.shape[1]
    out = np.zeros(m, dtype=bool)
    ok, _, sv, Vt, norms = _columns_of(S)
    inverse = np.full((m, m), np.nan)
    if not ok.any() or not sv.max() > 0.0:
        return out, 0, inverse, ()
    null = sv <= _cut(sv, norms, ok, rounding, Vt if each else None)
    scale = 1.0 / norms[ok]
    inverse[np.ix_(ok, ok)] = (Vt[~null].T / sv[~null] ** 2) @ Vt[~null] * np.outer(scale, scale)
    if not null.any():
        return out, 0, inverse, ()
    V = Vt[null].T
    # with `each`, a smaller share is read by moving along the direction (`_bars_along`)
    out[np.where(ok)[0]] = np.max(np.abs(V), axis=1) > (PART if each else 1e-6)
    place, P = np.where(ok)[0], V @ V.T
    pairs = tuple(
        (int(place[a]), int(place[b]), float(np.sign(P[a, b])))
        for a in range(len(place))
        for b in range(a + 1, len(place))
        if out[place[a]] and out[place[b]] and abs(P[a, b]) > 1e-6 * np.sqrt(P[a, a] * P[b, b])
    )
    return out, int(null.sum()), inverse, pairs


def _pseudo(S: np.ndarray, rounding=None, share: float = 0.0, each: bool = False) -> tuple:
    """(the directions of the parameters that the whitened columns S leave out, under the cut of
    `_not_fixed` or under `share` of their largest singular value, each in the units of the
    parameters, and the least squares solve of the columns on the directions that they keep, as a
    function of a whitened residual). With `each`, each direction is cut at the rounding of its own
    columns, as the bars at the end of the fit cut them (`_not_fixed`)."""
    m, rows = S.shape[1], S.shape[0]
    ok, U, sv, Vt, norms = _columns_of(S)
    if not ok.any() or not sv.max() > 0.0:
        return [], (lambda rhs: np.zeros(m))
    null = sv <= np.maximum(_cut(sv, norms, ok, rounding, Vt if each else None), share * sv.max())
    left = []
    for v in Vt[null]:
        d = np.zeros(m)
        d[ok] = v / norms[ok]
        left.append(d)
    keep = ~null

    def solve(rhs: np.ndarray) -> np.ndarray:
        x = np.zeros(m)
        x[ok] = (Vt[keep].T @ ((U[:rows, keep].T @ rhs) / sv[keep])) / norms[ok]
        return x

    return left, solve


def _bars_along(
    problem,
    parts: list,
    shared: np.ndarray,
    own: np.ndarray,
    chi2: float,
    cov: np.ndarray,
    fixed: np.ndarray,
    S: np.ndarray,
    rounding: np.ndarray,
) -> dict:
    """The shared parameters whose bar a move along a direction that the whitened columns leave out
    exceeds, chi square staying at its minimum. The bars of the others are read on the directions
    that the columns fix, so a parameter with a share in a direction left out has a bar of the fit
    in which that direction is held, and no bar of its own: in y = (a + b) x + eps b + c the curves
    are unchanged by (a + t, b - t, c + eps t) and only a + b and c + eps b are fixed, while below
    eps = 1e-6 the share of c in that direction sat under the 1e-6 by which `_not_fixed` names the
    parameters that take part in it, and c kept the bar of c + eps b. A move of t = 0.5 changed c by
    403 of them at eps = 1e-7 and a noise of 1e-9.

    Each direction left out, `_not_fixed` with each direction cut at the rounding of its own
    columns, is scaled as `_check_end` scales it, by the size of each parameter, and moved by every
    amplitude of `LADDER` both ways that stays inside the bounds, and to the first bound that it
    meets, where a bounded range of equally good values can still be wider than the bar. Since
    0.2.12 it is also moved by amplitudes read in the bars and not in the values, which a change of
    origin moves: by one bar of each parameter that it moves at first order, with a share of it
    above `AIM` in the columns scaled to unit length, and, for a parameter that it moves only
    through the curvature of the model, by the amplitude that carries the two farthest moves of that
    parameter, read as a power of the amplitude, to one bar. In y = (a + b) x + c + 0.01 b with a
    and b near zero the largest move of `LADDER` took b by 4096 times 1e-6 and c by 1e-8 of its bar,
    and c kept the bar of c + 0.01 b, while with a and b near one it had none. In y = (a + b) x + c
    + k b^2 at b = 0 the direction does not move c at first order, and the curves are unchanged by
    (a + b - s, s, c + k (b^2 - s^2)). These moves reach as far as `REACH` times the size of the
    parameters, so a model that allocates by the value of a parameter can feel them: a move that the
    model refuses, or where it gives no number, says nothing of the bars. The directions that the
    columns fix and the own parameters of each record are then solved again twice at first order
    from the columns of the end, and chi square evaluated. Where it stands within 1/4 of its
    minimum, a parameter that the move took farther than half its bar has no bar: on a curve of chi
    square that is a parabola, a move that raises it by 1/4 takes no parameter farther than that.
    The partners of such a parameter are the others that the same move took farther than half their
    bar, or moved at all where they have none, each with the sign of its move beside that of the
    parameter. A move out of the bounds, or where the model gives no number or refuses, is left out.
    Returns {j: ((partner, sign), ...)}."""
    p, n_rec = shared.size, len(problem.records)
    free = ~fixed
    bars = np.sqrt(np.diag(cov)) if p else np.zeros(0)
    barred = np.isfinite(bars) & free
    if not barred.any():
        return {}
    left, solve_shared = _pseudo(S[:, free], rounding[free], each=True)
    if not left:
        return {}
    solve_own = [_pseudo(B)[1] if B.shape[1] else None for r, A, B, Q, hold in parts]
    lo, hi = problem.bounds_shared
    bounded = problem.bounded
    box = [problem.own_bounds(k) for k in range(n_rec)] if bounded else None
    size = np.maximum(np.maximum(np.abs(shared), 1e-3 * (np.max(np.abs(shared)) or 1.0)), 1e-9)

    def settled(s_t: np.ndarray) -> tuple:
        o_t = own.copy()
        for _ in range(2):
            res = [problem.whitened(k, s_t, o_t[k]) for k in range(n_rec)]
            ds = np.zeros(p)
            ds[free] = solve_shared(
                np.concatenate([q - Q @ (Q.T @ q) for q, (r, A, B, Q, hold) in zip(res, parts)])
            )
            o_t = o_t.copy()
            for k, (r, A, B, Q, hold) in enumerate(parts):
                if B.shape[1]:
                    o_t[k, ~hold] += solve_own[k](res[k] - A @ ds)
            s_t = s_t + ds
            if bounded:
                s_t = np.clip(s_t, lo, hi)
                o_t = np.array([np.clip(o_t[k], *box[k]) for k in range(n_rec)])
        return s_t, o_t

    found = {}
    norms = np.linalg.norm(S[:, free], axis=0)

    def tried(t: float, step: np.ndarray):
        """The moves of the parameters after a move of `t` along `step` with the rest solved again,
        where chi square stays within 1/4 of its minimum, each parameter taken farther than half its
        bar noted in `found`. None where chi square rose more, or the model gave no number or
        refused."""
        s_t = np.clip(shared + t * step, lo, hi)
        with np.errstate(all="ignore"):
            try:
                s_c, o_c = settled(s_t)
                value = cost(problem, s_c, o_c)
            except Exception:  # noqa: BLE001
                # a model that refuses so far from the end says nothing of its bars
                return None
        if not (np.isfinite(value) and value - chi2 <= 0.25):
            return None
        moved = s_c - shared
        # with a bar, farther than half of it, and without one, moved at all
        far = np.where(
            np.isfinite(bars), np.abs(moved) > 0.5 * bars, np.abs(moved) > 1e-6 * t * size
        )
        for j in np.where(barred & far)[0]:
            found.setdefault(
                int(j),
                tuple(
                    (int(i), float(np.sign(moved[i] * moved[j]) or 1.0))
                    for i in np.where(far & free)[0]
                    if i != j
                ),
            )
        return moved

    for part in left:
        d = np.zeros(p)
        d[free] = part
        unit = np.zeros(p)
        unit[free] = np.abs(part) * norms
        # the share of each parameter in the direction, in the columns scaled to unit length
        unit = unit / (np.linalg.norm(unit) or 1.0)
        d = d / np.max(np.abs(d) / size)
        takes_part = np.abs(d) / size > 1e-6
        for sign in (1.0, -1.0):
            step = sign * d
            with np.errstate(all="ignore"):
                room = np.where(
                    step > 0, (hi - shared) / step, np.where(step < 0, (lo - shared) / step, np.inf)
                )
                # one bar of each parameter that the direction moves at first order, whatever the
                # origin of the values
                aim = np.where(
                    barred & (unit > AIM) & (bars > 0.0) & (step != 0.0),
                    bars / np.abs(step),
                    np.inf,
                )
            room = float(np.min(room[takes_part], initial=np.inf))
            reach = min(room, REACH)
            seen = []
            # and to the first bound that the move meets
            for t in sorted(
                {
                    *LADDER[LADDER < room].tolist(),
                    *([room] if 0.0 < room < np.inf else []),
                    *aim[aim < reach].tolist(),
                }
            ):
                moved = tried(t, step)
                if moved is not None:
                    seen.append((t, moved))
            # a parameter that the direction moves through the curvature of the model alone: its two
            # farthest moves carried to one bar
            for j in np.where(barred & (bars > 0.0))[0]:
                read = [(t, abs(m[j])) for t, m in seen if abs(m[j]) > FOLLOW * bars[j]]
                for _ in range(2):
                    if int(j) in found or len(read) < 2:
                        break
                    (t1, m1), (t2, m2) = read[-2], read[-1]
                    if not (t2 > t1 and m2 > m1):
                        break
                    power = float(np.clip(np.log(m2 / m1) / np.log(t2 / t1), 0.5, 4.0))
                    t = min(t2 * (bars[j] / m2) ** (1.0 / power), reach)
                    if not t > t2:
                        break
                    moved = tried(t, step)
                    if moved is None:
                        break
                    read.append((t, abs(moved[j])))
    return found


def _check_end(
    problem, parts: list, shared: np.ndarray, own: np.ndarray, chi2: float, tol: float
) -> tuple:
    """The check of every end along the directions of the parameters that the rank of their whitened
    columns leaves out, those under the cut of `_not_fixed` or under the square root of `RANK` of
    the largest singular value. Neither test of an end sees such a direction, and the rank does not
    say that the curves stay the same along it: the central differences round a column to about
    1e-11 of its size, and a direction that moves the curves by less than that is left out however
    much chi square falls along it. A move of the size of the parameters sees it: at y = (a + b) x +
    1e-12 b x^2, where an earlier search said that it had ended at a chi square of 502 003 against
    0, a move of a and b by -1 and +1 lowers chi square by 2e-6 and one of 256 by 5e-4. Each
    direction is moved by every amplitude of `LADDER` in turn, both ways, with the directions that
    the records fix solved again at first order after each move, and chi square evaluated, of the
    point moved and of the point solved again. The first amplitude that changes chi square by more
    than what the end test leaves, `tol` squared for each parameter or `ARITHMETIC` of chi square,
    decides: a fall either way and the search goes on from the lowest point of the line followed
    that way by steps of 16 to `REACH`, with the parabola of its last three points, and a rise both
    ways is a minimum along the direction. A move out of the bounds, or where the model gives no
    number or refuses, is left out. At first the check was read only where the normal matrix is
    singular to the machine's precision (`_aliased`), or after the second test of an end, and on a
    set of test problems a fit of a curved valley said that it had ended at a chi square 1 200 above
    its minimum, with a direction under the cut and a normal matrix that is not singular. Returns
    (the lower point as (shared, own, chi2), or None, the fall of chi square to it, how many
    directions no move changed, and the largest share of its length by which a whitened column moves
    when the step of its central difference is doubled, the shared columns stacked over the records
    and the own columns of each record: where the model bends within the step, as at parameters of
    1e4 to 1e10 whose sum cancels to the scale of the curve, the columns are not derivatives and no
    test of an end read from them says that the search has ended. On that set nine fits of tanh(a +
    k c + ...) said that they had ended 1 900 to 28 000 above the minimum. The share is 0.2 to 0.97
    at the ends of the 17 fits of that set that now say that they have not ended, at most 0.0085 at
    the ends of its fits that reach the minimum, and at most 6e-9 at those of the earlier test fits
    that reach it)."""
    n_rec, p = len(problem.records), shared.size
    bounded = problem.bounded
    lo_s, hi_s = problem.bounds_shared
    box = [problem.own_bounds(k) for k in range(n_rec)] if bounded else None
    rows = [A - Q @ (Q.T @ A) for r, A, B, Q, hold in parts]
    g = np.zeros(p)
    for At, (r, A, B, Q, hold) in zip(rows, parts):
        g += At.T @ (r - Q @ (Q.T @ r))
    fixed = _held(shared, g, lo_s, hi_s) if bounded and p else np.zeros(p, dtype=bool)
    free = ~fixed
    wobble, wide = {}, {}

    def rounding(k: int) -> tuple:
        """As `_rounding`, keeping the columns of the doubled step."""
        if k not in wobble:
            _, A, B, _, hold = parts[k]
            _, A2, B2 = derivatives(problem, k, shared, own[k], wider=2.0)
            wide[k] = (A2, B2[:, ~hold])
            wobble[k] = (np.linalg.norm(A - A2, axis=0), np.linalg.norm(B - B2[:, ~hold], axis=0))
        return wobble[k]

    def doubled() -> float:
        worst = 0.0
        for k in range(n_rec):
            rounding(k)
        pairs = (
            [
                (
                    np.vstack([A for r, A, B, Q, hold in parts]),
                    np.vstack([wide[k][0] for k in range(n_rec)]),
                )
            ]
            if p
            else []
        )
        pairs += [(B, wide[k][1]) for k, (r, A, B, Q, hold) in enumerate(parts) if B.shape[1]]
        for X, X2 in pairs:
            n = np.linalg.norm(X, axis=0)
            if (n > 0).any():
                worst = max(worst, float(np.max(np.linalg.norm(X2 - X, axis=0)[n > 0] / n[n > 0])))
        return worst

    lines, S, solve_shared, solve_own = [], None, None, [None] * n_rec
    if p and free.any():
        S = np.vstack(rows)[:, free]
        left, solve_shared = _pseudo(
            S, np.sqrt(sum(rounding(k)[0] ** 2 for k in range(n_rec)))[free], np.sqrt(RANK)
        )
        for d in left:
            full = np.zeros(p)
            full[free] = d
            lines.append((None, full))
    for k, (r, A, B, Q, hold) in enumerate(parts):
        if B.shape[1]:
            left, solve_own[k] = _pseudo(B, rounding(k)[1], np.sqrt(RANK))
            for d in left:
                full = np.zeros(own.shape[1])
                full[~hold] = d
                lines.append((k, full))
    if not lines:
        return None, 0.0, 0, doubled()
    if S is not None and solve_shared is None:
        solve_shared = _pseudo(S)[1]
    for k, (r, A, B, Q, hold) in enumerate(parts):
        if B.shape[1] and solve_own[k] is None:
            solve_own[k] = _pseudo(B)[1]
    keep = sum(Q.shape[1] for r, A, B, Q, hold in parts) + int(free.sum())
    floor = max(max(keep, 1) * tol**2, ARITHMETIC * chi2)

    def settle(s_t: np.ndarray, o_t: np.ndarray) -> tuple:
        """A point moved, with the directions that the records fix solved again at first order from
        the columns of the point of the end."""
        res = [problem.whitened(k, s_t, o_t[k]) for k in range(n_rec)]
        ds = np.zeros(p)
        if S is not None:
            ds[free] = solve_shared(
                np.concatenate([q - Q @ (Q.T @ q) for q, (r, A, B, Q, hold) in zip(res, parts)])
            )
        o_c = o_t.copy()
        for k, (r, A, B, Q, hold) in enumerate(parts):
            if B.shape[1]:
                o_c[k, ~hold] += solve_own[k](res[k] - A @ ds)
        s_c = s_t + ds
        if bounded:
            s_c = np.clip(s_c, lo_s, hi_s)
            o_c = np.array([np.clip(o_c[k], *box[k]) for k in range(n_rec)])
        return s_c, o_c

    def at(kind, d: np.ndarray, t: float):
        """(chi square, shared, own) at the lower of the point moved by t along d and of that point
        solved again, or None."""
        s_t, o_t = shared.copy(), own.copy()
        if kind is None:
            s_t = shared + t * d
            if bounded and (np.any(s_t < lo_s) or np.any(s_t > hi_s)):
                return None
        else:
            o_t[kind] = own[kind] + t * d
            if bounded and (np.any(o_t[kind] < box[kind][0]) or np.any(o_t[kind] > box[kind][1])):
                return None
        best = None
        with np.errstate(all="ignore"):
            try:
                for point in ((s_t, o_t), settle(s_t, o_t)):
                    value = cost(problem, *point)
                    if np.isfinite(value) and (best is None or value < best[0]):
                        best = (value, point[0], point[1])
            except Exception:  # noqa: BLE001, S110
                # a model that refuses so far from the end says nothing of the end
                pass
        return best

    flat = 0
    for kind, d in lines:
        vec = shared if kind is None else own[kind]
        size = np.maximum(np.maximum(np.abs(vec), 1e-3 * (np.max(np.abs(vec)) or 1.0)), 1e-9)
        d = d / np.max(np.abs(d) / size)
        moved = False
        for t in LADDER:
            ends = [
                (sign, e) for sign in (1.0, -1.0) for e in (at(kind, d, sign * t),) if e is not None
            ]
            moved = moved or any(abs(e[0] - chi2) > floor for _, e in ends)
            down = [(sign, e) for sign, e in ends if chi2 - e[0] > floor]
            if down:
                sign, first = min(down, key=lambda se: se[1][0])
                line, step = [(0.0, (chi2, shared, own)), (t, first)], t
                while step * 16.0 <= REACH:
                    after = at(kind, d, sign * step * 16.0)
                    if after is None:
                        break
                    line.append((step * 16.0, after))
                    if after[0] >= line[-2][1][0]:
                        break
                    step *= 16.0
                i = min(range(len(line)), key=lambda j: line[j][1][0])
                best = line[i][1]
                # the parabola through the lowest point and its two neighbours
                if 0 < i < len(line) - 1:
                    (ta, (fa, *_)), (tb, (fb, *_)), (tc, (fc, *_)) = (
                        line[i - 1],
                        line[i],
                        line[i + 1],
                    )
                    den = (tb - ta) * (fb - fc) - (tb - tc) * (fb - fa)
                    if den != 0.0:
                        tv = (
                            tb
                            - 0.5 * ((tb - ta) ** 2 * (fb - fc) - (tb - tc) ** 2 * (fb - fa)) / den
                        )
                        if ta < tv < tc:
                            vertex = at(kind, d, sign * tv)
                            if vertex is not None and vertex[0] < best[0]:
                                best = vertex
                return (best[1], best[2], best[0]), chi2 - best[0], 0, 0.0
            if len(ends) == 2 and all(e[0] - chi2 > floor for _, e in ends):
                break  # a minimum along the direction at this amplitude
        flat += not moved
    return None, 0.0, flat, doubled()


def _inverse(M: np.ndarray) -> np.ndarray:
    """The inverse of a curvature, or its pseudo-inverse where it is exactly singular: two
    parameters that move the curves alike then get a correlation of 1, which says that the records
    cannot tell them apart. On Linux the first fits of the toy raised numpy's "Singular matrix"
    here, where the library of the Mac gave a near inverse."""
    try:
        return np.linalg.inv(M)
    except np.linalg.LinAlgError:
        return np.linalg.pinv(M)


def _fixed_inverse(M: np.ndarray, columns=None) -> np.ndarray:
    """The inverse of a curvature that the search reads to decide whether it has ended: on the
    directions that the records fix, where a direction is not fixed as `_aliased` decides, and the
    inverse of `_inverse` where every direction is fixed. Along an exact alias the inverse of a
    singular matrix can come back from the library with no error and with entries of 1e16 or of
    either sign: the step asked of each parameter, in its own deviations, then read as nothing at
    the start, and the fit of y = (a + b) x said that it had ended at a + b = 1 with a chi square of
    407 530 against 17.27 at the true minimum, in twinfit 0.2.1 to 0.2.7. On the directions that are
    fixed, the step and the deviations are those of the fit with the alias left out, so the sum is
    asked to move as far as the records ask it. Where `columns` gives the whitened columns of M and
    their rounding, they decide which directions are fixed (`_not_fixed`): a near alias that the
    records fix is then asked to move too, where the normal matrix alone had called it an alias and
    the fit of y = (a + b) x + 1e-8 b x^2 had said that it ended far from its minimum."""
    if M.shape[0] > 1 and np.all(np.diag(M) > 0):
        _, n_null, inverse, _ = _aliased(M)
        if n_null:
            return _not_fixed(*columns())[2] if columns is not None else inverse
    return _inverse(M)


def _replaced(
    problem, parts: list, shared: np.ndarray, own: np.ndarray, H: np.ndarray, dead: np.ndarray
) -> np.ndarray:
    """Which shared parameters the own parameters of the records replace at this point, to the
    rounding of the derivatives: the own columns leave of the column of such a parameter no more
    than `RANK` of it, or `TRUST` times its rounding, that of its central difference and that of the
    own columns that stand for it, the rule of `_cut`. Where the model is linear in both the central
    differences are exact and what is left is the rounding of the projection alone, 1e-16 of the
    column, under `RANK`. The damped step of the search is a share of the diagonal of the reduced
    normal matrix, which for such a parameter is rounding: the step ran to a bound or to any value,
    the own parameters followed by a linear step that the damping then cut, and no trial lowered chi
    square, so a fit of three lines of half width w + b_k said on 7 of 12 seeds that it had not
    ended. The rounding is read only where the own columns leave under `SCREEN` of the column, so a
    fit in which no parameter is replaced reads nothing more and keeps its digits."""
    p = shared.size
    out = np.zeros(p, dtype=bool)
    if not p or not any(B.shape[1] for r, A, B, Q, hold in parts):
        return out
    raw = sum(np.sum(A**2, axis=0) for r, A, B, Q, hold in parts)
    left = np.diag(H)
    weak = ~dead & np.isfinite(left) & (left <= SCREEN**2 * raw)
    if not weak.any():
        return out
    out[weak] = left[weak] <= RANK**2 * raw[weak]
    weak &= ~out
    if not weak.any():
        return out
    wobble = np.zeros(p)
    for k, (r, A, B, Q, hold) in enumerate(parts):
        if not (np.all(np.isfinite(A)) and np.all(np.isfinite(B))):
            return out
        try:
            round_a, round_b = _rounding(problem, k, shared, own[k], A, B, hold)
        except (ValueError, ArithmeticError):
            return out
        wobble += round_a**2
        if B.shape[1]:
            # how much of each own column stands for the shared one
            share = np.linalg.lstsq(B, A[:, weak], rcond=None)[0]
            wobble[weak] += np.sum((share * round_b[:, None]) ** 2, axis=0)
    if np.all(np.isfinite(wobble)):
        out[weak] = left[weak] <= TRUST**2 * wobble[weak]
    return out


def _own_follow(B: np.ndarray, moved: np.ndarray) -> np.ndarray:
    """The step of the own parameters of a record that keeps its curve where the step of the shared
    parameters, of which `moved` is the change of the whitened curve, would move it: by least
    squares on the own columns, undamped. An own parameter whose column is not finite does not
    move."""
    ok = np.all(np.isfinite(B), axis=0)
    step = np.zeros(B.shape[1])
    if ok.any() and np.all(np.isfinite(moved)):
        step[ok] = -np.linalg.lstsq(B[:, ok], moved, rcond=RANK)[0]
    return step


def _own_step(B: np.ndarray, rhs: np.ndarray, lam: float) -> np.ndarray:
    ok = np.all(np.isfinite(B), axis=0)
    # an own parameter whose column is not finite, the model giving no number a step away, does not
    # move at this step and is read again at the next
    if not ok.all():
        step = np.zeros(B.shape[1])
        if ok.any():
            step[ok] = _own_step(B[:, ok], rhs[ok], lam)
        return step
    M = B.T @ B
    damped = M + lam * np.diag(np.diag(M))
    try:
        step = np.linalg.solve(damped, rhs)
        if np.all(np.isfinite(step)):
            return step
    except np.linalg.LinAlgError:
        pass
    # a parameter that the record does not fix does not move
    return np.linalg.lstsq(damped, rhs, rcond=RANK)[0]


def _refusal(problem, parts: list, shared: np.ndarray, own: np.ndarray, dead: np.ndarray) -> str:
    """Why the search cannot start: what the first columns say of each shared parameter whose
    column, with the own parameters projected out, has no length. A start
    can be refused though the curves hold the parameter: the step of a parameter of 4e9 overflows an
    exponential, or it steps over a whole peak, so that the column is exactly zero while a smaller
    step moves the curves."""
    names = (
        list(problem.shared)
        if len(problem.shared) == shared.size
        else [f"number {j}" for j in range(shared.size)]
    )
    lo_s, hi_s = problem.bounds_shared

    # the step of parameter j, as `_slope` takes it: of the shared ones, or of the own ones of
    # record k
    def size(vec: np.ndarray, j: int, k: int | None = None) -> float:
        lo, hi = (lo_s, hi_s) if k is None else problem.own_bounds(k)
        return STEP * _size(vec, j, lo[j], hi[j])[0]

    for k, (r, A, B, Q, hold) in enumerate(parts):
        free = np.flatnonzero(~hold)
        lost = [int(free[j]) for j in range(B.shape[1]) if not np.all(np.isfinite(B[:, j]))]
        if lost:
            j = lost[0]
            return (
                "the model gives no number where the fit steps an own parameter to take its "
                f"derivative: {problem.own[j]} of record {problem.records[k].name!r}, from "
                f"{own[k][j]:.6g} by {size(own[k], j, k):.3g}. Give it bounds inside which "
                "the model gives numbers, or write the model in a parameter whose step it "
                "bears"
            )
    lost = [
        j
        for j in np.flatnonzero(dead)
        if any(not np.all(np.isfinite(A[:, j])) for r, A, B, Q, hold in parts)
    ]
    if lost:
        j = lost[0]
        return (
            "the model gives no number where the fit steps a shared parameter to take "
            f"its derivative: {', '.join(names[i] for i in lost)}. The step of "
            f"{names[j]} is {size(shared, j):.3g} from its start, {shared[j]:.6g}: 1e-5 "
            "of the parameter, or of a thousandth of the largest. Give it bounds inside "
            "which the model gives numbers, or write the model in a parameter whose "
            "step it bears"
        )
    # no length, as the normal matrix reads it: a column of 1e-200 counts as none
    still = [
        j
        for j in np.flatnonzero(dead)
        if all(not A[:, j] @ A[:, j] > 0 for r, A, B, Q, hold in parts)
    ]
    for shrink in (1e-2, 1e-4, 1e-6):
        if not still:
            break
        with np.errstate(all="ignore"):
            try:
                finer = [
                    derivatives(problem, k, shared, own[k], wider=shrink)[1]
                    for k in range(len(parts))
                ]
            except Exception:  # noqa: BLE001
                # a model that refuses the finer step says nothing more of the start
                break
        moved = [
            j
            for j in still
            if any(np.all(np.isfinite(F[:, j])) and F[:, j] @ F[:, j] > 0 for F in finer)
        ]
        if moved:
            j = moved[0]
            return (
                f"a step of {size(shared, j):.3g} from the start of {names[j]}, "
                f"{shared[j]:.6g}, moves no curve, and a step {1.0 / shrink:g} times smaller "
                "moves them: the step of the derivative, 1e-5 of the parameter, is wider "
                f"than the place where {', '.join(names[i] for i in moved)} acts. Write the "
                "model in a parameter of the size of that place, as a shift from a value "
                "near its start"
            )
    return (
        "the records hold nothing about a shared parameter"
        + (
            f", {', '.join(names[j] for j in np.flatnonzero(dead))}"
            if len(problem.shared) == shared.size
            else ""
        )
        + ": at its start a change of it moves no curve. Look at its start and its "
        "bounds"
    )


def _unchanged_along(
    problem,
    shared: np.ndarray,
    own: np.ndarray,
    j: int,
    step: np.ndarray,
    lo: np.ndarray,
    hi: np.ndarray,
    chi2: float,
    floor: float,
) -> float:
    """How far shared parameter j can move with chi square unchanged, the other parameters following
    it along `step`, the straight line of a unit move of j found at first order by
    `_interchangeable`. The line is followed to the first bound that a parameter meets, by a
    quarter, a half, three quarters and the whole of that length, or, with no bound on it, by a
    quarter, a half, once and twice the size of the parameter, or 1 where it is zero. Chi square is
    evaluated at each point, inside the bounds, and the farthest length is returned before the first
    that changes it by more than `floor`, what the test of an end leaves, or at which the model
    gives no number or refuses: 0 where the first does. A direction that holds at first order only,
    as a gain against the amplitude of each record, bends away from the line, and its length is
    0."""
    p = shared.size
    theta = np.concatenate([shared, own.ravel()])
    with np.errstate(all="ignore"):
        room = np.where(
            step > 0,
            (hi - theta) / np.where(step != 0, step, 1.0),
            np.where(step < 0, (lo - theta) / np.where(step != 0, step, 1.0), np.inf),
        )
    longest = float(np.min(room[step != 0], initial=np.inf))
    if not longest > 0.0:
        return 0.0
    size = abs(float(theta[j])) or 1.0
    tried = (
        longest * np.array([0.25, 0.5, 0.75, 1.0])
        if np.isfinite(longest)
        else size * np.array([0.25, 0.5, 1.0, 2.0])
    )
    reached = 0.0
    for length in tried:
        at = np.clip(theta + length * step, lo, hi)
        with np.errstate(all="ignore"):
            try:
                value = cost(problem, at[:p], at[p:].reshape(own.shape))
            except Exception:  # noqa: BLE001
                # a model that refuses a point of the line ends the interval before it
                break
        if not (np.isfinite(value) and abs(value - chi2) <= floor):
            break
        reached = float(length)
    return reached


def _left_of(Jn: np.ndarray, c: int, others: np.ndarray, rounding: np.ndarray) -> tuple:
    """(what the columns `others` of Jn leave of its column c, on the directions that they fix
    beyond their rounding, and the rounding of the combination that closes it): column c is told
    apart from the others where the first stands above the second. Each direction of the others is
    cut at the rounding of the columns that take part in it, never at that of the noisiest column of
    all, which left out a weak direction of two heights that a nearly exact slope had nothing to do
    with. The columns are scaled to unit length and `rounding` gives the share of each that the
    doubled step moves."""
    col = Jn[:, c]
    own_noise = max(RANK, TRUST * float(rounding[c]))
    if not others.any():
        return float(np.linalg.norm(col)), own_noise
    U, sv, Vt = np.linalg.svd(Jn[:, others], full_matrices=False)
    keep = sv > np.maximum(RANK * sv.max(), TRUST * (np.abs(Vt) @ rounding[others]))
    proj = U[:, keep].T @ col
    coef = Vt[keep].T @ (proj / sv[keep])
    left = float(np.linalg.norm(col - U[:, keep] @ proj))
    return left, own_noise + float(np.abs(coef) @ np.maximum(RANK, TRUST * rounding[others]))


def _interchangeable(
    problem,
    parts: list,
    shared: np.ndarray,
    own: np.ndarray,
    fixed: np.ndarray,
    barred: np.ndarray,
    aliased: np.ndarray,
    chi2: float,
    tol: float,
) -> tuple:
    """Which shared parameters the records do not tell apart from other parameters, once the own
    parameters of every record and the parameters that stand at a bound may move with them. `barred`
    are those that have a bar so far, and `aliased` those that a direction of the shared parameters
    alone already left without one: they are read too, for the own parameters that move with them
    and for the count of what is fitted.

    The bars of the shared parameters are read with the own parameters of each record taken out and
    with every parameter at a bound held. Two cases escape that reading. A shared parameter that the
    own parameters of the records replace, as a width w beside a width b_k of each record in w +
    b_k, leaves of its column only the rounding of the central differences, which the inverse turned
    into a bar of 1e13 times the value, finite and of no meaning, and the degrees of freedom counted
    one parameter too many. And a parameter at a bound is not a number where it can move inward with
    others following: with b_k >= 0 and one b_k at 0, w took the bar of a fit with that b_k held,
    0.99713 +- 0.00326 on three simulated lines, while w lower by 0.8 and every b_k higher by 0.8
    gave the same curves (0.2.1 and 0.2.7 gave that bar).

    For each shared parameter with a bar and each way to move it, the other parameters are asked to
    follow at first order, by least squares on the whitened columns of all of them, each scaled to
    unit length. A parameter at a bound may follow only inward. Where what is left of the column is
    under the rounding of the columns that take part, `RANK` of them or `TRUST` times their rounding
    measured by doubling the step, the parameter is not told apart from those that followed: the
    rule of `_not_fixed` for two shared parameters, read on all the parameters. The columns of each
    record are first brought to their triangular factor, which keeps every product between them, so
    the least squares is small whatever the number of samples.

    A direction found at first order is then followed by finite moves, chi square evaluated
    (`_unchanged_along`): an exact trade, as of two widths that add, leaves chi square unchanged as
    far as the bounds allow, and the values of the parameter between which it does are returned. A
    trade that holds at first order only returns none, and the parameter still has no bar: the bar
    is a first order statement, and at first order the records do not fix it.

    Returns ({j: (the shared partners as (place, sign), the names of the own partners, the values of
    parameter j between which chi square was evaluated unchanged)}, the rank of the columns of the
    parameters that are fitted, and the covariance of the shared parameters read from those columns
    on the directions that the records fix, in which every other fitted parameter is free: the bars
    of the parameters that keep one are taken from it, since the reduced normal matrix holds at its
    value a parameter that stands at a bound. Where nothing is found, the first value is empty, the
    second and the third are None and the fifth is empty. The fourth value gives, where a parameter
    stands at a bound, the bar of each shared parameter that was read with every parameter at a
    bound free, the own parameters of the records among them: what all the other columns leave of
    its own, with no regard to the bounds (`Fit.sd_released`). None where the columns were not read.
    It is read from the columns where the normal matrix is too coarse, and infinite where the others
    replace the column to their rounding. The fifth value gives the shared parameters whose bar is
    withheld (`Fit.unresolved`): a direction that the records do not fix, which is left out of the
    covariance, holds a share of their column, and what the other fitted columns leave of it is
    under their rounding or gives another bar. Nothing is read, and nothing changes, where the
    problem has no own parameter and no parameter at a bound, or where the own columns leave more
    than `SCREEN` of every shared column that has a bar, no direction of the shared parameters alone
    was left out and no parameter stands at a bound. A direction of the shared parameters alone, in
    which no own parameter and no parameter at a bound takes part, is left to `_not_fixed`.

    Two limits. The test is one of the derivatives: a record that fixes the parameter must carry
    more of its whitened column than the rounding of the central differences of the others, about
    1e-7 for an own parameter near zero, or the parameter is said not to be fixed. On two records
    more precise than a third, which alone fixes a width to 0.0033, every fit of 20 that ends gives
    that bar, in `sd` or in `sd_released`, up to a ratio of 1e5 between the precisions, and at 1e6
    13 of 20 say that the width is not fixed. And where a direction is found, the columns of all the
    parameters are read together, in a time that grows faster than their number. For a model of six
    shared and four own parameters with one such direction, the fit takes about as long as without
    this reading on 60 records, 1.5 times as long on 240 and 5 times as long on 600. Where there is
    no such direction, the time stays within 20 per cent."""
    n_rec, p, m = len(problem.records), shared.size, own.shape[1]
    nothing = ({}, None, None, None, ())
    at_a_bound = bool(fixed.any() or any(hold.any() for *_, hold in parts))
    read = barred | aliased
    if not p or not read.any() or (not m and not at_a_bound) or not np.isfinite(chi2):
        return nothing
    blocks = []
    for k, (r, A, B, Q, hold) in enumerate(parts):
        # the columns of the own parameters held at a bound are read again, and their basis with
        # them
        if hold.any():
            _, A, B = derivatives(problem, k, shared, own[k])
            if not np.all(np.isfinite(B)):
                return nothing
            Q = basis(B)
        if B.shape[1] != m or not np.all(np.isfinite(A)):
            return nothing
        blocks.append((A, B, Q))
    # The screen. What the own columns alone leave of each shared column, and what every other
    # column leaves of it with no regard to the bounds, by the reduced normal matrix with the whole
    # own columns taken out: a parameter that may only move inward leaves no less, so a column of
    # which more than `SCREEN` is left is not read further.
    raw = np.sqrt(sum(np.sum(A**2, axis=0) for A, B, Q in blocks))
    moves = raw > 0.0
    G = sum((A - Q @ (Q.T @ A)).T @ (A - Q @ (Q.T @ A)) for A, B, Q in blocks) / np.outer(
        np.where(moves, raw, 1.0), np.where(moves, raw, 1.0)
    )
    alone = np.sqrt(np.clip(np.diag(G), 0.0, None))
    if not at_a_bound and not aliased.any() and np.all(alone[barred] > SCREEN):
        return nothing
    asked = np.zeros(p, dtype=bool)
    # the bar of each shared parameter with every parameter at a bound free: what all the other
    # columns leave of its own
    released = np.full(p, np.nan)
    for j in np.where(read & moves)[0]:
        rest = moves & (np.arange(p) != j)
        beside = float(
            G[j, j]
            - (
                G[rest, j] @ np.linalg.lstsq(G[np.ix_(rest, rest)], G[rest, j], rcond=None)[0]
                if rest.any()
                else 0.0
            )
        )
        asked[j] = beside <= SCREEN**2
        if at_a_bound and beside > 0.0:
            released[j] = 1.0 / (raw[j] * np.sqrt(beside))
    if not asked.any():
        return {}, None, None, released, ()
    width = p + n_rec * m
    rows = []
    for k, (A, B, Q) in enumerate(blocks):
        R = np.linalg.qr(np.hstack([A, B]), mode="r")
        full = np.zeros((R.shape[0], width))
        full[:, :p] = R[:, :p]
        full[:, p + k * m : p + (k + 1) * m] = R[:, p:]
        rows.append(full)
    J = np.vstack(rows)
    norms = np.linalg.norm(J, axis=0)
    live = norms > 0.0
    place = np.where(live)[0]
    Jn = J[:, live] / norms[live]
    theta = np.concatenate([shared, own.ravel()])
    if problem.bounded:
        boxes = [problem.own_bounds(k) for k in range(n_rec)]
        lo = np.concatenate([problem.bounds_shared[0]] + [b[0] for b in boxes])
        hi = np.concatenate([problem.bounds_shared[1]] + [b[1] for b in boxes])
    else:
        lo, hi = np.full(width, -np.inf), np.full(width, np.inf)
    at_lo, at_hi = (theta <= lo)[live], (theta >= hi)[live]
    from scipy.optimize import lsq_linear

    def read_rounding():
        moved = np.zeros(width)
        for k, (A, B, Q) in enumerate(blocks):
            _, A2, B2 = derivatives(problem, k, shared, own[k], wider=2.0)
            moved[:p] += np.sum((A - A2) ** 2, axis=0)
            moved[p + k * m : p + (k + 1) * m] = np.sum((B - B2) ** 2, axis=0)
        return np.sqrt(moved[live]) / norms[live]

    rounding, found, moved_in = None, {}, np.zeros(place.size, dtype=bool)
    for j in map(int, np.where(asked & live[:p])[0]):
        col = int(np.searchsorted(place, j))
        others = np.arange(place.size) != col
        for sign in (-1.0, 1.0):
            if (sign < 0 and at_lo[col]) or (sign > 0 and at_hi[col]):
                continue
            d = np.zeros(place.size)
            d[col] = sign
            if others.any():
                lower, upper = (
                    np.where(at_lo, 0.0, -np.inf)[others],
                    np.where(at_hi, 0.0, np.inf)[others],
                )
                d[others] = lsq_linear(
                    Jn[:, others], -sign * Jn[:, col], bounds=(lower, upper), method="bvls"
                ).x
            left = float(np.linalg.norm(Jn @ d))
            if left > SCREEN:
                continue
            if rounding is None:  # read once, and only where a column is nearly replaced
                rounding = read_rounding()
                if not np.all(np.isfinite(rounding)):
                    return nothing
            if left > float(np.abs(d) @ np.maximum(RANK, TRUST * rounding)):
                continue
            shared_partners = [
                int(c2)
                for c2 in np.argsort(np.abs(d))
                if others[c2] and d[c2] != 0.0 and place[c2] < p
            ]
            # the shared partners that the trade does not need, all at once and then one at a time
            # from the smallest share: on two heights of a weak pair beside a slope that the slopes
            # of the curves replace, the rounding gave the heights a share of the trade, and the
            # report said that the slope was not told apart from them
            for drop in (
                ([shared_partners] + [[c2] for c2 in shared_partners]) if shared_partners else ()
            ):
                d2 = d.copy()
                d2[drop] = 0.0
                if float(np.linalg.norm(Jn @ d2)) <= float(
                    np.abs(d2) @ np.maximum(RANK, TRUST * rounding)
                ):
                    d = d2
                    if drop is shared_partners:
                        break
            took = (
                others
                & (np.abs(d) > 1e-6 * np.max(np.abs(d[others]), initial=0.0))
                & (np.abs(d) > 0.0)
            )
            inward = took & (at_lo | at_hi)
            names_j = tuple(
                dict.fromkeys(
                    problem.own[(i - p) % m] for c, i in enumerate(place) if took[c] and i >= p
                )
            )
            # a direction of the shared parameters alone: `_not_fixed` reads it
            if not (names_j or inward.any()):
                continue
            step = np.zeros(width)
            # the line in the units of the parameters
            step[place] = np.where(took | ~others, d, 0.0) / norms[live]
            step /= abs(step[j])
            went = _unchanged_along(
                problem,
                shared,
                own,
                j,
                step,
                lo,
                hi,
                chi2,
                max(int(np.count_nonzero(step)) * tol**2, ARITHMETIC * abs(chi2)),
            )
            before = found.get(j)
            pairs_j = tuple(
                (int(i), float(np.sign(d[c] * sign)))
                for c, i in enumerate(place)
                if took[c] and i < p
            )
            low, high = before[2] if before else (float(shared[j]), float(shared[j]))
            # a bound reached is the bound, to its digits
            low, high = (
                (min(low, max(float(shared[j]) - went, float(lo[j]))), high)
                if sign < 0
                else (low, max(high, min(float(shared[j]) + went, float(hi[j]))))
            )
            found[j] = (
                before[0] if before else pairs_j,
                tuple(dict.fromkeys((before[1] if before else ()) + names_j)),
                (low, high),
            )
            moved_in |= inward
    # the bar with every parameter at a bound free, of a column that the others nearly replace: read
    # from the columns, where the normal matrix is too coarse, and infinite where the others replace
    # it to their rounding. A finite one there was as large as the rounding made it
    if at_a_bound:
        for j in map(int, np.where(asked & live[:p] & np.isfinite(released))[0]):
            if j in found:  # traded: it has no bar, and no bar with the bounds free either
                released[j] = np.inf
                continue
            if rounding is None:
                rounding = read_rounding()
                if not np.all(np.isfinite(rounding)):
                    return nothing
            col = int(np.searchsorted(place, j))
            left, noise = _left_of(Jn, col, np.arange(place.size) != col, rounding)
            released[j] = 1.0 / (left * norms[j]) if left > noise else np.inf
    if not found:
        return {}, None, None, released, ()
    # the parameters that the fit moves: not those held at a bound, but for those that a direction
    # found above moves inward
    fitted = np.ones(place.size, dtype=bool)
    for c, i in enumerate(place):
        if i < p:
            fitted[c] = not fixed[i] or moved_in[c]
        else:
            k, q = divmod(int(i - p), m)
            fitted[c] = not parts[k][4][q] or moved_in[c]
    _, sv, Vt = np.linalg.svd(Jn[:, fitted], full_matrices=False)
    # each direction at the rounding of its own columns
    fixed_by_the_records = sv > np.maximum(
        RANK * (sv.max() if sv.size else 0.0), TRUST * (np.abs(Vt) @ rounding[fitted])
    )
    # The covariance of the shared parameters that are fitted, on the directions that the records
    # fix: every other fitted parameter is free in it, the own parameters and those that a direction
    # found moves off their bound.
    where = place[fitted]
    rows_s = np.where(where < p)[0]
    V = (Vt[fixed_by_the_records].T / sv[fixed_by_the_records])[rows_s]
    block = np.full((p, p), np.nan)
    block[np.ix_(where[rows_s], where[rows_s])] = (V @ V.T) / np.outer(
        norms[where[rows_s]], norms[where[rows_s]]
    )
    # A bar is kept only where the directions left out do not take its parameter with them. Where
    # one of them holds more than `SHARE` of it, the bar is read once more from what the other
    # fitted columns leave of its own column, and it is withheld where that is not told apart from
    # the rounding or where the two readings differ: the pseudo-inverse on the directions kept gave
    # a height whose weak direction had been left out a bar 4e5 times too small.
    out_dirs = Vt[~fixed_by_the_records]
    Jf, rf = Jn[:, fitted], rounding[fitted]
    withheld = []
    for c in rows_s:
        s = int(where[c])
        if (
            s in found
            or not out_dirs.size
            or not np.isfinite(block[s, s])
            or np.max(np.abs(out_dirs[:, c])) <= SHARE
        ):
            continue  # a traded parameter has no bar, read or not
        left, noise = _left_of(Jf, int(c), np.arange(Jf.shape[1]) != c, rf)
        if left <= noise or not np.isclose(block[s, s], 1.0 / (left * norms[s]) ** 2, rtol=1e-3):
            withheld.append(s)
    for s in withheld:
        block[s, :], block[:, s] = np.nan, np.nan
    return found, int(np.sum(fixed_by_the_records)), block, released, tuple(withheld)


def fit(problem, shared0=None, own0=None, max_iter: int = 80, tol: float = 1e-4) -> Fit:
    """Fit every curve of a problem jointly by weighted least squares.

    Parameters
    ----------
    problem : Problem
        The curves, the model and its parameters.
    shared0 : sequence of float, optional
        The starting values of the shared parameters. By default those of the problem.
    own0 : sequence of sequences of float, optional
        The starting values of the parameters of each curve, one row for each curve. By default
        those of the problem.
    max_iter : int
        The largest number of steps.
    tol : float
        The search has ended when the next step would change every parameter by less than this share
        of its standard deviation.

    Returns
    -------
    Fit
        `shared` and `own` are the fitted values, `sd` and `cov` the standard deviations and the
        covariance matrix of the shared parameters, `chi2` and `dof` the chi square and the degrees
        of freedom, and `converged` whether the search has ended. The standard deviations contain a
        correlation of the noise that a curve declares, and `correlated` says so. `at_bound` lists
        the places of the shared parameters at a bound, and `sd_released` the standard deviations
        with these parameters free. A parameter that the data determine only together with others has
        no standard deviation, and `no_bar(j)` says why.

    Raises
    ------
    FloatingPointError
        The model does not give a number at the starting values.
    numpy.linalg.LinAlgError
        A parameter changes no curve at the starting values.

    Notes
    -----
    The search also ends if a full step would lower chi square by less than the rounding of the
    arithmetic. It ends as well if the search lowers chi square no further and a full step would
    lower it by less than 1% of its value per degree of freedom. Before the end it changes the
    combinations of parameters that the derivatives leave undetermined, and it goes on if chi square
    decreases along one of them. The fit has not converged if its derivatives, which are central
    differences, change by more than 10% when their step is doubled. This share is `doubled_step` of
    the result.
    """
    n_rec = len(problem.records)
    shared = np.array(problem.start_shared if shared0 is None else shared0, dtype=float)
    own = np.array(
        [problem.own_start(k) for k in range(n_rec)] if own0 is None else own0, dtype=float
    ).reshape(n_rec, len(problem.own))
    # the second search of a fit with bounds, at the end of this function: the bounds are walls
    walls = bool(getattr(problem, "_walls", False))
    bounded = problem.bounded and not walls
    lo_s, hi_s = problem.bounds_shared
    box = [problem.own_bounds(k) for k in range(n_rec)] if problem.bounded else None
    if problem.bounded:  # a start outside the bounds is brought to them
        shared = np.clip(shared, lo_s, hi_s)
        own = np.array([np.clip(own[k], *box[k]) for k in range(n_rec)])
    chi2 = cost(problem, shared, own)
    if not np.isfinite(chi2):
        raise FloatingPointError("the model does not give a number at the start")
    lam, converged, it = 1e-3, False, 0
    p = shared.size
    by_the_arithmetic, fall_left, flat, end_parts, wide = False, 0.0, 0, None, 0.0
    # chi square at the start and after each step, and the step still asked where the search ended
    # by its third test
    seen, within = [chi2], 0.0
    # the shared parameters that the last step held as replaced by the own parameters (`_replaced`)
    stood = np.zeros(p, dtype=bool)
    # whether the own parameters follow a shared step in full, undamped: from the first step at
    # which no damped trial lowered chi square
    in_full = False
    while True:
        while it < max_iter:
            it += 1
            parts = reduced(problem, shared, own, release=True)
            # an own column that is not finite stopped the fit in numpy's solver, with numpy's words
            if it == 1 and any(not np.all(np.isfinite(B)) for r, A, B, Q, hold in parts):
                raise np.linalg.LinAlgError(
                    _refusal(problem, parts, shared, own, np.zeros(p, dtype=bool))
                )
            H, g = np.zeros((p, p)), np.zeros(p)
            for r, A, B, Q, hold in parts:
                At = A - Q @ (Q.T @ A)
                H += At.T @ At
                g += At.T @ (r - Q @ (Q.T @ r))
            dead = ~(np.diag(H) > 0) if p else np.zeros(0, dtype=bool)
            if dead.any() and it == 1:
                raise np.linalg.LinAlgError(_refusal(problem, parts, shared, own, dead))
            columns = lambda parts=parts, shared=shared, own=own: _shared_columns(
                problem, parts, shared, own
            )
            cov = _fixed_inverse(H, columns) if p else np.zeros((0, 0))
            want = cov @ g if p else np.zeros(0)
            sds = np.sqrt(np.diag(cov)) if p else np.zeros(0)
            fixed = _held(shared, g, lo_s, hi_s) if bounded and p else np.zeros(p, dtype=bool)
            stood = _replaced(problem, parts, shared, own, H, dead)
            # and one that the own parameters replace, to the rounding of the derivatives: held for
            # this step and read again at the next
            fixed = fixed | stood
            # a parameter that moves no curve after a step, since another stands at a bound, as the
            # spacing of a second line whose share the first step took to zero: held for this step
            # and read again at the next. The whole fit was refused so, said to move no curve at its
            # start, where a start near its truth was the start that failed
            fixed = fixed | dead
            if fixed.any():
                # A shared parameter at a bound whose chi square falls only beyond the bound is held
                # for this step, and the others are solved without it: left in the solve, its pull
                # is cut at the bound while the others still move as if it had moved, and the search
                # creeps. The test is the slope of the chi square at this point and not the step
                # that the whole solve asks: with parameters that trade, the step of one can point
                # out of its bound while its slope points in, and to hold it then ends the search at
                # a corner that is not the best point. The set is read again at every step, so a
                # parameter is released when its slope turns.
                free = ~fixed
                want, sds = np.zeros(p), np.ones(p)
                if free.any():
                    part = _fixed_inverse(
                        H[np.ix_(free, free)],
                        lambda columns=columns, free=free: tuple(c[..., free] for c in columns()),
                    )
                    want[free], sds[free] = part @ g[free], np.sqrt(np.diag(part))
            asked = float(np.max(np.abs(want) / sds)) if p else 0.0
            # the step that each record asks of its own parameters
            for k, (r, A, B, Q, hold) in enumerate(parts):
                if B.shape[1]:
                    asked = max(
                        asked,
                        _asked_of(
                            B,
                            r,
                            lambda k=k, A=A, B=B, hold=hold, shared=shared, own=own: _rounding(
                                problem, k, shared, own[k], A, B, hold
                            )[1],
                        ),
                    )
            if asked < tol:
                converged = True
                break
            moved = False
            first = lam
            while lam < 1e12 or (not in_full and not moved and _worth(problem, shared, own, chi2)):
                # no damped trial lowered chi square and a whole step still promises a fall: the
                # trials once more, the own parameters following the shared step in full
                if not lam < 1e12:
                    in_full, lam = True, first
                if fixed.any():
                    ds, free = np.zeros(p), ~fixed
                    if free.any():
                        Hf = H[np.ix_(free, free)]
                        ds[free] = np.linalg.solve(Hf + lam * np.diag(np.diag(Hf)), g[free])
                else:
                    ds = np.linalg.solve(H + lam * np.diag(np.diag(H)), g) if p else np.zeros(0)
                trial_shared = np.clip(shared + ds, lo_s, hi_s) if bounded else shared + ds
                # with no bounds the step itself: its digits are those of the search before bounds
                moved_by = trial_shared - shared if bounded else ds
                trial_own = own.copy()
                for k, (r, A, B, Q, hold) in enumerate(parts):
                    if B.shape[1]:
                        step = (
                            _own_step(B, B.T @ r, lam) + _own_follow(B, A @ moved_by)
                            if in_full
                            else _own_step(B, B.T @ (r - A @ moved_by), lam)
                        )
                        if problem.bounded:
                            full = np.zeros(own.shape[1])
                            full[~hold] = step
                            trial_own[k] = (
                                np.clip(own[k] + full, *box[k]) if bounded else own[k] + full
                            )
                        else:
                            trial_own[k] = own[k] + step
                across = walls and not (
                    np.all(trial_shared >= lo_s)
                    and np.all(trial_shared <= hi_s)
                    and all(
                        np.all(trial_own[k] >= box[k][0]) and np.all(trial_own[k] <= box[k][1])
                        for k in range(n_rec)
                    )
                )
                # a step across a wall is refused as one that raises chi square, and the model is
                # not called there
                trial = float("inf") if across else cost(problem, trial_shared, trial_own)
                if np.isfinite(trial) and (trial < chi2 if in_full else trial <= chi2):
                    shared, own, chi2 = trial_shared, trial_own, trial
                    seen.append(chi2)
                    lam = max(lam / 5.0, 1e-12)
                    moved = True
                    break
                lam *= 4.0
            if not moved:
                break
        promised = (
            fall_promised(problem, shared, own)
            if not converged and np.isfinite(chi2)
            else float("inf")
        )
        # what a fall of one is worth where the model leaves more than the noise
        unit = max(1.0, chi2 / max(problem.samples - p - own.size, 1)) if np.isfinite(chi2) else 1.0
        if not converged and promised < ARITHMETIC * max(chi2, 1e-300):
            # the second test of an end: on records much cleaner than their noise, the step that the
            # first test asks shrinks with the noise and the arithmetic does not, so a fit of a
            # model that lacks a term stopped at its minimum and said that it had not ended
            converged = by_the_arithmetic = True
        elif (
            not converged
            and np.isfinite(promised)
            and (
                not moved
                or (
                    len(seen) > STILL
                    and seen[-1 - STILL] - chi2 < min(1e-3 * promised, NEAR * unit)
                )
            )
        ):
            within = float(np.sqrt(promised / unit))
            # the third test: the search lowers chi square no more, and what first order still asks
            # is less than a reader of the values can see
            converged = promised < NEAR * unit
        if not converged:
            break
        end_parts = reduced(problem, shared, own)
        lower, fall_left, flat, wide = _check_end(problem, end_parts, shared, own, chi2, tol)
        if lower is None:
            # a column that is not finite is no derivative: `_own_step` held its parameter, and the
            # search said that it had ended at a chi square of 0.168 against 0
            finite = all(
                np.all(np.isfinite(A)) and np.all(np.isfinite(B)) for r, A, B, Q, hold in end_parts
            )
            # the columns at the end are derivatives, or the fit has not ended
            converged = finite and wide <= 1.0 / TRUST
            break
        # a move along a direction that the rank left out lowered chi square: the search goes on
        # from there, and says that it has not ended where its budget runs out first
        shared, own, chi2 = lower
        converged, by_the_arithmetic, within = False, False, 0.0
        end_parts = None
        if it >= max_iter:
            break
    parts = end_parts if end_parts is not None else reduced(problem, shared, own)
    H, g = np.zeros((p, p)), np.zeros(p)
    for r, A, B, Q, hold in parts:
        At = A - Q @ (Q.T @ A)
        H += At.T @ At
        g += At.T @ (r - Q @ (Q.T @ r))
    fixed = _held(shared, g, lo_s, hi_s) if bounded and p else np.zeros(p, dtype=bool)
    if fixed.any():  # the bars of the others are those of a fit with these held: a parameter that
        # cannot move takes no part in their scatter, and has no bar of its own
        cov = np.full((p, p), np.nan)
        if (~fixed).any():
            cov[np.ix_(~fixed, ~fixed)] = _inverse(H[np.ix_(~fixed, ~fixed)])
    else:
        cov = _inverse(H) if p else np.zeros((0, 0))
    aliased, n_null, pairs = np.zeros(p, dtype=bool), 0, ()
    S = wobble = None
    lost_here = np.zeros(p, dtype=bool)
    # a direction that the records do not fix: the inverse of a singular matrix gave its parameters
    # a bar, finite and meaningless
    if p and (~fixed).sum() > 1:
        aliased[~fixed], n_null, inverse, pairs = _aliased(H[np.ix_(~fixed, ~fixed)])
        # the columns say which directions the records fix, and give the bars of the others
        S, wobble = _shared_columns(problem, parts, shared, own)
        if n_null:  # singular to the machine's precision
            aliased[~fixed], n_null, inverse, pairs = _not_fixed(
                S[:, ~fixed], wobble[~fixed], each=True
            )
            if not n_null:
                cov[np.ix_(~fixed, ~fixed)] = inverse
        else:
            # read too where it is not: its rounding hid that two slopes add, (a1 + a2) x, in 25 of
            # 171 fits that ended. A column that the own parameters replace, of which only its
            # rounding is left, is read by `_interchangeable` and not here
            at_rounding = np.linalg.norm(S, axis=0) <= TRUST * wobble
            by_columns = _not_fixed(
                np.where(at_rounding, 0.0, S)[:, ~fixed], wobble[~fixed], each=True
            )
            if by_columns[1]:
                aliased[~fixed], n_null, inverse, pairs = by_columns
                lost_here = at_rounding & ~fixed
        place = np.where(~fixed)[0]
        pairs = tuple((int(place[a]), int(place[b]), sign) for a, b, sign in pairs)
        if n_null:  # the others take the bars of the fit with that direction left out
            cov[np.ix_(~fixed, ~fixed)] = inverse
            cov[aliased, :], cov[:, aliased] = np.nan, np.nan
    # a parameter that moves no curve where the search ended has no bar: the pseudo-inverse gave it
    # a bar of zero
    if p and not np.all(np.diag(H) > 0):
        gone = ~(np.diag(H) > 0)
        cov[gone, :], cov[:, gone] = np.nan, np.nan
    # the own parameters that are free and that their record fixes
    free = sum(Q.shape[1] for _, _, _, Q, _ in parts)
    held = int(sum(int(hold.sum()) for *_, hold in parts))
    at_bound = tuple(int(j) for j in np.where(fixed)[0])
    dof = int(problem.samples - p - free + int(fixed.sum()) + n_null)
    has_bar = np.isfinite(np.diag(cov)) if p else np.zeros(0, dtype=bool)
    # nothing is left of the column with the own columns taken out: a parameter that moves no curve,
    # or one that the own parameters replace to the last digit, which is read with the others
    lost = ~(np.diag(H) > 0) if p else np.zeros(0, dtype=bool)
    traded, rank, free_block, released, withheld = _interchangeable(
        problem, parts, shared, own, fixed, has_bar, aliased | lost | lost_here, chi2, tol
    )
    if converged and any(stood[j] and has_bar[j] and j not in traded for j in range(p)):
        # held by the last step as replaced by the own parameters, and given a bar at the end: the
        # search did not move it, and the fit has not ended
        converged = False
    unresolved = np.zeros(p, dtype=bool)
    # a shared parameter that the own parameters of the records replace, or that moves with a
    # parameter at a bound: no bar, and the others take the bars of the fit in which it is free
    if traded:
        gone = np.zeros(p, dtype=bool)
        gone[list(traded)] = True
        keep = has_bar & ~gone & np.isfinite(np.diag(free_block))
        unresolved[list(withheld)] = True  # the check of each bar in `_interchangeable` withheld it
        unresolved &= has_bar & ~gone
        cov[unresolved, :], cov[:, unresolved] = np.nan, np.nan
        # not the block of H inverted again, which holds the parameter and what stands at a bound:
        # an amplitude beside such a width took a bar 14 per cent too small
        if keep.any():
            cov[np.ix_(keep, keep)] = free_block[np.ix_(keep, keep)]
        cov[gone, :], cov[:, gone] = np.nan, np.nan
        known = {(a, b) for a, b, _ in pairs}
        pairs = pairs + tuple(
            (min(j, i), max(j, i), sign)
            for j, (others, _, _) in sorted(traded.items())
            for i, sign in others
            if (min(j, i), max(j, i)) not in known and not known.add((min(j, i), max(j, i)))
        )
        dof = int(problem.samples - rank)
    along = (
        _bars_along(problem, parts, shared, own, chi2, cov, fixed, S, wobble)
        if n_null and S is not None
        else {}
    )
    # a bar that a move along a direction left out exceeds, chi square unchanged: no bar, and its
    # partners named
    if along:
        for j in along:
            cov[j, :], cov[:, j] = np.nan, np.nan
        known = {(a, b) for a, b, _ in pairs}
        pairs = pairs + tuple(
            (min(j, i), max(j, i), sign)
            for j, others in sorted(along.items())
            for i, sign in others
            if (min(j, i), max(j, i)) not in known and not known.add((min(j, i), max(j, i)))
        )
    # with a parameter at a bound, each bar once more with every such parameter free: never under
    # the bar of the fit with them held
    sd_released = ()
    if released is not None and (held or fixed.any()):
        bars = np.sqrt(np.diag(cov)) if p else np.zeros(0)
        # infinite where the parameter is not fixed with them free
        sd_released = tuple(
            float(max(bars[j], released[j]))
            if np.isfinite(bars[j]) and not np.isnan(released[j])
            else float(bars[j])
            for j in range(p)
        )
    out = Fit(
        shared,
        own,
        cov,
        chi2,
        dof,
        bool(converged),
        it,
        held,
        int(own.size - held - free),
        at_bound,
        still_asks=within,
        ended_by_the_arithmetic=by_the_arithmetic,
        aliased=pairs,
        left_out_fall=fall_left,
        doubled_step=wide,
        left_out_flat=flat,
        interchangeable=tuple(
            (j, own_names) for j, (_, own_names, _) in sorted(traded.items()) if own_names
        ),
        unchanged_between=tuple(
            (j, low, high) for j, (_, _, (low, high)) in sorted(traded.items()) if high > low
        ),
        sd_released=sd_released,
        unresolved=tuple(int(j) for j in np.where(unresolved)[0]),
    )
    if any(getattr(rec, "correlation", 0.0) for rec in problem.records):
        out = under_the_noise(problem, out)
    finite = bounded and (
        np.any(np.isfinite(lo_s))
        or np.any(np.isfinite(hi_s))
        or any(
            np.any(np.isfinite(box[k][0])) or np.any(np.isfinite(box[k][1])) for k in range(n_rec)
        )
    )
    if finite and not converged:
        # A search with bounds that did not end is tried once more from the same start, with the
        # bounds as walls: no shared parameter is held at a bound and no step is cut at one, and a
        # step that would cross a bound is refused as one that raises chi square. If that search
        # ends, at a chi square no higher than the first by more than the share `ARITHMETIC` that
        # the arithmetic sets, its point is the fit, and the result says so in
        # `finished_without_bounds`. This finishes some stalls and does not trace them: the joint
        # step of the shared and the own parameters can point uphill at every damping, with a bound
        # active or with none. Found on traces of four lines with a kernel in the model, where the
        # bounded search stopped 12 in chi square above that point. Where the best point lies on a
        # bound nothing changes and the search is reported as not ended, as before. The share admits
        # the units of the last place by which two searches differ at one minimum: the width of the
        # nmr example along the temperature written twice, w0 (1 + a z)(1 + b z), stopped with
        # bounds after 400 steps at a = b, where the derivative along a - b vanishes and a fall is
        # promised that only a negative ((a - b)/2)^2 would give, while the search without bounds
        # ended inside them 4.5e-13 above it, two units of the last place of 1670, and the strict
        # test had refused it. The steps of the derivatives stay inside the bounds in both searches,
        # and no point of the second lies outside them. A refusal of the arithmetic there leaves the
        # first result as it is. With no finite bound the second search would repeat the first, and
        # is not made.
        from .problem import Problem

        loose = Problem(
            problem.records,
            problem.model,
            problem.shared,
            problem.own,
            problem.start_shared,
            problem._start_own,
            problem.centre,
            problem.name,
            problem._bounds_shared,
            problem._bounds_own,
        )
        loose._walls = True
        try:
            other = fit(loose, shared0, own0, max_iter, tol)
        except (ValueError, ArithmeticError):
            return out
        inside = bool(
            np.all(other.shared >= lo_s)
            and np.all(other.shared <= hi_s)
            and all(
                np.all(other.own[k] >= box[k][0]) and np.all(other.own[k] <= box[k][1])
                for k in range(n_rec)
            )
        )
        if other.converged and inside and other.chi2 <= chi2 + ARITHMETIC * abs(chi2):
            other.finished_without_bounds = True
            return other
    return out


def _held(shared, g, lo, hi) -> np.ndarray:
    """Which shared parameters are held at a bound at this point: those that sit at a bound and
    whose chi square falls only beyond it. `g` is half of minus the slope of the chi square:
    positive where a larger value of the parameter lowers it."""
    return ((shared <= lo) & (g < 0.0)) | ((shared >= hi) & (g > 0.0))
