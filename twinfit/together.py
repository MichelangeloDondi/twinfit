"""The candidates of a turn together: the smallest set of them with which the curves are described.

A turn sets its candidates side by side, each alone on the model as it stands. While several effects
are missing that comparison can put a wrong one first: one false shape stands for a part of many. On
a line with four effects missing and nearly no noise, a cause that was not there took 99.4% of the
misfit alone and the right one 91.8%. So the same candidates are asked a second question. From the
model as it stands the search takes one term in, or two at once, since some do nothing alone, or one
out, or one or two in the place of another, whichever lowers chi square and the price of the
parameters most, `ln(samples) + 2` for each, and goes on until none of these lowers it. It begins at
the set of the turn before. Where that end leaves something above the noise it goes from the model
as it stands and from the first model too, and the best end counts: with two of ten effects in it a
model stood at a wrong size of one of them, and no right set was found from there. The terms of the
model can leave too. What it ends with:

    needed       in the set. Chi square rises without it by more than its parameter pays for, every
                 other one of the set in the model
    not needed   out of the set: the curves are described as well without it. A term of the model
                 comes to that when the cause that it stood for goes in
    same         out of the set, and it does here what one of the set does: with it in the place of
                 the other the criterion is as low, to `close`. The curves do not choose between the
                 two
    aside        nothing can be said: it moves no curve, or it reads the values of other terms by
                 their place. It can stand for any cause of the set, and the page says so

A candidate is kept to sizes of at most `most`, `FAR` times the one that the notes give its effect:
a shape at two hundred times its size is no evidence for the effect, and here it would hide what is
missing. One that ends there is `at_the_limit`.

Not needed is not absent. An effect that the curves do not ask for can stand in the values of the
model unseen: a rate came out as 0.9972 ± 0.00001 where the truth was 1, since another effect that
moves it did not show. So once nothing more is needed each of the others is let in beside the set,
and `values_with_it` gives the values that move with it, or whose uncertainty grows, by the values
that they then have. Which of them the physics asks for no curve says.

Where several effects are small more than one set does. `as_good` holds every set that the search
has fitted whose criterion lies within `close` of the best, the best first, and `margin`, for each
effect of the set, by how much the best one without it is worse. That holds for the sets that were
fitted, so each effect of a whole set is left out and the search made again without it, `tested`.
Where one of the set can be exchanged for others no name is needed by itself, and one of the group
can be: the search is made again without all of them, `one_of`. The curves do not choose among the
sets that are as good: the physics has to, and it may well prefer one that needs no fault of the
apparatus.

The criterion charges each size of a set, and that charge is no word of the curves: one absent cause
with the form of five true ones together is the smaller set, and it was called needed. So a cause is
singled out only where it passes two tests with the limit `close`, which grows with the number of
causes on the table. The best set without it is worse, where a set with up to `MORE` sizes more than
the best is compared by chi square alone, `apart`. And the whole table without it is worse than the
whole table, both fitted with every size inside its bounds, `_bounded`: among all the sets without a
cause that one describes the curves best, so it speaks for those too that the search never fitted.
`margin` is the smaller of the two differences. For effects that are linear in their sizes, with no
bounds and a normal noise of known size that is independent from sample to sample, the second
difference of a cause that is not there is a chi square of one degree of freedom at most, so that
any of n absent causes is singled out with a probability of at most 2 n Phi(-sqrt(c)), twice
`CHANCE`. A noise that neighboring samples share breaks this. Where the curves declare its
correlation the limit is as many times higher as the variance of a sum can be, `for_the_noise`, and
the bound holds again. Where the residuals show it the page of a turn warns of it and says which
causes pass a limit that grows with it, `noise_ratio`.
For a group the limit is that of as many degrees of freedom as it has causes, `limit`, and causes
that change the curves in the same way count once, `_ways`. A group that fails is in
`one_of_refused`.

The terms of a set act one after another, and two of them can give other curves in the other order:
a line broadened after it got an asymmetric tail is no line that gets the tail after it was
broadened. In the wrong order the two right causes left a misfit, and two absent ones were needed
beside them. So a set is fitted in each order that changes its curves, and the lowest chi square
counts, `in_order`. The whole table is treated alike, one term moved at a time. `ordered` gives the
order of the set where it matters.

`leaves` is what the set leaves above the noise, in chi square. The search takes in two causes at
once at most, and three can act together alone. So before it is said that an effect is missing all of
the causes are fitted at once, `whole_list`, and where these describe the curves the search goes on
from them. Where they do not, an effect that none of them holds is missing, any of them can stand for
a part of it, and `whole` is False.

A set that describes the curves can still be the wrong one: three effects that nearly cancel can look
like two others, and no step of the search leads from the two to the three. So the answer is compared
with every set of the causes, `looked_through`. Up to `ALL_FITTED` causes each set is fitted. With up
to `RANKED` every set is ranked at first order about the fit of all the causes together, and those
that promise the lowest criterion are fitted. A longer list has the answer of the search alone. Every
set that was fitted counts in `margin`, `one_of` and `as_good`, and if one of them is better than the
answer all this is read again from it. `every_set` says how far this went, and `sets_fitted` how many
sets were fitted to their end. `same` names only those causes that do as well by one exchange."""

from __future__ import annotations

import math
from dataclasses import replace
from itertools import combinations, permutations

import numpy as np

from .fit import derivatives, fall_promised, fit
from .matters import SMALL, _reads_the_others, above_the_noise, sums_vary

# a search of values has ended where a whole step promises less than this of chi square
ENOUGH = 0.1
# or less than this part of what the model still leaves above the noise: there no set is right yet,
# and which is better shows long before the last digit
FAR_OFF = 0.01
STEPS, ROUNDS = 10, 6  # of a search of values, and how often it goes on from where it stood
# as `compare.CLOSE`: two criteria closer than this are not told apart, where two causes are
# compared
CLOSE = 6.0
# the level from which the limit is taken, all the causes on the table together: a bound for sets of
# fixed sizes alone, as `close` says
CHANCE = 0.01
# the sizes that a set may have more than another and still be measured against it by chi square
# alone
MORE = 2
TESTS = 3  # how often a better set that a test has found takes the place of the answer
# the fit of a set in which one term has taken the place of another goes on so many times, each from
# where the last one stopped
FURTHER = 6
# the sets that are fitted at each step once one of them is better, the first by the fall of chi
# square that the first order promises, and three times as many where none is
TRIED = 4
# how often the noise is read again under the set, and the move of its median under which it has
# stayed
AGAIN, SAME_NOISE = 3, 0.03
# an uncertainty that grows by more than this when an effect is let in says that the value hangs on
# it
HANGS = 1.5
# of the search of sets, and of the model for each of the records, at most: a search that finds a
# whole set took 10,000 to 15,000 with eighteen candidates, and one in which something is missing
# says so long before its end
MOVES, CALLS = 60, 40000
ALIKE = 1e-10  # the square of the part of a change that is its own: under it two terms do the same
QUICK = 40  # steps of a quick search, at most
OFF = 3  # how often a search goes on from sizes that it had left at zero, where they have no slope
# two orders of a set are two models where their curves differ by more than this at the same sizes, in
# standard deviations of the noise in all, and the most orders that are fitted from one set
DIFFER, ORDERS = 0.3, 12
# up to so many causes each of their sets is fitted, and up to so many the sets are ranked at first
# order and so many of the best are fitted
ALL_FITTED, RANKED, FITTED = 6, 12, 12
PART = 0.2  # of the way to a chi square that has to be reached, which another order has to promise
# what is left to gain is read at first order: a fit is given up where this many times as much would
# not do
GIVE_UP = 5.0
# of the size where a candidate starts, at which its change is read: one that stands in the curves
# at a hundredth of its size bends away from what it does at the whole
SHARES = (1.0, 0.03)
# a bound of a size is read too where it lies within so many times the size where the term starts
AT_THE_END = 10.0
# and a term that would start beyond this part of the way to its bound starts where it begins
NEAR_THE_END = 0.7


def close(n: int) -> float:
    """How far apart two criteria have to stand to be told apart among `n` causes. The noise alone
    can put a wrong cause ahead of the right one with as many parameters. For two sets of fixed
    sizes and a normal noise of known size the probability that it stands more than c ahead is at
    most Phi(-sqrt(c)), with Phi the cumulative normal distribution: the difference of the two chi
    squares is spread about -d^2 with 2 d, and (c + d^2) / 2 d is least at d = sqrt(c). The program
    uses the c for which n Phi(-sqrt(c)) is `CHANCE`, 1 per cent, which is 10.8 for twenty causes,
    and never less than `CLOSE`. This bounds no choice between two fitted sets: with many sets
    compared the probability can be several times larger. It does bound the test of a cause against
    the whole table, as the head of this file says."""
    from scipy.stats import norm

    return max(CLOSE, float(norm.isf(CHANCE / max(n, 1))) ** 2)


def limit(near: float, causes: int) -> float:
    """The limit for a group of so many causes left out of the whole table: a chi square of as many
    degrees of freedom passes it as rarely as one of a single degree passes `near`."""
    from scipy.stats import chi2

    return float(chi2.isf(chi2.sf(near, 1), max(causes, 1)))


def apart(chi2: float, sizes: int, best: float, of_the_best: int, pays: float) -> float:
    """How much worse a set of so many sizes describes the curves than the best one: by the
    criterion, which charges `pays` for each size, but for up to `MORE` that it has more."""
    return chi2 - best + pays * (sizes - of_the_best - min(max(sizes - of_the_best, 0), MORE))


def within(term, most: float | None):
    """The same term, its parameter kept to sizes of at most `most`."""
    if most is None or not most > 0.0 or not math.isfinite(most):
        return term
    lo, hi = max(float(term.lower), -most), min(float(term.upper), most)
    return (
        replace(
            term,
            lower=lo,
            upper=hi,
            start=float(np.clip(term.start, lo + 0.01 * (hi - lo), hi - 0.01 * (hi - lo))),
        )
        if lo < hi
        else term
    )


def _searched(problem, shared, own) -> tuple:
    """The fit of the package from a start, gone on while a whole step still promises something, and
    whether it has ended."""
    got = fit(problem, shared, own, max_iter=STEPS)
    for _ in range(ROUNDS):
        if (
            got.converged
            or fall_promised(
                problem, np.asarray(got.shared, dtype=float), np.asarray(got.own, dtype=float)
            )
            < ENOUGH
        ):
            return got, True
        more = fit(problem, got.shared, got.own, max_iter=STEPS)
        if not more.chi2 <= got.chi2:
            break
        got = more
    return got, bool(got.converged)


def begins_at(problem, shared, own, term, target: float) -> float:
    """The size at which the change that a term makes is read, and from which its search begins: the
    start that the term gives. A term that is linear in its parameter may start at zero, where it
    changes nothing, and seven of the terms of the package do. For such a term it is the size at
    which it moves these curves by `target` standard deviations of their noise in all. A term that
    moves no curve here, as one that acts through another, keeps a size of one, or of half its
    bound."""
    if float(term.start) != 0.0:
        return float(term.start)
    way = 1.0 if float(term.upper) > 0.0 else -1.0
    end = abs(float(term.upper if way > 0.0 else term.lower))
    first = v = min(1.0, 0.5 * end)
    try:
        larger = term.extend(problem)
        stood = [
            np.asarray(problem.predict(k, shared, own[k]), dtype=float)
            for k in range(len(problem.records))
        ]
    except (ValueError, ArithmeticError):
        return way * first

    def moves(size: float) -> float:
        at, whole = np.append(shared, way * size), 0.0
        try:
            with np.errstate(all="ignore"):
                for k, rec in enumerate(problem.records):
                    d = (np.asarray(larger.predict(k, at, own[k]), dtype=float) - stood[k]) / rec.sd
                    whole += float(d @ d)
        except (ValueError, ArithmeticError):
            return math.inf
        return math.sqrt(whole) if math.isfinite(whole) else math.inf

    low, high = 0.0, end  # it moves them by less than the target below `low`, and by more at `high`
    for _ in range(60):
        does = moves(v)
        if does == 0.0:
            return way * first
        if abs(does / target - 1.0) < 0.1:
            break
        low, high = (v, high) if does < target else (low, v)
        new = v * float(np.clip(target / does, 1e-3, 1e3)) if math.isfinite(does) else 0.1 * v
        if not low < new < high:
            new = 0.5 * (low + high) if math.isfinite(high) else 10.0 * v
        if abs(new - v) < 1e-9 * v:
            break
        v = new
    return way * v


class _Point:
    """Where a quick search stopped: the values, chi square, the degrees of freedom, whether it has
    ended, the calls of the model that it took, and by how much its last step still promised to
    lower chi square."""

    def __init__(
        self,
        shared,
        own,
        chi2: float,
        dof: int,
        converged: bool,
        calls: int,
        promised: float = math.inf,
    ):
        self.promised = promised
        self.shared, self.own, self.chi2, self.dof, self.converged, self.calls = (
            shared,
            own,
            chi2,
            dof,
            converged,
            calls,
        )


def _quick(problem, shared, own, beat: float = math.inf) -> _Point:
    """A plain damped search with the values kept in their bounds, to compare sets of terms: the
    values at a bound toward which chi square falls are held for the step. It has none of the care
    of `fit` and gives no uncertainty, at a tenth of its time. It ends where a whole step promises
    less than `ENOUGH`, or than `FAR_OFF` of what the model leaves above the noise, since far from
    the noise no set is right yet and which is better shows long before the last digit. It is given
    up where chi square stands above `beat` by more than `GIVE_UP` times what a whole step
    promises."""
    count, shared, own = (
        range(len(problem.records)),
        np.array(shared, dtype=float),
        np.array(own, dtype=float),
    )
    lo, hi = (
        (
            np.asarray(problem.bounds_shared[0], dtype=float),
            np.asarray(problem.bounds_shared[1], dtype=float),
        )
        if problem.bounded
        else (np.full(shared.size, -np.inf), np.full(shared.size, np.inf))
    )
    dof = problem.samples - shared.size - own.size

    def left(s, o) -> float:
        try:
            with np.errstate(all="ignore"):
                v = sum(float(np.sum(problem.whitened(k, s, o[k]) ** 2)) for k in count)
        except (ValueError, ArithmeticError):
            return math.inf
        return v if math.isfinite(v) else math.inf

    shared = np.clip(shared, lo, hi)
    chi2, damp, ended, calls, all_ = (
        left(shared, own),
        1e-4,
        False,
        len(problem.records),
        (2 * (shared.size + own.shape[1]) + 1) * len(problem.records),
    )
    for _ in range(QUICK):
        parts, calls = [derivatives(problem, k, shared, own[k]) for k in count], calls + all_
        r, A, _ = _reduced(parts)
        g = A.T @ r
        free = np.flatnonzero(
            ~((shared <= lo) & (g <= 0.0) | (shared >= hi) & (g >= 0.0))
            & (np.linalg.norm(A, axis=0) > 0.0)
        )
        size = np.linalg.norm(A[:, free], axis=0)
        U, s, Vt = (
            np.linalg.svd(A[:, free] / size, full_matrices=False)
            if free.size
            else (np.zeros((r.size, 0)), np.zeros(0), np.zeros((0, 0)))
        )
        keep = s > 1e-9 * s[0] if s.size else np.zeros(0, dtype=bool)
        along = U[:, keep].T @ r
        # what the values of each record alone still promise
        inner = sum(
            float(np.sum((B @ np.linalg.lstsq(B, res, rcond=1e-10)[0]) ** 2))
            for res, _, B in parts
            if B.shape[1]
        )
        promised = float(along @ along) + inner
        if promised < max(
            ENOUGH, FAR_OFF * max(chi2 - dof - 6.0 * math.sqrt(2.0 * max(dof, 1)), 0.0)
        ):
            ended = True
            break
        if chi2 - GIVE_UP * promised > beat:
            break
        for _ in range(8):
            step = np.zeros(shared.size)
            if keep.any():
                step[free] = (Vt[keep].T @ (along * s[keep] / (s[keep] ** 2 + damp))) / size
            new = np.clip(shared + step, lo, hi)
            moved = new - shared
            o = np.array(
                [
                    own[k]
                    + (np.linalg.lstsq(B, res - a @ moved, rcond=1e-10)[0] if B.shape[1] else 0.0)
                    for k, (res, a, B) in enumerate(parts)
                ]
            )
            there, calls = left(new, o), calls + len(problem.records)
            if there < chi2:
                break
            damp = min(damp * 10.0, 1e8)
        else:
            ended = promised < 1.0
            break
        shared, own, chi2, damp = new, o, there, max(damp / 10.0, 1e-9)
    return _Point(shared, own, chi2, dof, ended, calls)


def _bounded(problem, shared, own, sure=None) -> _Point:
    """The least chi square of a model with every size inside its bounds, for a table of causes of
    which many do nearly the same. Each step solves the linear problem inside the bounds, so that
    neither a direction in which nothing changes nor a size at its bound stops the search. Where
    the whole step does not bring half of what it promises, shorter steps are tried and damped
    ones, which hold back the sizes that the curves hardly determine, and the best is taken. The
    search ends where a whole step promises less than `ENOUGH`, or where ten steps have brought
    less than that and little is promised. `sure`, of chi square and what is promised, stops it
    where nothing can turn the answer any more."""
    from scipy.optimize import lsq_linear

    count, own = range(len(problem.records)), np.array(own, dtype=float)
    lo, hi = (
        (np.asarray(b, dtype=float) for b in problem.bounds_shared)
        if problem.bounded
        else (np.full(len(shared), -np.inf), np.full(len(shared), np.inf))
    )
    dof = problem.samples - len(shared) - own.size

    def left(s, o) -> float:
        try:
            with np.errstate(all="ignore"):
                v = sum(float(np.sum(problem.whitened(k, s, o[k]) ** 2)) for k in count)
        except (ValueError, ArithmeticError):
            return math.inf
        return v if math.isfinite(v) else math.inf

    shared = np.clip(np.array(shared, dtype=float), lo, hi)
    chi2, ended, calls = left(shared, own), False, len(problem.records)
    promised, path = math.inf, []
    for _ in range(3 * QUICK):
        try:
            parts = [derivatives(problem, k, shared, own[k]) for k in count]
        except (ValueError, ArithmeticError):
            break
        calls += (2 * (shared.size + own.shape[1]) + 1) * len(problem.records)
        r, A, _ = _reduced(parts)
        size = np.linalg.norm(A, axis=0)
        use = np.flatnonzero(np.isfinite(size) & (size > 0.0) & (hi > lo))
        box = (
            np.minimum((lo - shared)[use] * size[use], 0.0),
            np.maximum((hi - shared)[use] * size[use], 1e-300),
        )
        Q, R = np.linalg.qr(A[:, use] / size[use])
        c = Q.T @ r
        # what the values of each record alone still promise
        inner = sum(
            float(np.sum((B @ np.linalg.lstsq(B, res, rcond=1e-10)[0]) ** 2))
            for res, _, B in parts
            if B.shape[1]
        )

        def step_of(mu: float) -> np.ndarray:
            """The step in the bounds with this damping, for sizes in units of what each does to the
            curves. The solver's own limit is one iteration for each size, and many tables need
            twice as many."""
            if not use.size:
                return np.zeros(0)
            M, v = (
                (R, c)
                if not mu
                else (
                    np.vstack([R, math.sqrt(mu) * np.eye(use.size)]),
                    np.concatenate([c, np.zeros(use.size)]),
                )
            )
            return lsq_linear(M, v, box, method="bvls", tol=1e-9, max_iter=1000).x

        def there_with(got: np.ndarray, part: float) -> tuple:
            whole = np.zeros(shared.size)
            whole[use] = got / size[use]
            new = np.clip(shared + part * whole, lo, hi)
            o = np.array(
                [
                    own[k]
                    + (
                        np.linalg.lstsq(B, res - a @ (new - shared), rcond=1e-10)[0]
                        if B.shape[1]
                        else 0.0
                    )
                    for k, (res, a, B) in enumerate(parts)
                ]
            )
            return left(new, o), new, o

        got = step_of(0.0)
        promised = float(c @ c) - float(np.sum((c - R @ got) ** 2)) + inner
        path.append(chi2)
        creeps = len(path) > 10 and path[-11] - chi2 < ENOUGH
        if promised < ENOUGH or creeps and promised < 1.0:
            ended = True
            break
        if sure is not None and sure(chi2, promised):
            break
        best = there_with(got, 1.0)
        tried = 1
        if chi2 - best[0] < 0.5 * promised:
            tries = [(got, part) for part in (0.5, 0.25, 0.1, 0.03, 0.01, 0.003)]
            tries += [(step_of(10.0**e), 1.0) for e in range(-7, 1)]
            best = min([best] + [there_with(*q) for q in tries], key=lambda q: q[0])
            tried += len(tries)
            if chi2 - best[0] < 0.01 * promised:
                # a valley that bends within a small part of the step
                tries = [(step_of(10.0**e), 1.0) for e in range(1, 9)]
                best = min([best] + [there_with(*q) for q in tries], key=lambda q: q[0])
                tried += len(tries)
        calls += tried * len(problem.records)
        if not best[0] < chi2 - 1e-6:
            ended = promised < 1.0
            break
        chi2, shared, own = best
    return _Point(shared, own, chi2, dof, ended, calls, promised)


def _off_zero(problem, point: _Point, begins: np.ndarray) -> np.ndarray | None:
    """The values from which a search has to go on that ended with sizes at zero, and nothing where
    none of these sizes would lower chi square by `ENOUGH`. An effect that grows with the square of
    its size has no slope at zero, so `_bounded` cannot see what it would bring. Its change is read
    here at its size in `begins`, and it is as large as the linear problem asks at the geometric mean
    of the two sizes. `begins`: one number for each shared value, not finite for those of the first
    model."""
    from scipy.optimize import lsq_linear

    count, shared, own = range(len(problem.records)), np.asarray(point.shared), point.own
    lo, hi = (
        (np.asarray(b, dtype=float) for b in problem.bounds_shared)
        if problem.bounded
        else (np.full(shared.size, -np.inf), np.full(shared.size, np.inf))
    )
    stands = [
        j
        for j, b in enumerate(begins)
        if np.isfinite(b) and (shared[j] == 0.0 or shared[j] <= lo[j])
    ]
    if not stands:
        return None
    parts, flat = [list(derivatives(problem, k, shared, own[k])) for k in count], []
    for j in stands:
        at, away = shared.copy(), float(begins[j]) - float(shared[j])
        at[j] = begins[j]
        try:
            with np.errstate(all="ignore"):
                change = [parts[k][0] - problem.whitened(k, at, own[k]) for k in count]
        except (ValueError, ArithmeticError):
            continue
        does = math.sqrt(sum(float(d @ d) for d in change))
        slope = math.sqrt(sum(float(np.sum(p[1][:, j] ** 2)) for p in parts)) * abs(away)
        if not math.isfinite(does) or not away or slope > 0.5 * does:
            continue  # nothing, or an effect whose slope `_bounded` has read
        for p, d in zip(parts, change):
            p[1] = p[1].copy()
            p[1][:, j] = d / away
        flat.append(j)
    if not flat:
        return None
    r, A, _ = _reduced([tuple(p) for p in parts])
    size = np.linalg.norm(A, axis=0)
    use = np.flatnonzero(np.isfinite(size) & (size > 0.0) & (hi > lo))
    box = (
        np.minimum((lo - shared)[use] * size[use], 0.0),
        np.maximum((hi - shared)[use] * size[use], 1e-300),
    )
    M = A[:, use] / size[use]
    got = lsq_linear(M, r, box, method="bvls", tol=1e-9, max_iter=1000).x
    if float(r @ r) - float(np.sum((r - M @ got) ** 2)) < ENOUGH:
        return None
    new = shared.copy()
    for i, j in enumerate(use):
        away = float(begins[j]) - float(shared[j])
        if j in flat and got[i] * away > 0.0:
            v = math.sqrt(got[i] / size[j] * away)
            new[j] = float(np.clip(shared[j] + math.copysign(v, away), lo[j], hi[j]))
    return None if np.array_equal(new, shared) else new


class _Set:
    """A model of the search: the terms that it holds, by their keys, its fit, and whether that
    ended."""

    def __init__(self, keys: tuple, problem, got, ended: bool):
        # `got`: a `Fit`, or a `_Point` of a quick search
        self.keys, self.problem, self.got, self.ended = keys, problem, got, ended

    def value(self, k) -> float:
        return float(self.got.shared[len(self.got.shared) - len(self.keys) + self.keys.index(k)])


def _held(s: _Set, slope: np.ndarray) -> list:
    """The places of the sizes that stand at a bound beyond which chi square would fall. `slope`: by
    how much it falls where each grows."""
    if not s.problem.bounded:
        return []
    at = np.asarray(s.got.shared, dtype=float)
    lo, hi = (np.asarray(b, dtype=float) for b in s.problem.bounds_shared)
    near = 1e-6 * np.where(np.isfinite(hi - lo), hi - lo, 0.0)
    out = (at <= lo + near) & (slope < 0.0) | (at >= hi - near) & (slope > 0.0)
    return [int(j) for j in np.flatnonzero(out)]


def _counts(v: _Set | None, w: _Set | None) -> bool:
    """Whether of two fits of one set the first counts: the lower one, and of two that stand as low
    the one that has ended."""
    return v is not None and (
        w is None
        or v.got.chi2 < w.got.chi2 - (1.0 if w.ended and not v.ended else 0.0)
        or v.ended
        and not w.ended
        and v.got.chi2 < w.got.chi2 + 1.0
    )


class _Search:
    def __init__(self, first, terms: dict, pays: float):
        self.first, self.terms, self.pays, self.fits, self.calls, self.kept, self.given_up = (
            first,
            terms,
            pays,
            0,
            0,
            {},
            {},
        )
        self.begins: dict = {}  # {key: the size from which the search of a term begins}
        self.stand: tuple = ()  # the values of the first model and the own ones, for `commute`
        self.fixed: set = set()  # the terms that read others by their place, which keep their own
        self.same: dict = {}  # {what was asked: whether two orders of terms give the same curves}
        self.alone: np.ndarray | None = None  # the curves of the first model, for the same question

    def off_zero(self, k, size: float, share: float = 1.0) -> float:
        """The size from which a search begins, for a term that stands at `size`. An effect that grows
        with the square of its size, as a width that adds in quadrature, has no slope at zero, so a
        search that begins there never leaves it. A term at zero, or at its lower bound, therefore
        begins at the size of `begins_at`, or at this share of it."""
        away = float(size) != 0.0 and float(size) > float(self.terms[k].lower)
        return float(size) if away or k not in self.begins else share * self.begins[k]

    def built(self, keys: tuple):
        problem = self.first
        for k in keys:
            problem = self.terms[k].extend(problem)
        return problem

    def curves(self, problem, shared, own) -> np.ndarray | None:
        """The curves in standard deviations of the noise, None where they cannot be calculated."""
        self.calls += len(problem.records)
        try:
            with np.errstate(all="ignore"):
                y = np.concatenate(
                    [
                        np.asarray(problem.predict(i, shared, own[i]), dtype=float) / rec.sd
                        for i, rec in enumerate(problem.records)
                    ]
                )
        except (ValueError, ArithmeticError):
            return None
        return y if np.all(np.isfinite(y)) else None

    def elsewhere(self, k, share: float) -> float:
        """Another size of a term than the one where it begins, inside its bounds."""
        begins, lower, upper = (
            float(v) for v in (self.begins[k], self.terms[k].lower, self.terms[k].upper)
        )
        size = min(max(share * begins, lower), upper)
        if size != begins:
            return size
        return 0.5 * (begins + upper) if math.isfinite(upper) else 2.0 * begins

    def alike(self, name, before: tuple, one: tuple, other: tuple) -> bool:
        """Whether two orders of the same terms, after those `before` them, give the same curves:
        at the sizes where they begin and at others, since two orders can agree at one pair of sizes
        by coincidence. Curves that cannot be calculated say nothing, and the orders are then told
        apart. Read once for each `name`."""
        if name not in self.same:
            base, own = self.stand
            shares = {k: 0.4 + 0.5 * n / len(before + one) for n, k in enumerate(before + one)}
            self.same[name] = True
            for sizes in (
                {k: self.begins[k] for k in shares},
                {k: self.elsewhere(k, v) for k, v in shares.items()},
            ):
                a, b = (
                    self.curves(self.built(o), np.append(base, [sizes[k] for k in o]), own)
                    for o in (before + one, before + other)
                )
                if before or self.alone is None:
                    at = np.append(base, [sizes[k] for k in before])
                    stood = self.curves(self.built(before), at, own)
                    self.alone = self.alone if before else stood
                else:
                    stood = self.alone
                if (
                    a is None
                    or b is None
                    or stood is None
                    or float(np.linalg.norm(a - b))
                    > 1e-6 * max(float(np.linalg.norm(a - stood)), float(np.linalg.norm(b - stood)))
                ):
                    self.same[name] = False
                    break
        return self.same[name]

    def commute(self, k, q, of: tuple = ()) -> bool:
        """Whether two terms of a set give the same curves in both orders: on the first model, and
        after the others of the set. Two can do nothing on the first model, or the same in both
        orders, and differ after a third one, as a width and a saturation of a line that another term
        adds. The second question is asked where the set as a whole says so, `turned_round`."""
        pair, rest = frozenset((k, q)), tuple(p for p in of if p not in (k, q))
        if not self.alike(pair, (), (k, q), (q, k)):
            return False
        if not rest or self.turned_round(of):
            return True
        return self.alike((pair, frozenset(rest)), rest, (k, q), (q, k))

    def turned_round(self, of: tuple) -> bool:
        """Whether a set gives the same curves where the terms that commute on the first model stand
        the other way round, as many as can, and the others keep their order. One look at the whole
        set takes the place of one at each pair."""
        name = ("turned round", frozenset(of))
        if name not in self.same:
            left, turned = list(of), []
            while left:
                k = next(
                    k
                    for n, k in reversed(list(enumerate(left)))
                    if all(self.alike(frozenset((k, q)), (), (q, k), (k, q)) for q in left[:n])
                )
                left.remove(k)
                turned.append(k)
            self.same[name] = tuple(turned) == tuple(of) or self.alike(
                ("order", frozenset(of)), (), tuple(of), tuple(turned)
            )
        return self.same[name]

    def orders(self, keys: tuple) -> list:
        """The other orders of a set that can change its curves: every one of up to four terms, and
        of more than that each term moved to another place."""
        if len(keys) < 2 or not self.stand or self.fixed & set(keys):
            return []
        moves = [k for k in keys if any(q != k and not self.commute(k, q, keys) for q in keys)]
        if not moves:
            return []
        rest = [k for k in keys if k not in moves]
        if len(moves) <= 4:
            tried = permutations(moves)
        else:
            tried = (
                [*[q for q in moves if q != k][:i], k, *[q for q in moves if q != k][i:]]
                for k in moves
                for i in range(len(moves))
            )
        out, seen = [], {self.mark(keys)}
        for order in tried:
            order = tuple([*order, *rest])
            if self.mark(order) not in seen:
                seen.add(self.mark(order))
                out.append(order)
        return out

    def mark(self, keys: tuple) -> frozenset:
        """What tells two orders apart: which term comes first of every two that do not commute."""
        return frozenset(
            (k, q)
            for i, k in enumerate(keys)
            for q in keys[i + 1 :]
            if not self.commute(k, q, keys)
        )

    def matters(self, s: _Set) -> bool:
        """Whether another order of the terms gives other curves at the sizes of this set."""
        n0, stood = len(s.got.shared) - len(s.keys), None
        for keys in self.orders(s.keys):
            stood = self.curves(s.problem, s.got.shared, s.got.own) if stood is None else stood
            at = np.append(s.got.shared[:n0], [s.value(k) for k in keys])
            there = self.curves(self.built(keys), at, s.got.own)
            if stood is None or there is None:
                continue
            if float(np.linalg.norm(there - stood)) > 1.0:
                return True
        return False

    def in_order(self, s: _Set, again, goal: float = math.inf) -> _Set:
        """The same terms in the order that describes the curves best. `again`, of a set and the
        values in another order: the fit from there, or None. What an order can reach is read from its
        curves at the same sizes and from the derivatives of the order that was fitted, and it is
        fitted where that is lower. `goal`: the chi square that has to be reached. Where a set stands
        above it an order has to promise a part of the way, `PART`."""
        n0, count = len(s.got.shared) - len(s.keys), range(len(s.problem.records))
        seen = {self.mark(s.keys)} if len(s.keys) > 1 else set()
        for _ in range(TESTS):
            others = [keys for keys in self.orders(s.keys) if self.mark(keys) not in seen]
            stood = self.curves(s.problem, s.got.shared, s.got.own) if others else None
            if stood is None:
                return s
            try:
                parts = [derivatives(s.problem, i, s.got.shared, s.got.own[i]) for i in count]
            except (ValueError, ArithmeticError):
                return s
            self.calls += (2 * (len(s.got.shared) + len(s.got.own[0])) + 1) * len(parts)
            r, A, bases = _reduced(parts)
            u, cuts = _span(A), np.cumsum([0] + [rec.x.size for rec in s.problem.records])

            def reaches(d) -> float:
                """The least chi square of the linear problem with this change of the curves."""
                left = r - np.concatenate(
                    [d[a:b] - v @ (v.T @ d[a:b]) for a, b, v in zip(cuts, cuts[1:], bases)]  # noqa: B023
                )
                return float(left @ left) - float(np.sum((u.T @ left) ** 2))  # noqa: B023

            now, found = reaches(0.0 * stood), []
            least = now - max(ENOUGH, PART * (now - goal))
            for keys in others:
                problem = self.built(keys)
                at = np.append(s.got.shared[:n0], [s.value(k) for k in keys])
                there = self.curves(problem, at, s.got.own)
                if there is None or float(np.linalg.norm(there - stood)) <= DIFFER:
                    continue
                can = reaches(there - stood)
                if can < least:
                    found.append((can, keys, problem, at))
            best = None
            for _, keys, problem, at in sorted(found, key=lambda f: f[0])[:ORDERS]:
                seen.add(self.mark(keys))
                v = again(keys, problem, at, s.got.own)
                w = best or s
                if (
                    v is not None
                    and _counts(v, w)
                    and (v.got.chi2 < w.got.chi2 - ENOUGH or v.ended and not w.ended)
                ):
                    best = v
            if best is None:
                return s
            s = best
        return s

    def fitted(
        self,
        keys: tuple,
        base,
        values: dict,
        own,
        beat: float = math.inf,
        whole: bool = False,
        order: bool = True,
    ) -> _Set | None:
        """The model of these terms fitted from the values of the first model `base` and those of
        the terms. `beat`: the criterion that it has to reach. `whole`: by the fit of the package,
        which gives the uncertainties. `order`: in the order that describes the curves best, where
        the terms do not commute."""
        problem, start = (
            self.built(keys),
            np.append(
                np.asarray(base, dtype=float),
                [values[k] if whole else self.off_zero(k, values[k]) for k in keys],
            ),
        )
        limit_ = beat - self.pays * len(keys)

        def quick(keys, problem, start, own) -> _Set | None:
            if problem.bounded:
                start = np.clip(start, problem.bounds_shared[0], problem.bounds_shared[1])
            self.fits += 1
            try:
                point = _quick(problem, start, own, limit_)
                self.calls += point.calls
                return (
                    _Set(keys, problem, *_searched(problem, point.shared, point.own))
                    if whole
                    else _Set(keys, problem, point, point.converged)
                )
            except (ValueError, ArithmeticError, np.linalg.LinAlgError):
                return None

        got = quick(keys, problem, start, own)
        return got if got is None or whole or not order else self.in_order(got, quick)

    def criterion(self, s: _Set) -> float:
        return float(s.got.chi2) + self.pays * len(s.keys)


def _ranked(
    b: np.ndarray, D: np.ndarray, box: list, charge: list, slack: float, goal: float = math.inf
) -> list:
    """The sets of columns that describe `b` with the lowest criterion: [(its chi square, the
    columns)], the lowest criterion first. `box`: the bounds of the multiple of each column.
    `charge`: what the criterion adds to chi square for each number of columns, never less for more
    of them. `slack`: how much worse than the best a set can be, and `goal`: a criterion that it has
    to reach. Chi square never falls when a column is left out, so a set is passed over with all that
    it holds where it is too high already (branch and bound, a selection of variables). A set that
    holds a better one and something needless beside it is left out."""
    from scipy.optimize import lsq_linear

    small = np.linalg.qr(np.column_stack([D, b]), mode="r")
    D, b = small[:, :-1], small[:, -1]

    def free_of_bounds(s: list) -> tuple:
        """The least chi square with these columns, and by how much it rises without each."""
        if not s:
            return float(b @ b), np.zeros(0)
        inverse = np.linalg.pinv(D[:, s], rcond=1e-10)
        x, square = inverse @ b, np.sum(inverse**2, axis=1)
        left = b - D[:, s] @ x
        return float(left @ left), np.where(square > 0.0, x**2 / np.maximum(square, 1e-300), 0.0)

    def inside(s: list) -> float:
        """The least chi square with every multiple inside its bounds."""
        if not s:
            return float(b @ b)
        lo, hi = np.array([box[k] for k in s], dtype=float).T
        x = np.linalg.pinv(D[:, s], rcond=1e-10) @ b
        if np.any(x < lo) or np.any(x > hi):
            x = lsq_linear(D[:, s], b, bounds=(lo, hi), method="bvls").x
        left = b - D[:, s] @ x
        return float(left @ left)

    found, best = {}, goal
    stack = [((), tuple(j for j in range(D.shape[1]) if box[j][0] < box[j][1]), None)]
    while stack:
        held, still_open, known = stack.pop()
        s = sorted(held + still_open)
        chi2, rises = known or free_of_bounds(s)
        if chi2 + charge[len(held)] > best + slack:
            continue
        if known is None and chi2 + charge[len(s)] <= best + slack:
            found[tuple(s)] = chi2
            if chi2 + charge[len(s)] < best:
                best = min(best, inside(s) + charge[len(s)])
        if still_open:
            # without the one that is missed most, and with it
            k = max(still_open, key=lambda k: rises[s.index(k)])  # noqa: B023
            rest = tuple(q for q in still_open if q != k)
            stack.append((held, rest, None))
            stack.append(((*held, k), rest, (chi2, rises)))
    ranked = []
    for v, s in sorted((v + charge[len(s)], s) for s, v in found.items()):
        if v > best + slack:
            break
        if not any(set(q) < set(s) and c <= v for c, _, q in ranked):
            chi2 = inside(list(s))
            ranked.append((chi2 + charge[len(s)], chi2, s))
            best = min(best, ranked[-1][0])
    return [(v, s) for c, v, s in sorted(ranked) if c <= best + slack]


def _by_the_package(look: _Search, now: _Set, n0: int) -> _Set:
    """A set by the fit of the package, which gives the uncertainties. That fit refuses a term that
    moves no curve where it stands, as one that acts through another does once that other has come
    to nothing, and far from the noise such a term can stay in the best set: the first turn on a
    curve of ten effects ended with that word in the place of an answer. The set goes without it.
    Where the fit refuses all the same the values stand, with no uncertainty. `n0`: the shared
    values of the first model."""
    moves = np.vstack(
        [
            derivatives(now.problem, k, now.got.shared, now.got.own[k])[1]
            for k in range(len(now.problem.records))
        ]
    )
    less = tuple(k for j, k in enumerate(now.keys) if np.any(moves[:, n0 + j]))
    if len(less) < len(now.keys):
        got = look.fitted(less, now.got.shared[:n0], {k: now.value(k) for k in less}, now.got.own)
        now = got if got is not None and got.got.chi2 <= now.got.chi2 + 1.0 else now
    end = look.fitted(
        now.keys, now.got.shared[:n0], {k: now.value(k) for k in now.keys}, now.got.own, whole=True
    )
    if end is not None and end.got.chi2 <= now.got.chi2 + 1.0:
        return end
    try:
        return _Set(
            now.keys, now.problem, _searched(now.problem, now.got.shared, now.got.own)[0], False
        )
    except (ValueError, ArithmeticError, np.linalg.LinAlgError):
        now.got.sd = np.full(len(now.got.shared), np.nan)
        return _Set(now.keys, now.problem, now.got, False)


def _reduced(parts: list) -> tuple:
    """The residual and the columns of the shared values, over all the records, with what the values
    of each record can follow taken out, and the bases that take it out."""
    r, A, bases = [], [], []
    for res, a, b in parts:
        q = np.linalg.svd(b, full_matrices=False) if b.shape[1] else None
        u = (
            q[0][:, q[1] > 1e-10 * q[1][0]]
            if q is not None and q[1][0] > 0
            else np.zeros((res.size, 0))
        )
        r.append(res - u @ (u.T @ res)), A.append(a - u @ (u.T @ a)), bases.append(u)
    return np.concatenate(r), np.vstack(A), bases


def _span(A: np.ndarray) -> np.ndarray:
    """An orthonormal basis of what the columns span, each scaled to one length."""
    size = np.linalg.norm(A, axis=0)
    if not A.shape[1] or not np.any(size > 0):
        return np.zeros((A.shape[0], 0))
    u, s, _ = np.linalg.svd(A[:, size > 0] / size[size > 0], full_matrices=False)
    return u[:, s > 1e-9 * s[0]]


def _ways(A: np.ndarray) -> int:
    """In how many ways these causes change the curves, from the derivatives by their sizes: two
    that do the same count once, and one that does nothing where it stands counts too."""
    size = np.linalg.norm(A, axis=0)
    s = np.linalg.svd(A[:, size > 0.0] / size[size > 0.0], compute_uv=False)
    return int(np.sum(size == 0.0)) + int(np.sum(s > 1e-3 * s[0]) if s.size else 0)


def _with_its_noise(problem, got):
    """The problem with the noise of each record read from what a fit leaves."""
    from .noise import from_residuals

    curves = [
        np.asarray(problem.predict(k, got.shared, got.own[k]), dtype=float)
        for k in range(len(problem.records))
    ]
    return problem.with_records(
        [
            replace(rec, sd=sd)
            for rec, sd in zip(
                problem.records,
                from_residuals([rec.y - c for rec, c in zip(problem.records, curves)], curves),
            )
        ]
    )


def smallest_set(
    first,
    terms: list,
    whole,
    result,
    offered: list,
    most: dict | None = None,
    read_again: bool = False,
    begin: tuple | None = None,
    left: float | None = None,
    known: dict | None = None,
    seeds: list | None = None,
    alone: dict | None = None,
    correlation_read: bool = False,
) -> dict:
    """`first`: the model before its first term. `terms`: the terms of the model `whole`, whose fit
    is `result`, in their order, none of them held. `offered`: (key, term) of the candidates.
    `most`: {key: the largest size of its parameter}. Rows for the terms of the model, their key the
    place, and for the candidates. `read_again`: the noise of the records was read from what the
    model leaves. A poor model leaves more than the noise, so it is read again under the set, and
    the search goes on from there, up to `AGAIN` times while it moves: with the noise of a poor
    model a set without one of its effects passed for whole. `begin`: the set of the turn before,
    its keys, the values of the first model and of its terms, and the own ones: the search starts
    there, and elsewhere only where that end leaves something. `left`: what `begin` left above the
    noise where the same terms had been offered. Where its end leaves about that much still, the
    search from elsewhere has been made and is not made again. `known`: {the keys of a set: {an
    effect of it: by how much the best set without it was worse}}, what was put to the test before
    with the same terms offered, and `seeds`: (keys, sizes) of the sets that did as well then.
    `alone`: {key: the size of a candidate where it was fitted alone}. Its change is read there too,
    since a term that is not linear can start too far from its size to be recognized.
    `correlation_read`: the correlation of the noise was read from what a model leaves. It is read
    again under the set, since a model that lacks an effect leaves residuals that correlate."""
    out = _smallest_set(
        first,
        terms,
        whole,
        result,
        offered,
        most,
        start=begin,
        left=left,
        known=known,
        seeds=seeds,
        say=not read_again,
        alone=alone,
    )
    # also where the set leaves something: the law that a model far off leaves came out 56 times too
    # large on a line and too small on its flanks, and under it the true curve itself left as much
    # above the noise as the right set
    for _ in range(AGAIN if read_again else 0):
        end, was = out["_set"], whole
        try:
            quieter = _with_its_noise(end.problem, end.got)
        except (ValueError, ArithmeticError, np.linalg.LinAlgError):
            break
        # anywhere on the curves but for a fiftieth of the samples: a law can stay far from a line
        # and move on it
        moved = max(
            float(np.quantile(np.abs(np.log(np.asarray(a.sd) / np.asarray(b.sd))), 0.98))
            for a, b in zip(quieter.records, was.records)
        )
        if moved < SAME_NOISE:  # it stands still, and all that was fitted has it
            break
        whole = whole.with_records(quieter.records)
        try:
            result, ended = _searched(
                whole, np.asarray(result.shared, dtype=float), np.asarray(result.own, dtype=float)
            )
        except (ValueError, ArithmeticError, np.linalg.LinAlgError):
            break
        out = _smallest_set(
            first,
            terms,
            whole,
            result,
            offered,
            most,
            start=(end.keys, end.got.shared, end.got.own),
            there_alone=out["whole"],
            say=False,
            alone=alone,
        )
    if read_again and out["whole"]:  # the noise stands still: what each effect of the set is worth
        end = out["_set"]
        out = _smallest_set(
            first,
            terms,
            whole,
            result,
            offered,
            most,
            start=(end.keys, end.got.shared, end.got.own),
            there_alone=True,
            known=known,
            seeds=seeds,
            alone=alone,
        )
    for _ in range(TESTS):
        if not out["_better"]:
            break
        out = _smallest_set(
            first,
            terms,
            whole,
            result,
            offered,
            most,
            start=out["_better"],
            there_alone=True,
            known=known,
            seeds=seeds,
            alone=alone,
            kept=out["_kept"],
        )
    end = out["_set"]
    if correlation_read and out["whole"]:
        from .twin import correlated

        end = _Set(end.keys, correlated(end.problem, end.got), end.got, end.ended)
    out.update(_shared_noise(end, out["whole"], correlation_read))
    phi = max(float(rec.correlation or 0.0) for rec in end.problem.records)
    _with_the_limit_of_the_noise(
        out, sums_vary(end.problem), known=not (correlation_read and phi >= STRONG)
    )
    return {k: v for k, v in out.items() if not k.startswith("_")}


def _with_the_limit_of_the_noise(out: dict, times: float, known: bool = True) -> None:
    """The answers of a search at a limit that is `times` as high as for independent samples, which
    a correlation of the noise that the curves declare asks. What passes the lower limit alone stays
    in the set and is not called needed. `known`: whether the limit is known. A strong correlation
    that was read from the residuals is read too small, and nothing is then called needed."""
    out["for_the_noise"], out["limit_is_known"] = times, known
    out["close"] *= times
    for row in out["rows"].values():  # `state` says only which causes are in the best set
        row["called_needed"] = bool(
            out["whole"]
            and known
            and row.get("tested")
            and row.get("margin") is not None
            and row["margin"] >= out["close"]
        )
    if times <= 1.0:
        return
    out["noise_ratio"] = max(out["noise_ratio"] / times, 1.0)
    groups = [dict(g, holds_to=g["holds_to"] / times) for g in out["one_of"]]
    out["one_of"] = [g for g in groups if known and g["holds_to"] >= 1.0]
    out["one_of_refused"] += [
        {
            "keys": g["keys"],
            "margin": g["margin"],
            "rises_in_the_whole_table": g["margin"],
            "of_the_noise": True,
        }
        for g in groups
        if not known or g["holds_to"] < 1.0
    ]


# the correlation of the residuals of neighboring samples from which the page of a turn warns, and
# the chi square for each degree of freedom beyond which a misfit is no question of the noise
NEIGHBORS, PLAINLY = 0.3, 10.0
# from this correlation on one that was read from the residuals gives no limit: at a true one of 0.99
# an absent constant passed it in 59 of 200 simulations of 1000 samples
STRONG = 0.9
# the variance of the sums of neighboring residuals from which it warns too, over that of
# independent samples, how rarely independent samples give such a sum by chance, and the fewest sums
# that are read
SUMS_VARY, BY_CHANCE, FEWEST = 1.5, 0.003, 8
ALL = "all the curves together"  # where the residuals of every curve stand in one order


def _scatter(problem, got) -> tuple:
    """The variance of the sums of neighboring residuals over that of independent samples, the
    largest that chance does not explain, with the number of samples in a sum and where it was read:
    the name of a curve, an empty one for the sums of each curve in the mean over the curves, or
    `ALL` for the residuals of all the curves in the one order of their abscissa. Last, whether the
    curves share it: read over all of them it is that much larger than in each. (1, 0, "", False)
    where there is none. A weak noise that changes slowly hardly correlates two neighbors, and adds up
    over a line: with a slow part of 15% of the variance neighbors correlate at 0.15, and sums of 64
    samples have 6.5 times the variance. A disturbance that is the same in every curve adds up over
    the curves as well. The part of the sums that the fitted values follow is taken off what
    independent samples would give."""
    from scipy.stats import chi2

    count = range(len(problem.records))
    parts = [derivatives(problem, k, got.shared, got.own[k]) for k in count]
    _, A, bases = _reduced(parts)
    span, cuts = _span(A), np.cumsum([0] + [len(r.x) for r in problem.records])
    curves = {}  # {curve: its residuals over their own size, and what its own and the shared follow}
    for k in count:
        r, u, v = np.asarray(parts[k][0], dtype=float), bases[k], span[cuts[k] : cuts[k + 1]]
        free = r.size - float(np.sum(u**2)) - float(np.sum(v**2))
        if free > 0.0 and float(r @ r) > 0.0:
            curves[k] = (r / math.sqrt(float(r @ r) / free), u, v)

    def sums(which: list):
        """Of these curves in the one order of their abscissa, for 2, 4, 8 and more neighbors of the
        longest one with those of the others between them: the squares of their sums over those of
        independent samples, times the sums that the fit leaves free, and their number."""
        x = np.concatenate([np.asarray(problem.records[k].x, dtype=float) for k in which])
        place = np.empty(x.size, dtype=int)
        place[np.argsort(x, kind="stable")] = np.arange(x.size)
        at = np.split(place, np.cumsum([curves[k][0].size for k in which])[:-1])
        together = 2 * max(round(x.size / max(curves[k][0].size for k in which)), 1)
        while x.size // together >= FEWEST:
            n = x.size // together

            def add(v, p):  # the samples after the last whole sum are left out
                return np.bincount(np.minimum(p // together, n), v, n + 1)[:n]  # noqa: B023

            total, held, shared = np.zeros(n), 0.0, np.zeros((n, span.shape[1]))
            for k, p in zip(which, at):
                r, u, v = curves[k]
                total += add(r, p)
                held += sum(float(np.sum(add(c, p) ** 2)) for c in u.T)
                shared += np.column_stack([add(c, p) for c in v.T] or [np.zeros((n, 0))])
            left = n - (held + float(np.sum(shared**2))) / together
            yield together, float(total @ total) / together, left
            together *= 2

    read = [(problem.records[k].name, list(sums([k]))) for k in curves]
    if len(curves) > 1:
        mean = {}
        for _, rows in read:
            for together, squares, left in rows:
                was = mean.get(together, (0.0, 0.0))
                mean[together] = (was[0] + squares, was[1] + left)
        read += [("", [(q, *v) for q, v in mean.items()]), (ALL, list(sums(list(curves))))]
    else:
        read = [("", rows) for _, rows in read]
    best, in_each = (1.0, 0, ""), 1.0
    for name, rows in read:
        for together, squares, left in rows:
            if left < FEWEST:
                continue
            by_chance = float(chi2.isf(BY_CHANCE / len(read), left)) / left
            if squares / left > max(SUMS_VARY, by_chance, best[0]):
                best = (squares / left, together, name)
            in_each = max(in_each, 0.0 if name else squares / left)
    return *best, best[2] == ALL and best[0] > SUMS_VARY * in_each


def _shared_noise(best: _Set, whole: bool, read: bool = False) -> dict:
    """The warning where neighboring samples share their noise, `of_the_noise`, by how much the
    limit for a name has to grow with it, `noise_ratio`, and the advice on thinner curves, `thinner`.
    The limit takes the samples as independent: on eight causes, four of them present, an absent one
    was named in 4.5% of the simulations at a correlation of 0.55 between neighbors, in 38% at 0.9,
    and in 5% with a weak slow noise that correlates neighbors at 0.15 alone. So the sums of
    neighboring residuals are read too, `_scatter`. And a noise whose size is read from neighboring
    samples is read too small there, so that the right set leaves something. Thinned samples do not
    tell this from a missing effect: read on them, the noise holds the changes of the curve too, and
    the missing effect was gone.

    A record can declare the correlation phi of its noise. A sum of such samples then has at most
    (1 + phi) / (1 - phi) times the variance of independent ones, whatever their weights, and
    `_with_the_limit_of_the_noise` raises the limit by that much. An absent cause passes it as rarely
    as it passes the limit itself where the samples are independent. `read`: that correlation was read
    from the residuals of this set. It is then an estimate, and from `STRONG` on no limit."""
    from .loop import correlation_span, thin_said

    none = {"of_the_noise": "", "noise_ratio": 1.0, "thinner": ""}
    rho, span = correlation_span(best.problem, best.got)
    shortest = min(len(r.x) for r in best.problem.records)
    near = rho is not None and rho > max(NEIGHBORS, 3.0 / math.sqrt(shortest))
    try:
        ratio, together, name, same = _scatter(best.problem, best.got)
    except (ValueError, ArithmeticError, np.linalg.LinAlgError):  # the answer stands without it
        ratio, together, name, same = 1.0, 0, "", False
    phi = max(float(rec.correlation or 0.0) for rec in best.problem.records)
    most = sums_vary(best.problem)
    said = [f"The residuals of neighboring samples correlate at {rho:.2f}."] if near else []
    if together:
        said.append(
            f"Sums of {together} neighboring residuals{f' of {name}' if name else ''} have "
            f"{ratio:.2g} times the variance of independent samples."
        )
    if not said and not (phi and whole):
        return none
    if not whole:
        # what is left is no question of the noise where it is far more than a noise read too small
        # would leave
        per = best.got.chi2 / max(best.got.dof, 1)
        if per > (PLAINLY if near else 1.0 / (1.0 - NEIGHBORS)):
            return none
        said.append(
            "A missing effect gives this, and so does a noise that neighboring samples share, since "
            "the size of the noise is read from them. Such a noise also correlates where the curve "
            "is flat."
        )
        return dict(none, of_the_noise=" ".join(said))
    declared = (
        (
            f"The correlation of the noise between neighbors, read from the residuals of this set, is "
            f"up to {phi:.2f}."
            if read
            else f"The noise of these curves is given as correlated, at up to {phi:.2f} between "
            "neighbors."
        )
        + (
            " An estimate as high as this is too small on average, so the limit of these answers is not "
            "known. No cause is therefore called needed. Give the correlation as a number if it is known."
            if read and phi >= STRONG
            else f" A sum of samples can then have {most:.2g} times the variance of independent ones, "
            f"and the limit of these answers is {most:.2g} times as high."
            + " It is an estimate, since the true correlation can be larger."
            * read
        )
    ) * bool(phi)
    if phi and ratio <= most:  # the correlation explains what the residuals show
        return dict(none, of_the_noise=declared)
    what, short = (
        ("disturbance that is the same in every curve", "disturbance")
        if same
        else ("noise that neighboring samples share", "noise")
    )
    said += [
        f"A {what} gives this, and so does a small effect that is missing.",
        *[declared] * bool(phi),
        f"Such a {short} can bring an absent cause into the set, since the limit of these answers "
        f"holds for {'a smaller correlation' if phi else 'independent samples'}.",
    ]
    thinner = ""
    if near:
        thinner = "The correlation " + (
            thin_said(
                best.problem,
                span,
                "and `python -m twinfit thin DIR {span}` makes copies that keep one sample in "
                "every {span}. Make the turn again on one of them",
            ).strip()
            if span
            else "does not fall under 0.05 within 200 samples."
        )
    return {"of_the_noise": " ".join(said), "noise_ratio": ratio, "thinner": thinner}


def _smallest_set(
    first,
    terms: list,
    whole,
    result,
    offered: list,
    most: dict | None,
    start: tuple | None = None,
    there_alone: bool = False,
    left: float | None = None,
    known: dict | None = None,
    seeds: list | None = None,
    say: bool = True,
    alone: dict | None = None,
    kept: dict | None = None,
) -> dict:
    """The search with one noise. `say`: each effect of the set is put to the test. `kept`: the sets
    that were fitted before with the same noise, which count beside those of this search. `start`: the
    keys, the shared values and the own ones of a set to begin with. Where its end leaves nothing
    above the noise it stands, else the search goes from the model as it stands too, and from the
    first model with nothing in it, and the best end counts. `there_alone`: from `start` and from
    nowhere else."""
    # counted once for all of them, the budget of twenty records ended at the first move, and the
    # answer said that something was missing
    most, inside, pays, budget = (
        most or {},
        tuple(range(len(terms))),
        math.log(whole.samples) + 2.0,
        CALLS * len(whole.records),
    )
    of = {**dict(enumerate(terms)), **{k: within(t, most.get(k)) for k, t in offered}}
    base = first.with_records([replace(r) for r in whole.records])
    look, n0, near = _Search(base, of, pays), len(first.shared), close(len(of))
    look.kept.update(kept or {})
    own, shared = np.asarray(result.own, dtype=float), np.asarray(result.shared, dtype=float)
    aside = {}
    # one that takes the values of others by their place would read wrong ones in another set
    for k, t in of.items():
        try:
            # the values of the first model have the same places in every set
            if (
                _reads_the_others((t, False), whole, shared, own, n0)
                if k not in inside
                else _reads_the_others(
                    (t, False), look.built(inside[:k]), shared[: n0 + k], own, n0
                )
            ):
                aside[k] = "it reads the values of other terms by their place"
        except (ValueError, ArithmeticError):
            aside[k] = "its curves could not be calculated"
    free = [k for k in of if k not in aside]
    # a term that starts at zero changes nothing there: its change is read at the size that it has in
    # the model, or at the one that moves the curves by as much as is left above the noise
    wants = math.sqrt(max(float(result.chi2 - result.dof), 9.0))
    begins = {
        k: float(shared[n0 + k])
        if k in inside and float(t.start) == 0.0 and shared[n0 + k] != 0.0
        else begins_at(
            whole if k not in inside else look.built(inside[:k]),
            shared if k not in inside else shared[: n0 + k],
            own,
            t,
            wants,
        )
        for k, t in of.items()
    }
    look.begins, look.stand, look.fixed = begins, (shared[:n0], own), set(aside)
    alone = {
        k: float(np.clip(v, of[k].lower, of[k].upper))
        for k, v in (alone or {}).items()
        if k in free and v is not None and math.isfinite(v) and v != 0.0
    }
    now = model = _Set(inside, look.built(inside), result, True)
    count = range(len(whole.records))

    def curves(problem, shared, own) -> np.ndarray:
        return np.concatenate(
            [
                np.asarray(problem.predict(i, shared, own[i]), dtype=float) / problem.records[i].sd
                for i in count
            ]
        )

    # {a candidate: {its size over the one where it starts: how much it changes the curves there}},
    # as the search has read it last
    grows: dict = {}

    def columns(s: _Set, bases: list, share: float | None, out_of: tuple = ()) -> tuple:
        """What each candidate that is out would change on the curves of this model for the size
        where it starts, read at this share of it, reduced. And for one that changes nothing alone,
        what it adds beside each of the others: {(the other, it): the change}. With no share each is
        read at the size that it had where it was fitted alone. How much each changes them is kept
        in `grows`, also at a bound of its size that is near."""
        stood, out, beside = curves(s.problem, s.got.shared, s.got.own), {}, {}
        cuts = np.cumsum([0] + [r.x.size for r in s.problem.records])

        def change(keys: tuple, part: float):
            try:
                with np.errstate(all="ignore"):
                    problem = s.problem
                    for k in keys:
                        problem = of[k].extend(problem)
                    d = (
                        curves(
                            problem,
                            np.append(
                                s.got.shared,
                                [
                                    float(np.clip(q * begins[k], of[k].lower, of[k].upper))
                                    for k, q in zip(keys, (part, 1.0))
                                ],
                            ),
                            s.got.own,
                        )
                        - stood
                    )
            except (ValueError, ArithmeticError):
                return None
            return (
                np.concatenate(
                    [d[a:b] - u @ (u.T @ d[a:b]) for a, b, u in zip(cuts, cuts[1:], bases)]
                )
                / part
                if np.all(np.isfinite(d))
                else None
            )

        left = [
            k
            for k in free
            if k not in s.keys and k not in out_of and (share is not None or k in alone)
        ]
        for k in left:
            at = inside_of(k, share if share is not None else alone[k] / begins[k])
            d = change((k,), at)
            if share == SHARES[0]:
                grows[k] = {}
            if d is None or not np.max(np.abs(d)) * abs(at) > 1e-9:
                continue
            out[k], grows[k][at] = d, float(np.linalg.norm(d)) * abs(at)
            for end in bounds_of(k) if share == SHARES[0] else ():
                if 0.0 < abs(end) <= AT_THE_END and end not in grows[k]:
                    d = change((k,), end)
                    if d is not None:
                        grows[k][end] = float(np.linalg.norm(d)) * abs(end)
        if share is None:
            return out, beside
        idle = [k for k in left if k not in out]
        for k in idle:
            for q, without_it in out.items():
                d, at = change((q, k), inside_of(q, share)), inside_of(q, share)
                if d is not None and np.max(np.abs(d - without_it)) * at > 1e-9:
                    beside[(q, k)] = d - without_it
        for i, k in enumerate(idle):  # two that do nothing alone, and something together
            for q in idle[i + 1 :]:
                d, at = change((k, q), inside_of(k, share)), inside_of(k, share)
                if d is not None and np.max(np.abs(d)) * at > 1e-9:
                    beside[(k, q)] = d
        return out, beside

    def bounds_of(k) -> tuple:
        """The bounds of the size of a term, over the one where it starts."""
        return tuple(sorted((float(of[k].lower) / begins[k], float(of[k].upper) / begins[k])))

    def inside_of(k, share: float) -> float:
        """The share of the size where a term starts at which its change is read. A size that cannot
        be zero is read inside its bounds."""
        return max(share, bounds_of(k)[0])

    def limits(k, column: float | None = None) -> tuple:
        """How often the column of a term can be taken inside the bounds of its size, the column of
        this length: what the term changes at the bound, over that length. For a term that is linear
        in its size these are the bounds, as they are with no column. A term whose size cannot be
        zero, as a lifetime or a temperature, can change the curves less for a larger size and to
        both sides, so the first order sets it no limit and the fit alone holds its bounds."""
        read, (lo, hi) = grows.get(k, {}) if column else {}, bounds_of(k)
        if lo > 0.0:
            return -math.inf, math.inf
        return tuple(
            math.copysign(max(n for q, n in read.items() if q * end > 0.0), end) / column
            if end in read
            else end
            for end in (lo, hi)
        )

    def start_at(k, v: float, column: float) -> float:
        """The size of a term, over the one where it starts, at which it changes the curves as much
        as its column of this length taken `v` times. The change of an effect that grows with the
        square of its size, read at a small size and taken for linear, put its start at the bound,
        and from there no search came back. So the change is followed through the sizes at which it
        was read, as a power of the size between two of them. A term that would start at its bound
        all the same starts where it begins, since the first order says nothing so far away."""
        if not v or not grows.get(k):
            return v
        read = {abs(q): n for q, n in grows[k].items() if q * v > 0.0 and n > 0.0}
        points = sorted((read or {abs(q): n for q, n in grows[k].items() if n > 0.0}).items())
        rising = [points[0]]
        for q, n in points[1:]:  # as far as a larger size changes them more
            if not n > 1.01 * rising[-1][1]:
                break
            rising.append((q, n))
        at, does = np.log(np.array(rising)).T
        wanted = math.log(abs(v) * column)
        if len(at) < 2:
            slope, j = 1.0, 0
        else:
            j = int(np.clip(np.searchsorted(does, wanted) - 1, 0, len(at) - 2))
            slope = (at[j + 1] - at[j]) / (does[j + 1] - does[j])
            if wanted > does[-1]:
                slope, j = min(slope, 2.0), len(at) - 1
        there, (lo, hi) = math.exp(at[j] + slope * (wanted - does[j])), bounds_of(k)
        end = hi if v > 0.0 else -lo
        return math.copysign(there if there < NEAR_THE_END * end else min(1.0, 0.5 * end), v)

    def entries(there: dict, beside: dict, basis: np.ndarray, rest: np.ndarray) -> list:
        """What one candidate more, and two more, take of chi square at first order beside the
        columns of `basis`, where `rest` is what is left: (the fall, the keys, their sizes over
        those where they start)."""
        names, more = list(there), list(beside)
        if not names and not more:
            return []
        D = np.column_stack([there[k] for k in names] + [beside[q] for q in more])
        whole_of = np.sum(D**2, axis=0)
        long = [math.sqrt(v) for v in whole_of]
        box = [limits(k, c) for k, c in zip(names, long)]
        kept = lambda v, b: min(max(float(v), b[0]), b[1])  # noqa: E731
        D = D - basis @ (basis.T @ D)
        # what the terms of the set can do already, to rounding
        D[:, np.sum(D**2, axis=0) < ALIKE * whole_of] = 0.0
        G, g, out = D.T @ D, D.T @ rest, []
        for i, k in enumerate(names):
            if G[i, i] > 0.0:
                v = kept(g[i] / G[i, i], box[i])
                out.append(
                    (2 * v * g[i] - v * v * G[i, i], (k,), (start_at(k, v, long[i]) or 1.0,))
                )
        for i, j, k, q, tied in [
            (i, j, names[i], names[j], False)
            for i in range(len(names))
            for j in range(i + 1, len(names))
        ] + [
            (names.index(k), len(names) + n, k, q, True)
            for n, (k, q) in enumerate(more)
            if k in there
        ]:
            det = G[i, i] * G[j, j] - G[i, j] ** 2
            if not det > 1e-8 * G[i, i] * G[j, j]:
                continue
            v, w = (G[j, j] * g[i] - G[i, j] * g[j]) / det, (G[i, i] * g[j] - G[i, j] * g[i]) / det
            # what the second adds goes with the size of the first: a size of its own is their ratio
            if tied:
                v = kept(v, box[i])
                w = kept(w / v, limits(q)) * v if v else 0.0
            elif v != kept(v, box[i]) or w != kept(w, box[j]):
                continue
            fall = (
                2 * (v * g[i] + w * g[j]) - v * v * G[i, i] - 2 * v * w * G[i, j] - w * w * G[j, j]
            )
            of_q = (w / v if v else w) if tied else start_at(q, w, long[j])
            out.append((fall, (k, q), (start_at(k, v, long[i]) or 1.0, of_q or 1.0)))
        # what the two do together goes with the size of the first
        for j, (k, q) in [(len(names) + n, z) for n, z in enumerate(more) if z[0] not in there]:
            if G[j, j] > 0.0:
                v = kept(g[j] / G[j, j], limits(k))
                out.append((2 * v * g[j] - v * v * G[j, j], (k, q), (v or 1.0, 1.0)))
        return out

    def changed(keys) -> float:
        """`CLOSE` where a term of the model is not in a set that holds others: one that does the
        same is no reason to change the model. Under what one more parameter costs, or a term that
        stood for another would never leave."""
        return (
            CLOSE
            if any(k not in keys for k in inside) and any(k not in inside for k in keys)
            else 0.0
        )

    def costs(s: _Set) -> float:
        return look.criterion(s) + changed(s.keys)

    def walked(now: _Set, out_of: tuple = (), enough: float = -math.inf) -> tuple:
        """The search from one set to its end: the set, the moves, and what the last look promised
        of every other one. `out_of`: terms that may not enter. `enough`: the criterion at which it
        stops before its end."""
        moves, tries = 0, []
        while moves < MOVES and not (now.ended and look.criterion(now) <= enough):
            moves += 1
            parts = [
                derivatives(
                    now.problem,
                    i,
                    np.asarray(now.got.shared, dtype=float),
                    np.asarray(now.got.own[i], dtype=float),
                )
                for i in count
            ]
            r, A, bases = _reduced(parts)
            read = [columns(now, bases, q, out_of) for q in (*SHARES, *([None] if alone else []))]
            values = {k: now.value(k) for k in now.keys}
            base_now, tries = now.got.shared[:n0], []
            cuts = np.cumsum([0] + [q.x.size for q in now.problem.records])
            # the model as it stands, and without each of its terms: what each leaves, the place of
            # the one that is out, the terms and their sizes
            leave = [(r, None, now.keys, values)]
            for k in [k for k in now.keys if k not in aside]:
                out = n0 + now.keys.index(k)
                less = tuple(q for q in now.keys if q != k)
                try:
                    gone = curves(look.built(less), np.delete(now.got.shared, out), now.got.own)
                except (ValueError, ArithmeticError):
                    continue
                miss = np.concatenate([rec.y / rec.sd for rec in now.problem.records]) - gone
                miss = np.concatenate(
                    [miss[a:b] - v @ (v.T @ miss[a:b]) for a, b, v in zip(cuts, cuts[1:], bases)]
                )
                leave.append((miss, out, less, {q: v for q, v in values.items() if q != k}))
            # a size that its bound holds leaves on the curves what it may not take. Read as if it
            # could go on, a term that takes that in its place promises too little, 3 of chi square
            # where it took 23, so the look is made with these sizes fixed too
            ways, held = [], _held(now, A.T @ r)
            for still in ([], held) if held else ([],):
                for miss, out, keys, start in leave:
                    u = _span(np.delete(A, still + [out] * (out is not None), axis=1))
                    rest = miss - u @ (u.T @ miss)
                    left = float(rest @ rest)
                    if out is None:
                        now_left = left
                    gain = 0.0 if out is None else pays - (left - now_left)
                    ways.append((gain, keys, start, u, rest))
            for gain, keys, start, basis, left in ways:
                if keys != now.keys:
                    tries.append((gain + changed(now.keys) - changed(keys), keys, start))
                for fall, new, sizes in [
                    e for there, beside in read for e in entries(there, beside, basis, left)
                ]:
                    tries.append(
                        (
                            gain + fall - pays * len(new) + changed(now.keys) - changed(keys + new),
                            keys + new,
                            {
                                **start,
                                **{k: v * begins[k] for k, v in zip(new, sizes)},
                            },
                        )
                    )
            best, tried = None, 0
            for hope, keys, start in sorted(tries, key=lambda t: -t[0]):
                won = costs(now) - costs(best) if best is not None else 0.0
                if (
                    tried >= (TRIED if won > 0.0 else 3 * TRIED)
                    or won > 0.0
                    and hope < won
                    or hope < -4.0 * pays
                    or look.calls >= budget
                ):
                    break
                name = frozenset(keys)
                old = look.kept.get(name)
                # one that was given up may do better from here
                if (
                    name not in look.kept
                    or old is not None
                    and not old.ended
                    and hope > 0.0
                    and look.given_up.get(name, 0) < 2
                ):
                    tried += 1
                    look.given_up[name] = look.given_up.get(name, 0) + 1
                    look.kept[name] = look.fitted(
                        keys,
                        base_now,
                        start,
                        now.got.own,
                        min(costs(now), costs(best) if best is not None else math.inf),
                    )
                got = look.kept[name]
                if got is not None and (best is None or costs(got) < costs(best)):
                    best = got
            if best is None or not costs(best) < costs(now) - 1e-6 * max(1.0, now.got.chi2):
                break
            now = best
        return now, moves, tries

    def sides(k) -> bool:
        """Whether a cause can have either sign and its change is neither the opposite on the other
        side of zero nor the same."""
        there = [q for q in (begins[k], -begins[k]) if float(of[k].lower) < q < float(of[k].upper)]
        if len(free) > RANKED or len(there) < 2 or k in inside:
            return False
        stood = look.curves(base, look.stand[0], own)
        a, b = (look.curves(look.built((k,)), np.append(look.stand[0], [q]), own) for q in there)
        if stood is None or a is None or b is None:
            return False
        a, b = a - stood, b - stood
        size = 0.01 * float(np.linalg.norm(a))
        return float(np.linalg.norm(a + b)) > size and float(np.linalg.norm(a - b)) > size

    two_sided = [k for k in free if sides(k)]

    def other_side(sizes: dict) -> list:
        """The same sizes with one cause on the other side of zero, for each cause whose change is not
        the opposite there. Chi square can have a least value on each side, and a fit that begins on
        the wrong one does not come back."""
        return [{**sizes, k: -(sizes[k] or begins[k])} for k in sizes if k in two_sided]

    ends = []  # (the set, its moves, what its last look promised)

    def from_here(s: _Set | None):
        """One more end of the search, with fits of its own: a set that was fitted from other values
        can have ended in a wrong place."""
        if s is None:
            return
        kept, calls, look.kept, look.given_up, look.calls = look.kept, look.calls, {}, {}, 0
        ends.append(walked(s))
        for name, v in kept.items():
            if name not in look.kept or _counts(v, look.kept[name]):
                look.kept[name] = v
        look.calls, cut[0] = look.calls + calls, cut[0] or look.calls >= budget

    over = lambda s: above_the_noise(s.got, s.problem)  # noqa: E731
    cut, still = [False], lambda: not ends or min(over(e[0]) for e in ends) > 0.0  # noqa: E731

    def all_but(
        gone: tuple, s: _Set, sure=None, share: float = SHARES[1], enough=-math.inf
    ) -> _Set:
        """Every cause of the table together but for those `gone`, from the sizes of a set and in its
        order, the others after it, from this share of the size where each begins. `sure`: where the
        fit can stop. `enough`: the chi square at which nothing more is asked."""
        keys = tuple(k for k in s.keys if k in free and k not in gone)
        keys += tuple(k for k in free if k not in gone and k not in keys)
        sizes = [look.off_zero(k, s.value(k) if k in s.keys else 0.0, share) for k in keys]

        def bounded(keys, problem, at, own) -> _Set:
            got = _bounded(problem, at, own, sure)
            look.fits, look.calls = look.fits + 1, look.calls + got.calls
            reads = np.append(np.full(n0, np.nan), [begins[k] for k in keys])
            for _ in range(OFF):
                on = None if got.chi2 <= enough else _off_zero(problem, got, reads)
                if on is None:
                    break
                more = _bounded(problem, on, got.own, sure)
                look.calls += more.calls
                if not more.chi2 < got.chi2 - ENOUGH:
                    break
                got = more
            return _Set(keys, problem, got, got.converged)

        v = bounded(keys, look.built(keys), np.append(s.got.shared[:n0], sizes), s.got.own)
        return v if v.got.chi2 <= enough else look.in_order(v, bounded, enough)

    if start is not None and all(k in of for k in start[0]):
        from_here(
            look.fitted(
                tuple(start[0]),
                start[1][:n0],
                dict(zip(start[0], np.asarray(start[1], dtype=float)[n0:])),
                start[2],
            )
        )
    if still() and not (ends and (there_alone or left and over(ends[0][0]) <= 1.5 * left + 50.0)):
        from_here(now)
        # a model that lacks much can stand at values from which no right set is found
        if still() and inside:
            from_here(look.fitted((), shared[:n0], {}, own))
    # three causes or more can act together alone, and the search takes in two at once at most: the
    # fit of all of them says whether any set of them describes the curves
    whole_list = None
    if still() and len(free) > 2:
        stands = min((e[0] for e in ends), key=costs)

        def hopeless(chi2: float, promised: float) -> bool:
            point = _Point((), (), chi2 - 4.0 * promised, whole_dof, True, 0)
            return above_the_noise(point, whole) > 0.0

        whole_dof = whole.samples - n0 - len(free) - own.size
        for share in SHARES[::-1]:
            v = all_but((), stands, hopeless, share, whole_dof)
            if whole_list is None or v.got.chi2 < whole_list.got.chi2:
                whole_list = v
            if not over(whole_list):
                break
        for begin in other_side({k: whole_list.value(k) for k in whole_list.keys}):
            if not over(whole_list):
                break
            sizes = [begin[k] for k in whole_list.keys]
            at = _Point(
                np.append(whole_list.got.shared[:n0], sizes), whole_list.got.own, 0.0, 0, True, 0
            )
            v = all_but((), _Set(whole_list.keys, whole, at, True), hopeless, enough=whole_dof)
            if v.got.chi2 < whole_list.got.chi2:
                whole_list = v
        if not over(whole_list):
            from_here(whole_list)

    def far(v: _Set, w: _Set) -> float:
        return apart(v.got.chi2, len(v.keys), w.got.chi2, len(w.keys), pays)

    def without(now: _Set, k, others: tuple = ()) -> _Set | None:
        """The end of the search made again with one term of the set kept out, and `others` with it,
        from the set without it. Where that end is not as good, sets with a term or two more are
        fitted, those that promise the lowest chi square. What it fits counts among the sets that
        `as_good` and `margin` read."""
        less = look.fitted(
            tuple(q for q in now.keys if q != k),
            now.got.shared[:n0],
            {q: now.value(q) for q in now.keys if q != k},
            now.got.own,
        )
        if less is None:
            return None
        kept, calls, look.kept, look.given_up, look.calls = (
            look.kept,
            look.calls,
            {frozenset(less.keys): less},
            {},
            0,
        )
        end, _, looks = walked(
            less, (k, *others), min(look.criterion(now) + near, costs(now) - 1e-3)
        )
        if far(end, now) > near:
            promised = lambda keys, hope: apart(
                costs(end) - hope - changed(keys) - pays * len(keys),
                len(keys),
                now.got.chi2,
                len(now.keys),
                pays,
            )  # noqa: E731
            wider = sorted(
                (promised(keys, hope), i)
                for i, (hope, keys, _) in enumerate(looks)
                if len(now.keys) < len(keys) <= len(now.keys) + MORE
                and not {k, *others} & set(keys)
                and frozenset(keys) not in look.kept
            )
            for _, i in [q for q in wider if q[0] < 2.0 * near][:TRIED]:
                _, keys, start = looks[i]
                look.kept[frozenset(keys)] = v = look.fitted(
                    keys, end.got.shared[:n0], start, end.got.own
                )
                if v is not None and v.ended and far(v, now) < far(end, now):
                    end = v
                    if far(end, now) <= near:
                        break
        v = best_without((k, *others), now) if far(end, now) > near else None
        if v is not None and v.ended and far(v, now) < far(end, now):
            end = v
        for name, v in kept.items():
            if name not in look.kept or _counts(v, look.kept[name]):
                look.kept[name] = v
        look.calls += calls
        return end

    def at_first_order(table: _Set) -> tuple:
        """The first order about the fit of all the causes together: what is left of the curves without
        them, what each of them does, and how often that can be taken, as `_ranked` asks for it. What
        a cause does is read from the curves with it and without it."""
        sizes, own = np.asarray(table.got.shared, dtype=float), table.got.own
        parts = [derivatives(table.problem, i, sizes, np.asarray(own[i])) for i in count]
        r, A, bases = _reduced(parts)
        cuts = np.cumsum([0] + [rec.x.size for rec in table.problem.records])
        u, stood = _span(A[:, :n0]), curves(table.problem, sizes, own)

        def left_of(d: np.ndarray) -> np.ndarray:
            """A change of the curves without what the values of the first model can follow."""
            d = [d[a:b] - v @ (v.T @ d[a:b]) for a, b, v in zip(cuts, cuts[1:], bases)]
            d = np.concatenate(d)
            return d - u @ (u.T @ d)

        rest, read, box = r - u @ (u.T @ r), [], []
        for j, k in enumerate(table.keys):
            less = look.built(tuple(q for q in table.keys if q != k))
            without_it = curves(less, np.delete(sizes, n0 + j), own)

            def change(size: float) -> np.ndarray:
                """What the cause does to the curves at this size."""
                at = sizes.copy()
                at[n0 + j] = size  # noqa: B023
                d = curves(table.problem, at, own) - without_it  # noqa: B023
                return left_of(d) if np.all(np.isfinite(d)) else np.zeros(d.size)

            size, lo, hi = table.value(k), float(of[k].lower), float(of[k].upper)
            does = left_of(stood - without_it)
            rest = rest + does
            # one that has come to nothing in the fit of all is read at the size where it begins
            if abs(size) < SHARES[1] * abs(begins[k]) or not float(does @ does) > 1e-12:
                size = float(np.clip(begins[k], lo, hi))
                does = change(size)
            read.append(does)
            square, ends_of, alike = float(does @ does), [], True
            # how often its change can be taken: as far as at its bounds, and to the other side only
            # where the change turns round with the sign of the size
            for end in (lo, hi) if square > 0.0 else ():
                far_away = not math.isfinite(end) or abs(end) > AT_THE_END * abs(size)
                q = math.copysign(abs(size), end) if far_away else end
                there = change(q)
                times = float(there @ does) / square
                alike = alike and float(there @ there) < times**2 * square * (1.0 + 1e-6) + 1e-12
                ends_of.append(math.copysign(math.inf, times) if far_away and times else times)
            if not square > 0.0:
                box.append((0.0, 0.0))
            elif lo <= 0.0 <= hi:
                box.append((min(0.0, *ends_of), max(0.0, *ends_of)))
            else:  # one that cannot be zero, as a lifetime, can do something else at another size
                box.append((min(ends_of), max(ends_of)) if alike else (-math.inf, math.inf))
        return rest, np.column_stack(read), box

    def best_without(gone: tuple, w: _Set) -> _Set | None:
        """The set without the causes `gone` that promises, at first order, to come nearest to the set
        `w`, by its own fit, where up to `MORE` sizes more are not charged. None where no set comes as
        near as the limit."""
        if first_order is None:
            return None
        rest, read, box = first_order
        table, more = all_of_them, lambda n: min(max(n - len(w.keys), 0), MORE)
        # looked through as far as the limit that a declared correlation raises, and one limit beyond
        sets = _ranked(
            rest,
            read,
            [(0.0, 0.0) if k in gone else q for k, q in zip(table.keys, box)],
            [pays * (n - more(n)) for n in range(len(table.keys) + 1)],
            0.0,
            w.got.chi2 + pays * len(w.keys) + (1.0 + sums_vary(whole)) * near,
        )
        if not sets:
            return None
        keys = tuple(table.keys[j] for j in sets[0][1])
        old = look.kept.get(frozenset(keys))
        if old is None or not old.ended or old.got.chi2 > sets[0][0] + 1.0:
            v = look.fitted(
                keys, table.got.shared[:n0], {k: table.value(k) for k in keys}, table.got.own
            )
            if _counts(v, old):
                look.kept[frozenset(keys)] = old = v
        return old

    def looked_through(s: _Set, table: _Set) -> str:
        """Fits the sets of the causes that the search may have missed: every set of a short list, and
        of a longer one those that promise most, from the sizes that they have in the fit of all the
        causes, `table`, and from those of the set `s`. The lowest fit of a set counts, that of the
        search among them. How far this went."""
        short = len(free) <= ALL_FITTED
        if short:
            every = [set(q) for n in range(len(free) + 1) for q in combinations(free, n)]
            sets = [(-math.inf, tuple(k for k in table.keys if k in q)) for q in every]
        else:
            rest, read, box = first_order
            sets = _ranked(rest, read, box, [pays * n for n in range(len(box) + 1)], near)
            sets = [(v, tuple(table.keys[j] for j in q)) for v, q in sets[:FITTED]]
        for promised, keys in sets:
            name = frozenset(keys)
            old = look.kept.get(name)
            if old is not None and old.ended and old.got.chi2 <= promised + 1.0:
                continue
            if look.calls >= budget:
                return "a part"
            # one that cannot come near the answer is given up before its end
            more = min(max(len(keys) - len(s.keys), 0), MORE)
            beat = costs(s) + 2.0 * near + pays * more
            sizes = {k: table.value(k) for k in keys}
            starts = [
                (table, sizes),
                (s, {k: s.value(k) if k in s.keys else sizes[k] for k in keys}),
            ]
            for at, begin in starts + [(table, q) for q in other_side(sizes)]:
                v = look.fitted(keys, at.got.shared[:n0], begin, at.got.own, beat)
                if _counts(v, old):
                    look.kept[name] = old = v
                if old is not None and old.ended and old.got.chi2 <= promised + 1.0:
                    break
        return "fitted" if short else "ranked"

    now, moves, tries = min(ends, key=lambda e: costs(e[0]))
    every_set, all_of_them, first_order = None, None, None
    short_enough = 1 < len(free) <= RANKED and not set(now.keys) & set(aside)
    if say and over(now) <= 0.0 and short_enough:
        try:
            all_of_them = all_but((), now)
            if len(free) > ALL_FITTED:
                first_order = at_first_order(all_of_them)
            every_set = looked_through(now, all_of_them)
        except (ValueError, ArithmeticError, np.linalg.LinAlgError):
            every_set = "a part"
    # {an effect of the set: by how much the best set without it was worse when it was tested
    # before, None where it is now}
    tested: dict = {}
    # an effect stands in every set that a search has fitted, and another set without it does as
    # well: at 1% of the noise of an experiment that was so for a fault that was not there on 3
    # traces of 36
    for _ in range(TESTS):
        tested.clear()
        if over(now) > 0.0 or not now.keys:
            break
        # what the last look promises to do as well, fitted before anything is said of the set
        for hope, keys, start in tries:
            if frozenset(keys) not in look.kept and hope > -near:
                look.kept[frozenset(keys)] = look.fitted(
                    keys, now.got.shared[:n0], start, now.got.own
                )
        other = min(
            (
                v
                for v in (model, *look.kept.values())
                if v is not None and v.ended and over(v) <= 0.0
            ),
            key=costs,
            default=now,
        )
        # a set that is no better is no reason to leave the model: with a double 0.1 lower in the
        # place of a term of the model, neither was put to the test
        if costs(other) < costs(now) - 1e-3:
            from_here(other)
            was, (now, moves, tries) = now, min(ends, key=lambda e: costs(e[0]))
            if now is not was:
                continue
        rise, better = (
            {
                next(q for q in now.keys if q not in keys): -hope
                for hope, keys, _ in tries
                if len(keys) == len(now.keys) - 1 and set(keys) < set(now.keys)
            },
            None,
        )
        as_well = lambda k: any(
            v is not None and v.ended and k not in v.keys and far(v, now) <= near
            for v in look.kept.values()
        )  # noqa: E731, B023
        # with the same terms offered the search without it came to the same end. A noise that was
        # read too large makes a margin too small, never too large
        tested.update(
            {
                k: m
                for k, m in (known or {}).get(frozenset(now.keys), {}).items()
                if not isinstance(k, frozenset) and m >= near
            }
        )
        # the new ones first, and of them the one without which chi square rises most
        for k in sorted(now.keys, key=lambda k: (k in inside, -rise.get(k, 0.0))) if say else ():
            if k in aside or k in tested or as_well(k):
                continue
            for keys, sizes in seeds or []:  # one that did as well before, by one fit
                if (
                    k not in keys
                    and frozenset(keys) not in look.kept
                    and all(q in of for q in keys)
                ):
                    look.kept[frozenset(keys)] = look.fitted(
                        tuple(keys), now.got.shared[:n0], sizes, now.got.own
                    )
                    if as_well(k):
                        break
            if as_well(k):
                continue
            end = without(now, k)
            # where its last fit has not ended too: that is how far the search came
            tested[k] = far(end, now) if end is not None else None
            if (
                end is not None
                and end.ended
                and costs(end) < costs(now) - 1e-3
                and over(end) <= 0.0
            ):
                better = end
                break
        if better is None:
            break
        from_here(better)
        now, moves, tries = min(ends, key=lambda e: costs(e[0]))
    moves = sum(e[1] for e in ends)
    if isinstance(now.got, _Point):  # the set that won, by the fit of the package
        now = _by_the_package(look, now, n0)
    rows, leaves = {}, over(now)
    for k, t in of.items():
        rows[k] = {
            "name": t.name,
            "in_the_model": k in inside,
            "state": "aside" if k in aside else "needed" if k in now.keys else "not needed",
            "why": aside.get(k, ""),
            "tested": k in tested,
        }
    best_of = min(
        look.criterion(now),
        *(
            look.criterion(v)
            for v in look.kept.values()
            if v is not None and v.ended and frozenset(v.keys) == frozenset(now.keys)
        ),
        math.inf,
    )
    # what the last look says: how much chi square rises without each, and which other sets do as
    # well
    for hope, keys, start in tries:
        gone, new = [k for k in now.keys if k not in keys], [k for k in keys if k not in now.keys]
        if not gone or -hope > (2.0 * near + 4.0 if new else math.inf):
            continue
        name = frozenset(keys)
        if (
            name not in look.kept or look.kept[name] is not None and not look.kept[name].ended
        ) and (new or -hope + pays < 100.0 * pays):
            look.kept[name] = look.fitted(keys, now.got.shared[:n0], start, now.got.own)
        got = look.kept.get(name)
        rise = (
            float(got.got.chi2 - now.got.chi2)
            if got is not None and got.ended
            else pays - hope + changed(now.keys) - changed(keys)
        )
        if not new:
            rows[gone[0]]["chi_square_rises"] = rise
        elif (
            len(new) == 1
            and len(gone) == 1
            and rise < near
            and rows[new[0]]["state"] == "not needed"
        ):
            rows[new[0]].update(state="same", same_as=gone[0], chi_square_in_its_place=rise)
    beyond = lambda v: apart(
        v.got.chi2, len(v.keys), best_of - pays * len(now.keys), len(now.keys), pays
    )  # noqa: E731
    one_of, good, places = [], lambda v: v is not None and v.ended and beyond(v) <= near, {}
    by_itself = lambda k, q: next(
        (
            look.criterion(v)
            for v in [look.kept.get(frozenset([p for p in now.keys if p != k] + [q]))]
            if v is not None and v.ended
        ),
        math.inf,
    )  # noqa: E731
    # one whose place others can take. Each term that stands in a set as good without k is put in
    # its place alone, and that fit goes on to its end
    for k in now.keys if leaves <= 0.0 and say else ():
        rest = tuple(q for q in now.keys if q != k)
        if k in aside or good(look.kept.get(frozenset(rest))):
            continue
        # {another term: its size}. In most of those sets more than one term is another: where every
        # set held one of two doubles and no two sets differed by that name alone, nothing had been
        # said of what they all need
        places[k] = {}
        for v in sorted(
            (v for v in look.kept.values() if good(v) and k not in v.keys), key=look.criterion
        ):
            for q in v.keys:
                if q not in now.keys and q not in places[k]:
                    places[k][q] = v.value(q)
        for q, size in places[k].items():
            name = frozenset(rest + (q,))
            if good(look.kept.get(name)):
                continue
            got = look.fitted(
                rest + (q,),
                now.got.shared[:n0],
                {**{p: now.value(p) for p in rest}, q: size},
                now.got.own,
            )
            for _ in range(FURTHER):
                if got is None or got.ended:
                    break
                more = look.fitted(
                    got.keys, got.got.shared[:n0], {p: got.value(p) for p in got.keys}, got.got.own
                )
                if more is None or not (more.ended or more.got.chi2 < got.got.chi2 - 1e-3):
                    break
                got = more
            if _counts(got, look.kept.get(name)):
                look.kept[name] = got
    # first those that have a double of their own: in a set without k and without another term of
    # the model a double of that one stands for it, and not for k
    for k in sorted(
        places, key=lambda k: not any(by_itself(k, q) <= best_of + near for q in places[k])
    ):
        if any(k in g for g, _ in one_of):
            continue
        news = lambda v: (
            lambda new: (
                [
                    q
                    for q in new
                    if not any(
                        q in g and any(c in g and c not in v.keys for c in now.keys if c != k)
                        for g, _ in one_of
                    )
                ]
                or new
            )
        )([q for q in v.keys if q not in now.keys])  # noqa: B023, E731
        # each of these stands in every set that does without k: where two terms together take its
        # place, that one of k and the first is needed, and one of k and the second
        there = [v for v in look.kept.values() if good(v) and k not in v.keys]
        shared_by_all = [
            q
            for q in dict.fromkeys(q for v in there for q in news(v))
            if all(q in v.keys for v in there)
        ]
        for group in [
            {k, q} for q in sorted(shared_by_all, key=lambda q: (by_itself(k, q), str(q)))[:TESTS]
        ] or [{k} | {q for q in places[k] if by_itself(k, q) <= best_of + near}]:  # noqa: B023
            # the group holds one term at least of every set that does as well. Where two others are
            # needed in the place of k, the one that stands in more of those sets, and of equal ones
            # that which comes nearer by itself
            for _ in range(TESTS):
                while (
                    still_out := [
                        v for v in look.kept.values() if good(v) and not group & set(v.keys)
                    ]
                ) and (names := [q for v in still_out for q in news(v)]):
                    group.add(
                        min(set(names), key=lambda q: (-names.count(q), by_itself(k, q), str(q)))
                    )  # noqa: B023
                # a part of the set does as well, or this is said already
                if still_out or len(group) < 2 or any(g <= group for g, _ in one_of):
                    break
                margin = (known or {}).get(frozenset(now.keys), {}).get(frozenset(group))
                if margin is None or margin < near:
                    end = without(now, k, tuple(group - {k}))
                    # as for one cause, the lowest of all the sets without them that were fitted
                    margin = min(
                        (
                            beyond(v)
                            for v in look.kept.values()
                            if v is not None and v.ended and not group & set(v.keys)
                        ),
                        default=beyond(end) if end is not None else None,
                    )
                if margin is not None and margin >= near:
                    one_of.append((frozenset(group), float(margin)))
                if (
                    margin is None
                    or margin >= near
                    or not any(good(v) and not group & set(v.keys) for v in look.kept.values())
                ):
                    break
    ended = sorted([v for v in look.kept.values() if v is not None and v.ended], key=look.criterion)
    as_good = [now] + [
        v
        for v in ended
        if frozenset(v.keys) != frozenset(now.keys) and beyond(v) <= near and leaves <= 0.0
    ]
    # a better set and something needless beside it is no other answer
    as_good = [
        v
        for v in as_good
        if not any(
            set(w.keys) < set(v.keys) and look.criterion(w) <= look.criterion(v) for w in as_good
        )
    ]
    for k in now.keys:  # by how much the best set without it is worse
        others = [beyond(v) for v in ended if k not in v.keys] + [
            m for m in [tested.get(k)] if m is not None
        ]
        rows[k]["margin"] = float(min(others)) if others else None

    # the whole table against the whole table without a cause: what a set with many sizes would do
    # that the search never fitted. It takes a name away and gives none. With no other set to
    # compare with, `margin` is None and the search has said that the cause is needed
    refused, holds = [], {}
    single = [
        k
        for k in now.keys
        if k not in aside
        and (k in tested if rows[k]["margin"] is None else rows[k]["margin"] >= near)
    ]
    if leaves <= 0.0 and say and (single or one_of):
        lowest = lambda gone: min(  # noqa: E731
            (v for v in look.kept.values() if v is not None and not set(gone) & set(v.keys)),
            key=lambda v: v.got.chi2,
            default=now,
        )
        # its chi square is never under the least one, so what it is measured against is not more
        # than it should be
        begun = lowest(())
        table, lower = (
            min(
                (
                    *([] if all_of_them is None else [all_of_them]),
                    *(all_but((), s) for s in ([now, begun] if all_of_them is None else [begun])),
                ),
                key=lambda v: v.got.chi2,
            ),
            [],
        )

        def rise(gone: tuple, needs: float) -> float | None:
            """How much worse the whole table is without them, at least. A point that is as good is
            an answer before its fit has ended, and so is one that stays worse though chi square
            fell by four times what is promised there. An answer that this could turn goes on from
            where it stood, a few times, and is None if it stays open. Where the answer is close it
            is asked from a second start."""
            least, ended, falls, best = math.inf, False, math.inf, None

            def sure(chi2: float, promised: float) -> bool:
                more = chi2 - float(table.got.chi2)
                return more < needs or more - 4.0 * promised > 4.0 * needs

            enough = float(table.got.chi2) + needs
            for s in (lowest(gone), table):
                v = all_but(gone, s, sure, enough=enough)
                more = float(v.got.chi2 - table.got.chi2)
                if more < -1.0:
                    lower.append(v)
                if more < least:
                    least, ended, falls, best = more, v.ended, v.got.promised, v
                if least < needs or least - (0.0 if ended else 4.0 * falls) > 4.0 * needs:
                    break
            for _ in range(5):
                if ended or best is None or least < needs or least - 4.0 * falls > needs:
                    break
                v = all_but(gone, best, sure, enough=enough)
                more = float(v.got.chi2 - table.got.chi2)
                if more > least - 1e-6 and not v.ended:
                    break
                least, ended, falls, best = min(more, least), v.ended, v.got.promised, v
            if ended or least < needs:
                return least
            return least - 4.0 * falls if least - 4.0 * falls > needs else None

        def needs_of(g: tuple) -> float:
            """The limit of a group. The ways in which it changes the curves are read where each of
            its causes has its expected size at least: at zero a width can do nothing, and two that
            do the same would look like two."""
            at, places = table.got.shared.copy(), [n0 + table.keys.index(k) for k in g]
            for j, k in zip(places, g):
                if float(of[k].start) != 0.0:
                    at[j] = max(at[j], begins[k])
                elif abs(at[j]) < abs(begins[k]):
                    at[j] = begins[k]
            if table.problem.bounded:
                at = np.clip(at, *(np.asarray(b, dtype=float) for b in table.problem.bounds_shared))
            A = _reduced([derivatives(table.problem, i, at, table.got.own[i]) for i in count])[1]
            return limit(near, _ways(A[:, places]))

        def as_a_set(gone: tuple, less: float) -> float:
            """How much worse all the others together are than the best set. They are a set like any
            other, and its fit among the sets can have stopped before its end."""
            return apart(
                float(table.got.chi2) + less,
                len(table.keys) - len(gone),
                float(now.got.chi2),
                len(now.keys),
                pays,
            )

        for _ in range(3):
            needs = {(k,): near for k in single} | {tuple(g): needs_of(tuple(g)) for g, _ in one_of}
            rises = {g: rise(g, c) for g, c in needs.items()}
            if not lower:
                break
            # a set without a cause stands lower than the whole table: that fit was not at its least
            table, lower = all_but((), min(lower, key=lambda v: v.got.chi2)), []
        for k in single:
            less = rises[(k,)]
            rows[k]["rises_in_the_whole_table"] = less
            rows[k]["margin"] = min(
                math.inf if rows[k]["margin"] is None else rows[k]["margin"],
                0.0 if less is None else min(less, as_a_set((k,), less)),
            )
        for g, found in list(one_of):
            less = rises[tuple(g)]
            m = found if less is None else min(found, as_a_set(tuple(g), less))
            if less is None or less < needs[tuple(g)] or m < near:
                one_of.remove((g, found))
                refused.append((g, m, less))
            else:
                holds[g] = min(m / near, less / needs[tuple(g)])
    for k in now.keys:
        j = n0 + now.keys.index(k)
        sd = float(now.got.sd[j])
        rows[k].update(
            value=float(now.got.shared[j]),
            bar=sd if math.isfinite(sd) else None,
            at_the_limit=bool(
                k not in inside
                and most.get(k)
                and abs(abs(now.got.shared[j]) - most[k]) < 1e-3 * most[k]
            ),
            at_its_bound=bool(
                any(
                    math.isfinite(b) and b != 0.0 and abs(now.got.shared[j] - b) < 1e-3 * abs(b)
                    for b in (float(of[k].lower), float(of[k].upper))
                )
            ),
        )
    # nothing more is needed: what the others could still hide in the values
    if now.keys and all(k in inside for k in now.keys):
        shared, sd, own = (
            np.asarray(now.got.shared, dtype=float),
            np.asarray(now.got.sd, dtype=float),
            now.got.own,
        )
        for k in [k for k in of if rows[k]["state"] == "not needed" and k not in inside]:
            name = frozenset(now.keys + (k,))
            if look.kept.get(name) is None or not look.kept[name].ended:
                for share in (SHARES[1], SHARES[0]):
                    look.kept[name] = look.fitted(
                        now.keys + (k,),
                        shared[:n0],
                        {**{q: now.value(q) for q in now.keys}, k: share * begins[k]},
                        own,
                        order=False,
                    )
                    if look.kept[name] is not None and look.kept[name].ended:
                        break
            with_it = look.kept[name]
            if with_it is None or not with_it.ended:
                continue
            with_it = look.fitted(
                with_it.keys,
                with_it.got.shared[:n0],
                {q: with_it.value(q) for q in with_it.keys},
                with_it.got.own,
                whole=True,
            )
            if (
                with_it is None
                or not with_it.ended
                or with_it.got.chi2 > now.got.chi2 + 1.0
                or tuple(with_it.keys[:-1]) != tuple(now.keys)
            ):
                continue
            v, b = (
                np.asarray(with_it.got.shared, dtype=float),
                np.asarray(with_it.got.sd, dtype=float),
            )
            released = (
                np.asarray(with_it.got.sd_released, dtype=float)
                if len(with_it.got.sd_released)
                else b
            )
            b = np.where(np.isfinite(released), np.fmax(released, np.nan_to_num(b)), b)
            hangs = {
                n: [float(v[j]), float(b[j])]
                for j, n in enumerate(now.problem.shared)
                if math.isfinite(sd[j])
                and sd[j] > 0.0
                and math.isfinite(b[j])
                and (abs(v[j] - shared[j]) > SMALL * sd[j] or b[j] > HANGS * sd[j])
            }
            rows[k].update(
                value=float(v[-1]),
                bar=float(b[-1]) if math.isfinite(b[-1]) else None,
                values_with_it=hangs,
            )
    values = {
        n: [float(v), float(b) if math.isfinite(b) else None]
        for n, v, b in zip(now.problem.shared, now.got.shared, now.got.sd)
    }
    # the best set of the terms of the model alone, by its own fit: among the sets of a longer list
    # that were fitted it can be missing
    if first_order is not None and say:
        rest, read, box = first_order
        only = [q if k in inside else (0.0, 0.0) for k, q in zip(all_of_them.keys, box)]
        for _, js in _ranked(rest, read, only, [pays * n for n in range(len(box) + 1)], 0.0)[:1]:
            keys = tuple(all_of_them.keys[j] for j in js)
            v = look.fitted(
                keys,
                all_of_them.got.shared[:n0],
                {k: all_of_them.value(k) for k in keys},
                all_of_them.got.own,
            )
            if _counts(v, look.kept.get(frozenset(keys))):
                look.kept[frozenset(keys)] = v
    ends_of_all = [v for v in look.kept.values() if v is not None and v.ended]
    lowest_of_all = min((v for v in ends_of_all if over(v) <= 0.0), key=costs, default=now)
    without_new = min(
        [model] + [v for v in ends_of_all if set(v.keys) <= set(inside)], key=look.criterion
    )
    return {
        "_set": now,
        "_kept": look.kept,
        # a set that the tests have found and that is better than the answer
        "_better": (lowest_of_all.keys, lowest_of_all.got.shared, lowest_of_all.got.own)
        if every_set and leaves <= 0.0 and costs(lowest_of_all) < costs(now) - 1e-3
        else None,
        # how the answer was compared with all the other sets of the causes: "fitted" where each of
        # them was fitted, "ranked" where each was ranked at first order and the best were fitted, "a
        # part" where this did not come to its end, None where it was not asked, as for a long list
        "every_set": every_set,
        "sets_fitted": len(ends_of_all),
        "close": near,
        # the names of the terms of the set in their order, where another order gives other curves
        "in_order": [of[k].name for k in now.keys] if look.matters(now) else [],
        # `holds_to`: how many times as high the limits can be before the group fails one of its tests
        "one_of": [
            {"keys": sorted(g, key=str), "margin": m, "holds_to": holds.get(g, m / near)}
            for g, m in one_of
        ],
        # each with how much worse the whole table is without it, None where that fit did not end
        "one_of_refused": [
            {"keys": sorted(g, key=str), "margin": m, "rises_in_the_whole_table": less}
            for g, m, less in refused
        ],
        "rows": rows,
        "values": values,
        "own": np.asarray(now.got.own, dtype=float).tolist(),
        "as_good": [
            {
                "keys": list(v.keys),
                "chi_square": float(v.got.chi2),
                "criterion": look.criterion(v) - best_of,
                "sizes": {k: v.value(k) for k in v.keys},
            }
            for v in as_good[:60]
        ],
        # the best set without any new cause, and how far it lies above the best set
        "without_new": {
            "keys": list(without_new.keys),
            "criterion": look.criterion(without_new) - best_of,
        },
        "chi_square": float(now.got.chi2),
        "degrees_of_freedom": int(now.got.dof),
        "leaves": leaves,
        "whole": leaves <= 0.0,
        # all the causes at once, fitted where the search had left something
        "whole_list": None
        if whole_list is None
        else {
            "chi_square": float(whole_list.got.chi2),
            "degrees_of_freedom": int(whole_list.got.dof),
            "leaves": over(whole_list),
            "ended": bool(whole_list.ended),
        },
        "samples": whole.samples,
        "ended": now.ended,
        "fits": look.fits,
        "calls": look.calls,
        "cut": bool(cut[0]),
        "moves": moves,
    }
