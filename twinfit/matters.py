"""Does each effect matter? Every term of the model left out, one at a time, and what the values and
the residuals do.

A term can improve a fit and change no value that is asked, and another one can leave nothing in the
residuals and move a value by many of its uncertainties. So a term is judged by both:

    moves        how far each value goes when the term is left out and the rest is fitted again,
                 over the uncertainty that the value has in the whole model
    rises        how much chi square rises

The two sides are not alike. One fit that does as well without a term shows that it can be left out.
That it cannot is never shown by a fit that failed, or by one that ended near the values of the
whole model: another set of values may do without it. So where chi square rises, the model without
the term is looked at along each of its values far from where it stands, `_further`, and where the
deepest dip promises less, one more fit starts from it and the lowest chi square counts. A fit
without a term has ended where the search says so, or where a whole step promises less than `LITTLE`
of what chi square has risen: the word does not hang on the rest. One that has not ended gives the
most that chi square rises, and no word, however large that is.

The answer holds for the values that are asked: every shared parameter, or those that model.py
names, `TARGETS = ("width", "place")`, the parameters of single curves among them. It is

    needed       an asked value moves by more than `SMALL` of its uncertainty, and no fit that was
                 found does as well without the term
    hidden       a value moves, and chi square rises by less than one more parameter pays for: these
                 curves do not decide, and only the physics of the term can ask for it
    local        no asked value moves, and values that each curve has for itself do
    visible      no value moves, and the residuals ask for the term
    negligible   none of these: for the asked values it may be left out, and the numbers say so
    refused      the term is held, and chi square falls by more than `REFUSED` when it is left out:
                 these curves do not want it at the size at which it is held
    unresolved   an asked value has no uncertainty, none is left to compare, the fit without the
                 term did not end, or the curves allow a size of the term that would matter: nothing
                 can be said. The same where the whole model still leaves more of chi square above
                 the noise than the term takes: it can stand for a part of what is missing. A term
                 that the curves did not hold has taken 23,000 of chi square where 500,000 were
                 left, and read "needed"

A term whose fitted size is told from zero is left out as it stands. One that stands within `TOLD`
of its uncertainties from zero has a size by chance, and the values that trade with it move by
chance when it goes. So it is weighed at the size that its theory gives, or without a theory at the
largest size that these curves allow: negligible is what has been shown to be so, and no word for
what was not seen.

`SMALL` is a third, a tolerance for a smaller model and no test of significance. A bias of a third
of the uncertainty makes the root mean square error 5% larger, where the whole model is right and
the uncertainty stays the same. Where the whole model does not describe the curves, a move says how
the values depend on the model, and not which of the two is right. The rise of chi square is read
against the Bayesian criterion of one parameter, a first look and no calibrated test. Terms that are
negligible one by one are not always so together, since one can hide another, so all of them are
left out at once too, `together`.

A term is left out by giving it the size at which it does nothing, in the model as it stands: zero
for most, a very large one for a size in the denominator, or the one that its file says, `none =
VALUE`. Whether it does nothing there is checked on the curves. A model that is built again without
a term would read wrong values where a later term writes the whole line and takes the others by
their place, so that is done only where the curves show that it is right.

How the others move is calculated at first order, from the derivatives at the end of the whole fit,
and the model without the term is then evaluated at that place: where its chi square is the one
foreseen, that is the answer. Where it is not, the model is fitted again from there and, where that
ends nowhere or as well as the whole model, from the values of the whole model too. An effect that
no term holds yet is judged before its fit, at the size of its theory, `compare.before_its_fit`."""

from __future__ import annotations

import math
from dataclasses import replace

import numpy as np

from .fit import fall_promised, fit
from .problem import Problem

SMALL = 1.0 / 3.0
# the steps after which a fit without a term is looked at, and how many times it goes on from there:
# a model that lacks a large effect is wrong on purpose, and may never settle
STEPS, ROUNDS = 10, 6
# it has ended too where a whole step promises less than this part of what chi square has risen
LITTLE = 0.01
STANDS = 0.01  # two ends whose chi squares differ by less than this are one place
# the first order holds where chi square is the one foreseen to a tenth of its rise, or to a tenth
FORESEEN = 0.1
# where the model without a term is looked at along each of its values: so many places between its
# bounds, and at these multiples of its size, or of ten uncertainties, from where it stands
LOOKS, STRIDES = 8, (-3.0, -2.0, -0.9, -0.5, 0.5, 1.0, 3.0)
# what a model leaves counts as more than the noise from this many standard deviations of chi square
# on
ABOVE = 6.0
# a held term adds no parameter, so chi square alone says whether the curves are better without it:
# a ratio of about 20 between the two, as `compare.CLOSE`
REFUSED = 6.0
TOLD = 2.0  # a fitted size within this many of its uncertainties from zero is not told from it
ALLOWED = "the largest that these curves allow"
# a term does nothing at a size where the curves differ from those before it by less than this part
# of what it does, or of the noise
SILENT = 1e-3
WORDS = {
    "needed": "needed",
    "hidden": "not determined: the fit is as good without it, but a parameter changes",
    "local": "changes only parameters of single curves",
    "visible": "visible in the residuals, with no change of a parameter",
    "negligible": "negligible for these parameters",
    "refused": "inconsistent with the curves at its fixed size: fit the size or check it",
    "unresolved": "undecided",
}


def above_the_noise(result, problem=None) -> float:
    """What chi square holds above the noise at a fit, 0 where it holds no more than chance gives.
    `problem`: its curves, whose noise can be declared as correlated. The variance of chi square is
    then (1 + phi^2) / (1 - phi^2) times that of independent samples."""
    from .uncertainty import squares_vary

    more, wider = float(result.chi2 - result.dof), 1.0 if problem is None else squares_vary(problem)
    return more if more > ABOVE * math.sqrt(2.0 * max(result.dof, 1) * wider) else 0.0


def sums_vary(problem) -> float:
    """By how much the variance of a sum of samples can exceed that of independent ones under the
    correlation that the curves declare, (1 + phi) / (1 - phi) for the largest phi. A rise of chi
    square counts as evidence from so many times what it takes for independent samples."""
    phi = max((float(rec.correlation or 0.0) for rec in problem.records), default=0.0)
    return (1.0 + phi) / (1.0 - phi)


def verdict(
    moves: dict,
    rises: float,
    samples: int,
    own: dict | None = None,
    lost=(),
    added: int = 1,
    wider: float = 1.0,
) -> str:
    """One of the words, but for `refused`, which `judged` alone says. `moves`: the asked values, in
    their uncertainties. `own`: the farthest move of each parameter that every curve has for itself,
    {name: move}. `lost`: asked values without an uncertainty. `added`: the parameters that the term
    adds. `wider`: `sums_vary` of the curves."""
    far = max((abs(v) for v in moves.values()), default=0.0) > SMALL
    seen = rises > wider * (added * math.log(samples) + 2.0)
    if far:
        return "needed" if seen else "hidden"
    if lost:
        return "unresolved"
    if not moves:  # no other parameter to compare: chi square alone decides
        return "needed" if seen else "unresolved"
    if any(abs(v) > SMALL for v in (own or {}).values()):
        return "local"
    return "visible" if seen else "negligible"


def own_moves(problem, result, own) -> tuple:
    """How far the parameters that each curve has for itself stand from those of the fit `result`,
    in their uncertainties: for each name the farthest, {name: (move, curve)}, and the names without
    an uncertainty."""
    from .best import own_bars

    out, lost = {}, set()
    for k, bars in enumerate(own_bars(problem, result)):
        for j, name in enumerate(problem.own):
            value, bar = bars[name]
            if not bar or not math.isfinite(bar):
                lost.add(name)
                continue
            move = float((own[k][j] - value) / bar)
            if name not in out or abs(move) > abs(out[name][0]):
                out[name] = (move, problem.records[k].name or f"curve {k + 1}")
    return out, sorted(lost)


def _settled(problem, shared, own, least: float) -> tuple:
    """The fit from one start, gone on from where it stopped while chi square falls, whether it has
    ended, and what a whole step still promises there. `least`: the chi square of the whole model. A
    search that goes up has stalled, and it is left where it stood lowest."""
    got = fit(problem, shared, own, max_iter=STEPS)
    for k in range(ROUNDS):
        promised = (
            0.0
            if got.converged
            else fall_promised(
                problem, np.asarray(got.shared, dtype=float), np.asarray(got.own, dtype=float)
            )
        )
        if got.converged or got.chi2 > least and promised < LITTLE * (got.chi2 - least):
            return got, True, promised
        more = fit(problem, got.shared, got.own, max_iter=STEPS) if k + 1 < ROUNDS else None
        if (
            more is None
            or not more.chi2 <= got.chi2
            or got.chi2 - more.chi2 < STANDS
            and not more.converged
        ):
            break
        got = more
    return got, False, promised


def _further(problem, shared, own, chi2: float, parts: list, sd: dict) -> tuple | None:
    """Where else the search for a model without a term can start: the deepest dip of chi square
    along each shared value in its turn, the others as they stand and those of single curves
    following at first order, but for the dip in which it stands. (shared, own, the place of the
    value) or None where there is no other, or where a whole step from its lowest point promises no
    less than `chi2`, what the model stands at. `sd`: {place of a value: its uncertainty}. It is one
    look and one start, no search of every minimum."""
    count, best = range(len(problem.records)), None
    span = [
        u[:, w > 1e-10 * w[0]] if w.size and w[0] > 0.0 else u[:, :0]
        for u, w in (np.linalg.svd(q, full_matrices=False)[:2] for _, _, q in parts)
    ]

    def left(at) -> tuple:
        r = [problem.whitened(k, at, own[k]) for k in count]
        return r, sum(float(np.sum((v - u @ (u.T @ v)) ** 2)) for v, u in zip(r, span))

    here = left(np.asarray(shared, dtype=float))[1]
    for j, v in enumerate(shared):
        low, high = (
            (float(problem.bounds_shared[0][j]), float(problem.bounds_shared[1][j]))
            if problem.bounded
            else (-math.inf, math.inf)
        )
        stride = max(abs(v), 10.0 * sd.get(j, 0.0)) or 1.0
        places = [v + stride * q for q in STRIDES]
        if math.isfinite(high - low) and high > low:
            places += (
                list(np.geomspace(low, high, LOOKS))
                if low > 0.0 and high > 1e3 * low
                else [low + (high - low) * (i + 0.5) / LOOKS for i in range(LOOKS)]
            )
        turned = np.array(shared, dtype=float)
        turned[j] = -v
        with np.errstate(all="ignore"):
            try:
                # the curve does not know the sign of this value: what lies beyond zero is what lies
                # on this side
                same = (
                    v != 0.0
                    and low <= -v <= high
                    and abs(left(turned)[1] - here) <= 1e-6 * max(here, 1.0)
                )
            except (ValueError, ArithmeticError, np.linalg.LinAlgError):
                same = False
        seen = [(float(v), here, None)]
        for p in places:
            if not low <= p <= high or p == v or same and p * v < 0.0:
                continue
            at = np.array(shared, dtype=float)
            at[j] = p
            with np.errstate(all="ignore"):
                try:
                    r, c = left(at)
                except (ValueError, ArithmeticError, np.linalg.LinAlgError):
                    continue
            if math.isfinite(c):
                seen.append((float(p), c, (at, r)))
        seen.sort(key=lambda q: q[0])
        for i, (p, c, there) in enumerate(seen):
            if (
                there is not None
                and all(c < seen[q][1] for q in (i - 1, i + 1) if 0 <= q < len(seen))
                and (best is None or c < best[0])
            ):
                best = (c, j, there, seen[max(i - 1, 0)][0], seen[min(i + 1, len(seen) - 1)][0])
    if best is None:
        return None
    c, j, (at, r), a, b = best
    for _ in range(LOOKS):  # to the lowest point of the dip, by thirds
        for p in (a + (b - a) / 3.0, b - (b - a) / 3.0):
            there = np.array(at)
            there[j] = p
            with np.errstate(all="ignore"):
                try:
                    q, d = left(there)
                except (ValueError, ArithmeticError, np.linalg.LinAlgError):
                    continue
            if math.isfinite(d) and d < c:
                c, at, r = d, there, q
        third = (b - a) / 3.0
        a, b = max(a, at[j] - third), min(b, at[j] + third)
    follow = [
        np.asarray(own[k], dtype=float)
        + (np.linalg.lstsq(parts[k][2], r[k], rcond=1e-10)[0] if parts[k][2].shape[1] else 0.0)
        for k in count
    ]
    if problem.bounded:
        follow = [np.clip(o, *problem.own_bounds(k)) for k, o in zip(count, follow)]
    follow = np.array(follow, dtype=float).reshape(np.shape(own))
    with np.errstate(all="ignore"):
        try:
            promised = sum(
                float(np.sum(problem.whitened(k, at, follow[k]) ** 2)) for k in count
            ) - fall_promised(problem, at, follow)
        except (ValueError, ArithmeticError, np.linalg.LinAlgError):
            return None
    return (at, follow, j) if promised < chi2 - STANDS else None


def _chain(first, terms: list, whole, result) -> tuple:
    """The working models one after the other, each with the values that the whole fit gives them,
    and the cell of each held term. The last one is the whole model."""
    from .loop import hold_in

    # one noise for all, that of the whole model
    problem, place = (
        first.with_records([replace(r) for r in whole.records]),
        len(first.shared),
    )
    at, cells = [float(v) for v in result.shared[:place]], {}
    steps = [(problem, np.array(at))]

    class Now:
        own = result.own

    for k, (term, hold) in enumerate(terms):
        Now.shared = np.array(at)
        if hold:
            problem, entry = hold_in(problem, Now, term)
            cells[k] = next(iter(entry.values()))[2]
        else:
            problem = term.extend(problem, Now)
            at.append(float(result.shared[place]))
            place += 1
        steps.append((problem, np.array(at)))
    return steps, cells


def _curves(problem, values, own) -> list:
    return [
        np.asarray(problem.predict(k, values, own[k]), dtype=float) / rec.sd
        for k, rec in enumerate(problem.records)
    ]


def _apart(a: list, b: list) -> float:
    d = max((float(np.max(np.abs(p - q))) for p, q in zip(a, b)), default=0.0)
    return d if math.isfinite(d) else math.inf


def _held_at(cells: dict, sizes: dict, make):
    """What `make()` gives with the held terms of `sizes` at those sizes."""
    was = {k: cells[k]["value"] for k in sizes}
    for k, v in sizes.items():
        cells[k]["value"] = v
    try:
        return make()
    finally:
        for k, v in was.items():
            cells[k]["value"] = v


def silent(steps: list, cells: dict, terms: list, own, said: dict | None = None) -> dict:
    """{place of a term: the size at which it does nothing}, for those that have one: with that size
    the curves are those of the model before the term. `said`: the sizes that the files of the terms
    give."""
    out = {}
    for k, (term, hold) in enumerate(terms):
        (before, v0), (after, v1) = steps[k], steps[k + 1]
        size = float(cells[k]["value"]) if hold else float(v1[-1])
        try:
            stood, now = _curves(before, v0, own), _curves(after, v1, own)
        except (ValueError, ArithmeticError):
            continue
        does = _apart(stood, now)
        for none in ([float(said[k])] if said and k in said else []) + [
            0.0,
            1e3 * size,
            1e6 * size,
            1e-3 * size,
        ]:
            with np.errstate(all="ignore"):
                try:
                    curves = (
                        _held_at(cells, {k: none}, lambda: _curves(after, v1, own))
                        if hold
                        else _curves(after, np.append(v0, none), own)
                    )  # noqa: B023
                except (ValueError, ArithmeticError):
                    continue
            if _apart(stood, curves) <= SILENT * max(does, 1.0):
                out[k] = none
                break
    return out


def _lacking(first, terms: list, whole, result, out: set, chain: tuple) -> tuple:
    """The model without the terms at the places `out`, on the records of `whole`, not fitted, and
    the places in `whole` of the shared values that it keeps. `chain`: what `_chain` gives, and what
    `silent` does."""
    steps, cells, none = chain
    names, (last, values) = list(whole.shared), steps[-1]
    place_of = {k: names.index(n) for k, n in _places(first, terms, names) if k >= 0}
    stay = [j for j in range(len(names)) if j not in {place_of[k] for k in out if k in place_of}]
    if all(k in none for k in out):
        gone, held = (
            {place_of[k]: none[k] for k in out if k in place_of},
            {k: none[k] for k in out if k in cells},
        )

        def model(x, shared, own, design):
            full = np.empty(len(names))
            full[stay] = shared
            for j, v in gone.items():
                full[j] = v
            return _held_at(cells, held, lambda: last.model(x, full, own, design))

        box = (last.bounds_shared[0][stay], last.bounds_shared[1][stay]) if last.bounded else None
        return Problem(
            last.records,
            model,
            [names[j] for j in stay],
            last.own,
            list(values[stay]),
            [np.array(row, dtype=float) for row in result.own],
            None,
            "without " + ", ".join(terms[k][0].name for k in sorted(out)),
            box,
            last._bounds_own,
        ), stay
    from .loop import hold_in

    begin = min(out)
    problem, at = steps[begin][0], list(steps[begin][1])
    later = [k for k in range(begin, len(terms)) if k not in out]
    # the values before the first term that is left out keep their places
    kept = len(steps[begin][1])
    if any(_reads_the_others(terms[k], *steps[k], result.own, kept) for k in later):
        raise ValueError(
            "no size is known at which it does nothing, and a term after it reads the "
            "other values by their place. Its file can say the size, `none = VALUE`"
        )

    class Now:
        own = result.own

    for k in later:
        term, hold = terms[k]
        Now.shared = np.array(at)
        if hold:
            problem = hold_in(problem, Now, term)[0]
        else:
            problem = term.extend(problem, Now)
            at.append(float(result.shared[place_of[k]]))
    return problem, stay


def _reads_the_others(entered: tuple, before, values, own, fixed: int = 0) -> bool:
    """Whether a term reads the shared values that stand before its own by a place that can change.
    The first `fixed` of them keep their places in every model that is compared, so a term may read
    those. It is given a model that draws the same curves, with the same centers, whatever the
    values: a term that reads its own value alone then draws the same curves too."""
    from .loop import hold_in

    term, hold = entered
    of = {id(rec.design): own[k] for k, rec in enumerate(before.records)}

    def same_curves(x, s, o, design):
        return before.model(x, values, of.get(id(design), own[0]), design)

    def same_centers(s, o, design):
        return before.centre(values, of.get(id(design), own[0]), design)

    class Now:
        shared = values

    Now.own = own
    still = Problem(
        before.records,
        same_curves,
        before.shared,
        before.own,
        list(values),
        [np.array(row, dtype=float) for row in own],
        None if before.centre is None else same_centers,
        before.name,
        before._bounds_shared,
        before._bounds_own,
    )
    larger, tail = (
        (hold_in(still, Now, term)[0], [])
        if hold
        else (term.extend(still, Now), [float(term.start)])
    )
    stood = _curves(larger, np.append(values, tail), own)
    for i, v in enumerate(values):
        if i < fixed:
            continue
        moved = np.append(values, tail)
        moved[i] = v * 1.01 or 0.01
        try:
            if _apart(stood, _curves(larger, moved, own)) > 1e-9:
                return True
        except (ValueError, ArithmeticError):
            return True
    return False


def _idle(problem, values, own, sd: list, whole, shared, where: list) -> list:
    """The shared values, by their place, whose change moves the curves by nothing against what it
    does in the whole model."""
    stood, out = _curves(problem, values, own), []
    for i, v in enumerate(values):
        moved = np.array(values, dtype=float)
        moved[i] = v + (sd[i] if math.isfinite(sd[i]) and sd[i] > 0 else 0.01 * abs(v) or 0.01)
        if problem.bounded and moved[i] > problem.bounds_shared[1][i]:
            moved[i] = 2 * v - moved[i]
        there = np.array(shared, dtype=float)
        there[where[i]] = moved[i]
        try:
            if _apart(stood, _curves(problem, moved, own)) <= 10 * SILENT * _apart(
                _curves(whole, shared, own), _curves(whole, there, own)
            ):
                out.append(i)
        except (ValueError, ArithmeticError):
            continue
    return out


def _response(parts: list, keep: list, miss: list) -> tuple:
    """What the values at the places `keep`, and those that each curve has for itself, do at first
    order to take up `miss`, one whitened array a record. `parts`: (residual, derivatives by the
    shared values, by the own ones) of each record at the end of the whole fit. Returns the moves of
    the shared values, of the own ones, chi square after them, and the uncertainties of the shared
    values in this model."""
    n, blocks = len(keep), []
    N, g = np.zeros((n, n)), np.zeros(n)
    for (_, A, own), m in zip(parts, miss):
        a = A[:, keep]
        q = np.linalg.svd(own, full_matrices=False) if own.shape[1] else None
        u = (
            q[0][:, q[1] > 1e-10 * q[1][0]]
            if q is not None and q[1][0] > 0
            else np.zeros((m.size, 0))
        )
        rest = a - u @ (u.T @ a)
        N, g = N + rest.T @ rest, g + rest.T @ (m - u @ (u.T @ m))
        blocks.append((a, own, m))
    scale = np.sqrt(np.diag(N))
    scale[scale == 0.0] = 1.0
    inverse = np.linalg.pinv(N / np.outer(scale, scale), rcond=1e-14, hermitian=True) / np.outer(
        scale, scale
    )
    ds = inverse @ g
    do = [
        np.linalg.lstsq(own, m - a @ ds, rcond=1e-10)[0] if own.shape[1] else np.zeros(0)
        for a, own, m in blocks
    ]
    return (
        ds,
        do,
        float(sum(np.sum((m - a @ ds - own @ d) ** 2) for (a, own, m), d in zip(blocks, do))),
        np.sqrt(np.clip(np.diag(inverse), 0.0, None)),
    )


def without(
    first,
    terms: list,
    whole,
    result,
    out: set,
    sizes: dict | None = None,
    parts: list | None = None,
    chain: tuple | None = None,
) -> dict:
    """The model with every term but those at the places `out`, and how far the values go from those
    of the whole fit `result`. `first`: the model before its first term. `terms`: (term, hold) in
    the order in which they entered. `sizes`: {place of the term: size}, the terms that are weighed
    at that size and not at the fitted one: the curves to fit are then those of the whole model with
    them, with no noise."""
    from .fit import derivatives

    names, shared, sizes = list(whole.shared), np.asarray(result.shared, dtype=float), sizes or {}
    parts = parts or [
        derivatives(whole, k, shared, np.asarray(result.own[k], dtype=float))
        for k in range(len(whole.records))
    ]
    if chain is None:
        steps, cells = _chain(first, terms, whole, result)
        chain = steps, cells, silent(steps, cells, terms, result.own)
    problem, where = _lacking(first, terms, whole, result, out, chain)
    kept, start, own0 = (
        [names[j] for j in where],
        shared[where],
        np.asarray(result.own, dtype=float),
    )
    place_of = {k: names.index(n) for k, n in _places(first, terms, names) if k >= 0}
    count = range(len(whole.records))
    idle = _idle(problem, start, own0, [result.sd[j] for j in where], whole, shared, where)
    # with the term another one goes: what one term does along a way does nothing where another
    # makes the way endless
    if idle:
        more = {k for k, j in place_of.items() if j in {where[i] for i in idle}}
        if len(more) < len(idle):
            raise ValueError(f"without it {', '.join(kept[i] for i in idle)} moves no curve")
        return dict(
            without(
                first,
                terms,
                whole,
                result,
                out | more,
                {k: v for k, v in sizes.items() if k not in more},
                parts,
                chain,
            ),
            gone_with_it=[terms[k][0].name for k in sorted(more)],
        )
    # what the model leaves without the terms, before any value moves
    measured = [
        (rec.y - problem.predict(k, start, own0[k])) / rec.sd
        for k, rec in zip(count, whole.records)
    ]
    free = [i for i, j in enumerate(where) if j not in result.at_bound]
    in_data = _response(parts, [where[i] for i in free], measured)[2] - result.chi2
    least, miss = float(result.chi2), measured
    if sizes:  # the curves that the whole model draws with these terms at those sizes
        sized = shared.copy()
        for k, v in sizes.items():
            sized[place_of[k]] = v
        curves = [np.asarray(whole.predict(k, sized, own0[k]), dtype=float) for k in count]
        problem = problem.with_records([replace(r, y=c) for r, c in zip(whole.records, curves)])
        least, miss = 0.0, [problem.whitened(k, start, own0[k]) for k in count]
    ds, do, foreseen, sd = _response(parts, [where[i] for i in free], miss)
    at, own = start.copy(), own0 + np.array(do).reshape(own0.shape)
    at[free] += ds
    inside = np.isfinite(at).all() and np.isfinite(own).all()
    if problem.bounded and inside:
        inside = bool(
            np.all((at >= problem.bounds_shared[0]) & (at <= problem.bounds_shared[1]))
            and all(
                np.all((own[k] >= problem.own_bounds(k)[0]) & (own[k] <= problem.own_bounds(k)[1]))
                for k in count
            )
        )
    try:
        there = (
            sum(float(np.sum(problem.whitened(k, at, own[k]) ** 2)) for k in count)
            if inside
            else math.inf
        )
    except (ValueError, ArithmeticError):
        there = math.inf
    # one so near the tolerance is fitted again
    sure = lambda moves: all(not 0.8 * SMALL < abs(v) < 1.25 * SMALL for v in moves)  # noqa: E731
    moved = [
        d / result.sd[where[i]]
        for i, d in zip(free, ds)
        if math.isfinite(result.sd[where[i]]) and result.sd[where[i]] > 0
    ]
    bars = {
        kept[i]: float(b / result.sd[where[i]])
        for i, b in zip(free, sd)
        if math.isfinite(result.sd[where[i]]) and result.sd[where[i]] > 0
    }
    ends, why, ended, got, looked, promised = [], None, True, None, None, 0.0
    # what makes the word "needed" or "seen", as in `verdict`
    seen = lambda chi2: chi2 - least > (len(names) - len(where)) * math.log(whole.samples) + 2.0  # noqa: E731
    if not (
        len(free) == len(where)
        and abs(there - foreseen) <= max(FORESEEN * abs(foreseen - least), FORESEEN)
        and sure(moved)
    ):
        for s0, o0 in ([(at, own)] if inside and math.isfinite(there) else []) + [(start, own0)]:
            try:
                ends.append(_settled(problem, s0, o0, least))
            except (ValueError, ArithmeticError, np.linalg.LinAlgError) as err:
                why = why or str(err)
                continue
            # the second start lies as near as the first. What could do without the term lies
            # further away
            if ends[-1][1] and seen(ends[-1][0].chi2):
                break
        if not ends:
            raise ValueError(why)
        got, ended, promised = min(ends, key=lambda f: f[0].chi2)
        at, own, there = (
            np.asarray(got.shared, dtype=float),
            np.asarray(got.own, dtype=float),
            float(got.chi2),
        )
    if seen(there):
        far = _further(
            problem,
            at,
            own,
            there,
            parts,
            {i: float(result.sd[j]) for i, j in enumerate(where) if math.isfinite(result.sd[j])},
        )
        if far:
            looked = {"along": kept[far[2]], "from": float(far[0][far[2]])}
            try:
                with np.errstate(all="ignore"):
                    other, stood, more = _settled(problem, *far[:2], least)
            except (ValueError, ArithmeticError, np.linalg.LinAlgError) as err:
                looked["why_not"] = str(err)
            else:
                looked.update(
                    chi_square_rises=float(other.chi2 - least),
                    ended=stood,
                    taken=bool(other.chi2 < there - STANDS),
                )
                if looked["taken"]:
                    got, ended, promised, at, own, there = (
                        other,
                        stood,
                        more,
                        np.asarray(other.shared, dtype=float),
                        np.asarray(other.own, dtype=float),
                        float(other.chi2),
                    )
    if got is not None:
        bars = {
            n: float(got.sd[i] / result.sd[j])
            for i, (n, j) in enumerate(zip(kept, where))
            if math.isfinite(got.sd[i]) and math.isfinite(result.sd[j]) and result.sd[j] > 0
        }
    lost = [
        n for n, j in zip(kept, where) if not (math.isfinite(result.sd[j]) and result.sd[j] > 0.0)
    ]
    moves = {
        n: float((at[i] - shared[j]) / result.sd[j])
        for i, (n, j) in enumerate(zip(kept, where))
        if n not in lost
    }
    each, each_lost = own_moves(whole, result, own)
    return {
        "ended": ended,
        "how": "fitted again" if got is not None else "first order",
        "looked_further": looked,
        "a_step_promises": float(promised),
        "chi_square_rises": float(in_data if sizes else there - least),
        "chi_square_of_each_start": [float(f[0].chi2) for f in ends],
        "moves": moves,
        "uncertainty_over_that_of_the_whole_model": bars,
        "own_moves": {n: list(v) for n, v in each.items()},
        "without_an_uncertainty": lost,
        "own_without_an_uncertainty": each_lost,
        "values": {n: float(at[i]) for i, n in enumerate(kept)},
    }


def _places(first, terms: list, names: list) -> list:
    """Each shared parameter of the whole model with the place of the term that brought it, -1 for
    the first model."""
    out, at = [(-1, n) for n in names[: len(first.shared)]], len(first.shared)
    for k, (_, hold) in enumerate(terms):
        if not hold:
            out.append((k, names[at]))
            at += 1
    return out


def judged(
    row: dict,
    samples: int,
    targets=None,
    added: int = 1,
    leaves: float = 0.0,
    wider: float = 1.0,
) -> str:
    """The word for one fit without a term, on the values that are asked. `row["weighed_at"]` says
    at which size: the largest that the curves allow can show that a term is negligible, and never
    that it is needed. `leaves`: what the whole model still leaves above the noise. A term that
    takes less than that has no word that rests on the residuals."""
    said = _judged(row, samples, targets, added, wider)
    return (
        "unresolved"
        if said in ("needed", "local", "visible")
        and leaves > 0.0
        and row["chi_square_rises"] < leaves
        else said
    )


def _judged(row: dict, samples: int, targets, added: int, wider: float = 1.0) -> str:
    if row.get("hold") and row.get("chi_square_rises", 0.0) < -REFUSED:
        return "refused"
    # where a search stopped is the most that chi square rises. However much it is, a better fit may
    # stand elsewhere
    if not row["ended"]:
        return "unresolved"
    own = {n: v[0] for n, v in row["own_moves"].items()}
    every = {**own, **row["moves"]}
    asked = {n: v for n, v in every.items() if n in targets} if targets else row["moves"]
    lost = (
        [
            n
            for n in row["without_an_uncertainty"] + row["own_without_an_uncertainty"]
            if n in targets
        ]
        if targets
        else row["without_an_uncertainty"]
    )
    if row.get("weighed_at", {}).get("from") == ALLOWED:
        said = verdict(asked, row["chi_square_rises"], samples, None, lost, added, wider)
        return "unresolved" if said in ("needed", "hidden") else said
    return verdict(
        asked,
        row["chi_square_rises"],
        samples,
        {n: v for n, v in own.items() if n not in asked},
        lost,
        added,
        wider,
    )


def matters(first, terms: list, whole, result, targets=None, none: dict | None = None) -> dict:
    """Each term of the model `whole` left out in its turn, and then all those that are negligible
    together. `targets`: the names of the values that are asked, shared ones or those of single
    curves. None: every shared one. `none`: {place of a term: the size at which it does nothing},
    where its file says it."""
    unknown = [n for n in targets or () if n not in tuple(whole.shared) + tuple(whole.own)]
    if unknown:
        raise ValueError(
            f"TARGETS of model.py names {', '.join(map(repr, unknown))}, and the model "
            "has no such value: its values are "
            f"{', '.join(tuple(whole.shared) + tuple(whole.own))}"
        )
    from .fit import derivatives

    rows, samples, place = [], whole.samples, len(first.shared)
    leaves = above_the_noise(result, whole)
    # once, for every term
    parts = [
        derivatives(
            whole, k, np.asarray(result.shared, dtype=float), np.asarray(result.own[k], dtype=float)
        )
        for k in range(len(whole.records))
    ]
    steps, cells = _chain(first, terms, whole, result)
    if (
        _apart(
            _curves(steps[-1][0], steps[-1][1], result.own),
            _curves(whole, result.shared, result.own),
        )
        > SILENT
    ):
        raise ValueError("the model built again from its terms is not the one that was fitted")
    chain = steps, cells, silent(steps, cells, terms, result.own, none)
    for k, (term, hold) in enumerate(terms):
        row, against = (
            {
                "term": term.name,
                "hold": bool(hold),
                "does": math.sqrt(
                    sum(
                        float(np.sum((b - a) ** 2))
                        for a, b in zip(
                            _curves(*steps[k], result.own), _curves(*steps[k + 1], result.own)
                        )
                    )
                ),
                # what it does to the curves as it stands, in standard deviations, no other
                # value following
                "changes": max(
                    float(np.max(np.abs(b - a) * rec.sd))
                    for a, b, rec in zip(
                        _curves(*steps[k], result.own),
                        _curves(*steps[k + 1], result.own),
                        whole.records,
                    )
                ),
            },
            None,
        )
        if not hold:
            size, bar = float(result.shared[place]), float(result.sd[place])
            place += 1
            if (
                math.isfinite(bar)
                and bar > 0.0
                and abs(size) < TOLD * bar
                and hasattr(term, "hold")
            ):
                known = term.theory is not None
                taken = (
                    float(term.theory[0])
                    if known
                    else math.copysign(abs(size) + TOLD * bar, size or 1.0)
                )
                taken = float(
                    np.clip(taken, getattr(term, "lower", -np.inf), getattr(term, "upper", np.inf))
                )
                row["weighed_at"], against = (
                    {"size": taken, "from": "its theory" if known else ALLOWED},
                    {k: taken},
                )
        try:
            row.update(without(first, terms, whole, result, {k}, against, parts, chain))
        except (ValueError, ArithmeticError, np.linalg.LinAlgError) as err:
            rows.append(dict(row, ended=False, why_not=str(err), verdict="unresolved"))
            continue
        row["verdict"] = judged(row, samples, targets, 0 if hold else 1, leaves, sums_vary(whole))
        rows.append(row)
    small = {k for k, r in enumerate(rows) if r["verdict"] == "negligible"}
    together = None
    if len(small) > 1:
        try:
            # each at the size at which it was weighed alone
            weighed = {k: rows[k]["weighed_at"] for k in sorted(small) if rows[k].get("weighed_at")}
            got = without(
                first,
                terms,
                whole,
                result,
                small,
                {k: w["size"] for k, w in weighed.items()},
                parts,
                chain,
            )
            if any(w["from"] == ALLOWED for w in weighed.values()):
                got["weighed_at"] = {"from": ALLOWED}
            together = dict(
                got,
                terms=[rows[k]["term"] for k in sorted(small)],
                verdict=judged(
                    got,
                    samples,
                    targets,
                    sum(not terms[k][1] for k in small),
                    leaves,
                    sums_vary(whole),
                ),
            )
        except (ValueError, ArithmeticError, np.linalg.LinAlgError):
            together = None
    return {
        "terms": rows,
        "together": together,
        "samples": samples,
        "leaves": leaves,
        "targets": list(targets) if targets else None,
        "at_a_bound": [whole.shared[j] for j in result.at_bound],
    }


def farthest(row: dict, targets=None) -> tuple | None:
    """The asked value that moves most, and by how many of its uncertainties."""
    own = {n: v[0] for n, v in (row.get("own_moves") or {}).items()}
    asked = (
        {n: v for n, v in {**own, **(row.get("moves") or {})}.items() if n in targets}
        if targets
        else row.get("moves") or {}
    )
    return max(asked.items(), key=lambda q: abs(q[1])) if asked else None


def farthest_own(row: dict) -> tuple | None:
    """The value of a single curve that moves most: its name, the move and the curve."""
    return max(
        ((n, v[0], v[1]) for n, v in (row.get("own_moves") or {}).items()),
        key=lambda q: abs(q[1]),
        default=None,
    )


def two(v: float) -> str:
    return f"{float(format(v, '.2g')):,g}"


def _as_far(r: dict) -> str:
    """How much chi square rises where the search without a term did not end: at most what it stands
    at, and what is left of it after the whole step that first order still asks for."""
    if "chi_square_rises" not in r:
        return ""
    most, less = r["chi_square_rises"], r["chi_square_rises"] - r.get("a_step_promises", math.inf)
    return f"at most {two(most)}" + (
        f", and {two(less)} if its next step gave all that it promises" if less > 0.0 else ""
    )


def _signed(v: float) -> str:
    return ("+" if v > 0 else "") + two(v)


def page(out: dict) -> list:
    """The table for the page of a turn."""
    asked = ", ".join(out["targets"]) if out.get("targets") else "every shared parameter"
    lines = [
        "",
        "## Terms of the model",
        "",
        "Each term was left out in turn and the others were fitted again. The result refers to "
        f"{asked}. A change of a parameter below a third of its standard error is neglected.",
        "",
    ]
    for r in out["terms"] + (
        [dict(out["together"], term="all negligible terms together")] if out.get("together") else []
    ):
        if not r["ended"]:
            why = r.get("why_not") or "the fit without it did not converge"
            rises = _as_far(r)
            lines.append(
                f"- {r['term']}: {WORDS[r['verdict']]}, since {why}."
                + (f" χ² increases by {rises}." if rises else "")
            )
            continue
        far, own = farthest(r, out.get("targets")), farthest_own(r)
        both = (
            f", together with {', '.join(r['gone_with_it'])}, which has no effect without it"
            if r.get("gone_with_it")
            else ""
        )
        bar = (r.get("uncertainty_over_that_of_the_whole_model") or {}).get(far[0]) if far else None
        rise = r["chi_square_rises"]
        parts = [f"χ² {'in' if rise >= 0.0 else 'de'}creases by {two(abs(rise))}"]
        if far:
            parts.append(
                f"{far[0]} changes most, by {_signed(far[1])} standard errors"
                + (f", and its standard error is {two(bar)} times as large" if bar else "")
            )
        if own:
            parts.append(
                f"the {own[0]} of {own[2]} changes most of the parameters of single curves, by "
                f"{_signed(own[1])} standard errors"
            )
        lines.append(
            f"- {r['term']}{both}: {WORDS[r['verdict']]}{r.get('but', '')}. Without it "
            + ". ".join([parts[0], *(q[:1].upper() + q[1:] for q in parts[1:])])
            + "."
        )
    less = [
        r["term"]
        for r in out["terms"]
        if r["verdict"] == "unresolved"
        and 0.0 < r.get("chi_square_rises", 0.0) < out.get("leaves", 0.0)
    ]
    if less:
        lines += [
            "",
            f"The χ² of the whole model still lies {two(out['leaves'])} above the noise, more than the "
            f"part removed by {', '.join(less)}. Such a term can stand for a part of a missing effect.",
        ]
    if out.get("leaves", 0.0) > 0.0:
        lines += [
            "",
            "The whole model does not describe the curves yet, so these results are provisional.",
        ]
    for r in out["terms"]:
        far = r.get("looked_further") or {}
        if far.get("taken") and r["ended"]:
            lines += [
                "",
                f"Without {r['term']} the minimum of χ² lies at other values of the parameters, "
                f"{', '.join(f'{n} = {v:.4g}' for n, v in r['values'].items())}, with an increase of χ² "
                f"by {two(r['chi_square_rises'])}. Another measurement or a known value of these "
                "parameters can distinguish the two solutions.",
            ]
    apart = [
        r["term"]
        for r in out["terms"]
        if len(r.get("chi_square_of_each_start") or []) == 2
        and abs(r["chi_square_of_each_start"][0] - r["chi_square_of_each_start"][1]) >= STANDS
    ]
    if apart:
        lines += [
            "",
            f"Without {', '.join(apart)} the fits from two starting points end at different minima. The "
            "lower χ² is used, and a lower one may exist.",
        ]
    weak = [
        f"{r['term']} at {two(r['weighed_at']['size'])}, {r['weighed_at']['from']}"
        for r in out["terms"]
        if r.get("weighed_at")
    ]
    if weak:
        lines += [
            "",
            "The fitted size is consistent with zero, so another size was used for the test: "
            f"{'. '.join(weak)}.",
        ]
    if out.get("at_a_bound"):
        lines += [
            "",
            f"At a bound in the whole model: {', '.join(out['at_a_bound'])}. The other parameters "
            "compensate this, and their changes can be larger than the effect itself.",
        ]
    return lines
