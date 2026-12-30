"""The candidates of a stage developed as fitted models, and the default choice among them.

At first order a candidate is ranked with no fit (propose.py). That is where a stage begins and not
where it ends: a term that is not small moves the estimates by more, or otherwise, than first order
says. So the most plausible candidates, three by default, are each made into a model with one
parameter more (mechanisms.py), fitted from the current fit, and set beside each other: what each
gains, what its own parameter comes back as, what it does to every other parameter, and what the
criteria say (criteria.py).

    table = develop(problem, result, [mechanism, ...])
        each candidate fitted, in the order given
    law = null_gains(problem, result, mechanisms, sets=30)
        the gains that the same candidates reach on synthetic sets of the working model: the law of
        a gain when nothing is missing
    choice = decide(table, law)                                  the default choice of the stage
    held = carried(problem, result, mechanism)
        a term on theory that the records cannot fix: held at its theory size, with what the bar of
        the theory costs each estimate
    trial = on_the_twin(problem, result, table[0], sets=30)
        the chosen candidate put into synthetic records: what the working model then shows, and what
        the whole procedure returns

`workers` above 1 runs the synthetic sets in several processes. The processes are forked, so a model
written in a file or in the session both work. Each process should use one thread of the linear
algebra library: with many, a fork can hang, and the sets would not run faster.

What a developed candidate does not settle. Two candidates with nearly the same gain cannot be told
apart by these records. A gain is the gain of the best form that was tried, and the true term may
have another form. And an estimate made after a candidate was chosen for its gain was chosen after
looking: its bar keeps its level only once synthetic records with the term have shown what the whole
procedure returns."""

from __future__ import annotations

from dataclasses import replace

import numpy as np

from .criteria import choose, criteria, family_threshold, level_of
from .pool import Lazy
from .pool import in_order as _map
from .fit import basis, fit, reduced
from .linear import Linear
from .twin import replicas


from .seeds import seed_of


def working_fit_of(problem, result) -> str:
    """A short digest of a working fit: the abscissae, the values and the weights of its records,
    the names of its parameters and their fitted values. A law of the gains holds for the fit that
    it was simulated from, and `decide` reads this to refuse one that was simulated from other
    records, other weights or another working model. Two models that give the same fitted values to
    the last digit on the same records are not told apart: the model is a function, and a function
    has no digest. And the same model fitted again to another tolerance is another fit here, to its
    last digit: its law is simulated again, which costs a run and cannot mislead."""
    import hashlib

    h = hashlib.sha256()
    for rec in problem.records:
        for arr in (rec.x, rec.y, rec.sd):
            h.update(np.ascontiguousarray(arr, dtype=float).tobytes())
    h.update(("|".join(problem.shared) + "||" + "|".join(problem.own)).encode())
    h.update(np.ascontiguousarray(result.shared, dtype=float).tobytes())
    h.update(np.ascontiguousarray(result.own, dtype=float).tobytes())
    return h.hexdigest()[:16]


# two searches whose chi squares differ by less than this ended at one place: the first of them is
# kept
SAME = 0.01
# the shares of its size at which a term is held, one after the other, while the other parameters
# follow
GROWS = (0.25, 0.5, 1.0)
# the same where they could not follow such steps, as the place of a line that the term moves by
# many widths
FINER = tuple(k / 16.0 for k in range(1, 17))
ON = 2  # the searches more that one gets whose chi square still falls at its last step
# the sizes looked at between those that the author of a term wrote and the place at which it does
# nothing, each half as far from it as the one before
HALVES = 60
# what is known of a term where nothing could be looked at
UNSEEN = {"none": None, "fall": 0.0, "size": None, "still": None, "fall_at": None}
# a fit on the way ends when its step is this share of a standard deviation: the last one, with the
# term free, is as exact as any other
ON_THE_WAY = 0.1


def why_not_ended(got, max_iter: int = 80) -> str:
    """Why a fit has not ended, for the reader who has to do something about it."""
    if got.still_asks:
        return (
            f"its chi square stands still at {got.chi2:.6g} while first order still asks "
            f"for a step of {got.still_asks:.2g} standard deviations. More steps or "
            "another start do not help. The curve of the model has kinks there, as "
            "between the points of a table: compute it more finely, or read the table "
            "by a smooth curve"
        )
    return (
        f"its search did not end in {got.iterations} steps, and chi square was still falling"
        if got.iterations >= max_iter
        else f"its search stopped after {got.iterations} steps, where no step lowered the "
        "chi square any more, though the step that first order asks was not yet "
        "small. More steps do not help: look at the model of the term"
    )


def along_its_size(problem, result, larger, bounds: tuple, written: list) -> dict:
    """What first order says of a term at every size from those that its author wrote down to the
    place at which it does nothing, with no fit.

    The other parameters follow each size to first order, so chi square falls by 2 r.v - v.v, with r
    the residuals and v what the others cannot take of the change of the curves. The place is the
    size, zero or a bound, at which the curves are those of the working model: the curves themselves
    are compared, since two models with one chi square need not be one model. Each size stands half
    as far from there as the one before, until the change is so small that no shape of it could
    lower chi square by `SAME`, and farther out than the written ones while the fall still grows. A
    search that starts where the law of a term is flat, as one that levels off is at a large size,
    sees no slope there, and what the curves hold of the term would be missed.

    Returns `none`, that place or None, `fall` and `size`, the largest fall that first order
    promises and where, None where there is none, and `still`, the farthest size looked at where no
    size moves any curve, None where one does. Where the only size written is that place, the sizes
    go out to the bounds that are finite. `fall_at(size)` gives the fall at any other size."""
    n, lower, upper = len(problem.shared), *bounds
    parts, chi2 = reduced(problem, result.shared, result.own), result.chi2
    free = [j for j in range(n) if j not in tuple(result.at_bound)]
    others = basis(np.vstack([(A - Q @ (Q.T @ A))[:, free] for _, A, _, Q, _ in parts]))
    curves = [problem.predict(k, result.shared, result.own[k]) for k in range(len(parts))]

    # what neither the own parameters of each curve nor the shared ones can take
    def left(z: list) -> np.ndarray:
        v = np.concatenate([w - Q @ (Q.T @ w) for w, (_, _, _, Q, _) in zip(z, parts)])
        return v - others @ (others.T @ v)

    def change(size: float):
        try:
            # a size at which the curve is no number, as a stretch of zero, is looked at and left
            # out
            with np.errstate(all="ignore"):
                d = [
                    (
                        np.asarray(
                            larger.predict(k, np.append(result.shared, size), result.own[k]),
                            dtype=float,
                        )
                        - c
                    )
                    / rec.sd
                    for k, (c, rec) in enumerate(zip(curves, problem.records))
                ]
        except (ArithmeticError, ValueError, np.linalg.LinAlgError):  # the model refuses this size
            return None
        return d if all(np.all(np.isfinite(w)) for w in d) else None

    # no shape of a change this small moves chi square by more than SAME, or than its own arithmetic
    def silent(d: list) -> bool:
        size = float(np.sqrt(sum(w @ w for w in d)))
        return 2.0 * np.sqrt(chi2) * size + size * size <= max(SAME, 1e-9 * chi2)

    r = left([w for w, *_ in parts])
    ends = [b for b in (lower, upper) if np.isfinite(b)]
    places = [
        (b, change(b)) for b in dict.fromkeys(([0.0] if lower <= 0.0 <= upper else []) + ends)
    ]
    none = next((b for b, d in places if d is not None and silent(d)), None)
    out, moves, farthest = dict(UNSEEN, none=none), False, []

    def read(size: float, there: list | None):
        """The fall at a size, None where it cannot be read, and whether the change from the place
        `there` is silent."""
        nonlocal moves
        d = change(size)
        if d is None:
            return None, False
        farthest.append(float(size))
        v = left(d)
        fall = float(2.0 * (r @ v) - v @ v)
        moves = moves or not silent(d)
        if fall > out["fall"]:
            out.update(fall=fall, size=float(size))
        return fall, silent(d if there is None else [w - u for w, u in zip(d, there)])

    for place, there in (
        [(none, None)] if none is not None else [(b, d) for b, d in places if b in ends]
    ):
        far = max(abs(w - place) for w in written)
        for side, end in ((1.0, upper), (-1.0, lower)):
            reach = min(far or np.inf, abs(end - place)) if side * (end - place) > 0 else 0.0
            if not 0.0 < reach < np.inf:
                continue
            first, quiet = read(place + side * reach, there)
            for j in range(1, HALVES):
                if quiet:
                    break
                quiet = read(place + side * reach * 0.5**j, there)[1]
            # the fall is the largest at the farthest size: farther out
            while (
                first is not None
                and first > 0.0
                and first == out["fall"]
                and reach < abs(end - place)
                and reach < 2.0**20 * (far or 1.0)
            ):
                reach = min(2.0 * reach, abs(end - place))
                first = read(place + side * reach, there)[0]
    if not farthest:  # no size could be looked at: nothing is known of the place either
        return dict(UNSEEN)
    out["fall_at"] = lambda size: read(size, None)[0]
    return out if moves else dict(out, still=max(farthest, key=abs))


def _absent(larger, result, none: float):
    """The working fit read as a fit of the model with the term, the term at the size `none` at
    which the curves are those of the working model."""
    n = len(result.shared)
    cov = np.full((n + 1, n + 1), np.nan)
    cov[:n, :n] = result.cov
    return replace(
        result,
        shared=np.append(result.shared, float(none)),
        cov=cov,
        at_bound=tuple(result.at_bound) + (n,),
        sd_released=(),
    )


def searched_with(problem, result, mechanism, max_iter: int = 80) -> tuple:
    """The working model with the term, its fit, and what each search for that fit gave. Raises what
    the first search raised where none gives a fit.

    A search goes downhill from where it starts, and between two sizes of a term there can be a
    hill. The first starts the term at its own `start`, with every other parameter where the current
    fit left it. Where the others have to move before the term lowers chi square, that one ends with
    the term at zero, and an effect that the curves hold would be refused. So where theory gives a
    size, the term grows to it in the steps of `GROWS` while the others follow, and is then set
    free. From its own `start` the same is done where nothing was found before: no fit, a fit at the
    bound of the term, or a fall that one more parameter does not pay for. With a term more no model
    fits worse than without it, so where every search ended worse the steps were too long, and
    `FINER` ones are taken. The lowest chi square is kept, so a size that is wrong costs time and
    changes no answer.

    No search is taken for the whole of the sizes. Where first order sees a fall that none of them
    reached (`along_its_size`), one more starts there. And a term of either sign that moves the
    others far has often two ends, one on each side of zero: a line drawn out to the right and one
    drawn out to the left are as wide as each other. So where its fall is not the one that first
    order gives, one search more grows to the mirrored size. A term is called absent, at the size at
    which it does nothing (`_absent`), only where no size on the way there promises a fall: a width
    that adds in squares has no slope at zero, so a search that takes it there stops beside that fit
    and does not end."""
    larger = mechanism.extend(problem, result)
    best, searches, first, held = None, [], None, []

    def look(name: str, size: float, grows: tuple = ()) -> None:
        nonlocal best, first
        row = {"from": name, "size": float(size), "ended": False, "chi_square": None, "value": None}
        searches.append(row)
        try:
            if grows:
                there = result
                for share in grows:
                    there = fit(
                        mechanism.hold(problem, share * size),
                        there.shared,
                        there.own,
                        max_iter=max_iter,
                        tol=ON_THE_WAY,
                    )
                    held.append(there.chi2)
                got = fit(larger, np.append(there.shared, size), there.own, max_iter=max_iter)
            else:
                got = fit(larger, max_iter=max_iter)
            # a search whose chi square still falls at its last step goes on from there
            for _ in range(ON):
                if got.converged or got.still_asks or got.iterations < max_iter:
                    break
                taken, got = got.iterations, fit(larger, got.shared, got.own, max_iter=max_iter)
                got.iterations += taken
        except (np.linalg.LinAlgError, FloatingPointError, ValueError) as err:
            # a model that refuses a point, as the toy's line does where a width overflows, fails
            # this search and not the loop
            first = first or err
            return
        row.update(
            ended=bool(got.converged), chi_square=float(got.chi2), value=float(got.shared[-1])
        )
        # what one standard deviation costs: a search that ended is no end where another stands
        # lower than that
        one = max(1.0, min(got.chi2, best.chi2) / max(got.dof, 1)) if best is not None else 0.0
        if best is None or got.chi2 < best.chi2 + (
            -SAME if got.converged == best.converged else one if got.converged else -one
        ):
            best = got

    def nothing() -> bool:
        n = len(problem.shared)
        return (
            best is None
            or not best.converged
            or n in best.at_bound
            or result.chi2 - best.chi2 <= np.log(problem.samples) + 2.0
        )

    lower, upper = getattr(mechanism, "lower", -np.inf), getattr(mechanism, "upper", np.inf)
    start, theory = (
        float(getattr(mechanism, "start", 0.0) or 0.0),
        getattr(mechanism, "theory", None),
    )
    size = start if theory is None else float(np.clip(theory[0], lower, upper))
    look("its start", start)
    # a term of one's own that is no Mechanism has its start alone
    if not hasattr(mechanism, "hold"):
        size = start = 0.0
    if size and theory is not None:
        look("the size of its theory", size, GROWS)
    if start and lower < start < upper and nothing():
        look("its start, the other parameters following", start, GROWS)
    try:
        seen = (
            along_its_size(problem, result, larger, (lower, upper), [start, size])
            if hasattr(mechanism, "hold")
            else dict(UNSEEN)
        )
    except (ArithmeticError, ValueError, np.linalg.LinAlgError):
        # the look is a help: where it fails, what the searches found stands
        seen = dict(UNSEEN)
    if seen["still"] is not None and nothing():
        raise ValueError(
            f"the term changes no curve at any size down from {seen['still']:.4g}: its "
            "parameter does not reach the curve, or the model already holds this term"
        )
    gained = result.chi2 - best.chi2 if best is not None and best.converged else 0.0
    if seen["size"] is not None and seen["fall"] > max(gained, 0.0) + (
        SAME if nothing() else 0.1 * gained + np.log(problem.samples) + 2.0
    ):
        look("the size at which first order sees it", seen["size"], (1.0,))
    if (
        best is not None
        and best.converged
        and seen["none"] is not None
        and len(problem.shared) not in best.at_bound
    ):
        there, gained = float(best.shared[-1]), result.chi2 - best.chi2
        foreseen, other = seen["fall_at"](there), 2.0 * seen["none"] - there
        if (
            lower < other < upper
            and gained > SAME
            and (foreseen is None or abs(foreseen - gained) > 0.1 * gained + 1.0)
        ):
            look("the other side of the size at which it does nothing", other, GROWS)
    if size and (best is None or best.chi2 > result.chi2 + SAME):
        look("its size, in finer steps", size, FINER)
    # no search ended at a fit that is as good as that without the term
    if seen["none"] is not None and (
        best is None or not best.converged or best.chi2 > result.chi2 + SAME
    ):
        if (
            result.converged
            and seen["fall"] <= SAME
            and not (held and min(held) < result.chi2 - SAME)
        ):
            best = _absent(larger, result, seen["none"])
            searches.append(
                {
                    "from": "the bound at which it does nothing",
                    "size": float(best.shared[-1]),
                    "ended": True,
                    "chi_square": float(best.chi2),
                    "value": float(best.shared[-1]),
                }
            )
        elif best is not None and best.converged:
            raise ValueError(
                f"its searches ended at a chi square of {best.chi2:.6g}, above the "
                f"{result.chi2:.6g} of the same model with the term at {seen['none']:.4g}, "
                f"where first order sees a fall of {seen['fall']:.3g} at a size of "
                f"{seen['size'] or 0.0:.3g}"
            )
    if best is None:
        raise first
    return larger, best, searches


def develop_one(problem, result, mechanism, max_iter: int = 80) -> dict:
    """One candidate as a fitted model: the working model with the term, fitted from the current
    fit, `searched_with`."""
    try:
        larger, got, searches = searched_with(problem, result, mechanism, max_iter)
    except (np.linalg.LinAlgError, FloatingPointError, ValueError) as err:
        return {
            "name": mechanism.name,
            "family": mechanism.family,
            "ground": mechanism.ground,
            "ended": False,
            "why_not": "its search failed: " + str(err),
            "theory_given": mechanism.theory is not None,
            "working_fit": working_fit_of(problem, result),
            "_mechanism": mechanism,
        }
    n = len(problem.shared)
    value, bar = float(got.shared[n]), float(got.sd[n])
    # the search ended where the term is absent, or as large as it may be
    at_its_bound = n in got.at_bound
    out = {
        "name": mechanism.name,
        "family": mechanism.family,
        "ground": mechanism.ground,
        "ended": bool(got.converged),
        "steps": got.iterations,
        "at_its_bound": bool(at_its_bound),
        "theory_given": mechanism.theory is not None,
        "working_fit": working_fit_of(problem, result),
        "searches": searches,
        "parameter": {
            "name": mechanism.parameter,
            "value": value,
            "bar": bar,
            "started_at": mechanism.start,
            "from_its_start_in_bars": (value - mechanism.start) / bar
            if bar > 0 and not at_its_bound
            else float("nan"),
        },
        "criteria": criteria(
            max(result.chi2 - got.chi2, 0.0) if at_its_bound else result.chi2 - got.chi2,
            1,
            problem.samples,
            len(problem.records),
            # the parameters that the working fit took out of the residuals
            problem.samples - result.dof,
        ),
        "chi_square": got.chi2,
        "held": got.held,
        "what_it_does_to_each_parameter": {
            name: {
                "before": float(result.shared[j]),
                "after": float(got.shared[j]),
                "moved_in_bars_of_before": float((got.shared[j] - result.shared[j]) / result.sd[j]),
                "bar_before": float(result.sd[j]),
                "bar_after": float(got.sd[j]),
            }
            for j, name in enumerate(problem.shared)
        },
    }
    if mechanism.theory is not None:
        centre, sd = mechanism.theory
        out["parameter"]["theory"] = {
            "centre": centre,
            "bar": sd,
            "from_theory_in_joint_bars": (value - centre) / float(np.hypot(bar, sd)),
        }
    # a search that stopped before its limit is not helped by a higher limit: say which of the two
    # it was
    if not got.converged:
        out["why_not"] = why_not_ended(got, max_iter)
    # for the caller that goes on with this candidate. Not written to a table
    out["_fit"], out["_problem"], out["_mechanism"] = got, larger, mechanism
    return out


def develop(problem, result, mechanisms: list, max_iter: int = 80) -> list:
    return [develop_one(problem, result, m, max_iter) for m in mechanisms]


def _gains_of_one_set(args) -> list:
    twin, mechanisms, max_iter = args
    try:
        base = fit(twin, max_iter=max_iter)
    except (np.linalg.LinAlgError, FloatingPointError, ValueError):
        return [float("nan")] * len(mechanisms)
    row = []
    for m in mechanisms:
        try:
            # the search of the records, or the law would be that of another one
            got = searched_with(twin, base, m, max_iter)[1]
            # a larger model fitted to its end never fits worse
            row.append(
                max(float(base.chi2 - got.chi2), 0.0)
                if base.converged and got.converged
                else float("nan")
            )
        except (np.linalg.LinAlgError, FloatingPointError, ValueError):
            row.append(float("nan"))
    return row


def null_gains(
    problem,
    result,
    mechanisms: list,
    sets: int = 30,
    level: float = 1.0,
    seed: int | None = None,
    max_iter: int = 80,
    workers: int = 1,
) -> dict:
    """The gain of each candidate on synthetic sets of the working model at its fit, where nothing
    is missing. Each set is fitted with the working model and then with each candidate."""
    # null_gains: drawn from the records, the old seed its salt
    seed = seed_of(problem, 5) if seed is None else seed
    twins = replicas(problem, result, sets, level=level, seed=seed)
    jobs = Lazy(lambda i: (twins[i], mechanisms, max_iter), sets)
    g = np.array(_map(_gains_of_one_set, jobs, workers), dtype=float)
    whole = g[np.all(np.isfinite(g), axis=1)]
    out = {
        "sets_asked": sets,
        "sets_that_ended": int(whole.shape[0]),
        "sets_dropped": int(sets - whole.shape[0]),
        "names": [m.name for m in mechanisms],
        "working_fit": working_fit_of(problem, result),
        "noise_level": float(level),
        "gains": whole.tolist(),
        "what_the_dropped_sets_cost": "a set is dropped when one of its searches did not end. Its other gains are "
        "lost with it, so the law is that of the sets that ended and can sit low: "
        "with a share of sets dropped, fit the candidate that fails apart or leave "
        "it out",
    }
    if whole.shape[0] >= 2:
        out.update(family_threshold(whole))
    return out


def _one_twin_of_the_larger(args) -> dict:
    working, mechanism, table_of, max_iter = args
    out = {"ended": False}
    try:
        base = fit(working, max_iter=max_iter)
        if not base.converged:
            return out
        tab = table_of(Linear(working, base)) if table_of is not None else None
        got = searched_with(working, base, mechanism, max_iter)[1]
    except (np.linalg.LinAlgError, FloatingPointError, ValueError):
        return out
    if not got.converged:
        return out
    out.update(
        {
            "ended": True,
            "working": base.shared.tolist(),
            "larger": got.shared.tolist(),
            "bars": got.sd.tolist(),
            "gain": float(base.chi2 - got.chi2),
        }
    )
    if tab is not None:
        ranked = [c for c in tab["candidates"] if c["status"] == "ranked"]
        out.update(
            {
                "seen": bool(tab["leading_set"]),
                "first": ranked[0]["name"] if ranked else None,
                "family": ranked[0]["family"] if ranked else None,
            }
        )
    return out


def on_the_twin(
    problem,
    result,
    developed: dict,
    sets: int = 30,
    level: float = 1.0,
    seed: int | None = None,
    table_of=None,
    max_iter: int = 80,
    workers: int = 1,
) -> dict:
    """A developed candidate put into synthetic records. The sets are drawn from the larger model at
    its fit, so the term is in them at the size that was fitted. Each is then read as the records
    were: the working model fitted, its table of candidates when `table_of(linear)` is given, the
    larger model fitted. What comes back:

      what the working model shows of the term: its estimates, to set beside those of the records,
      and how often its
        table sees that something is missing, with the family that it then puts first
      what the whole procedure returns: the larger model's estimates against the values that were
      put in, their
        scatter against their bars, and how often a bar holds the value. This is where a bar earns
        its level after a term was chosen for its gain
      the gains on these sets, and where the gain of the records stands among them

    A candidate that reproduces the readings of the records is not excluded. Nothing more can be
    said of it."""
    # on_the_twin: drawn from the records, the old seed its salt
    seed = seed_of(problem, 6) if seed is None else seed
    larger, at = developed["_problem"], developed["_fit"]
    mechanism = developed["_mechanism"]
    twins = replicas(larger, at, sets, level=level, seed=seed)
    jobs = Lazy(
        lambda i: (problem.with_records(twins[i].records), mechanism, table_of, max_iter), sets
    )
    rows = [r for r in _map(_one_twin_of_the_larger, jobs, workers) if r["ended"]]
    out = {
        "the_planted_candidate": developed["name"],
        "sets": sets,
        "read": len(rows),
        "level": level,
    }
    if len(rows) < 2:
        return out
    names = list(larger.shared)
    est, bars = np.array([r["larger"] for r in rows]), np.array([r["bars"] for r in rows])
    work = np.array([r["working"] for r in rows])
    gains = np.array([r["gain"] for r in rows])
    scatter = est.std(axis=0, ddof=1)
    out["what_the_whole_procedure_returns"] = {
        n: {
            "put_in": float(at.shared[j]),
            "mean": float(est[:, j].mean()),
            "bias_in_scatters": float((est[:, j].mean() - at.shared[j]) / scatter[j]),
            "scatter": float(scatter[j]),
            "mean_bar_over_scatter": float(bars[:, j].mean() / scatter[j]),
            "inside_one_bar": float(np.mean(np.abs(est[:, j] - at.shared[j]) < bars[:, j])),
        }
        for j, n in enumerate(names)
    }
    out["what_the_working_model_shows"] = {
        n: {
            "on_the_records": float(result.shared[j]),
            "mean_on_these_sets": float(work[:, j].mean()),
            "scatter": float(work[:, j].std(ddof=1)),
            "the_records_in_scatters_from_that_mean": float(
                (result.shared[j] - work[:, j].mean()) / work[:, j].std(ddof=1)
            ),
        }
        for j, n in enumerate(problem.shared)
    }
    recorded = developed["criteria"]["gain_in_chi_square"]
    out["gain"] = {
        "on_the_records": float(recorded),
        "mean": float(gains.mean()),
        "scatter": float(gains.std(ddof=1)),
        "share_of_sets_with_a_smaller_gain": float(np.mean(gains < recorded)),
    }
    if "seen" in rows[0]:
        fam = {}
        for r in rows:
            if r["seen"]:
                fam[r["family"]] = fam.get(r["family"], 0) + 1
        out["share_of_sets_in_which_something_is_seen"] = float(np.mean([r["seen"] for r in rows]))
        out["family_put_first_when_something_is_seen"] = dict(
            sorted(fam.items(), key=lambda kv: -kv[1])
        )
    return out


def _one_twin_of_the_held(args) -> dict:
    working, mechanism, centre, table_of, max_iter = args
    out = {"ended": False}
    try:
        base = fit(working, max_iter=max_iter)
        if not base.converged:
            return out
        tab = table_of(Linear(working, base)) if table_of is not None else None
        got = fit(mechanism.hold(working, centre), base.shared, base.own, max_iter=max_iter)
    except (np.linalg.LinAlgError, FloatingPointError, ValueError):
        return out
    if not got.converged:
        return out
    out.update(
        {
            "ended": True,
            "working": base.shared.tolist(),
            "larger": got.shared.tolist(),
            "bars": got.sd.tolist(),
            "gain": float(base.chi2 - got.chi2),
        }
    )
    if tab is not None:
        ranked = [c for c in tab["candidates"] if c["status"] == "ranked"]
        out.update(
            {
                "seen": bool(tab["leading_set"]),
                "first": ranked[0]["name"] if ranked else None,
                "family": ranked[0]["family"] if ranked else None,
            }
        )
    return out


def held_on_the_twin(
    problem,
    result,
    held: dict,
    sets: int = 30,
    level: float = 1.0,
    seed: int | None = None,
    table_of=None,
    max_iter: int = 80,
    workers: int = 1,
    nuisances=None,
) -> dict:
    """A term that is held at the size of its theory, put into synthetic records. `held` is what
    `carried` gives.

    A quantity that is given with a bar is drawn in the synthetic records and held in the fit. So
    each set holds the term at a size of its own, drawn from the normal law of the theory, its
    centre and its bar, inside the bounds of the term. Each set is then read as the records were:
    the working model fitted, its table of candidates when `table_of(linear)` is given, the model
    with the term held at the centre fitted. What comes back is what `on_the_twin` gives, with one
    thing more for each shared estimate: its scatter over these sets, which holds the noise and the
    bar of the theory together, over the bar of the fit, which holds the noise alone. Where that
    ratio is above one the bar of the fit is too short for a term that is held, and the scatter is
    the bar to quote.

    The sets are drawn at the fit of the model with the term held at its centre. What it cannot
    show: whether the centre of the theory is right. A term held at a wrong centre biases every set
    alike, and nothing here sees it.

    Two things to know of the draw. A size drawn outside the bounds of the term is put at the bound,
    so where the centre is within two or three bars of a bound the sizes pile up there and their
    scatter is under the bar of the theory: a size of centre 4 and bar 2 with a bound at 0 has 2.3
    per cent of its draws at 0 and a scatter of 0.98 of its bar. And the size of a set is drawn from
    the generator of that set before its noise, so the noise of set i here is not the noise of set i
    of `on_the_twin` or of `admission` at the same seed: the runs are not paired."""
    # held_on_the_twin: drawn from the records, the old seed its salt
    seed = seed_of(problem, 6) if seed is None else seed
    mechanism, at, larger = held["_mechanism"], held["_fit"], held["_problem"]
    centre, bar = mechanism.theory

    def model_of(rng):
        return mechanism.hold(
            problem,
            float(np.clip(centre + bar * rng.standard_normal(), mechanism.lower, mechanism.upper)),
        ).model

    twins = replicas(
        larger, at, sets, level=level, seed=seed, nuisances=nuisances, model_of=model_of
    )
    jobs = Lazy(
        lambda i: (problem.with_records(twins[i].records), mechanism, centre, table_of, max_iter),
        sets,
    )
    rows = [r for r in _map(_one_twin_of_the_held, jobs, workers) if r["ended"]]
    out = {
        "the_planted_candidate": held["name"],
        "held_at": float(centre),
        "its_size_is_drawn_with_a_bar_of": float(bar),
        "sets": sets,
        "read": len(rows),
        "level": level,
    }
    if len(rows) < 2:
        return out
    names = list(problem.shared)
    est, bars = np.array([r["larger"] for r in rows]), np.array([r["bars"] for r in rows])
    work = np.array([r["working"] for r in rows])
    gains = np.array([r["gain"] for r in rows])
    scatter = est.std(axis=0, ddof=1)
    out["what_the_whole_procedure_returns"] = {
        n: {
            "put_in": float(at.shared[j]),
            "mean": float(est[:, j].mean()),
            "bias_in_scatters": float((est[:, j].mean() - at.shared[j]) / scatter[j]),
            "scatter": float(scatter[j]),
            "mean_bar_over_scatter": float(bars[:, j].mean() / scatter[j]),
            "scatter_over_the_bar_of_the_fit": float(scatter[j] / (at.sd[j] * level)),
            "inside_one_bar": float(np.mean(np.abs(est[:, j] - at.shared[j]) < bars[:, j])),
        }
        for j, n in enumerate(names)
    }
    out["what_the_working_model_shows"] = {
        n: {
            "on_the_records": float(result.shared[j]),
            "mean_on_these_sets": float(work[:, j].mean()),
            "scatter": float(work[:, j].std(ddof=1)),
            "the_records_in_scatters_from_that_mean": float(
                (result.shared[j] - work[:, j].mean()) / work[:, j].std(ddof=1)
            ),
        }
        for j, n in enumerate(names)
    }
    recorded = held["gain_in_chi_square"]
    out["gain"] = {
        "on_the_records": float(recorded),
        "mean": float(gains.mean()),
        "scatter": float(gains.std(ddof=1)),
        "share_of_sets_with_a_smaller_gain": float(np.mean(gains < recorded)),
    }
    if "seen" in rows[0]:
        fam = {}
        for r in rows:
            if r["seen"]:
                fam[r["family"]] = fam.get(r["family"], 0) + 1
        out["share_of_sets_in_which_something_is_seen"] = float(np.mean([r["seen"] for r in rows]))
        out["family_put_first_when_something_is_seen"] = dict(
            sorted(fam.items(), key=lambda kv: -kv[1])
        )
    return out


def carried(problem, result, mechanism, max_iter: int = 80) -> dict:
    """A term that stands on theory and is held, not fitted: the working model with the term at the
    centre that the theory gives, and again one bar of the theory below and above it. The move of
    each shared estimate between those two is what the bar of the theory costs it: a systematic bar,
    half of that move, to be quoted beside the bar of the fit and never folded into it without a
    word. `mechanism.theory` gives the centre and the bar."""
    if mechanism.theory is None:
        raise ValueError(
            f"{mechanism.name}: a held term needs the centre and the bar that the theory "
            "gives, as `theory=(centre, bar)`"
        )
    centre, bar = mechanism.theory
    # a held value stays where the term is defined
    low, high = max(centre - bar, mechanism.lower), min(centre + bar, mechanism.upper)
    fits = {}
    for label, value in (("centre", centre), ("minus", low), ("plus", high)):
        held = mechanism.hold(problem, value)
        fits[label] = (held, fit(held, result.shared, result.own, max_iter=max_iter))
    at = fits["centre"][1]
    out = {
        "name": mechanism.name,
        "ground": mechanism.ground,
        "held_at": centre,
        "bar_of_the_theory": bar,
        "ended": all(f.converged for _, f in fits.values()),
        "held_between": (low, high),
        "interval_cut_at_a_bound": bool(low > centre - bar or high < centre + bar),
        "gain_in_chi_square": float(result.chi2 - at.chi2),
        "chi_square": at.chi2,
        "what_it_does_to_each_parameter": {
            name: {
                "before": float(result.shared[j]),
                "with_the_term": float(at.shared[j]),
                "bar_of_the_fit": float(at.sd[j]),
                "moved_in_bars_of_before": float((at.shared[j] - result.shared[j]) / result.sd[j]),
                "systematic_bar": float(
                    0.5 * abs(fits["plus"][1].shared[j] - fits["minus"][1].shared[j])
                ),
            }
            for j, name in enumerate(problem.shared)
        },
    }
    out["_fit"], out["_problem"], out["_mechanism"] = at, fits["centre"][0], mechanism
    return out


def decide(
    developed: list, law: dict | None = None, problem=None, result=None, max_iter: int = 80
) -> dict:
    """The default choice, with what it rests on. The gain of each candidate is set against the law
    of the gains under a right model when one was simulated: the share of those sets on which the
    best candidate gained as much.

    A term on theory that could not be fitted is added held (criteria.choose). With `problem` and
    `result` given the held fit is made here, by `carried`: the choice then holds, under "held", the
    working model with the term at the size of the theory and what the bar of the theory costs each
    estimate. A held fit that fails is said, not hidden."""
    # The law is that of a list of candidates. It may be the list of every candidate here, or the
    # list of the guesses alone: a term on theory is added whatever a criterion says, so its gain is
    # set against no law, and a stage simulates the law of its guesses
    every, guessed = (
        sorted(d["name"] for d in developed),
        sorted(d["name"] for d in developed if not d.get("ground")),
    )
    if law and law.get("names") is not None and sorted(law["names"]) not in (every, guessed):
        raise ValueError(
            "REFUSED: the law of the gains was simulated for another list of candidates "
            "("
            + ", ".join(law["names"])
            + "), and the best gain of a list holds for that list alone. Simulate it "
            "again for these, or for the guesses among them: "
            + ", ".join(d["name"] for d in developed)
        )
    if (
        law
        and law.get("working_fit") is not None
        and any(d.get("working_fit") not in (None, law["working_fit"]) for d in developed)
    ):
        raise ValueError(
            "REFUSED: the law of the gains was simulated from other records, from these "
            "records with other weights, or from another working fit of them. A law "
            "holds for the fit that it was simulated from: simulate it again from this "
            "one"
        )
    if law and law.get("noise_level") not in (None, 1.0):
        raise ValueError(
            f"REFUSED: the law of the gains was simulated at {law['noise_level']:g} "
            "times the noise of the records, and the gains of the records are those of "
            "their own noise. A choice is made against a law simulated at level 1"
        )
    best = np.max(np.array(law["gains"], dtype=float), axis=1) if law and law.get("gains") else None
    if best is not None:
        for d in developed:
            # a level in the family is that of a member of the family
            if d.get("ended") and d["name"] in law.get("names", [d["name"]]):
                d["level_in_the_family"] = level_of(d["criteria"]["gain_in_chi_square"], best)
    out = choose(developed, best)
    if out.get("how") == "held" and problem is not None and result is not None:
        chosen = next(d for d in developed if d["name"] == out["chosen"])
        try:
            out["held"] = carried(problem, result, chosen["_mechanism"], max_iter)
        except (np.linalg.LinAlgError, FloatingPointError, ValueError) as err:
            # a model that refuses a point, as the toy's line does where a width overflows, fails
            # this fit and not the loop
            out["held"] = {
                "name": out["chosen"],
                "ended": False,
                "why_not": "the fit with the term held failed: " + str(err),
            }
        # a term that could be neither fitted nor held is not added: the choice says so, and names
        # it
        if not out["held"].get("ended"):
            out["terms_on_theory_not_added_in_this_stage"] = [
                {
                    "name": out["chosen"],
                    "why": "it stands on theory, and the fit with it held at the size of the theory "
                    "did not end: nothing is added by default in this stage, and the researcher "
                    "decides",
                }
            ] + out["terms_on_theory_not_added_in_this_stage"]
            out.update(
                chosen=None,
                how=None,
                why="the term on theory could be neither fitted nor held, and no guess is put "
                "before it",
            )
    if law:
        out["the_law_of_the_gains"] = {
            k: law.get(k)
            for k in (
                "sets_asked",
                "sets_that_ended",
                "sets_dropped",
                "noise_level",
                "threshold",
                "smallest_level_that_these_sets_allow",
                "standard_error_of_the_level",
                "largest_gain_seen_under_a_right_model",
            )
        }
    return out


def table(developed: list) -> list:
    """The developed candidates as a table that can be written to a file: without the fits and the
    models that each holds."""
    return [{k: v for k, v in d.items() if not k.startswith("_")} for d in developed]


def held_lines(held: dict | None) -> list:
    """What a term held at the size of its theory does to each estimate, with the bar that the
    theory's own bar adds."""
    if not held:
        return []
    if not held.get("ended"):
        return [
            f"The fit with {held['name']} held did not end: "
            f"{held.get('why_not', 'one of its three searches stopped')}. The term is "
            "not added, and the stage says so."
        ]
    change = -held["gain_in_chi_square"]
    out = [
        f"With {held['name']} held at {held['held_at']:g}, where the theory gives a "
        f"bar of {held['bar_of_the_theory']:g}: the chi square changes by "
        f"{change:+.1f} against the working model, which is the model with the term "
        f"absent. For one parameter that is {np.sqrt(abs(change)):.1f} standard "
        "deviations "
        + ("against the term at that size." if change > 0 else "for the term at that size.")
        + (
            " The interval of the theory is cut at a bound of the term, to "
            f"{held['held_between'][0]:g} and {held['held_between'][1]:g}: the "
            "systematic bars are those of the cut interval."
            if held.get("interval_cut_at_a_bound")
            else ""
        )
    ]
    for name, v in held["what_it_does_to_each_parameter"].items():
        out.append(
            f"  {name} = {v['with_the_term']:.5g}, with a bar of the fit of "
            f"{v['bar_of_the_fit']:.2g} and a systematic bar of "
            f"{v['systematic_bar']:.2g} from the bar of the theory. Before: "
            f"{v['before']:.5g}."
        )
    return out


def lines(developed: list, choice: dict | None = None) -> str:
    """The table of the developed candidates, for a person."""
    rows = [
        "candidate | its parameter | gain | AIC | BIC (samples) | BIC (records) | "
        "level in the family | what it does to each parameter, in bars",
        "---|---|---|---|---|---|---|---",
    ]
    for d in developed:
        if not d.get("ended"):
            rows.append(
                f"{d['name']} | not fitted: {d.get('why_not', 'the search did not end')} | | "
                "| | | |"
            )
            continue
        p, c = d["parameter"], d["criteria"]
        moves = ", ".join(
            f"{k} {v['moved_in_bars_of_before']:+.1f}"
            for k, v in d["what_it_does_to_each_parameter"].items()
        )
        level = f"{d['level_in_the_family']:.3f}" if "level_in_the_family" in d else "not simulated"
        ground = " (on theory)" if d.get("ground") else ""
        value = (
            f"{p['name']} = {p['value']:.4g}, at its bound: the term is absent or as "
            "large as it may be"
            if d.get("at_its_bound")
            else f"{p['name']} = {p['value']:.4g} with a bar of {p['bar']:.2g}"
        )
        by_records = (
            f"{c['BIC_n_the_records']:+.1f}"
            if np.isfinite(c["BIC_n_the_records"])
            else "one record: none"
        )
        rows.append(
            f"{d['name']}{ground} | {value} | {c['gain_in_chi_square']:.1f} | "
            f"{c['AIC']:+.1f} | {c['BIC_n_the_samples']:+.1f} | {by_records} | {level} | "
            f"{moves}"
        )
    if choice is not None:
        rows.append("")
        rows.append(
            "By default: "
            f"{choice['chosen'] or 'no term is added'}{', held at the size that the theory gives' if choice.get('how') == 'held' else ''}. "
            f"{choice['why'][0].upper() + choice['why'][1:]}."
        )
        rows += held_lines(choice.get("held"))
        for other in choice.get("left_out", []):
            rows.append(
                f"Left out of the choice: {other['name']}. "
                f"{other['why'][0].upper() + other['why'][1:]}."
            )
        for other in choice.get("terms_on_theory_not_added_in_this_stage", []):
            rows.append(
                f"On theory and not added in this stage: {other['name']}. "
                f"{other['why'][0].upper() + other['why'][1:]}."
            )
    return "\n".join(rows)
