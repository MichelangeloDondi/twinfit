"""The candidates of one turn, side by side: what each would leave in the residuals at the size that
its physics gives, before any fit, and then the joint fit of each on the same records from the same
model.

At a turn the report says where the model fails, of which shape and along which setting. The
researcher, or the agent, writes the effects that could leave that, three as a rule, each a term
file as `terms/` holds them, in a folder of its own for the turn:

    DIR/candidates/01/a.py, b.py, c.py         `term`, a Mechanism, and `why`, its ground in a
                                               sentence

The loop reads them when it reaches that turn, compares them, and writes DIR/loop/candidates_K.md
for people and candidates_K.json, K the model that they would improve. It chooses nothing: the one
that is chosen is copied to `terms/01.py`, and the loop goes on from it.

    compare(problem, result, candidates, report, known)
        the table, for `candidates` a list of (file, term, why, hold)
    ranked(problem, result, terms, known)
        before any of them is written: how much of what the model leaves each of many terms would
        account for, a second for ten of them

What is read of each candidate:

    before its fit   where the term carries `theory`, a centre and its uncertainty: the curves of
                     the model with the term at that centre are fitted by the model without it.
                     `would_show` is what that fit leaves, in standard deviations of the noise of
                     these records, how visible the effect is here. `asked` is how much of that
                     pattern the residuals of the records hold, in units of the expected size, with
                     its uncertainty: 1 where the effect is there at the size of its theory, 0 where
                     nothing of its shape is. No parameter is fitted for it
    after its fit    the value of the term against its theory, the fall of chi square and of the
                     Bayesian criterion, what it moves the other parameters by, and which answers of
                     the report still stand beyond chance, each statistic read again on the
                     residuals of the larger model and set against the synthetic sets of the report
    the part it takes    `takes`, its fall of chi square over what chi square held above the noise
                         before it, and `leaves`, what it holds after. With a small noise every fall
                         is large, that of a wrong cause too. A
                     candidate that leaves more than it takes can stand for a part of what is
                     missing, and its fall is no evidence for its cause
    the known values where the terms kept so far carry a `theory`, or model.py gives `KNOWN`, a
    dictionary of a shared parameter to its
                     centre and its uncertainty, `against_known` reads how far the fitted values lie
                     from what is known of them. A missing effect leaves the residuals only the part
                     of it that the parameters could not follow, and the rest moves their values: a
                     model can fit every curve and return wrong values. So a candidate is judged by
                     both, the fall of the criterion and the fall of that distance, `falls_in_all`

Three warnings that the page repeats. The comparison is among the candidates written, and says
nothing of one that was not. Two candidates whose criteria differ by less than `CLOSE` are not told
apart by these records, and the physics or another measurement has to choose. And the best of three
can still leave something: the answers that stand beyond chance after its fit say so."""

from __future__ import annotations

import math
import re
from dataclasses import replace

import numpy as np

from .criteria import criteria
from .fit import fit
from .matters import above_the_noise, own_moves, two, verdict
from .refine import develop_one
from .uncertainty import chi_square_sd, judged, sum_varies, with_error

# a size within this factor of the one that theory gives, either way, is a size that the effect can
# have while others are still missing
FACTOR = 3.0
# two candidates whose Bayesian criteria differ by less than this are not told apart: a ratio of
# about 20 between their evidences (Kass and Raftery 1995)
CLOSE = 6.0
# the cells of the abscissa in which the residuals of all the records are pooled for the plots
CELLS = 60
# a candidate that starts further than this over the size of its effect in the notes was started at
# another size. Twenty candidates that agents wrote stood between 0.07 and 2, and one at 20
FAR = 5.0
AGREES = 2.0  # a value within this many joint standard deviations of its theory agrees with it
# up to a noise so many times larger than the one given the page names it beside a missing effect
LARGER_NOISE = 1.5


def pooled(problem, result, whitened=None) -> dict:
    """The residuals of every record placed about the centre of its curve and added over the records
    in `CELLS` cells of the abscissa, each over the root of its samples: in standard deviations,
    where a right model scatters by one."""
    places, values, noises = [], [], []
    for k, rec in enumerate(problem.records):
        c = problem.centre_of(k, result.shared, result.own[k])
        places.append(np.asarray(rec.x, dtype=float) - (c if c is not None else 0.0))
        values.append(
            problem.whitened(k, result.shared, result.own[k])
            if whitened is None
            else np.asarray(whitened[k], dtype=float)
        )
        noises.append(float(rec.correlation or 0.0))
    u, z = np.concatenate(places), np.concatenate(values)
    edges = np.linspace(u.min(), u.max(), CELLS + 1)
    cell = lambda q: np.clip(np.searchsorted(edges, q, side="right") - 1, 0, CELLS - 1)  # noqa: E731
    at = cell(u)
    n = np.bincount(at, minlength=CELLS)
    held = n > 0
    # the variance of each sum: neighboring samples of one curve share the noise that it declares
    varies = np.zeros(CELLS)
    for q, phi in zip(places, noises):
        varies += [c * sum_varies(int(c), phi) for c in np.bincount(cell(q), minlength=CELLS)]
    return {
        "abscissa": (0.5 * (edges[:-1] + edges[1:])[held]).tolist(),
        "deviations": (
            np.bincount(at, weights=z, minlength=CELLS)[held] / np.sqrt(varies[held])
        ).tolist(),
    }


def against_known(problem, result, known: dict | None) -> dict | None:
    """How far the fitted values lie from what is known of them outside these records. `known`: a
    shared parameter to (centre, standard deviation). The chi square is that of the distances in the
    covariance of the fit and of the knowledge together: what the known values would add to the chi
    square of the fit if they were fitted with the records, exactly where the model is linear. None
    where the model holds no value that is known."""
    names = [
        n
        for n in problem.shared
        if known and n in known and np.isfinite(result.sd[problem.shared.index(n)])
    ]
    if not names:
        return None
    at = [problem.shared.index(n) for n in names]
    apart = np.array([float(result.shared[j]) - known[n][0] for j, n in zip(at, names)])
    joint = np.asarray(result.cov)[np.ix_(at, at)] + np.diag([known[n][1] ** 2 for n in names])
    return {
        "chi_square": float(apart @ np.linalg.solve(joint, apart)),
        "values": {
            n: {
                "value": float(result.shared[j]),
                "bar": float(result.sd[j]),
                "known": [float(known[n][0]), float(known[n][1])],
                "apart": float(d / math.hypot(result.sd[j], known[n][1])),
            }
            for n, j, d in zip(names, at, apart)
        },
    }


def part_taken(before, after, problem) -> dict:
    """What a term takes of the misfit and what it leaves, from the fits before and after it.
    `problem`: the model with the term, whose curves can declare a correlation of their noise."""
    falls = float(before.chi2 - after.chi2)
    return {
        "takes": falls / max(float(before.chi2 - before.dof), falls) if falls > 0.0 else 0.0,
        # whether chi square before the term lies clearly above the noise, so that a share of it can
        # be given
        "of_a_deviation": before.chi2 - before.dof
        > 3.0 * chi_square_sd(problem, before.dof) * before.dof,
        "leaves": above_the_noise(after, problem),
    }


def untested(r: dict) -> bool:
    """Whether a candidate moved no curve, so that nothing was tested with it: it changes them by less
    than one standard deviation where it starts, and its fit did not lead away from there."""
    start = r.get("moved_at_its_start")
    if start is None or start >= 1.0:
        return False
    return not (r.get("ended") and (r.get("moved_at_its_value") or 0.0) >= 1.0)


def percent(part: float) -> str:
    return "under 1%" if 0.0 < part < 0.01 else f"{100.0 * part:.0f}%"


def ranked(
    problem, result, terms: list, known: dict | None = None, centre: str | None = None
) -> dict:
    """Many terms against what one model leaves, at first order and without a fit: `terms` a list of
    (key, term, size, sign, hold), the size that theory gives it, or any where it gives none, the
    sign of a size that can have one alone, or 0, and whether the term would be held at the size of
    its theory and not fitted.

    What a missing effect does is in two places. The residuals keep the part of its pattern that the
    parameters cannot follow, `Linear.visible`, and the parameters move by the rest,
    `Linear.absorbed`. So each term is read in both: the share of what every family of statistics
    reads on the residuals that its pattern accounts for, `where.matched_families`, and the share of
    the distance of the fitted values from the known ones that the move it causes accounts for,
    `against_known`. `falls` is the fall of the two chi squares together at the best size, or, where
    theory gives a size, at the nearest one within `FACTOR` of it, or at that size itself where the
    term would be held at it. The terms come back in the order of that fall."""
    from .candidates import from_mechanism
    from .linear import Linear
    from .where import matched_families

    lin = Linear(problem, result)
    apart = against_known(problem, result, known)
    names = list(apart["values"]) if apart else []
    at = [problem.shared.index(n) for n in names]
    if names:
        inverse = np.linalg.inv(
            np.asarray(result.cov)[np.ix_(at, at)] + np.diag([known[n][1] ** 2 for n in names])
        )
        d = np.array([apart["values"][n]["value"] - known[n][0] for n in names])
    rows, cands = [], []
    for key, term, size, sign, hold in terms:
        c = from_mechanism(lin, term, float(size), "any")
        c.key = key
        cands.append(c)
        p = lin.reduce(c.columns[0])
        seen, moves = lin.ledger.visible(p), lin.ledger.shift(p)
        num, den = [float(seen @ lin.r)], [float(seen @ seen)]
        if names:
            num.append(float(moves[at] @ inverse @ d))
            den.append(float(moves[at] @ inverse @ moves[at]))
        if not sum(den) > 0.0:
            continue
        best = sum(num) / sum(den)
        a = 1.0 if hold else best if term.theory is None else min(max(best, 1.0 / FACTOR), FACTOR)
        if sign and a * sign * float(size) < 0.0:
            a = 0.0
        falls = [2.0 * a * n - a * a * m for n, m in zip(num, den)]
        pattern = pooled(
            problem, result, [a * seen[lin.rows_of(k)] for k in range(len(problem.records))]
        )
        rows.append(
            {
                "key": key,
                "name": term.name,
                "size": float(size),
                "theory": list(term.theory) if term.theory else None,
                "hold": bool(hold),
                "asked": best,
                "taken": a,
                "falls": sum(falls),
                "falls_in_the_residuals": falls[0],
                "falls_in_the_known_values": falls[1] if names else None,
                "moves": {n: float(moves[j]) for n, j in zip(names, at)},
                "pattern": pattern,
            }
        )
    try:
        got = matched_families(lin, cands, centre)
    except ValueError:
        got = {"readings": {}, "candidates": []}
    after = {c["key"]: c for c in got["candidates"]}
    whole = sum(got["readings"].values())
    for r in rows:
        c = after.get(r["key"])
        r["share"] = c["score"] / whole if c and whole > 0.0 else 0.0
        r["share_of_each_family"] = (
            {f: 1.0 - c["after"][f] / v if v > 0.0 else 0.0 for f, v in got["readings"].items()}
            if c
            else {}
        )
    return {
        "terms": sorted(rows, key=lambda r: -r["falls"]),
        "families": got["readings"],
        "known": apart,
        "chi_square": float(result.chi2),
        "degrees_of_freedom": int(result.dof),
    }


def moved_at(problem, result, term, at: float) -> float | None:
    """How far the term moves the curves at the size `at`, in standard deviations of the noise of
    these records, no other value following it. None where the model refuses that point."""
    larger, whole = term.extend(problem, result), 0.0
    try:
        for k, rec in enumerate(problem.records):
            d = (
                np.asarray(
                    larger.predict(
                        k, np.append(np.asarray(result.shared, dtype=float), at), result.own[k]
                    ),
                    dtype=float,
                )
                - np.asarray(problem.predict(k, result.shared, result.own[k]), dtype=float)
            ) / rec.sd
            whole += float(d @ d)
    except (ValueError, ArithmeticError, np.linalg.LinAlgError):
        return None
    return math.sqrt(whole) if math.isfinite(whole) else None


def changes_at(problem, result, term, at: float) -> float | None:
    """The largest change that the term makes to a sample of the curves at the size `at`, in the
    unit of the value, no other value following it. The size of an effect in the notes is held
    against it, as the change of one sample too: a detector that is not linear acts at the top of a
    line alone, and against a shift of every sample of the curve its size read as a sixtieth of what
    it was."""
    larger, most = term.extend(problem, result), 0.0
    try:
        for k in range(len(problem.records)):
            d = np.asarray(
                larger.predict(
                    k, np.append(np.asarray(result.shared, dtype=float), at), result.own[k]
                ),
                dtype=float,
            ) - np.asarray(problem.predict(k, result.shared, result.own[k]), dtype=float)
            most = max(most, float(np.max(np.abs(d))))
    except (ValueError, ArithmeticError, np.linalg.LinAlgError):
        return None
    return most if math.isfinite(most) else None


def largest_size(problem, result, term, allowed: float | None) -> float | None:
    """The size of the parameter of a term at which it changes a sample of the curves by `allowed`.
    None where its bounds stop it before, or where it changes nothing at the size where it
    starts."""
    v, ends = abs(float(term.start)) or 1.0, max(abs(float(term.lower)), abs(float(term.upper)))
    way = 1.0 if float(term.start) > 0.0 or float(term.upper) > 0.0 else -1.0
    does = changes_at(problem, result, term, way * v) if allowed else None
    if not does:
        return None
    power = 1.0
    for _ in range(40):
        if abs(does / allowed - 1.0) < 0.02:
            return v
        new = v * float(np.clip((allowed / does) ** (1.0 / power), 1e-3, 1e3))
        if new >= ends:
            top = changes_at(problem, result, term, way * ends) if math.isfinite(ends) else None
            if top is not None and top <= allowed:
                return None
            new = 0.5 * (v + ends)
        now = changes_at(problem, result, term, way * new)
        if not now:
            return None
        power = (
            float(np.clip(math.log(now / does) / math.log(new / v), 0.5, 4.0))
            if new != v and now != does
            else power
        )
        v, does = new, now
    return v


def moved_at_its_start(problem, result, term, hold: bool = False) -> float | None:
    """How far the term moves the curves at the size at which its search starts, in standard
    deviations of the noise of these records, no other value following it. A term that moves them by
    less than one is no trial of anything, and one that moves them far more than the size of its
    effect could was started at another size than the one written. None where it starts at zero, as
    a term that is linear in its parameter may, or where the model refuses that point."""
    at = float(term.theory[0]) if hold and term.theory is not None else float(term.start)
    return None if at == 0.0 else moved_at(problem, result, term, at)


def before_its_fit(problem, result, term) -> dict | None:
    """What the term would leave at the centre of its theory, and how much of it the residuals hold.
    None with no theory, or where the model refuses that size."""
    if term.theory is None:
        return None
    centre, sd = term.theory
    larger = term.extend(problem, result)
    at = np.append(np.asarray(result.shared, dtype=float), float(centre))
    try:
        curves = [
            np.asarray(larger.predict(k, at, result.own[k]), dtype=float)
            for k in range(len(problem.records))
        ]
        if not all(np.all(np.isfinite(c)) for c in curves):
            return None
        there = problem.with_records([replace(rec, y=c) for rec, c in zip(problem.records, curves)])
        without = fit(there, result.shared, result.own)
    except (ValueError, ArithmeticError, np.linalg.LinAlgError):
        return None
    pattern = [
        there.whitened(k, without.shared, without.own[k]) for k in range(len(problem.records))
    ]
    # what the values do where the effect is there and the model lacks it
    moves = {
        n: float((without.shared[j] - result.shared[j]) / result.sd[j])
        for j, n in enumerate(problem.shared)
        if result.sd[j] > 0.0 and math.isfinite(result.sd[j])
    }
    lost, own = (
        [n for n in problem.shared if n not in moves],
        {n: v[0] for n, v in own_moves(problem, result, without.own)[0].items()},
    )
    p = np.concatenate(pattern)
    r = np.concatenate(
        [problem.whitened(k, result.shared, result.own[k]) for k in range(len(problem.records))]
    )
    size = float(p @ p)
    if not size > 0.0:
        return {
            "theory": [float(centre), float(sd)],
            "would_show": 0.0,
            "asked": None,
            "asked_bar": None,
            "moves_if_left_out": moves,
            "own_moves_if_left_out": own,
            "without_an_uncertainty": lost,
            "ended": bool(without.converged),
            "pattern": pooled(problem, result, pattern),
        }
    return {
        "theory": [float(centre), float(sd)],
        "would_show": math.sqrt(size),
        "asked": float(p @ r) / size,
        "asked_bar": 1.0 / math.sqrt(size),
        "moves_if_left_out": moves,
        "own_moves_if_left_out": own,
        "without_an_uncertainty": lost,
        "ended": bool(without.converged),
        "pattern": pooled(problem, result, pattern),
    }


def still_beyond(problem, result, report) -> list | None:
    """The answers of the report that stand beyond chance on another fit of the same records: each
    statistic read on it and set against the synthetic sets that the report holds, the line of the
    report the same. A statistic that is constant on these sets, as the statistics of the value are
    for a flat model, says nothing of another model and is left out. None where no statistic can be
    read."""
    from .where import CHANGE, _read, changes

    if not report or not report.get("answers"):
        return None
    try:
        seen, _ = _read(problem, result)
    except (ValueError, np.linalg.LinAlgError):
        return None
    sizes: dict = {}
    changes(problem, result, sizes)
    out = []
    for a in report["answers"]:
        key = (a["question"], a["answer"])
        if key not in seen:
            continue
        low, high = a["on_the_twin"]["median"], a["on_the_twin"]["95th percentile"]
        if not high - low > 1e-9 * max(abs(low), abs(high), abs(seen[key])):
            continue
        excess = float((seen[key] - low) / (high - low))
        small = (
            a["question"] == "changes along"
            and sizes.get(a["answer"], {}).get("by", math.inf) < CHANGE
        )
        if excess > report["largest_excess_on_the_twin"] and not small:
            out.append({"question": a["question"], "answer": a["answer"], "excess": excess})
    return sorted(out, key=lambda a: -a["excess"])


def compare(
    problem, result, candidates: list, report: dict | None = None, known: dict | None = None
) -> dict:
    """The table of the candidates, `(file, term, why, hold)` each, on the records of `problem` from
    its fit `result`. A term whose file says `hold = True` is held at the size of its theory: it
    adds no parameter, so chi square pays nothing for it, and it falls only where that size is
    right. `known`: what is known outside these records of the values that the model holds already,
    `against_known`."""
    from pathlib import Path
    from .loop import _named, held_term

    rows, apart = [], against_known(problem, result, known)
    for file, term, why, hold in candidates:
        start = float(term.theory[0]) if hold and term.theory is not None else float(term.start)
        try:
            changes = changes_at(problem, result, term, start)
        except (ValueError, IndexError) as err:
            raise _named(Path(file), err) from None
        row = {
            "file": file,
            "name": term.name,
            "why": str(why),
            "formula": term.formula,
            "parameter": term.parameter,
            "hold": bool(hold),
            "before_its_fit": before_its_fit(problem, result, term),
            "moved_at_its_start": moved_at_its_start(problem, result, term, hold),
            "changes_at_its_start": changes,
        }
        if hold:
            try:
                larger, got, _ = held_term(problem, result, term)
            except (ValueError, ArithmeticError, np.linalg.LinAlgError) as err:
                rows.append(dict(row, ended=False, why_not=str(err)))
                continue
            if not got.converged:
                rows.append(
                    dict(row, ended=False, why_not="the fit with it held at its theory did not end")
                )
                continue
            falls, left = float(result.chi2 - got.chi2), against_known(larger, got, known)
            row.update(
                part_taken(result, got, larger),
                ended=True,
                at_its_bound=False,
                value=float(term.theory[0]),
                bar=None,
                theory_bar=float(term.theory[1]),
                chi_square=float(got.chi2),
                chi_square_falls=falls,
                criterion_falls=falls,
                after_its_fit=pooled(larger, got),
                still_beyond=still_beyond(larger, got, report),
                known_values=left,
                falls_in_all=falls
                + (apart["chi_square"] - left["chi_square"] if apart and left else 0.0),
                what_it_does_to_each_parameter={
                    n: {
                        "before": float(result.shared[j]),
                        "after": float(got.shared[j]),
                        "bar_before": float(result.sd[j]),
                        "bar_after": float(got.sd[j]),
                    }
                    for j, n in enumerate(problem.shared)
                },
            )
            rows.append(row)
            continue
        developed = develop_one(problem, result, term)
        if not developed["ended"]:
            row.update(ended=False, why_not=developed.get("why_not"))
            rows.append(row)
            continue
        got, larger = developed["_fit"], developed["_problem"]
        value, bar = float(got.shared[-1]), float(got.sd[-1])
        counted = judged(problem, result, larger) - judged(larger, got)
        gain = criteria(
            max(counted, 0.0),
            1,
            problem.samples,
            len(problem.records),
            problem.samples - result.dof,
        )
        falls = counted - math.log(problem.samples)
        row.update(
            part_taken(result, got, larger),
            ended=True,
            at_its_bound=bool(developed["at_its_bound"]),
            moved_at_its_value=moved_at(problem, result, term, value),
            changes_at_its_value=changes_at(problem, result, term, value),
            value=value,
            bar=bar if math.isfinite(bar) else None,
            chi_square=float(got.chi2),
            chi_square_falls=float(result.chi2 - got.chi2),
            criterion_falls=falls,
            criteria=gain,
            what_it_does_to_each_parameter=developed["what_it_does_to_each_parameter"],
            after_its_fit=pooled(larger, got),
            still_beyond=still_beyond(larger, got, report),
        )
        if term.theory is not None:
            centre, sd = term.theory
            joint = math.hypot(bar if math.isfinite(bar) else 0.0, sd)
            row["from_its_theory"] = float(abs(value - centre) / joint) if joint > 0 else math.inf
        left = against_known(larger, got, known)
        row["known_values"] = left
        row["falls_in_all"] = falls + (
            apart["chi_square"] - left["chi_square"] if apart and left else 0.0
        )
        rows.append(row)
    out = {
        "known_values": apart,
        "candidates": rows,
        "before": pooled(problem, result),
        "about_the_center": problem.centre is not None,
        "chi_square": float(result.chi2),
        "degrees_of_freedom": int(result.dof),
        "samples": int(problem.samples),
    }
    return dict(out, **in_words(out))


def _beyond(r: dict) -> bool:
    """Whether the curves ask of a candidate a size far over the one that the notes give its
    effect."""
    return (r.get("fitted_over_the_size_in_the_notes") or 0.0) > FAR


def in_words(out: dict) -> dict:
    """The order of the candidates and what the comparison says, from its rows. The lowest criterion
    comes first, and a candidate that needs a size far over that of its effect in the notes comes
    after the others, however much it takes: with little noise a wrong cause at 230 times its size
    has taken 62% of a misfit, where the right one took 30%. Those that the curves need beside all
    the others, `together.smallest_set`, come before all of these, the one first without which the
    set is worst off, and then those that stand in a set as good. Where the set itself lacks
    something they come by what each takes alone. Alone, a wrong cause at a size that it can have
    has taken 99.4% where the right one took 91.8%."""
    rows = (out.get("together") or {}).get("rows", {})
    # one at the largest size that its effect can have stands for something else
    asked = {
        k
        for k, v in rows.items()
        if v["state"] == "needed" and not v["in_the_model"] and not v.get("at_the_limit")
    }
    # one that does the same as a term that stands in the model is not asked for
    asked |= {k for k, v in rows.items() if v["state"] == "same" and v.get("same_as") in asked}
    # nor is one left behind that stands in a set as good as the best
    asked |= {
        k
        for v in ((out.get("together") or {}).get("as_good") or [])[1:]
        for k in v["keys"]
        if asked and not rows[k]["in_the_model"]
    }
    whole = bool((out.get("together") or {}).get("whole"))
    # how much the set needs it: alone a right cause can ask for many times its size, while so much
    # else is missing. A set that lacks something itself gives no order
    rises = lambda r: (rows.get(r["file"], {}).get("chi_square_rises") or 0.0) if whole else 0.0  # noqa: E731
    ended = sorted(
        [
            r
            for r in out["candidates"]
            if r.get("ended") and not r.get("at_its_bound") or r["file"] in asked and r.get("ended")
        ],
        key=lambda r: (
            (0, -rises(r), -r["falls_in_all"])
            if r["file"] in asked
            else (1 + _beyond(r), 0.0, -r["falls_in_all"])
        ),
    )
    return {
        "order": [r["file"] for r in ended],
        "said": _together_said(out.get("together"), ended) + _said(ended, out.get("together")),
    }


def three(x: float) -> str:
    """A number for a page at three significant digits, with no power of ten: 10,200 and not
    1.02e+04."""
    return f"{float(f'{x:.3g}'):,.0f}" if abs(x) >= 1000.0 else f"{x:.3g}"


def _and(names: list) -> str:
    return names[0] if len(names) == 1 else ", ".join(names[:-1]) + " and " + names[-1]


def _at_a_higher_limit(t: dict, sure: list) -> str:
    """Which answers still hold where the limit grows with the variance of the sums of neighboring
    residuals, which the noise has where its samples share it."""
    times, limit = t.get("noise_ratio") or 1.0, t.get("close", CLOSE)
    if times <= 1.0:
        return ""
    out = [v["name"] for v in sure if v["margin"] < times * limit] + [
        f"the group of {_and([t['rows'][k]['name'] for k in g['keys']])}"
        for g in t.get("one_of", [])
        if g.get("holds_to", g["margin"] / limit) < times
    ]
    return f" For this variance the limit has to be {times:.2g} times as high, and " + (
        f"{_and(out)} {'does' if len(out) == 1 else 'do'} not pass it."
        if out
        else "every answer above passes it."
    )


def _of_a_larger_noise(t: dict) -> str:
    """The other reading of a chi square that stays a little above the noise: with many samples a
    noise that is stated a few per cent too small gives the same."""
    per = t["chi_square"] / max(t["degrees_of_freedom"], 1)
    return (
        f" A noise that is {100.0 * (math.sqrt(per) - 1.0):.2g}% larger than the one given leads to the "
        "same chi square."
        if per < LARGER_NOISE**2
        else ""
    )


def singled_out(v: dict, t: dict) -> bool:
    """Whether a cause of the best set passed both tests of `together`: no other set does as well
    without it. The others of the set are in it, and nothing says that they are needed."""
    return bool(
        t.get("whole")
        and t.get("limit_is_known", True)
        and v.get("tested")
        and v.get("margin") is not None
        and v["margin"] >= t.get("close", CLOSE)
    )


def _without_causes(t: dict | None) -> dict | None:
    """The best set without any of the new causes, with the terms of the model that it holds and the
    rise of the criterion. None where it rises by the limit or more, so that a cause is needed."""
    if not t or not t.get("whole") or not t.get("limit_is_known", True):
        return None
    best = t.get("without_new")
    return best if best and best["criterion"] < t.get("close", CLOSE) else None


def _exchanged(t: dict, key) -> str | None:
    """The name of the cause of the best set whose place another one can take. None where a set
    without both does better than the one with the exchange, so that neither is needed."""
    v, rows = t["rows"][key], t["rows"]
    if v["state"] != "same" or v.get("same_as") not in rows:
        return None
    wanted = {k for k, r in rows.items() if r["state"] == "needed" and k != v["same_as"]} | {key}
    if t.get("whole") and not any(set(s["keys"]) == wanted for s in t.get("as_good") or []):
        return None
    return rows[v["same_as"]]["name"]


def _of_all_sets(t: dict, causes: int) -> str:
    """How far the best set was compared with all the other sets of the causes."""
    if not t.get("whole") or causes < 2:
        return ""
    if t.get("every_set") == "fitted":
        return f" All {2**causes} sets of the causes were fitted."
    if t.get("every_set") == "ranked":
        return (
            f" All {2**causes} sets of the causes were ranked at first order, and the best of them "
            "were fitted."
        )
    return " The search did not go through every set, so a better one may exist."


def _together_said(t: dict | None, ended: list) -> list:
    """What the search for the smallest set says, in sentences. It names no cause that the project
    does not."""
    if not t:
        return []
    if t.get("why_not"):
        return [f"The causes were not compared together: {t['why_not']}"]
    rows, limit = t["rows"], t.get("close", CLOSE)
    alike = limit / t.get("for_the_noise", 1.0)  # the limit for independent samples
    if not t.get("limit_is_known", True):
        limit = math.inf
    new, inside = (
        [v for v in rows.values() if v["state"] == "needed" and not v["in_the_model"]],
        [v for v in rows.values() if v["in_the_model"]],
    )
    aside = [v for v in rows.values() if v["state"] == "aside"]
    others = len(rows) - len(aside) > 1  # than the one cause that was compared
    # of more than six causes not every set is fitted, so a better one can be missed
    every_set = t.get("every_set") == "fitted" or not others
    # alone they ask for more than the search allows them, and they are not in the set
    kept_small = [
        r for r in ended if _beyond(r) and rows.get(r["file"], {}).get("state") != "needed"
    ]
    fit = f"χ² = {t['chi_square']:.1f} for {t['degrees_of_freedom']} degrees of freedom"
    if new:
        found = f"The best set found is {_and([v['name'] for v in new])}" + (
            f", without {_and([v['name'] for v in inside if v['state'] != 'needed'])} of the model"
            if any(v["state"] != "needed" for v in inside)
            else ", added to the model"
            if inside
            else ""
        )
    elif t["whole"]:
        found = "The best set found contains none of the proposed causes"
    else:
        found = "None of the proposed causes improves the model" + (
            f" at a size of up to {FAR:g} times the size in the notes" if kept_small else ""
        )
    lines = [f"{found}, with {fit}." + _of_all_sets(t, len(rows) - len(aside))]
    bare = _without_causes(t) if new else None
    criterion = "B = χ² + m (ln N + 2), with m causes and N samples,"
    if bare:
        lines.append(
            f"Without any of these causes {criterion} rises by "
            + "at most " * (not every_set)
            + f"{bare['criterion']:.1f}, which is less than the limit of {limit:.1f}. None of them is "
            "therefore called needed, although a weak one can be present."
        )
    # a set with a lower criterion that the search did not take, since it changes a term of the model
    lower = min(t.get("as_good") or [{"keys": []}], key=lambda v: v.get("criterion", 0.0))
    gone = [v["name"] for k, v in rows.items() if v["in_the_model"] and k not in lower["keys"]]
    if lower["keys"] and gone and lower.get("criterion", 0.0) < -0.05:
        lines.append(
            f"The set of {_and([rows[k]['name'] for k in lower['keys']])} leaves out {_and(gone)} of "
            f"the model and lowers {'B' if bare else criterion} by {-lower['criterion']:.1f}. A set "
            "with a new cause and without a term of the present model is taken only if its B is lower "
            f"by more than {CLOSE:g}."
        )
    lines += [
        f"{v['name']} could not be compared with the others, since {v['why']}. It can replace any "
        "cause of the set."
        for v in aside
    ]
    if t.get("in_order") and len(new) + len(inside) > 1:
        lines.append(
            "These terms do not commute. The fit holds in this order: "
            + ", ".join(f"({i}) {name}" for i, name in enumerate(t["in_order"], 1))
            + ". Number the files of the terms in the same order."
        )
    lines += [
        f"In this comparison {r['name']} was allowed up to {FAR:g} times the size in the notes, "
        f"{r['size_in_the_notes']}, while its fit alone asks for "
        f"{two(r['fitted_over_the_size_in_the_notes'])} times. If this size or its unit is wrong, correct it "
        "and repeat the iteration."
        for r in kept_small
    ]
    if not t["whole"]:
        every = t.get("whole_list")
        lines.append(
            f"This χ² lies {three(t['leaves'])} above the noise. "
            + (
                "The search stopped at its limit of evaluations, so a better set may exist and no "
                "missing effect is shown. The next iteration continues from this set."
                if t.get("cut") and not (every and every["leaves"] and every["ended"])
                else (
                    "The fit with all proposed causes does not describe the curves either, with χ² = "
                    f"{every['chi_square']:.1f} for {every['degrees_of_freedom']} degrees of freedom. "
                    if every and every["leaves"]
                    else ""
                )
                + "An effect is missing from the list, or the noise is not as stated. Any of the "
                "proposed causes can stand for a part of a missing effect." + _of_a_larger_noise(t)
            )
        )
        if t.get("of_the_noise"):
            lines.append(t["of_the_noise"])
    singled = [
        v
        for v in rows.values()
        if v.get("tested") and v.get("margin") is not None and v["margin"] >= limit
    ]
    sure = [v["name"] for v in singled]
    any_set = "no set" if every_set else "no fitted set"
    if t["whole"] and sure:
        compared = "compared" if aside else "proposed"
        lines.append(
            (
                f"{sure[0]} is needed: without it {any_set} of the {compared} causes describes the "
                "curves as well, and neither do all the others together."
                if len(sure) == 1
                else f"{_and(sure)} are needed: without any one of them {any_set} of the {compared} "
                "causes describes the curves as well, and neither do all the others together."
            )
            + " A cause that is not on the list, such as an error of the calibration, may replace "
            + ("it." if len(sure) == 1 else "them.")
            if others
            else f"Without {sure[0]} the model does not describe the curves as well. It is the only cause "
            f"that was {compared}. One that is not on the list, such as an error of the calibration, "
            "may replace it."
        )
    lines += [
        f"One of {_and([rows[k]['name'] for k in g['keys']])} is needed: if "
        f"{'both' if len(g['keys']) == 2 else 'all of them'} are left out, {any_set} of the other "
        "causes describes the curves as well. The curves do not show which one is present."
        for g in t.get("one_of", [])
    ]
    # over the limit for independent samples, and under the one for the noise that the curves declare
    brought = [
        v["name"]
        for v in rows.values()
        if v.get("tested") and v.get("margin") is not None and alike <= v["margin"] < limit
    ]
    if t["whole"] and t.get("of_the_noise") and (sure or brought or t.get("one_of")):
        lines.append(
            t["of_the_noise"]
            + _at_a_higher_limit(t, singled)
            + (f" {t['thinner']}" if t.get("thinner") else "")
        )
    if t["whole"] and brought:
        lines.append(
            f"{_and(brought)} {'is' if len(brought) == 1 else 'are'} in the best set, but such a noise "
            f"can bring {'it' if len(brought) == 1 else 'them'} in. "
            + (
                "This cause is therefore not called needed."
                if len(brought) == 1
                else "These causes are therefore not called needed."
            )
        )
    lines += [
        f"{v['name']} is in every set that was found, but all the other causes together describe the "
        "curves as well without it. It is therefore not called needed."
        for v in rows.values()
        if v.get("rises_in_the_whole_table") is not None and v["rises_in_the_whole_table"] < alike
    ]
    lines += [
        f"{v['name']} is in every set that was found, but the fit of all the other causes without it "
        "did not converge. It is therefore not called needed."
        for v in rows.values()
        if v.get("rises_in_the_whole_table", 0.0) is None
    ]
    lines += [
        f"Every set that was found contains one of {_and([rows[k]['name'] for k in g['keys']])}. "
        + (
            "The fit of all the other causes without them did not converge, so this group is not "
            "called needed."
            if g.get("rises_in_the_whole_table", 0.0) is None
            else "Such a noise can bring one of them in, so this group is not called needed."
            if g.get("of_the_noise")
            else "All the other causes together describe the curves nearly as well without them, so "
            "this group is not called needed."
        )
        for g in t.get("one_of_refused", [])
        if t["whole"]
    ]
    alone = max(ended, key=lambda r: r["falls_in_all"]) if ended else None
    # a cause of the set that takes as much alone is as good as it
    of_the_set = [
        r["falls_in_all"] for r in ended if rows.get(r["file"], {}).get("state") == "needed"
    ]
    if (
        new
        and alone
        and t["whole"]
        and alone not in kept_small
        and rows.get(alone["file"], {}).get("state") == "not needed"
        and alone["falls_in_all"] > max([2.0, *[v + limit for v in of_the_set]])
    ):
        lines.append(
            f"Fitted alone, {alone['name']} reduces the deviation most, but it is not needed beside "
            + (
                "this cause."
                if len(new) == 1
                else "these causes. Alone it replaces several of them."
            )
        )
    # beside the others of the set they can be exchanged, and alone they can differ
    lines += [
        f"In the best set {v['name']} can take the place of {_exchanged(t, k)}, and the curves do "
        "not distinguish the two."
        for k, v in rows.items()
        # where no cause is needed there is no place that another one could take
        if not bare and _exchanged(t, k)
    ]
    doubt = [
        v["name"]
        for v in rows.values()
        if v["state"] == "needed" and v.get("margin") is not None and v["margin"] < alike
    ]
    # an exchange of one for one is said above
    more = [
        v
        for v in (t.get("as_good") or [])[1:]
        if len(v["keys"])
        and not (
            len(v["keys"]) == len(t["as_good"][0]["keys"])
            and len(set(v["keys"]) - set(t["as_good"][0]["keys"])) == 1
        )
    ]
    if doubt and more and not bare and t.get("limit_is_known", True):
        lines.append(
            f"{_and(doubt)} can be replaced. "
            + (
                "Another set found within the limit is "
                if len(more) == 1
                else "Other sets found within the limit are "
            )
            + ", or ".join(_and([rows[k]["name"] for k in v["keys"]]) for v in more[:3])
            + (f", and at least {len(more) - 3} more" if len(more) > 3 else "")
            + ". The choice needs a physical argument or another measurement."
        )
    hidden = []
    for v in rows.values():
        for n, (with_it, bar) in (v.get("values_with_it") or {}).items():
            (was, less) = t["values"][n]
            hidden.append(
                (
                    max(bar, abs(with_it - was)) / less,
                    f"The curves do not require {v['name']}, but the value of {n} depends on it: "
                    f"{with_error(with_it, bar)} with it and {with_error(was, less)} without it. If its "
                    "physics is established, keep it in the model with `keep = True`.",
                )
            )
    lines += [s for _, s in sorted(hidden, key=lambda q: -q[0])[:3]]
    lines += [
        f"{v['name']} reaches the largest size that is allowed, {FAR:g} times the size in the notes. "
        "Another effect may have its shape, or the size in the notes is too small."
        for v in new
        if v.get("at_the_limit")
    ]
    lines += [
        f"{v['name']} is at the bound that its term sets. If the effect can be larger, another cause may "
        "take the place of the missing part. Widen the bound and repeat the iteration."
        for v in new
        if v.get("at_its_bound") and not v.get("at_the_limit")
    ]
    lines += [
        f"{v['name']} of the model is no longer needed. Remove it with a term file that contains "
        f'`takes_out = "{k.split("/")[-1]}"`, unless its physics is established.'
        for k, v in rows.items()
        # while an effect is missing, a cause that is present can be left out of the best set
        if t["whole"]
        and v["in_the_model"]
        and (k not in bare["keys"] if bare else v["state"] == "not needed")
    ]
    return lines


def _said(ended: list, together: dict | None = None) -> list:
    """What the comparison says of each candidate alone, in sentences: the lowest criterion, which
    others the curves do not distinguish from it, which agree with their theory, and what the first
    of them still leaves. It names no choice. `together`: the search over sets of them. What it finds
    is not contradicted by what each of them does alone."""
    bare = _without_causes(together)
    needed = [
        v
        for v in ((together or {}).get("rows") or {}).values()
        if v["state"] == "needed" and not v["in_the_model"] and not bare
    ]
    whole = bool((together or {}).get("whole"))
    if not ended:
        return [
            "Alone, no candidate has a fit that converged inside its bounds"
            + (": they act together." if whole else ".")
            if len(needed) > 1
            else "No candidate has a fit that converged inside its bounds."
        ]
    first, others = ended[0], [r for r in ended if _beyond(r)]
    # of those at a size that the effect can have, the one with the largest fall alone. The first of
    # the order is the one without which the set is worst off
    top = max([r for r in ended if _beyond(r) == _beyond(first)], key=lambda r: r["falls_in_all"])
    if top["falls_in_all"] <= 2.0:
        lines = [
            "Alone, no candidate"
            + (" at a size that its effect can have" if others else "")
            + " lowers the Bayesian information criterion by more than 2. The best, "
            f"{top['name']}, "
            + (
                "changes it by less than 0.1."
                if abs(top["falls_in_all"]) < 0.05
                else f"{'lowers' if top['falls_in_all'] > 0.0 else 'raises'} it by "
                f"{abs(top['falls_in_all']):.1f}."
            )
            + (
                " The causes describe the curves only together."
                if len(needed) > 1 and whole
                else ""
            )
        ]
    else:
        back = top["falls_in_all"] - top["criterion_falls"]
        lines = [
            f"Of the candidates fitted alone, {top['name']} lowers the Bayesian information criterion "
            f"most{', at a size that its effect can have' if others and not _beyond(top) else ''}, "
            f"by {top['falls_in_all']:.1f}"
            + (
                f". Of this, {back:.1f} comes from the parameters of the model, which move closer to "
                "their known values."
                if back > 1.0
                else f". This includes an increase of {-back:.1f}, since the parameters of the model "
                "move away from their known values."
                if back < -1.0
                else "."
            )
        ]
        close = [
            r["name"]
            for r in ended
            if r is not top
            and abs(top["falls_in_all"] - r["falls_in_all"]) < CLOSE
            and _beyond(r) == _beyond(top)
        ]
        if close:
            lines.append(
                f"Alone, the curves do not distinguish it from {_and(close)}, whose criteri"
                f"{'on differs' if len(close) == 1 else 'a differ'} by less than {CLOSE:g}."
            )
    lines += [
        f"{r['name']} lowers the criterion by {r['falls_in_all']:.1f}, but it needs "
        f"{two(r['fitted_over_the_size_in_the_notes'])} times the size in the notes, "
        f"{r['size_in_the_notes']}. By this estimate another effect has this shape"
        + (", and the candidate is ranked after the others." if not _beyond(first) else ".")
        for r in others
    ]
    less = [r["name"] for r in ended if r.get("leaves", 0.0) > r["chi_square_falls"]]
    if whole and (needed or bare):
        less = []  # the set or the model describes the curves, so nothing larger is missing
    if less and len(less) == len(ended):
        lines.append(
            "Each candidate leaves a larger deviation than it removes, so the main missing effect is "
            "not among them, and any of them can stand for a part of it."
        )
    elif less:
        lines.append(
            f"{_and(less)} leave{'s' if len(less) == 1 else ''} a larger deviation than "
            f"{'it removes' if len(less) == 1 else 'they remove'}. While a larger effect is missing, a "
            "decrease of χ² is no evidence for such a cause."
        )
    for r in ended:
        if "from_its_theory" in r:
            lines.append(
                f"The fitted size of {r['name']} "
                + (
                    "agrees with its theoretical value"
                    if r["from_its_theory"] <= AGREES
                    else "does not agree with its theoretical value"
                )
                + f", with a difference of {r['from_its_theory']:.1f} standard deviations."
            )
    left = first.get("still_beyond")
    if left is not None:  # None where no statistic was calculated
        lines.append(
            f"With {first['name']} as the only new term, {len(left)} statistic{'s' * (len(left) > 1)} of "
            f"the residuals still exceed{'' if len(left) > 1 else 's'} the critical value of the present "
            "model. The report of the next model tests whether a further effect is missing."
            if left
            else f"With {first['name']} as the only new term, no statistic of the residuals exceeds the "
            "critical value."
        )
    return lines


def sentence(said: str) -> str:
    """A sentence that can begin with the name of a cause, with a capital letter where the name begins
    with a word. A symbol such as w_0 stays as it is."""
    word = re.match(r"(?:an?\b|[a-z]{2,}(?![a-z0-9_^]))", said)
    return said[:1].upper() + said[1:] if word else said


def page(out: dict, k: int, turn: str, home=None, axis: str = "") -> str:
    """The comparison of an iteration as a part of its page. `home`: the folder of the page, for the
    figure. `axis`: the label of the abscissa."""
    from . import figures
    from .details import named

    beside = (out.get("together") or {}).get("rows", {})

    def with_all(r) -> str:
        v = beside.get(r["file"], {})
        if not v:
            return ""
        if v["state"] == "needed":
            size = with_error(v["value"], v.get("bar"))
            said = "needed" if singled_out(v, out["together"]) else "in the best set"
            return f"{said}, {size}"
        if other := _exchanged(out["together"], r["file"]):
            return f"can take the place of {other} in the best set"
        if any(r["file"] in g["keys"] for g in out["together"].get("one_of", [])):
            return "in a group of which one is needed"
        return {"aside": "not compared", "same": "not needed"}.get(v["state"], v["state"])

    lines = [
        f"# Comparison of the candidate terms for model {k}",
        "",
        *figures.of_the_candidates(
            home, out, axis + ", from the center" * bool(out.get("about_the_center"))
        ),
        *[f"- {sentence(s)}" for s in out["said"]],
        "",
        "Each candidate, fitted alone:",
        "",
    ]
    for r in out["candidates"]:
        b = r.get("before_its_fit") or {}
        theory = with_error(*b["theory"]) if b else r.get("size_in_the_notes") or ""
        head = f"- {r['name']}" + (f" (expected {theory})" if theory else "")
        beside_all = with_all(r)
        tail = f" In the comparison of sets: {beside_all}." if beside_all else ""
        if not r.get("ended"):
            lines.append(f"{head}: no convergence.{tail}")
            continue
        value = with_error(r["value"], None if r.get("hold") else r.get("bar")) + (
            ", fixed"
            if r.get("hold")
            else ", at its bound"
            if r.get("at_its_bound") and not r.get("bar")
            else ""
        )
        lines.append(
            f"{head}: {value}. χ² decreases by {r['chi_square_falls']:.1f}"
            + (
                f", which is {percent(r['takes'])} of the deviation, and BIC"
                if r.get("of_a_deviation", True)
                else " and BIC"
            )
            + f" by {r['criterion_falls']:.1f}.{tail}"
        )
    lines += [
        "",
        "BIC is the Bayesian information criterion"
        + (
            ", and the deviation is the part of χ² above the noise."
            if any(r.get("ended") and r.get("of_a_deviation", True) for r in out["candidates"])
            else "."
        ),
    ]
    if any(
        r.get("falls_in_all") is not None and out.get("known_values") for r in out["candidates"]
    ):
        moved = [
            f"{r['name']} {r['falls_in_all']:.1f}"
            for r in out["candidates"]
            if r.get("ended") and abs(r["falls_in_all"] - r["criterion_falls"]) > 0.05
        ]
        if moved:
            lines += [
                "",
                "With the known values of the parameters taken into account the criterion decreases by: "
                f"{', '.join(moved)}.",
            ]
    left = [
        f"- {r['name']}: {', '.join(named(a['answer']) for a in r['still_beyond'][:2])}"
        for r in out["candidates"]
        if r.get("ended") and r["still_beyond"]
    ]
    if left:
        lines += [
            "",
            "Largest statistics above the critical value with one candidate alone:",
            "",
            *left,
        ]
    seen = [
        f"- {r['name']}: {b['would_show']:.1f} standard deviations"
        + (
            f". The residuals contain {b['asked']:.2f} ± {b['asked_bar']:.2f} of this size"
            if b.get("asked") is not None
            else ""
        )
        for r in out["candidates"]
        for b in [r.get("before_its_fit") or {}]
        if b
    ]
    if seen:
        lines += ["", "Expected significance of each candidate at its theoretical size:", "", *seen]
    if out.get("known_values"):
        lines += [
            "",
            "Parameters of the model compared with their known values:",
            "",
        ]
        for n, v in out["known_values"]["values"].items():
            with_ = [
                f"{r['known_values']['values'][n]['value']:.4g} with {r['name']}"
                for r in out["candidates"]
                if r.get("known_values") and n in r["known_values"]["values"]
            ]
            lines.append(
                f"- {n}, known as {with_error(*v['known'])}: {with_error(v['value'], v['bar'])} in the "
                "model" + "".join(f", {w}" for w in with_)
            )
    far = [
        f"- {r['name']} starts at "
        f"{float(format(r['over_the_size_in_the_notes'], '.2g')):g} times the size in the notes, "
        f"{r['size_in_the_notes']}. Check this starting value."
        for r in out["candidates"]
        if (r.get("over_the_size_in_the_notes") or 0.0) > FAR
    ]
    rows = (out.get("together") or {}).get("rows") or {}
    needed = {k for k, v in rows.items() if v.get("state") == "needed"}
    none = [
        f"- {r['name']} changes no curve at its starting size, so "
        f"{' or '.join(r.get('effect') or ['its effect'])} was not tested."
        for r in out["candidates"]
        if untested(r) and r["file"] not in needed
    ]
    # where the fit without it did not end, how far the values go is not known
    judged = lambda b: (
        verdict(
            b["moves_if_left_out"],
            b["would_show"] ** 2,
            out["samples"],
            b.get("own_moves_if_left_out"),
            b.get("without_an_uncertainty") or (),
        )
        if b.get("moves_if_left_out") is not None and b.get("ended", True)
        else None
    )  # noqa: E731
    none += [
        f"- {r['name']} is negligible at its theoretical size. Left out, it moves no shared parameter "
        f"by more than {two(max(map(abs, b['moves_if_left_out'].values()), default=0.0))} standard "
        f"errors and leaves {two(b['would_show'])} standard deviations in the residuals."
        for r in out["candidates"]
        for b in [r.get("before_its_fit") or {}]
        if judged(b) == "negligible"
    ]
    none += [
        f"- {r['name']} at its theoretical size moves no shared parameter. Left out, it moves {n} of a "
        f"single curve by {two(v)} standard errors."
        for r in out["candidates"]
        for b in [r.get("before_its_fit") or {}]
        if judged(b) == "local"
        for n, v in [max(b["own_moves_if_left_out"].items(), key=lambda q: abs(q[1]))]
    ]
    none += [
        f"- {r['name']} at its theoretical size would not be visible in the residuals, but left out it "
        f"moves {n} by {two(v)} standard errors. It has to be included because of its physics."
        for r in out["candidates"]
        for b in [r.get("before_its_fit") or {}]
        if judged(b) == "hidden"
        for n, v in [max(b["moves_if_left_out"].items(), key=lambda q: abs(q[1]))]
    ]
    if far or none:
        lines += ["", "Sizes of the candidates:", "", *far, *none]
    lines += ["", "Reasons for the candidates:", ""] + [
        f"- {r['name']}: {r['why']}" for r in out["candidates"]
    ]
    lines += [
        "",
        f"The comparison holds for the candidates on the list. Copy the chosen one to `{turn}` with its "
        "reason in `why`, and run the loop again.",
    ]
    return "\n".join(lines) + "\n"
