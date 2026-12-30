"""One turn of the refinement of a model, light enough to be waited for: what the model leaves, what
three changes of the experiment would give, and the candidates of the turn side by side.

    python -m twinfit turn DIR [--sets S] [--alone]
    python -m twinfit try DIR FILE[+FILE] ... [--alone]

A project is that of the loop, `description.toml`, `model.py` and `terms/01.py`, `terms/02.py` and
so on. The loop measures every proposal on synthetic sets of its own, which takes most of its time
and tells the bias and the scatter of each value: it is run once the model is settled. A turn asks
one thing, which term next, and does only what that choice needs:

    1  the model that `model.py` and the term files give is fitted to every curve at once, and where
       the description reads the noise from the residuals it is read again under each new model
    2  the report, `where.where`: where the model fails, of which shape and along which setting,
       each answer set against synthetic sets of the model itself
    3  the values already in the model against what is known of them, `compare.against_known`:
       `KNOWN` of model.py, a dictionary of a shared parameter to its centre and its uncertainty,
       and the `theory` of each term
    4  three changes of the experiment, `improvements`, at first order: the uncertainty of each
       value under each
    5  the candidates of the turn, DIR/candidates/0N/*.py, term files that the researcher or the
       agent wrote for it, three as a rule, fitted side by side, `compare.compare`
    6  the candidates of this turn and of the turns before it, offered all at once,
       `together.smallest_set`: the smallest set with which the curves are described, and every set
       that does as well. One at a time a wrong cause can take the most while several effects are
       missing. The set of a turn is kept in `turns/together.json`, with the values that it had, and
       the search of the next turn begins there. Where the same term files are offered again and
       that set leaves no more than it did, the search goes on from it alone
    7  whether each term matters, `matters.matters`: every one left out in its turn, how far the
       other values then move and how much chi square rises

It chooses nothing. The candidate that is chosen is copied to `terms/0N.py`, and the command run
again goes on from it. A term file is kept where the Bayesian criterion, with the distance of the
known values from what is known of them, falls by more than 2 with it, or where it says `keep =
True`: a term taken in with a set may do nothing alone, or stand at its bound until the others are
in. One that says `hold = True` is held at the centre of its theory. A term file that holds
`takes_out = "02.py"` and `why` takes a term out of the model again.

A candidate says which effect of the notes it stands for, `effect = "..."`, and it is not fitted
before that effect has its size there, `unsized`: a size written after the fit follows the fit.
`named.json` keeps every effect as the notes first gave it, so that a size that was changed and an
effect that was taken out show. With the same link `effects` knows what became of every effect that
was named, and the page lists those that no candidate holds though these curves could show them. A
candidate that moves no curve where it starts has tried nothing.

`try` fits the model as it stands with one term or several together, in seconds, without a report,
`attempt`. Each such fit is kept in `tries.json`, and the log shows it: the search that led to a
choice is a part of its ground. A fit made with a program of one's own goes into the notes,
`[[outside]]`.

The choice of a turn is read by two helpers, one blind and one not, before the next turn is made,
`unreviewed`. The blind one gets `blind_K.md`, what model K leaves with no word of a candidate, so
that it can name an effect that the researcher did not think of. The other gets everything and
speaks against the choice. What they name goes into the notes, `names`, and each name among the
effects with its size.

It writes, in DIR/turns/, `model_K.json`, `residuals_K.csv` and `blind_K.md` for each model,
`candidates_K.json` where a turn has candidates, `path.json`, the models in their order,
`together.json`, `fits.json`, where each model ended, and `page.md`, the last turn in words. Each
costly step is kept, `twinfit.reuse`, so a turn after one more term file computes that term alone.
"""

from __future__ import annotations

import hashlib
import json
import math
import time
import tomllib
from dataclasses import replace
from pathlib import Path

import numpy as np

from . import figures
from .best import TIED, TOLD_APART, correlation
from .compare import (
    FAR,
    against_known,
    compare,
    in_words,
    largest_size,
    moved_at_its_start,
    page,
    part_taken,
    untested,
    percent,
    three,
)
from .fit import fit
from .matters import SMALL, above_the_noise, matters, two
from .matters import page as what_matters
from .loop import (
    _criterion,
    _gain,
    _module,
    _on,
    _two,
    centers_of,
    correlation_given,
    held_of,
    held_term,
    hold_in,
    initial,
    noise_from_residuals,
    noise_settled,
    with_its_correlation,
    residuals,
    searched,
    term_file,
)
from .problem import Problem, Record
from .proposals import DEFAULTS, KINDS_IN_WORDS, _designed, from_the_description
from .refine import develop_one, searched_with, why_not_ended
from .reuse import Reuse, code_of, fingerprint
from .together import smallest_set
from .twin import correlation_at
from .description import read_from_the_residuals
from .uncertainty import bars_on, chi_square_sd, judged, no_exponent, sum_varies, with_error
from .where import where, without_refits

WORDS = {
    "where": "location",
    "shape": "shape",
    "changes along": "change with a setting",
    "what": "noise",
    "noise": "distribution of the noise",
}


class _Fitted:
    """The values of a fit on the records of another design."""

    def __init__(self, shared, own):
        self.shared, self.own = shared, own


def trades(problem, result) -> dict:
    """The shared values that no uncertainty of their own can be given, {value: [[another value,
    their correlation]]}: beyond `TOLD_APART` a small error of the model moves both far, one against
    the other, as in best.md."""
    corr = correlation(result.cov, result.sd, getattr(result, "aliased", ()))
    out = {
        n: [
            [m, float(corr[j, k])]
            for k, m in enumerate(problem.shared)
            if k != j and abs(corr[j, k]) > TOLD_APART
        ]
        for j, n in enumerate(problem.shared)
    }
    return {n: v for n, v in out.items() if v}


def carried(problem, result, cells: dict) -> dict:
    """What the uncertainty of each held size costs the shared values: how far each comes out from
    the truth, with all the others following. The curves are drawn at the centre of its theory and
    at one uncertainty on either side, or at two places of the one side where a bound stands on the
    other, and fitted with the size at its centre. Each value then moves by `moves` where the true
    size is one uncertainty larger, by as much the other way where it is smaller, and by
    `either_way` with the same sign in both: near a best alignment, or where a square stands in the
    law, the first can be nothing and the second all. `fixed_to`: the uncertainty that the curves
    would give the size if it alone were free. Where that is the smaller of the two the size is to
    be freed, `free`, with every one that can be freed beside it, and where it is not, to be held.
    `with`: what two sizes do together beyond what each does alone, both one uncertainty larger, as
    where one multiplies the other. `why_not`: what a size costs could not be calculated, which is
    no zero. `cells`: {name of the size: (centre, uncertainty, its cell, its least value, its
    largest)}. Nothing of this is seen in the residuals: a size held a tenth too large has moved
    another value by 2.6 of its uncertainties, and chi square by 0.004."""
    if not cells:
        return {}
    shared, own, count = (
        np.asarray(result.shared, dtype=float),
        np.asarray(result.own, dtype=float),
        range(len(problem.records)),
    )

    def put(at: dict) -> dict:
        """The sizes set at the places `at`, and where they stood."""
        was = {n: cells[n][2]["value"] for n in at}
        for n, v in at.items():
            cells[n][2]["value"] = v
        return was

    def followed(at: dict) -> tuple:
        """How far the shared values go to draw, with every size at its centre, the curves that the
        fitted values draw with the sizes `at` their places, and what they cannot draw. The third:
        how much there was to draw."""
        was = put(at)
        try:
            want = [np.asarray(problem.predict(k, shared, own[k]), dtype=float) for k in count]
            if not all(np.all(np.isfinite(g)) for g in want):
                raise ValueError("the curves are no numbers there")
            put({n: cells[n][0] for n in at})
            there = problem.with_records(
                [replace(rec, y=c) for rec, c in zip(problem.records, want)]
            )
            got = fit(there, shared, own)
            if not got.converged:
                raise ValueError("the fit of the values to it did not end")
            return (
                got.shared - shared,
                np.concatenate([there.whitened(k, got.shared, got.own[k]) for k in count]),
                sum(float(np.sum(there.whitened(k, shared, own[k]) ** 2)) for k in count),
            )
        finally:
            put(was)

    out, left_over, far = {}, {}, {}
    for name, (centre, bar, cell, least, most) in cells.items():
        row = out[name] = {
            "held_at": [centre, bar],
            "moves": {},
            "either_way": {},
            "with": {},
            "fixed_to": None,
            "free": False,
        }
        if not bar > 0.0:
            row["why_not"] = "its theory gives it no uncertainty"
            continue
        ends = [v for v in (max(centre - bar, least), min(centre + bar, most)) if v != centre]
        if not ends:
            row["why_not"] = "it stands between its two bounds"
            continue
        ends = ends if len(ends) == 2 else [0.5 * (centre + ends[0]), ends[0]]
        try:
            there = [followed({name: v}) for v in ends]
        except (ValueError, ArithmeticError, np.linalg.LinAlgError) as err:
            row["why_not"] = f"within one uncertainty of its theory this fails: {err}"
            continue
        a, b = [(v - centre) / bar for v in ends]
        # the curve through the three places, odd d + even d2, d in uncertainties of the size: of
        # the values, and of what they cannot draw
        even = [(q / b - p / a) / (b - a) for p, q in zip(there[0][:2], there[1][:2])]
        odd = [p / a - e * a for p, e in zip(there[0], even)]
        row["moves"], row["either_way"] = [
            {n: float(d) for n, d in zip(problem.shared, q[0])} for q in (odd, even)
        ]
        seen, seen_even = [float(q[1] @ q[1]) for q in (odd, even)]
        # under that it is the arithmetic of the two fits
        seen, seen_even = [
            q if q > 1e-9 * (there[0][2] + there[1][2]) else 0.0 for q in (seen, seen_even)
        ]
        # the farther place, in uncertainties, and where the values went
        far[name] = (ends[1], b, there[1][0])
        if seen or seen_even:  # where what the values cannot draw comes to one standard deviation
            d2 = 2.0 / (seen + math.sqrt(seen**2 + 4.0 * seen_even))
            row["fixed_to"] = bar * math.sqrt(d2)
            # the part that fixes it: straight, or by the square of the size, and then it is the
            # square that is told from the others
            left_over[name] = odd[1] if seen >= seen_even * d2 else even[1]
    for i, (one, (p1, b1, d1)) in enumerate(far.items()):
        for two_, (p2, b2, d2) in list(far.items())[i + 1 :]:
            try:
                more = (followed({one: p1, two_: p2})[0] - d1 - d2) / (b1 * b2)
                out[one]["with"][two_] = {n: float(d) for n, d in zip(problem.shared, more)}
            except (ValueError, ArithmeticError, np.linalg.LinAlgError) as err:
                out[one]["with"][two_] = f"with both an uncertainty larger this fails: {err}"
    chosen: list = []
    # several sizes may each be fixed by the curves and not all at once
    for name in sorted(
        (n for n, r in out.items() if r["fixed_to"] and r["fixed_to"] < r["held_at"][1]),
        key=lambda n: out[n]["fixed_to"] / out[n]["held_at"][1],
    ):
        if chosen:
            A = np.array([left_over[n] for n in (*chosen, name)]).T
            size = np.linalg.norm(A, axis=0)
            wide = (
                np.sqrt(
                    np.diag(np.linalg.pinv((A / size).T @ (A / size), rcond=1e-14, hermitian=True))
                )
                / size
                if np.linalg.matrix_rank(A / size, tol=1e-6) == len(size)
                else np.full(len(size), np.inf)
            )
            if not np.all(wide < 1.0):
                out[name]["not_with"] = list(chosen)
                continue
        out[name]["free"] = True
        chosen.append(name)
    return out


def unknown(row: dict) -> list:
    """The held sizes whose cost could not be calculated, alone or with another one."""
    held = row.get("carried") or {}
    return [n for n, c in held.items() if c.get("why_not")] + [
        f"{n} with {m}"
        for n, c in held.items()
        for m, w in (c.get("with") or {}).items()
        if isinstance(w, str)
    ]


def cost(row: dict, name: str) -> float:
    """What the uncertainties of all the held sizes together cost one value, in its unit: the root
    of the mean square of how far it comes out, each size spread normally about its theory and
    independent of the others. What goes with the size adds in squares, and so does what two of them
    do together. What has the same sign whichever way the size is off, e, adds its mean, e, and its
    spread, e times the root of two. It is no number, nan, where a part of it could not be
    calculated, `unknown`: a zero there would read as a size that costs nothing."""
    held = list((row.get("carried") or {}).values())
    if unknown(row):
        return math.nan
    odd, even = [[c.get(q, {}).get(name, 0.0) for c in held] for q in ("moves", "either_way")]
    pairs = [w.get(name, 0.0) for c in held for w in (c.get("with") or {}).values()]
    return math.sqrt(
        sum(m**2 for m in odd + pairs) + 2.0 * sum(m**2 for m in even) + sum(even) ** 2
    )


def freed(problem, result, cells: dict) -> tuple:
    """The same model with every held size as a shared value, for first order alone: with the
    uncertainty of its theory as what is known of it, `bars_on` then gives uncertainties that count
    the held sizes too."""
    n, names = len(problem.shared), list(cells)

    def model(x, shared, own, design):
        was = {q: cells[q][2]["value"] for q in names}
        try:
            for q, v in zip(names, shared[n:]):
                cells[q][2]["value"] = float(v)
            return problem.model(x, shared[:n], own, design)
        finally:
            for q, v in was.items():
                cells[q][2]["value"] = v

    values, own = (
        np.append(np.asarray(result.shared, dtype=float), [cells[q][0] for q in names]),
        [np.array(row, dtype=float) for row in result.own],
    )
    box = (
        (
            np.append(problem.bounds_shared[0], [cells[q][3] for q in names]),
            np.append(problem.bounds_shared[1], [cells[q][4] for q in names]),
        )
        if problem.bounded
        else None
    )
    return Problem(
        problem.records,
        model,
        tuple(problem.shared) + tuple(names),
        problem.own,
        list(values),
        own,
        problem.centre,
        problem.name,
        box,
        problem._bounds_own,
    ), _Fitted(values, np.array(own))


def improvements(
    problem,
    result,
    levers: list = (),
    setup: dict | None = None,
    known: dict | None = None,
    cells: dict | None = None,
) -> list:
    """Each change of the experiment that the description gives, and those that every problem has,
    with the uncertainty of each value under it over that under the records, at first order: no
    synthetic set is drawn, so a change costs one reading of the derivatives. A new record keeps the
    height, the place and the noise of the nearest one. What is known of a value outside the records
    is a change too: its uncertainty halved, a better characterization of the setup, which the
    values that trade with it gain from. The changes come back in the order of the mean ratio.
    `cells`: the sizes that the model holds, as `carried` takes them. The uncertainties count them,
    so that a change which tells a held size from the values is worth what it is worth, and more
    curves of the same kind are not."""
    asked = list(problem.shared)
    if not asked:  # no uncertainty that a change could lower
        return []
    if cells:
        problem, result = freed(problem, result, cells)
        known = dict(known or {}, **{n: (c[0], c[1]) for n, c in cells.items() if c[1] > 0.0})
    levers = list(levers)
    levers += [dict(d) for d in DEFAULTS if d["kind"] not in {x["kind"] for x in levers}]
    levers += [x for x in from_the_description(problem, setup, levers) if x["kind"] == "covariate"]
    here, out = bars_on(problem, result, known), []
    for lever in levers:
        if lever["kind"] in ("characterization", "setup"):
            continue
        designed = _designed(problem, result, lever)
        records = [
            Record(
                x,
                np.asarray(problem.model(x, result.shared, own, design), dtype=float),
                sd,
                design,
                "",
                correlation_at(problem.records[k].correlation, problem.records[k].x, x),
            )
            for x, sd, design, own, k in designed
        ]
        there = bars_on(
            problem.with_records(records),
            _Fitted(result.shared, np.array([own for _, _, _, own, _ in designed])),
            known,
        )
        ratio = (there / here)[: len(asked)]
        out.append(
            {
                "name": lever["name"],
                "kind": lever["kind"],
                "kind_in_words": KINDS_IN_WORDS[lever["kind"]],
                "words": lever.get("words", ""),
                "ratio": float(np.exp(np.mean(np.log(ratio)))),
                "of_each": dict(zip(asked, map(float, ratio))),
            }
        )
    for name, (centre, sd) in (known or {}).items():
        if name in problem.shared:
            ratio = (bars_on(problem, result, dict(known, **{name: (centre, 0.5 * sd)})) / here)[
                : len(asked)
            ]
            out.append(
                {
                    "name": f"{name} known twice as well",
                    "kind": "characterization",
                    "kind_in_words": KINDS_IN_WORDS["characterization"],
                    "of": name,
                    "words": f"{name.replace('_', ' ')} known to {0.5 * sd:.2g} from outside these "
                    f"records, where it is known to {sd:.2g}",
                    # what the others gain: its own gain is what was put in
                    "ratio": float(
                        np.exp(
                            np.mean(
                                np.log(
                                    np.delete(ratio, asked.index(name)) if name in asked else ratio
                                )
                            )
                        )
                    )
                    if len(ratio) > (name in asked)
                    else 1.0,
                    "of_each": dict(zip(asked, map(float, ratio))),
                }
            )
    # the ratios are those of the standard errors of the fit only where nothing else is known
    counted = any(name in problem.shared for name in known or {})
    out = [dict(r, with_known_values=counted) for r in out]
    return sorted(out, key=lambda r: r["ratio"])


def known_of(source) -> dict:
    """`KNOWN` of model.py, a parameter with its value and its uncertainty. An entry that is no such
    pair is refused by its name."""
    out = {}
    for name, given in (getattr(source, "KNOWN", None) or {}).items():
        try:
            value, sd = (float(v) for v in given)
        except (TypeError, ValueError):
            value = sd = math.nan
        if not (math.isfinite(value) and math.isfinite(sd) and sd > 0.0):
            raise ValueError(
                f'KNOWN["{name}"] of model.py is {given!r}. Write the value and its uncertainty, '
                "which is above zero, as in (0.021, 0.004)"
            )
        out[str(name)] = (value, sd)
    return out


def for_others(change: dict) -> bool:
    """Whether the ratio of a change is the mean of the other parameters: of a value that is known
    better, its own gain is what was put in."""
    return change.get("of") in change["of_each"]


def one_of_each_kind(changes: list) -> list:
    """The best change of each of the three kinds, a better setup, a better characterization of it
    and a better data collection. Twice the samples and twice the curves are half the noise by
    another name, so a change of the design stands for the third kind where it helps some value by a
    tenth. A kind whose best change helps nothing gives its place to the next best change."""

    def helps(r):
        return min((v for n, v in r["of_each"].items() if n != r.get("of")), default=1.0) < 0.98

    kinds = list(dict.fromkeys(KINDS_IN_WORDS[k] for k in ("noise", "characterization", "span")))
    out = []
    for kind in kinds:
        of = [r for r in changes if r["kind_in_words"] == kind and helps(r)]
        design = [
            r
            for r in of
            if r["kind"] not in ("samples", "repeats") and min(r["of_each"].values()) < 0.9
        ]
        if of:
            out.append(min(design or of, key=lambda r: r["ratio"]))
    rest = [
        r for r in changes if r not in out and helps(r) and r["kind"] not in ("samples", "repeats")
    ] + [r for r in changes if r not in out]
    return (out + rest)[:3]


# by the height of the fitted curve above its foot, over its whole height
PARTS = (
    ("where the curve is low", 0.0, 0.1),
    ("on its flanks", 0.1, 0.5),
    ("where it is high", 0.5, 1.01),
)


def scatter(problem, result) -> dict:
    """The scatter of the samples from one to the next, over the noise that the description states:
    the second differences of the whitened residuals along the abscissa, in which a misfit that is
    smooth over three samples cancels, so it reads the noise under a wrong model too. Over every
    sample, and in each of `PARTS`, with the number of samples read. For an AR(1) noise of
    coefficient phi the second differences hold (1 - phi) (3 - phi) / 3 of its variance, which is
    taken into account, and the number of samples is lowered by what the uncertainty of phi adds.
    While the model leaves something that coefficient is not known, and nothing is read."""
    d, h, share = [], [], 1.0
    if any(rec.correlation for rec in problem.records) and above_the_noise(result, problem) > 0.0:
        return {"all": [1.0, 0]}
    for k, rec in enumerate(problem.records):
        order = np.argsort(rec.x, kind="stable")
        f = np.asarray(problem.predict(k, result.shared, result.own[k]), dtype=float)
        r = ((rec.y - f) / rec.sd)[order]
        if r.size > 4:
            up = np.abs(f - np.median(f))[order]
            phi = float(rec.correlation or 0.0)
            d.append((r[:-2] - 2.0 * r[1:-1] + r[2:]) / math.sqrt(2.0 * (1.0 - phi) * (3.0 - phi)))
            share = max(share, 0.5 * (1.0 / (1.0 - phi) + 1.0 / (3.0 - phi)) ** 2 if phi else 1.0)
            h.append((up / (up.max() or 1.0))[1:-1])
    if not d:
        return {"all": [1.0, 0]}
    d, h = np.concatenate(d), np.concatenate(h)
    out = {"all": [math.sqrt(float(d @ d) / d.size), int(d.size / share)]}
    for name, low, high in PARTS:
        z = d[(h >= low) & (h < high)]
        if z.size >= 20:
            out[name] = [math.sqrt(float(z @ z) / z.size), int(z.size / share)]
    return out


def misstated(seen: dict, read: bool = False, correlated: bool = False) -> str | None:
    """What the scatter of the samples says against the noise that the description states, in words,
    or None where the two agree. `read`: the noise is not stated but read from what the model
    leaves. `correlated`: neighboring samples share it, so that its size cannot be read from them."""
    # a scatter is known to one part in the root of the number of samples, about
    off = {
        k: v
        for k, (v, n) in seen.items()
        if n and abs(v - 1.0) > max(0.05 if k == "all" else 0.15, 5.0 / math.sqrt(n))
    }
    if not off:
        return None
    if read:
        return (
            "The model is still too far from the curves for their noise to be read from "
            "what it leaves. The noise is read again under each new model."
        )
    parts = {k: v for k, v in off.items() if k != "all"}
    said = (
        ", ".join(f"{v:.2g} times {k}" for k, v in parts.items())
        if parts and len({v > 1 for v in parts.values()} | {len(parts) == len(PARTS)})
        else f"{off.get('all', 1.0):.2g} times"
    )
    small = all(v < 1.0 for v in off.values())
    return (
        (
            f"From one sample to the next the residuals scatter by {said} the noise that "
            "the description states. "
            if not parts
            else "Over the noise that the description states, the residuals scatter from one "
            f"sample to the next by {said}. "
        )
        + (
            "State it again, smaller: the report cannot see what is under the noise "
            "that it is given."
            if small
            else "State it again."
        )
        + ' from = "residuals" reads it at each turn from what the model leaves.' * (not correlated)
    )


# calls of the model for each curve, each synthetic set and each value fitted, counted on a line of
# one curve and five values: 58
CALLS = 60
SLOW = 180.0  # seconds of a report over which the time of the model is said


def _slow(problem, result, sets: int) -> str | None:
    """How long the report will take where the model is slow, from the time of one call: said before
    the wait, so that the model can be made faster."""
    t = time.perf_counter()
    for k in range(len(problem.records)):
        problem.predict(k, result.shared, result.own[k])
    one = time.perf_counter() - t
    whole = one * sets * CALLS * (len(problem.shared) + len(result.own[0]))
    return (
        f"One call of the model takes {1e3 * one / len(problem.records):.0f} ms: "
        f"about {whole / 60:.0f} minutes for the report of a model, and as long for "
        "each candidate. A Fourier transform, or a table computed once, makes it "
        "faster."
        if whole > SLOW
        else None
    )


REVIEWS = {
    "blind": "the blind one, by a helper who has turns/blind_{k}.md and not the choice",
    "informed": "the one by a helper who has the notes, the candidates and the choice",
}


def notes_of(folder) -> dict:
    """The notes of a folder, by turn."""
    out = {}
    for f in sorted((Path(folder) / "notes").glob("[0-9][0-9].toml")):
        try:
            out[int(f.stem)] = tomllib.loads(f.read_text())
        except tomllib.TOMLDecodeError as err:
            raise ValueError(f"notes/{f.name} cannot be read: {err}") from None
    return out


def unreviewed(folder, turn: int) -> list:
    """The reviews that the notes of a turn lack, of the two that a choice asks: `by = "blind"` and
    `by = "informed"` in its `[[red_team]]`. Where there are no notes, or no choice in them, none is
    lacking."""
    note = notes_of(folder).get(turn, {})
    by = {str(r.get("by", "")) for r in note.get("red_team", [])}
    return [k for k in REVIEWS if k not in by] if note.get("choice") else []


def _key(name) -> str:
    return " ".join(str(name).lower().split())


def _named_by(note: dict) -> dict:
    """The effects that the helpers of a turn named, by the helper: `names = [...]` in a
    `[[red_team]]`. None for the blind one where its tables do not say."""
    out = {}
    for r in note.get("red_team", []):
        by = str(r.get("by") or "informed")
        out[by] = (
            (out.get(by) or [])
            + [str(n) for n in ([r["names"]] if isinstance(r["names"], str) else r["names"])]
            if "names" in r
            else out.get(by)
        )
    return out


def unplaced(folder, turn: int) -> list:
    """What the reviews of a turn leave open, in sentences: a blind review that does not say which
    effects it named, and the effects that a helper named and that stand in no table of effects.
    What a helper names is worth nothing in a paragraph: there nobody gives it a size and nobody
    fits it."""
    notes = notes_of(folder)
    by = _named_by(notes.get(turn, {}))
    known = {_key(e.get("name", "")) for note in notes.values() for e in note.get("effects", [])}
    out = (
        [
            f"the blind review in notes/{turn:02d}.toml does not say which effects the "
            'helper named: write names = ["...", "..."] in its table, or names = [] '
            "where it named none"
        ]
        if "blind" in by and by["blind"] is None
        else []
    )
    lost = [n for names in by.values() for n in names or [] if _key(n) not in known]
    return out + (
        [
            f"no table of effects holds {', '.join(repr(n) for n in lost)}, named by a "
            f"helper of turn {turn}: write one for each in notes/{turn + 1:02d}.toml, "
            "with its size"
        ]
        if lost
        else []
    )


def stands_for(m) -> list:
    """The effects of the notes that a term file says that it stands for: `effect = "..."`, or a
    list of them where one term would stand for several."""
    e = getattr(m, "effect", None)
    return [] if e is None else [str(q) for q in ([e] if isinstance(e, str) else e)]


def _size(e: dict) -> float | None:
    v = e.get("size")
    return (
        abs(float(v))
        if isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)
        else None
    )


def unsized(folder, turn: int, files: list) -> list:
    """What term files lack before they may be fitted, in sentences: the effect that each stands
    for, and the size of that effect in the notes, with its unit and how it was estimated. `files`:
    (name, module)."""
    have, out = {}, []
    for t, note in notes_of(folder).items():
        if t <= turn:
            have.update({_key(e.get("name", "")): e for e in note.get("effects", [])})
    note = f"notes/{turn:02d}.toml"
    for name, m in files:
        of = stands_for(m)
        if not of:
            out.append(
                f'{name} names no effect: write effect = "..." in it, the `name` of a table '
                f"[[effects]] of {note}"
            )
        for e in of:
            row = have.get(_key(e))
            lacks = [
                w
                for w, there in (
                    ("size, a number", row is not None and _size(row) is not None),
                    ("unit", bool((row or {}).get("unit"))),
                    ("estimate, how the size was found", bool((row or {}).get("estimate"))),
                )
                if not there
            ]
            if row is None:
                out.append(
                    f"{name} stands for {e!r}, which no table [[effects]] of the notes holds: "
                    f"write it in {note}, with its size, its unit and its estimate"
                )
            elif lacks:
                out.append(
                    f"{e!r}, for which {name} stands, lacks its {' and its '.join(lacks)}: {note}"
                )
    return list(dict.fromkeys(out))


def _keep_named(folder) -> None:
    """Every effect as the notes first gave it, with the first size that it had, `turns/named.json`:
    written before anything is fitted, added to and never changed. So a size that followed a fit
    shows, one that shrank does not take its effect off the list, and an effect that leaves the
    notes is said."""
    at = Path(folder) / "turns" / "named.json"
    kept = json.loads(at.read_text()) if at.is_file() else {}
    for turn, note in notes_of(folder).items():
        for e in note.get("effects", []):
            row = kept.setdefault(
                _key(e.get("name", "")),
                {"name": str(e.get("name", "")), "turn": turn, "size": None},
            )
            if row["size"] is None and _size(e) is not None:
                row.update(
                    size=_size(e),
                    unit=str(e.get("unit", "")),
                    estimate=str(e.get("estimate", "")),
                    at=time.strftime("%Y-%m-%d %H:%M:%S"),
                )
    at.write_text(json.dumps(kept, indent=1) + "\n")


def sight(problem, result) -> dict:
    """The smallest change that these curves could show, at one standard deviation: of the abscissa,
    every curve displaced as a whole, and of the value, every curve lifted. No parameter of the
    model follows it here, so the size of an effect over it is the most by which the effect could
    stand out."""
    place = level = 0.0
    for k, rec in enumerate(problem.records):
        level += float(np.sum(np.asarray(rec.sd, dtype=float) ** -2.0))
        x, first = np.unique(np.asarray(rec.x, dtype=float), return_index=True)
        # the slope from the samples themselves: a model may refuse a point outside its record
        if x.size > 2:
            slope = np.gradient(
                np.asarray(problem.predict(k, result.shared, result.own[k]), dtype=float)[first], x
            )
            each = np.interp(rec.x, x, slope) / rec.sd
            place += float(np.sum(each[np.isfinite(each)] ** 2))
    return {
        "abscissa": 1.0 / math.sqrt(place) if place > 0.0 else None,
        "value": 1.0 / math.sqrt(level) if level > 0.0 else None,
    }


PREFIX = {
    "": 1.0,
    "f": 1e-15,
    "p": 1e-12,
    "n": 1e-9,
    "u": 1e-6,
    "µ": 1e-6,
    "μ": 1e-6,
    "m": 1e-3,
    "c": 1e-2,
    "k": 1e3,
    "M": 1e6,
    "G": 1e9,
    "T": 1e12,
}


def _factor(unit: str, of: str) -> float | None:
    """How many of the unit `of` the unit is: "mV at the peak" is 0.001 of a V, its first word read.
    None where it is no multiple of it."""
    word = (str(unit).split() or [""])[0].strip(",.;:()")
    if not word or not of:
        return None
    if word == of:
        return 1.0
    return next(
        (
            v / w
            for p, v in PREFIX.items()
            for q, w in PREFIX.items()
            if word.startswith(p)
            and of.startswith(q)
            and len(word) > len(p)
            and word[len(p) :] == of[len(q) :]
        ),
        None,
    )


STATES = ("never tried", "no fit", "no size", "taken out", "too small", "in the model", "tried")
OPEN = STATES[:3]  # what asks for a candidate still


def one_sample(problem, result) -> dict:
    """What a shift of the abscissa by one unit does at most to a sample of the curves, as the shift
    that changes a sample by one unit of the value, and the same for the value itself: the size of
    an effect over it is the most by which it can change a sample."""
    steep = 0.0
    for k, rec in enumerate(problem.records):
        x, first = np.unique(np.asarray(rec.x, dtype=float), return_index=True)
        if x.size > 2:
            slope = np.abs(
                np.gradient(
                    np.asarray(problem.predict(k, result.shared, result.own[k]), dtype=float)[
                        first
                    ],
                    x,
                )
            )
            steep = max(steep, float(np.max(slope[np.isfinite(slope)], initial=0.0)))
    return {"abscissa": 1.0 / steep if steep > 0.0 else None, "value": 1.0}


def effects(folder) -> list:
    """Every effect that the notes name, and what became of it, from the files that the turns wrote.
    `state`: tried, where a candidate or a try stands for it, in the model, where the notes say
    which parameter holds it, `in_the_model = "..."`, and the last model has that parameter, too
    small, where these curves could not show it, no size, no fit, where its fit did not end or its
    term moved no curve, taken out, where the notes hold it no more, and never tried. `up_to`: the
    larger of its first size and its last over what these curves could show, `sight`, where the unit
    is that of the abscissa or of the value. Those never tried come first, the largest before."""
    folder = Path(folder)
    home, tried, failed = folder / "turns", {}, {}
    for p in sorted(home.glob("candidates_*.json"), key=lambda p: int(p.stem.split("_")[1])):
        table = json.loads(p.read_text())
        for r in table["candidates"]:
            still = untested(r)
            for e in r.get("effect") or []:
                (tried if r.get("ended") and not still else failed).setdefault(
                    _key(e),
                    f"turn {table['turn']}, {Path(r['file']).name}"
                    + (
                        ", which moves no curve where it starts"
                        if still
                        else ""
                        if r.get("ended")
                        else ", whose fit did not end"
                    ),
                )
    for r in kept_tries(folder):
        for e in r["effects"]:
            (tried if r["ended"] and e not in r.get("moved_no_curve", []) else failed).setdefault(
                _key(e), f"a try of turn {r['turn']}"
            )
    sizes = json.loads((home / "named.json").read_text()) if (home / "named.json").is_file() else {}
    path = json.loads((home / "path.json").read_text()) if (home / "path.json").is_file() else None
    model = json.loads((home / f"model_{path['model']}.json").read_text()) if path else {}
    holds, see = (
        {*model.get("values", {}), *model.get("held", {}), *model.get("own", [])},
        model.get("sight") or {},
    )
    problem = tomllib.loads((folder / "description.toml").read_text())["problem"]
    x, y = str(problem.get("abscissa_unit", "")), str(problem.get("value_unit", ""))
    out: dict = {}
    for turn, note in notes_of(folder).items():
        for e in note.get("effects", []):
            row = out.setdefault(
                _key(e.get("name", "")),
                {
                    "name": str(e.get("name", "")),
                    "turn": turn,
                    "by": str(e.get("by", "")),
                    "size": None,
                    "unit": "",
                    "in_the_model": None,
                },
            )
            if _size(e) is not None:
                row.update(size=_size(e), unit=str(e.get("unit", "")))
            row["in_the_model"] = (
                str(e["in_the_model"]) if e.get("in_the_model") else row["in_the_model"]
            )
    gone = {k for k in sizes if k not in out}
    out.update(
        {
            k: {
                "name": sizes[k]["name"],
                "turn": sizes[k]["turn"],
                "by": "",
                "size": sizes[k]["size"],
                "unit": sizes[k].get("unit", ""),
                "in_the_model": None,
            }
            for k in gone
        }
    )

    def stands(size, unit) -> float | None:
        if size is None or x == y:
            return None
        return next(
            (
                size * f / least
                for of, least in ((x, see.get("abscissa")), (y, see.get("value")))
                for f in [_factor(unit, of)]
                if f is not None and least
            ),
            None,
        )

    for k, row in out.items():
        first = sizes.get(k)
        ups = [
            u
            for u in (
                stands(row["size"], row["unit"]),
                stands(first["size"], first.get("unit", "")) if first else None,
            )
            if u is not None
        ]
        up = max(ups) if ups else None
        row.update(
            up_to=up,
            first_size=[first["size"], first["unit"]]
            if first and first["size"] is not None and first["size"] != row["size"]
            else None,
            state="taken out"
            if k in gone and k not in tried
            else "tried"
            if k in tried
            else "in the model"
            if row["in_the_model"] in holds
            else "no fit"
            if k in failed
            else "no size"
            if row["size"] is None
            else "too small"
            if (up is not None and up < 1.0)
            or (row["size"] == 0.0 and not (first or {}).get("size"))
            else "never tried",
            where=tried.get(k)
            or (row["in_the_model"] if row["in_the_model"] in holds else failed.get(k)),
        )
    return sorted(
        out.values(), key=lambda r: (STATES.index(r["state"]), -(r["up_to"] or 0.0), r["turn"])
    )


def kept_tries(folder) -> list:
    at = Path(folder) / "turns" / "tries.json"
    return json.loads(at.read_text()) if at.is_file() else []


def attempt(folder, trials: list, sizes: bool = True) -> list:
    """Fit the model with further terms, with no simulation and no report.

    Parameters
    ----------
    folder : str or Path
        The folder of the project.
    trials : list of lists of str
        The term files of each trial. The files of one trial are fitted together.
    sizes : bool
        Whether the expected size of an effect has to be written before its term is fitted, as for
        `run`.

    Returns
    -------
    list of dict
        One row for each trial, with its chi square, the decrease of the Bayesian information
        criterion and the fitted values, or the reason why its fit has not converged.

    Notes
    -----
    Every fit is added to `turns/tries.json`, and the visual log shows it beside the iteration in
    which it was made.
    """
    folder = Path(folder)
    with without_refits():
        now = _run(folder, 2, 40, light=True)
    problem, result, _, known = now["fitted"]
    values, source = now["module"]
    read = {}
    for file in dict.fromkeys(f for t in trials for f in t):
        at = folder / file if (folder / file).is_file() else Path(file)
        if not at.is_file():
            raise ValueError(f"{file} is not there: a term file, from {folder}")
        read[file] = _module(at, f"try_{len(read)}_{at.stem}", values, source)
        term_file(at, read[file])
    _keep_named(folder)
    lacks = unsized(folder, now["turn"], list(read.items())) if sizes else []
    if lacks:
        raise ValueError(BEFORE + ". ".join(lacks))
    rows = []
    for trial in trials:
        t0, p, r, why, added, still, before = time.time(), problem, result, None, 0, [], []
        for file in trial:
            term = read[file].term
            move = moved_at_its_start(p, r, term, bool(getattr(read[file], "hold", False)))
            still += stands_for(read[file]) if move is not None and move < 1.0 else []
            try:
                if getattr(read[file], "hold", False):
                    p, r, _ = held_term(p, r, term)
                else:
                    p, r, _ = searched_with(p, r, term)
                    added += 1
            except (ValueError, ArithmeticError, np.linalg.LinAlgError) as err:
                why = (
                    f"with {term.name} added"
                    + (f" after {' and '.join(before)}" if before else "")
                    + f": {err}"
                    + (
                        ". A term that writes the whole curve again drops the terms before it"
                        if before
                        else ""
                    )
                )
                break
            before.append(term.name)
        why = why or (None if r.converged else why_not_ended(r))
        rows.append(
            {
                "at": time.strftime("%Y-%m-%d %H:%M:%S"),
                "turn": now["turn"],
                "model": now["model"],
                "files": list(trial),
                "terms": [read[f].term.name for f in trial],
                "effects": [e for f in trial for e in stands_for(read[f])],
                "moved_no_curve": still,
                "ended": bool(r.converged) and why is None,
                "why_not": why,
                "chi_square_before": float(result.chi2),
                "degrees_of_freedom_before": int(result.dof),
                "chi_square": float(r.chi2),
                "degrees_of_freedom": int(r.dof),
                "criterion_falls": judged(problem, result, p)
                - judged(p, r)
                - added * math.log(problem.samples),
                **{k: v for k, v in part_taken(result, r, p).items() if k != "leaves"},
                "values": _values(p, r),
                "known": against_known(p, r, known),
                "seconds": round(time.time() - t0, 1),
            }
        )
        at = folder / "turns" / "tries.json"
        at.write_text(json.dumps(kept_tries(folder) + rows[-1:], indent=1, default=float) + "\n")
    return rows


def reduced_of(row: dict) -> tuple:
    """The reduced chi square of the model before a try and of the fit with its terms, each with its
    own degrees of freedom. A try of an earlier version holds those of the fit alone."""
    after = row["degrees_of_freedom"]
    before = row.get("degrees_of_freedom_before", after)
    return row["chi_square_before"] / max(before, 1), row["chi_square"] / max(after, 1)


def said_of(rows: list) -> str:
    """The tries as a page."""
    lines = [
        f"# Fits of single terms with model {rows[0]['model']}",
        "",
        "The fits are stored in `turns/tries.json`. `python -m twinfit turn DIR` gives the full "
        "comparison with the statistics of the residuals.",
        "",
        "| terms | reduced χ² | removed part of the deviation | decrease of BIC | parameters |",
        "|---|---|---|---|---|",
    ]
    for r in rows:
        of = (r["known"] or {}).get("values", {})
        lines.append(
            f"| {' + '.join(r['terms'])} | "
            + (
                "{:.4g} to {:.4g} | ".format(*reduced_of(r))
                + f"{percent(r['takes']) if 'takes' in r and r.get('of_a_deviation', True) else ''} | "
                f"{r['criterion_falls']:.4g} "
                "| "
                + ", ".join(
                    f"{n} {with_error(v, b)}"
                    + (
                        f" ({of[n]['apart']:+.1f} standard deviations from the known value)"
                        if n in of
                        else ""
                    )
                    for n, (v, b) in r["values"].items()
                )
                if r["ended"]
                else f"the fit did not converge{': ' + r['why_not'] if r['why_not'] else ''} | | | "
            )
            + " |"
        )
    return "\n".join(lines) + "\n"


BEFORE = (
    "nothing was fitted. The expected size of an effect has to be written before its fit, so that the "
    "fit can contradict it. "
)


def _shown(v) -> str:
    """A setting of a curve, a number or a name."""
    return f"{v:g}" if isinstance(v, (int, float)) else str(v)


# of the residuals on the page of the blind reviewer: the places along a curve, and the curves
CELLS, SHOWN = 40, 4


def _blind(row: dict, path: list, problem, result) -> str:
    """What a model leaves, in words and numbers, for a reviewer who is not told what the researcher
    thinks of it: no candidate, no choice, no term that was refused."""
    lines = _state(f"# Residuals of model {row['model']}", path, row)
    if row.get("formula"):
        lines += ["", f"Equation of the last term: {row['formula']}"]
    lines += [
        "",
        "## Questions to you",
        "",
        "Which effects of this experiment could leave this? How large would each be "
        "here, in the unit of the abscissa or of the value, by an estimate from its "
        "conditions? Which would you test first, and what would speak against it?",
        "",
        "## Residuals along the curves",
        "",
        f"Mean of the curve minus the model in {CELLS} intervals of the abscissa, in units of its "
        "standard error and in the unit of the value. For a complete model the first of the two has a "
        "standard deviation of one.",
    ]
    for k, rec in list(enumerate(problem.records))[:SHOWN]:
        left = rec.y - np.asarray(problem.predict(k, result.shared, result.own[k]), dtype=float)
        at = np.clip(
            ((rec.x - rec.x.min()) / (np.ptp(rec.x) or 1.0) * CELLS).astype(int), 0, CELLS - 1
        )
        lines += [
            "",
            f"Curve {k + 1}"
            + (
                ", " + ", ".join(f"{n} = {_shown(v)}" for n, v in rec.design.items())
                if rec.design
                else ""
            ),
            "",
            "```",
            "abscissa, standard errors, unit of the value",
        ]
        for c in range(CELLS):
            here = at == c
            if here.any():
                # of the sum of the neighboring samples of an interval, under the declared correlation
                wide = math.sqrt(here.sum() * sum_varies(int(here.sum()), rec.correlation or 0.0))
                lines.append(
                    f"{float(np.mean(rec.x[here])):.4g}, "
                    f"{float(np.sum(left[here] / rec.sd[here]) / wide):+.3g}, "
                    f"{float(np.mean(left[here])):+.3g}"
                )
        lines.append("```")
    if len(problem.records) > SHOWN:
        lines += [
            "",
            f"The other {len(problem.records) - SHOWN} curves are in "
            f"turns/residuals_{row['model']}.csv.",
        ]
    return "\n".join(lines) + "\n"


def _values(problem, result) -> dict:
    return {
        n: [float(result.shared[j]), float(result.sd[j]) if math.isfinite(result.sd[j]) else None]
        for j, n in enumerate(problem.shared)
    }


def _sets_kept(folder) -> list:
    """The smallest sets that the turns before ended at, the last first, `turns/together.json`: each
    with the terms that were offered, the sets that did as well, the values of the first model, the
    own ones of each record, and what it left above the noise."""
    at = Path(folder) / "turns" / "together.json"
    return json.loads(at.read_text()) if at.is_file() else []


def _again(stood: dict | None, problem, result, term) -> dict | None:
    """A model fitted from where its fit has ended before, as `develop_one` gives it, or None where
    there is no such place, or where the fit does not end there any more or ends much higher."""
    if not stood or np.shape(stood["own"]) != np.shape(result.own):
        return None
    larger = term.extend(problem, result)
    if len(stood["shared"]) != len(larger.shared):
        return None
    start = np.asarray(stood["shared"], dtype=float)
    try:
        got = fit(
            larger,
            np.clip(start, *larger.bounds_shared) if larger.bounded else start,
            np.asarray(stood["own"], dtype=float),
        )
    except (ValueError, ArithmeticError, np.linalg.LinAlgError):
        return None
    if not got.converged or got.chi2 > 1.5 * stood["chi_square"] + 50.0:
        return None
    return {
        "ended": True,
        "at_its_bound": len(problem.shared) in got.at_bound,
        "_fit": got,
        "_problem": larger,
    }


def _from_the_set(folder, begun, entered: list, problem, result):
    """The fit of the last model once more, from the values that its terms have in the smallest set
    of a turn before, `_sets_kept`, where all of them stand there. The lower chi square counts: term
    after term a model can come to stand in a wrong place, from which no later fit leaves. And where
    a fit has come down to the noise and has no end there, since its last steps lower nothing while
    first order still asks for one, the end that the set has counts, no higher than that: the last
    term of a whole set was refused for it."""
    names = [t.name for t, _ in entered]
    # the best of the sets that are as good in which all of them stand
    kept, values = next(
        (
            (e, v)
            for e in _sets_kept(folder)
            for v in e["sets"]
            if all(n in v for n in names)
            and all(n in e["of_the_first_model"] for n in begun.shared)
        ),
        (None, None),
    )
    if (
        values is None
        or result.converged
        and result.chi2 <= result.dof + 6.0 * math.sqrt(2.0 * result.dof)
        or any(hold for _, hold in entered)
    ):
        return result
    start = np.array(
        [kept["of_the_first_model"][n] for n in begun.shared] + [values[n] for n in names],
        dtype=float,
    )
    try:
        other = _on(
            problem,
            fit(
                problem,
                np.clip(start, *problem.bounds_shared) if problem.bounded else start,
                np.asarray(kept["own"], dtype=float)
                if np.shape(kept.get("own")) == np.shape(result.own)
                else result.own,
            ),
        )
    except (ValueError, ArithmeticError, np.linalg.LinAlgError):
        return result
    return (
        other
        if other.converged
        and not result.converged
        and other.chi2 < result.chi2 + 1.0
        or (other.converged or not result.converged)
        and other.chi2 < result.chi2 - 1.0
        else result
    )


def _on_the_way(folder, names: list) -> bool:
    """Whether a kept set that leaves nothing holds all these terms and more. The model of these
    alone is then a stage on the way to it, and its own fit need not have an end: with several
    effects missing the values run along a valley."""
    return any(
        not e["leaves"] and all(n in v for n in names) and len(v) > len(names)
        for e in _sets_kept(folder)
        for v in e["sets"]
    )


def _without_one(begun, entered: list, gone: int, problem, result) -> tuple:
    """The model without its term at the place `gone`, fitted on the records of `problem` from the
    values that the others have, the cells of its held terms and what the rows say of them. None for
    the fit where it did not end."""
    smaller, at, cells, held, place = (
        begun.with_records(problem.records),
        [float(v) for v in result.shared[: len(begun.shared)]],
        {},
        {},
        len(begun.shared),
    )
    for k, (term, hold) in enumerate(entered):

        class Now:
            shared, own = np.array(at), result.own

        if k != gone:
            if hold:
                smaller, entry = hold_in(smaller, Now, term)
                held.update({n: [c, bar] for n, (c, bar, _) in entry.items()})
                cells.update(
                    {n: (*e, float(term.lower), float(term.upper)) for n, e in entry.items()}
                )
            else:
                smaller = term.extend(smaller, Now)
                at.append(float(result.shared[place]))
        place += 0 if hold else 1
    try:
        got = _on(smaller, fit(smaller, np.array(at), result.own))
    except (ValueError, ArithmeticError, np.linalg.LinAlgError):
        got = None
    return smaller, got if got is not None and got.converged else None, cells, held


def _earlier(folder, turn: int) -> list:
    """The term files of the candidates of the turns before, the last first."""
    return [
        f
        for t in range(turn - 1, 0, -1)
        for f in sorted((Path(folder) / "candidates" / f"{t:02d}").glob("*.py"))
    ]


def _together(
    folder,
    turn: int,
    modules: list,
    problem,
    result,
    begun,
    entered: list,
    files: list,
    stand: list,
    last: dict,
    units: list,
    see: dict,
    read: tuple,
    read_again: bool = False,
    alone: dict | None = None,
    correlation_read: bool = False,
) -> dict:
    """The candidates of this turn, those of the turns before that no term of the model stands for,
    and the terms of the model, as one search for the smallest set, `together.smallest_set`. A term
    that is held adds no parameter and cannot leave by this count, so the search starts at the last
    model that holds one, with the terms after it. `alone`: {file: the size of a candidate of this
    turn where it was fitted alone}."""
    fixed = max((k + 1 for k, (_, hold) in enumerate(entered) if hold), default=0)
    first = begun
    for term, hold in entered[:fixed]:

        class Now:
            shared, own = np.asarray(result.shared, dtype=float)[: len(first.shared)], result.own

        first = hold_in(first, Now, term)[0] if hold else term.extend(first, Now)
    taken, offered, sizes = {_key(e) for of in stand for e in of}, {}, {}
    for name, m in modules + [
        (f"candidates/{f.parent.name}/{f.name}", None) for f in _earlier(folder, turn)
    ]:
        try:
            m = m or _module(
                folder / name, f"earlier_{Path(name).parent.name}_{Path(name).stem}", *read
            )
        except Exception:  # noqa: BLE001
            # a file of an earlier turn that no longer loads is no candidate
            continue
        of = {_key(e) for e in stands_for(m)}
        if not hasattr(m, "term") or getattr(m, "hold", False) or of and of <= taken:
            continue
        taken |= of
        offered[name] = m.term
        most = _in_the_notes(last, stands_for(m), units, see)[1]
        limit = largest_size(problem, result, m.term, FAR * most) if most else None
        sizes.update({name: limit} if limit else {})
    key_of = {
        **{t.name: name for name, t in offered.items()},
        **{t.name: k for k, (t, _) in enumerate(entered[fixed:])},
    }
    text = lambda f: hashlib.sha256(Path(f).read_bytes()).hexdigest()[:16]  # noqa: E731
    these = sorted(
        [f"{t.name}, {text(Path(folder) / name)}" for name, t in offered.items()]
        + [f"{t.name}, {text(f)}" for f, (t, _) in zip(files[fixed:], entered[fixed:])]
    )
    kept = _sets_kept(folder)
    usable = [
        e
        for e in kept
        if e["sets"]
        and all(n in key_of for n in e["sets"][0])
        and all(n in e["of_the_first_model"] for n in first.shared)
    ]
    # its margins hold for its curves, its model, its noise and its largest sizes alone. On others, a
    # thinned copy among them, they are found again, and its set is only where the search begins. A
    # noise that is read again under each model follows from the curves
    of = fingerprint(
        [code_of(folder), sorted(sizes.items()), [text(f) for f in files[:fixed]]]
        + [
            [r.x, r.y, None if read_again else r.sd, None if correlation_read else r.correlation]
            for r in problem.records
        ]
    ).hexdigest()[:16]
    # the same terms were offered before: the search from elsewhere has been made
    same = next((e for e in usable if e["offered"] == these and e.get("curves", of) == of), None)
    start, begin = same or min(usable, key=lambda e: e["leaves"] > 0.0, default=None), None
    # with the height and the center of that set: from those of a poor model the same set ran to a
    # wrong place
    if start:
        own = start["own"] if np.shape(start["own"]) == np.shape(result.own) else result.own
        begin = (
            tuple(key_of[n] for n in start["sets"][0]),
            np.array(
                [start["of_the_first_model"][n] for n in first.shared]
                + list(start["sets"][0].values()),
                dtype=float,
            ),
            np.asarray(own, dtype=float),
        )
    try:
        there, before = (
            lambda names: all(n in key_of for n in names),
            (same or {}).get("tested") or [],
        )  # noqa: E731
        known = {
            frozenset(key_of[n] for n in q["set"]): {
                **{key_of[n]: m for n, m in q["margins"].items()},
                **{
                    frozenset(key_of[n] for n in g["names"]): g["margin"]
                    for g in q.get("one_of", [])
                    if there(g["names"])
                },
            }
            for q in before
            if there(q["set"])
        }
        seeds = [
            (tuple(key_of[n] for n in q), {key_of[n]: v for n, v in q.items()})
            for q in (same["sets"][1:12] if same else [])
            if there(q)
        ]
        out = smallest_set(
            first,
            [t for t, _ in entered[fixed:]],
            problem,
            result,
            list(offered.items()),
            sizes,
            read_again,
            begin,
            same["leaves"] if same else None,
            known,
            seeds,
            alone,
            correlation_read,
        )
    except (ValueError, ArithmeticError, np.linalg.LinAlgError) as err:
        return {"why_not": f"the search for the smallest set of them did not end: {err}"}
    keep = {
        "offered": these,
        "curves": of,
        "sets": [
            {out["rows"][k]["name"]: v for k, v in q["sizes"].items()} for q in out["as_good"]
        ],
        "of_the_first_model": {n: out["values"][n][0] for n in first.shared},
        "own": out["own"],
        "chi_square": out["chi_square"],
        "leaves": out["leaves"],
        "tested": [
            {
                "set": sorted(r["name"] for r in out["rows"].values() if r["state"] == "needed"),
                "margins": {
                    r["name"]: r["margin"]
                    for r in out["rows"].values()
                    if r["tested"] and r.get("margin") is not None
                },
                "one_of": [
                    {
                        "names": sorted(out["rows"][k]["name"] for k in g["keys"]),
                        "margin": g["margin"],
                    }
                    for g in out["one_of"]
                ],
            }
        ],
    }
    # one trace cannot tell some causes apart, and the best set changes its names from turn to turn
    keep["tested"] += [
        q for q in (same or {}).get("tested") or [] if q["set"] != keep["tested"][0]["set"]
    ][:7]
    # the answer to other candidates never takes its place
    (Path(folder) / "turns" / "together.json").write_text(
        json.dumps([keep] + [e for e in kept if e["offered"] != these][:4], indent=1) + "\n"
    )
    name_of = {k: f"terms/{f.name}" for k, f in enumerate(files[fixed:])}
    for r in out["rows"].values():
        if "same_as" in r:
            r["same_as"] = name_of.get(r["same_as"], r["same_as"])
    for g in out["one_of"] + out["one_of_refused"] + [out["without_new"]]:
        g["keys"] = [name_of.get(k, k) for k in g["keys"]]
    for v in out["as_good"]:
        v.update(
            keys=[name_of.get(k, k) for k in v["keys"]],
            sizes={name_of.get(k, k): q for k, q in v["sizes"].items()},
        )
    return dict(out, rows={name_of.get(k, k): r for k, r in out["rows"].items()})


def run(folder, sets: int = 30, most: int = 40, reviews: bool = True, sizes: bool = True) -> dict:
    """Make one iteration in a project: compare the candidate terms alone and in combination.

    Parameters
    ----------
    folder : str or Path
        The folder of the project.
    sets : int
        The number of simulated data sets for each model.
    most : int
        The largest number of iterations that a project can have.
    reviews : bool
        Whether the reviews of the last choice have to be written before the next iteration.
    sizes : bool
        Whether the expected size of an effect has to be written before its candidate is fitted.

    Returns
    -------
    dict
        The models up to this iteration (`path`), the rejected terms (`refused`), the number of the
        iteration (`turn`), the term file to write next (`write_next`) and what the comparison says
        (`candidates`). The page is `turns/page.md`.

    Notes
    -----
    Every model of the project is read from the last run or calculated, up to the first term file
    that does not exist yet.
    """
    with without_refits():
        return _run(folder, sets, most, reviews, sizes)


def _run(
    folder, sets: int, most: int, reviews: bool = True, sizes: bool = True, light: bool = False
) -> dict:
    """`light`: the fits of the path alone, with no report, no candidate and no page, for `attempt`
    and for a program that makes the choices itself. There a model on the way to a set that leaves
    nothing goes on though its own fit has no end, `_on_the_way`. On a page it would be read, so
    there it is refused."""
    folder = Path(folder)
    if not (folder / "description.toml").is_file():
        raise ValueError(
            f"{folder} holds no description.toml: `python -m twinfit init {folder}` "
            f"writes one to fill, and `python -m twinfit example nmr {folder}` a worked "
            "one"
        )
    home = folder / "turns"
    home.mkdir(exist_ok=True)
    reuse = Reuse(folder)
    d, problem, centre, source = initial(folder, with_module=True)
    values = getattr(source, "HELD", None)
    for name, a in (d.addenda.get("ansatz") or {}).items():
        if values is not None and name in values:
            values[name] = float(a["value"])
    held_of(d.addenda.get("ansatz") or {}, problem, values)
    result = searched(problem)
    if not result.converged:
        raise ValueError(
            "the fit of the first model did not end: look at its starts and its bounds"
        )
    problem, result = noise_settled(d, problem, result, source)
    # on nearly noiseless curves what a poor first model leaves bends between three samples, and is
    # read as noise
    read_again = d.noise["from"] == "residuals" and not d.noise.get("correlated")

    def settled(problem, result):
        """The new model with the noise read again from what it leaves, or with the noise read
        before where that fit does not end. A correlation of the noise is read again too."""
        try:
            return (
                noise_from_residuals(problem, result)
                if read_again
                else with_its_correlation(d, problem, result)
            )
        except ValueError:
            return problem, result

    if not light:
        _keep_named(folder)  # before anything is fitted in this run
    units = [
        str(tomllib.loads((folder / "description.toml").read_text())["problem"].get(q, ""))
        for q in ("abscissa_unit", "value_unit")
    ]
    slow = None if light else _slow(problem, result, sets)
    if slow:
        print(slow, flush=True)
    known = known_of(source)
    path, refused, held, left, cells = [], [], {}, [], {}
    # where each model ended, by the text of its term files: from its first start a model of some
    # turns ago may not find the place again
    at_fits, text = (
        home / "fits.json",
        lambda *names: "/".join(hashlib.sha256(f.read_bytes()).hexdigest()[:12] for f in names),
    )
    fits = json.loads(at_fits.read_text()) if at_fits.is_file() else {}
    stood = dict(fits)
    files, entered, begun, nones, stand = [], [], problem, {}, []

    def model(
        added: str,
        file: str | None,
        why: str,
        formula: str,
        more: dict | None = None,
        before: int = 1,
    ) -> dict | None:
        """One model of the path written, `before` the turn that starts on it. Its report is made
        where something is to be chosen on it: where that turn has candidates, or no term file
        yet."""
        k = len(path)
        if light:
            path.append({"model": k, "added": added, "file": file})
            return None
        code = code_of(folder, *files)
        asked = (folder / "candidates" / f"{before:02d}").is_dir() or not (
            folder / "terms" / f"{before:02d}.py"
        ).is_file()
        residuals(problem, result, home / f"residuals_{k}.csv")
        report = (
            reuse(
                "the report of a turn",
                lambda: where(
                    problem, result, sets=sets, fixed=d.fixed(), centre=centre, by_rank=True
                ),
                code,
                problem,
                result,
                sets,
            )
            if asked
            else None
        )
        row = {
            "model": k,
            "added": added,
            "file": file,
            "why": why,
            "formula": formula,
            "chi_square": float(result.chi2),
            "degrees_of_freedom": int(result.dof),
            "scatter": scatter(problem, result),
            "criterion": _criterion(problem, result),
            "values": _values(problem, result),
            "own": list(problem.own),
            "held": dict(held),
            "noise_read_from_the_residuals": read_again,
            "noise_given_as_correlated": result.correlated,
            "correlation_of_the_noise": correlation_given(problem),
            "names_a_center": problem.centre is not None,
            "centers": centers_of(problem, result),
            "reduced_chi_square_sd": chi_square_sd(problem, result.dof),
            "known": against_known(problem, result, known),
            "sight": sight(problem, result),
            "trades": trades(problem, result),
            "carried": carried(problem, result, cells),
            "report": report,
            "improvements": improvements(problem, result, d.levers(), d.setup, known, cells),
            **(more or {}),
        }
        (home / f"model_{k}.json").write_text(json.dumps(row, indent=1, default=float) + "\n")
        path.append({q: v for q, v in row.items() if q not in ("report", "improvements")})
        left.append(
            [
                rec.y - np.asarray(problem.predict(i, result.shared, result.own[i]), dtype=float)
                for i, rec in enumerate(problem.records)
            ]
        )
        if report:
            (home / f"blind_{k}.md").write_text(no_exponent(_blind(row, path, problem, result)))
        return report

    report = model(
        getattr(source, "NAME", "the first model"),
        None,
        "the first model of the description",
        getattr(source, "EQUATION", ""),
    )
    table, turn = None, 1
    for turn in range(1, most + 1):
        k = len(path) - 1
        shown = folder / "candidates" / f"{turn:02d}"
        written, modules = [], []
        for file in sorted(shown.glob("*.py")) if shown.is_dir() and not light else []:
            m = _module(file, f"candidate_{turn:02d}_{file.stem}", values, source)
            term_file(file, m)
            written.append(
                (
                    f"candidates/{turn:02d}/{file.name}",
                    m.term,
                    str(m.why),
                    bool(getattr(m, "hold", False)),
                )
            )
            modules.append((f"candidates/{turn:02d}/{file.name}", m))
        table = None
        lack = unreviewed(folder, turn - 1) if written and turn > 1 and reviews else []
        if lack:
            of = max(
                (p["model"] for p in path if p["file"] is None or int(p["file"][:2]) < turn - 1),
                default=0,
            )
            raise ValueError(
                f"the choice of turn {turn - 1} has not been read by its two helpers. "
                "Missing: "
                + ", and ".join(REVIEWS[q].format(k=of) for q in lack)
                + f". Start it, write each of its points in notes/{turn - 1:02d}.toml with by "
                f'= "{lack[0]}", answer it, and run the command again. With --alone the '
                "command does not wait: it is for a researcher who works without an agent"
            )
        lack = unplaced(folder, turn - 1) if written and turn > 1 and reviews else []
        if lack:
            raise ValueError(
                "what the helpers named is not in the notes yet: " + ", and ".join(lack)
            )
        lack = unsized(folder, turn, modules) if written and sizes else []
        if lack:
            raise ValueError(BEFORE + ". ".join(lack))
        if written:
            code = code_of(folder, *files, *(folder / w[0] for w in written))
            # called at once
            table = reuse(
                "the candidates of a turn",
                lambda: compare(problem, result, written, report, known),
                code,
                problem,
                result,
                sets,
                known,
            )  # noqa: B023
            table.update(turn=turn, model=k)
            last, see = (
                {
                    _key(e.get("name", "")): e
                    for t, note in notes_of(folder).items()
                    if t <= turn
                    for e in note.get("effects", [])
                },
                one_sample(problem, result),
            )
            for r, (_, m) in zip(table["candidates"], modules):
                r["effect"] = stands_for(m)
                r["size_in_the_notes"], most = _in_the_notes(last, r["effect"], units, see)
                r["over_the_size_in_the_notes"], r["fitted_over_the_size_in_the_notes"] = [
                    r[q] / most if r.get(q) is not None and most else None
                    for q in ("changes_at_its_start", "changes_at_its_value")
                ]
            # called at once
            table["together"] = reuse(
                "the candidates together",
                lambda: _together(
                    folder,
                    turn,
                    modules,
                    problem,
                    result,
                    begun,
                    entered,
                    files,
                    stand,
                    last,
                    units,
                    see,
                    (values, source),
                    read_again,
                    {
                        r["file"]: r["value"]
                        for r in table["candidates"]
                        if r.get("ended") and not r["hold"] and r.get("value") is not None
                    },
                    read_from_the_residuals(d.noise),
                ),
                code,
                code_of(folder, *_earlier(folder, turn)),
                problem,
                result,
                last,
            )  # noqa: B023
            # a noise of a stated size leaves nothing by being shared
            if d.noise["from"] not in ("neighbours", "residuals") and not table["together"].get(
                "whole", True
            ):
                table["together"].update(of_the_noise="", noise_ratio=1.0, thinner="")
            # the order counts what the notes say of each effect, which the fits do not know, and
            # which of them the curves need beside the others
            table.update(in_words(table))
            (home / f"candidates_{k}.json").write_text(
                json.dumps(table, indent=1, default=float) + "\n"
            )
        file = folder / "terms" / f"{turn:02d}.py"
        if not file.is_file():
            break
        m = _module(file, f"term_{turn:02d}", values, source)
        if hasattr(m, "takes_out"):
            gone = next((k for k, f in enumerate(files) if f.name == str(m.takes_out)), None)
            if gone is None or len(str(getattr(m, "why", "")).split()) < 6:
                raise ValueError(
                    f"{file.name} takes out {m.takes_out!r}: "
                    + (
                        "the model has no term of that file"
                        if gone is None
                        else "it needs `why`, the reason in six words or more"
                    )
                )
            terms = [e for k, e in enumerate(entered) if k != gone]
            smaller, got, kept_cells, kept_held = _without_one(
                begun, entered, gone, problem, result
            )
            if got is None:
                refused.append(
                    {
                        "term": entered[gone][0].name,
                        "file": file.name,
                        "on": k,
                        "why": "the fit of the model without it did not end",
                    }
                )
                continue
            name, (problem, result), cells, held = (
                entered[gone][0].name,
                settled(smaller, got),
                kept_cells,
                kept_held,
            )
            files, stand, entered, nones = (
                [f for q, f in enumerate(files) if q != gone],
                [e for q, e in enumerate(stand) if q != gone],
                terms,
                {q - (q > gone): v for q, v in nones.items() if q != gone},
            )
            report = model(
                f"without {name}",
                file.name,
                str(m.why),
                "",
                {"takes_out": str(m.takes_out)},
                before=turn + 1,
            )
            continue
        term_file(file, m)
        term = m.term
        if getattr(m, "hold", False):
            larger, got, entry = held_term(problem, result, term)
            if not got.converged:
                refused.append(
                    {
                        "term": term.name,
                        "file": file.name,
                        "on": k,
                        "why": "the fit with it held at the centre of its theory did not end",
                    }
                )
                continue
            problem, result = settled(larger, got)
            held.update({n: [c, bar] for n, (c, bar, _) in entry.items()})
            cells.update({n: (*e, float(term.lower), float(term.upper)) for n, e in entry.items()})
            files.append(file)
            stand.append(stands_for(m))
            entered.append((term, True))
            nones.update({len(entered) - 1: float(m.none)} if hasattr(m, "none") else {})
            report = model(
                term.name,
                file.name,
                str(m.why),
                term.formula,
                {"held_at": list(term.theory)},
                before=turn + 1,
            )
            continue
        more = (folder / "terms" / f"{turn + 1:02d}.py").is_file()  # a term after this one
        made = _again(stood.get(text(*files, file)), problem, result, term) or develop_one(
            problem, result, term
        )
        # it came in with a set, and without the others its fit may run through a valley with no
        # end: the next term goes on from there, and the last model starts from the set
        if not made["ended"] and getattr(m, "keep", False) and "_fit" in made:
            made["_fit"] = (
                made["_fit"]
                if more
                else _from_the_set(
                    folder, begun, [*entered, (term, False)], made["_problem"], made["_fit"]
                )
            )
            made.update(
                ended=more
                or bool(made["_fit"].converged)
                or light
                and _on_the_way(folder, [t.name for t, _ in entered] + [term.name]),
                at_its_bound=False,
            )
        # one that says keep = True may stand at its bound while others are missing: it leaves it
        # once they are in
        if not made["ended"] or made["at_its_bound"] and not getattr(m, "keep", False):
            # more steps do not help there, and it is no fault of the term
            waits = (
                not made["ended"]
                and "_fit" in made
                and _on_the_way(folder, [t.name for t, _ in entered] + [term.name])
            )
            refused.append(
                {
                    "term": term.name,
                    "file": file.name,
                    "on": k,
                    "why": "only for now: it stands in a set that describes the curves, and its own "
                    "fit has no end while others of that set are missing. "
                    f"{'It' if getattr(m, 'keep', False) else 'With keep = True in its file it'} "
                    "stays in the model once the next term is written"
                    if waits
                    else made.get("why_not") or "its fit ended at the bound of its own parameter",
                }
            )
            continue
        before, after = (
            against_known(problem, result, known),
            against_known(made["_problem"], made["_fit"], known),
        )
        gain = _gain(problem, result, made["_problem"], made["_fit"])
        falls = gain + (before["chi_square"] - after["chi_square"] if before and after else 0.0)
        if falls <= TIED and not getattr(m, "keep", False):
            refused.append(
                {
                    "term": term.name,
                    "file": file.name,
                    "on": k,
                    "why": "the Bayesian information criterion "
                    + (
                        f"increases by {-falls:.1f}"
                        if falls < 0
                        else f"decreases by only {falls:.1f}"
                    )
                    + f" with it, where a decrease by more than {TIED:g} is required",
                }
            )
            continue
        # without a page the noise is read again under the last model alone
        problem, result = (
            (made["_problem"], made["_fit"])
            if light and more
            else settled(
                made["_problem"],
                _from_the_set(
                    folder, begun, [*entered, (term, False)], made["_problem"], made["_fit"]
                )
                if not more
                else made["_fit"],
            )
        )
        if term.theory is not None:
            known[problem.shared[-1]] = (float(term.theory[0]), float(term.theory[1]))
        files.append(file)
        stand.append(stands_for(m))
        entered.append((term, False))
        if result.converged:
            fits[text(*files)] = {
                "shared": np.asarray(result.shared, dtype=float).tolist(),
                "own": np.asarray(result.own, dtype=float).tolist(),
                "chi_square": float(result.chi2),
            }
        # the size at which the term does nothing, where it is not zero
        nones.update({len(entered) - 1: float(m.none)} if hasattr(m, "none") else {})
        report = model(
            term.name,
            file.name,
            str(m.why),
            term.formula,
            {
                "criterion_falls": gain,
                "falls_in_all": falls,
                "theory": list(term.theory) if term.theory else None,
            },
            before=turn + 1,
        )
    if fits != stood:
        at_fits.write_text(json.dumps(fits) + "\n")
    if light:
        return {
            "path": path,
            "refused": refused,
            "turn": turn,
            "model": len(path) - 1,
            "module": (values, source),
            "fitted": (problem, result, centre, known),
            "terms": (begun, entered),
            "files": files,
            "stand": stand,
        }
    # the last model was made for a turn whose term was refused and whose candidates are gone: the
    # page needs its report all the same
    if report is None:
        at = home / f"model_{len(path) - 1}.json"
        last_row = json.loads(at.read_text())
        last_row["report"] = reuse(
            "the report of a turn",
            lambda: where(problem, result, sets=sets, fixed=d.fixed(), centre=centre, by_rank=True),
            code_of(folder, *files),
            problem,
            result,
            sets,
        )
        at.write_text(json.dumps(last_row, indent=1, default=float) + "\n")
        (home / f"blind_{len(path) - 1}.md").write_text(
            no_exponent(_blind(last_row, path, problem, result))
        )
    # every model in the units of one noise, that of the last: each was fitted with the noise read
    # under it
    for row, r in zip(path, left):
        row["chi_square_with_the_last_noise"] = float(
            sum(np.sum((v / rec.sd) ** 2) for v, rec in zip(r, problem.records))
        )
    needed = (
        reuse(
            "what each term is needed for",
            lambda: matters(
                begun, entered, problem, result, getattr(source, "TARGETS", None), nones
            ),
            code_of(folder, *files),
            problem,
            result,
        )
        if entered
        else None
    )
    if needed:
        last, see = (
            {
                _key(e.get("name", "")): e
                for note in notes_of(folder).values()
                for e in note.get("effects", [])
            },
            one_sample(problem, result),
        )
        for r, of in zip(needed["terms"], stand):
            r["size_in_the_notes"], most = _in_the_notes(last, of, units, see)
            r["over_the_size_in_the_notes"] = (
                r["changes"] / most if most and r.get("changes") else None
            )
            r["but"] = (
                f", at {two(r['over_the_size_in_the_notes'])} times the size of its effect "
                "in the notes"
                if (r["over_the_size_in_the_notes"] or 0.0) > FAR
                else ""
            )
        (home / "matters.json").write_text(json.dumps(needed, indent=1, default=float) + "\n")
    out = {
        "path": path,
        "refused": refused,
        "turn": turn,
        "model": len(path) - 1,
        "write_next": f"terms/{turn:02d}.py",
        "candidates": table["said"] if table else None,
        "steps_computed": reuse.computed,
        "steps_read_back": reuse.read,
    }
    (home / "path.json").write_text(json.dumps(out, indent=1, default=float) + "\n")
    page = _page(
        out,
        json.loads((home / f"model_{len(path) - 1}.json").read_text()),
        table,
        effects(folder),
        needed,
        home,
        f"{d.abscissa[0]} ({d.abscissa[1]})" if d.abscissa[1] else d.abscissa[0],
    )
    (home / "page.md").write_text(no_exponent(page))
    # the last model as it stands, for a program that goes on from it
    return dict(out, fitted=(problem, result, centre, known))


def _state(title: str, path: list, row: dict, home=None) -> list:
    """A model in words: its chi square, what it leaves, and its values against what is known of
    them. The page of a turn begins with it, and that of the blind reviewer. `home`: the folder of
    the page, for its figure."""
    from .details import named, not_tested

    report = row["report"]
    line = report["largest_excess_on_the_twin"]
    lines = [
        title,
        "",
        f"Model: {', '.join(p['added'] for p in path)}.",
        f"χ² = {row['chi_square']:.1f} for {row['degrees_of_freedom']} degrees of freedom.",
        "",
        "## Statistics of the residuals",
        "",
        f"Each statistic is compared with {report['sets']} data sets simulated from the model. Its excess is "
        "given in units of the critical value. A value above 1 is significant, and about 5% of the complete "
        "models have one."
        + (
            " `model.py` names no center, so the parts of the curves are counted from the middle of the "
            "abscissa." * (not row.get("names_a_center", True))
        ),
        "",
        *figures.of_the_statistics(home, {"model": f"model {row['model']}", "where": report}),
    ]
    said = (
        misstated(
            row["scatter"],
            row.get("noise_read_from_the_residuals", False),
            row.get("noise_given_as_correlated", False),
        )
        if row.get("scatter")
        else None
    )
    if said:
        lines.insert(next(i for i, x in enumerate(lines) if x.startswith("χ²")) + 1, said)
    for q, words in WORDS.items():
        asked = [a for a in report["answers"] if a["question"] == q]
        first = next((a for a in asked if a["beyond_the_twin"]), None)
        waits = next((a for a in asked if a.get("waits_for_the_mean")), None)
        # a setting that is the same in every curve, or a name, says nothing of a change: it is not an
        # answer that nothing changes
        if not asked and q == "changes along":
            lines.append(
                f"- {words}: not tested, "
                + (
                    "for " + ", and ".join(not_tested(w) for w in report["cannot_be_read"])
                    if report["cannot_be_read"]
                    else "since the curves have the same settings"
                )
            )
            continue
        if first is None and waits is not None:
            lines.append(
                f"- {words}: not tested yet, since the deviation of the curves is "
                f"{max(a['excess'] for a in report['answers'] if a['question'] in ('where', 'shape')) / waits['excess']:.2g} "
                "times larger"
            )
            continue
        lines.append(
            f"- {words}: "
            + (
                f"{named(first['answer'])}, {three(first['excess'] / line)}"
                if first
                else "none is significant, with "
                f"{max((a['excess'] for a in asked), default=0.0) / line:.2g} at most"
            )
        )
    if row["values"] or row["held"]:
        lines += [
            "",
            "## Parameters",
            "",
        ]
    for n, (v, bar) in row["values"].items():
        of, with_, more = (
            ((row["known"] or {}).get("values") or {}).get(n),
            (row.get("trades") or {}).get(n),
            cost(row, n),
        )
        blank = math.isnan(more)
        more = more if bar and more > 0.05 * bar else 0.0
        said = (
            ", no standard error: correlated with "
            f"{' and '.join(f'{m} at {r:.4f}' for m, r in with_)}"
            if with_
            else ("" if bar else ", no standard error")
            + (
                " (fit), and an unknown part from the fixed sizes"
                if blank and not with_
                else f" (fit) ± {_two(more)} (fixed sizes)"
                if more
                else ""
            )
        )
        lines.append(
            f"- {n} = {with_error(v, None if with_ else bar)}"
            + said
            + (
                f", known as {with_error(*of['known'])}, a difference of "
                f"{of['apart'] * math.hypot(bar or 0.0, of['known'][1]) / math.hypot(bar or 0.0, of['known'][1], more):+.1f} "
                "standard deviations"
                if of
                else ""
            )
        )
    return (
        lines
        + [f"- {n}: fixed at {with_error(c, b)}" for n, (c, b) in row["held"].items()]
        + (
            [
                "",
                "The noise is stated as correlated, and the standard errors contain this correlation.",
            ]
            if row.get("noise_given_as_correlated") and row["values"]
            else []
        )
        + _costs(row)
    )


def _costs(row: dict) -> list:
    """What each held size costs the values, in words, under their table."""
    lines = []
    for name, c in (row.get("carried") or {}).items():
        held = f"- {name}, fixed at {with_error(*c['held_at'])}: "
        if c.get("why_not"):
            lines.append(
                held
                + f"its effect on the parameters is not known, since {c['why_not']}. It is not "
                "included in the uncertainties above."
            )
            continue
        far, both = [
            [
                (n, m, abs(m) / row["values"][n][1])
                for n, m in (c.get(q) or {}).items()
                if (row["values"].get(n) or [0, None])[1] and abs(m) > SMALL * row["values"][n][1]
            ]
            for q in ("moves", "either_way")
        ]
        said = [
            f"{n} changes by {m:+.2g}, {two(times)} times its standard error"
            for n, m, times in sorted(far, key=lambda q: -q[2])
        ] + [
            f"{n} changes by {m:+.2g} for a larger and for a smaller size, {two(times)} times its "
            "standard error"
            for n, m, times in sorted(both, key=lambda q: -q[2])
        ]
        for other, w in (c.get("with") or {}).items():
            together = (
                []
                if isinstance(w, str)
                else [
                    (n, m)
                    for n, m in w.items()
                    if (row["values"].get(n) or [0, None])[1]
                    and abs(m) > SMALL * row["values"][n][1]
                ]
            )
            said += (
                [f"with {other}, {w}, which is not included in the uncertainties above"]
                if isinstance(w, str)
                else [
                    f"with {other}, both one uncertainty larger, {n} changes by a further {m:+.2g}"
                    for n, m in together
                ]
            )
        lines.append(
            held
            + (
                ", ".join(said)
                if said
                else "no parameter changes by more than a third of its standard error"
            )
            + "."
            + (
                f" The curves determine this size to ± {c['fixed_to']:.2g}, better than the theory. "
                "Fit it."
                if c.get("free")
                else f" The curves determine this size to ± {c['fixed_to']:.2g} if it alone is "
                f"fitted, but not together with {' and '.join(c['not_with'])}. Fit one of them."
                if c.get("not_with")
                else ""
            )
        )
    if not lines:
        return []
    return [
        "",
        "Effect of the fixed sizes on the parameters, if the true size is one uncertainty larger than "
        "the fixed one. The residuals do not show this effect.",
        "",
        *lines,
        "",
        "The total uncertainty contains both parts, for sizes that are normally distributed about their "
        "theoretical values and independent. It decreases with a better knowledge of these sizes, or "
        "with curves at a setting on which the size and the parameter depend differently.",
    ]


def _in_the_notes(last: dict, names: list, units: list, seen: dict) -> tuple:
    """The size that the notes give the effects `names`, in words, and the most that effects of
    those sizes could change one sample of the curves, in the unit of the value: None where one has
    no size, or a unit that is neither that of the abscissa nor that of the value. `last`: {key of
    an effect: its last table}. `seen`: what `one_sample` gives."""
    noted = [last[_key(e)] for e in names if _key(e) in last and _size(last[_key(e)]) is not None]
    most = [
        _size(e) * f / least
        for e in noted
        for of, least in zip(units, seen.values())
        for f in [_factor(e.get("unit", ""), of)]
        if f is not None and least and units[0] != units[1]
    ]
    return " and ".join(f"{_size(e):.3g} {e.get('unit', '')}".strip() for e in noted) or None, sum(
        most
    ) if most and len(most) == len(noted) == len(names) and sum(most) > 0.0 else None


def _not_that_effect(needed: dict | None) -> list:
    """The terms of the model that work at a size far over the one that the notes give their effect:
    the curves ask for the shape, and the physics of the notes refuses the name."""
    return [
        line
        for r in (needed or {}).get("terms", [])
        if (r.get("over_the_size_in_the_notes") or 0.0) > FAR
        for line in (
            "",
            f"The fitted size of {r['term']} is {two(r['over_the_size_in_the_notes'])} times the size "
            f"in the notes, {r['size_in_the_notes']}. The curves require a term of this shape, but by "
            "this estimate the named effect is not its cause. The cause is open until an independent "
            "result changes the estimate.",
        )
    ]


def _never(named: list) -> list:
    """The effects that the notes name and no candidate holds, for the page of a turn."""
    never, small = (
        [r for r in named if r["state"] in OPEN],
        [r["name"] for r in named if r["state"] == "too small"],
    )
    if not named:
        return []
    lines = ["", "## Effects in the notes", ""]
    if never:
        lines += [
            "These effects are in the notes, and no candidate stands for them. The significance is the "
            "largest that each can have in these curves, if no parameter of the model compensates it.",
            "",
        ]
        for r in never:
            up = (
                f"up to {float(format(r['up_to'], '.2g')):,g} standard deviations"
                if r["up_to"]
                else "not in the unit of the curve"
            )
            lines.append(
                f"- {r['name']}, "
                + (
                    f"{r['size']:.3g} {r['unit']}, {up}"
                    if r["size"] is not None
                    else "without a size"
                )
                + f", noted in iteration {r['turn']}{' by the ' + r['by'] + ' helper' if r['by'] else ''}"
                + (f". Not tested by {r['where']}" if r["state"] == "no fit" else "")
                + (
                    f". The model has no parameter {r['in_the_model']!r}"
                    if r["in_the_model"]
                    else ""
                )
            )
        lines += [
            "",
            "Each needs a candidate, or the parameter of the model that already contains it "
            '(`in_the_model = "..."` in its table).',
        ]
    else:
        lines += [
            "Every effect in the notes was tested, is part of the model or is too small to be visible "
            "in these curves."
        ]
    held, gone = (
        [f"{r['name']} ({r['where']})" for r in named if r["state"] == "in the model"],
        [
            f"{r['name']}"
            + (
                f", {r['size']:.3g} {r['unit']} at iteration {r['turn']}"
                if r["size"] is not None
                else ""
            )
            for r in named
            if r["state"] == "taken out"
        ],
    )
    again = [
        f"{r['name']} from {r['first_size'][0]:.3g} {r['first_size'][1]} to "
        f"{r['size']:.3g} {r['unit']}"
        for r in named
        if r["first_size"] and r["size"] is not None and r["state"] != "taken out"
    ]
    return (
        lines
        + ([f"Expected sizes that were changed: {', '.join(again)}."] if again else [])
        + ([f"Too small to be visible: {', '.join(small)}."] if small else [])
        + ([f"Part of the model according to the notes: {', '.join(held)}."] if held else [])
        + ([f"Removed from the notes without a fit: {'. '.join(gone)}."] if gone else [])
    )


def _page(
    out: dict,
    row: dict,
    table: dict | None,
    named: list = (),
    needed: dict | None = None,
    home=None,
    axis: str = "",
) -> str:
    """The last turn on one page. `home`: its folder, for the figures. `axis`: the label of the
    abscissa."""
    k = row["model"]
    lines = (
        _state(f"# Iteration {out['turn']}, starting from model {k}", out["path"], row, home)
        + (what_matters(needed) if needed else [])
        + _not_that_effect(needed)
        + _never(list(named))
    )
    three = [
        r
        for r in one_of_each_kind(row["improvements"])
        if math.isfinite(r["ratio"]) and len(r["of_each"]) > for_others(r)
    ]
    if three:
        lines += [
            "",
            "## Changes of the experiment",
            "",
            "Uncertainties of the parameters after each change, relative to the present ones, with the "
            "values known from outside combined with the curves."
            if any(r.get("with_known_values") for r in three)
            else "Standard errors of the parameters after each change, relative to the present ones.",
            "",
        ]
        lines += [
            f"- {(r['words'] or r['name'])[:1].upper() + (r['words'] or r['name'])[1:].rstrip('.')}: "
            f"{r['ratio']:.2f}" + " for the other parameters" * for_others(r)
            for r in three
        ]
    if table:
        lines += [
            "",
            page(table, k, out["write_next"], home, axis)
            .replace("# Comparison of the candidate", "## Comparison of the candidate", 1)
            .rstrip(),
        ]
    else:
        lines += [
            "",
            "## Next step",
            "",
            f"Write the effects that could cause the deviation into `notes/{out['turn']:02d}.toml`, "
            "each with its expected size. Then write the most plausible ones, usually three, as term "
            f"files in `candidates/{out['turn']:02d}/`, each with its `term`, its `why` and its "
            "`effect`, and run the command again. It fits them one by one and in combination.",
        ]
    if out["refused"]:
        lines += [
            "",
            "Rejected: "
            + ", and ".join(f"{r['term']} ({r['file']}), since {r['why']}" for r in out["refused"])
            + ".",
        ]
    return "\n".join(lines) + "\n"
