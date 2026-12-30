"""The output of the package: the best model after n iterations, its terms, its parameters with
proper care for their uncertainty, and what was tried and refused.

    out = best(iterations, sets=100)
        the output, from the models fitted in the iterations
    parts = uncertainty(problem, result, sets=100)
        the five parts of the uncertainty of each shared parameter

An iteration is one model fitted on the records, a dict:

    "model"     its name
    "problem"   the model, and "result" its fit
    "added"     the term that it adds to the model that it extends, and for the first the terms that
                it starts with, or None
    "after"     the name of the model that it extends, by default that of the iteration before
    "tried"     the terms tried in the iteration, and "refused" each term that was refused, as
                {"term": ..., "why": ...}
    "held"      the values of theory that the model holds, {name: (centre, bar, at)}: `at(value)` is
                the model with that value held in place of the centre, as `refine.carried` holds a
                term

The best model is that of the smallest Bayesian criterion among the iterations given, the chi square
plus the number of fitted parameters times the logarithm of the number of samples. The loop gives
them from the first model on, or from the last term held at its theory or kept by its file's `keep =
True`, so its best model is the last that it made, and best.md lists the models before that term
apart. The models whose criterion is within `TIED` of it are those that the records cannot tell
apart from it. Every iteration must be fitted on the same records: a criterion compares models, not
records.

The five parts of the uncertainty of each shared parameter, never folded into one number without a
word:

    the bar of the fit                 the standard deviation of the fit, at first order
    the coverage on the twin           the share of synthetic sets of the fitted model on which the
                                       interval of 1.96 bars, which holds the truth on 95 sets of
                                       100 under a right model, holds the value that made them, with
                                       the bias of the estimate on those sets in bars of the fit,
                                       which the output gives beside the value and does not take out
                                       of it
    the bar of theory                  half the move of the parameter between the fits with each
                                       held value of theory one bar of the theory below and above
                                       its centre, for each held value and together
    the spread over the models         half the range of the parameter over the best model and those
                                       that the records cannot tell apart from it
    not told apart                     a parameter correlated with another beyond `TOLD_APART` gets
                                       no bar: the records fix a combination of the two and not
                                       each, and the output names the other. A shared parameter that
                                       the own parameters of the records replace has in the output a
                                       bar that is not a number, and the output names no other:
                                       `Fit.no_bar` and the report give its reason

And beside them, `combined`, the estimate of each shared parameter by every family of statistics
that gives one, with its coverage on the twin and its gap from the fit: a check of the model and not
a sixth part of its bar. And two readings of the shared parameters together. `apart`: for parameters
correlated beyond 0.9, each combination that the records hold with its bar, its coverage and its
bias on the twin and the bar to quote, and each parameter's interval refitted along it, with no
combination for a group correlated beyond `TOLD_APART`, whose reading at first order rests on where
the fit stopped. `ladder`: the values in windows about the centre and off the peak, each set against
the fit's by its contrast, the window as an independent variable.

The package knows nothing of the field of the records. Which term of physical origin an iteration
adds is the choice of the researcher, or of the agent in the researcher's place."""

from __future__ import annotations

import math

import numpy as np

from .apart import held_apart
from .families import ladder
from .linear import Linear
from .fit import fit
from .twin import admission
from .uncertainty import judged

from .seeds import seed_of

# two models whose Bayesian criteria differ by less than this are not told apart by the records
TIED = 2.0
TOLD_APART = 0.999  # two parameters correlated beyond this get no bar


def theory_moves(result, held: dict | None, max_iter: int = 80) -> dict:
    """For each held value, {name: (centre, bar, at)}, half the move of each shared parameter
    between the fits made again at the value less and more one bar, from the fit `result`: the bar
    that the value puts on each. Each held value is put back at its centre after."""
    moved = {}
    for name, (centre, bar, at) in (held or {}).items():
        ends = []
        for value in (centre - bar, centre + bar):
            got = fit(at(value), result.shared, result.own, max_iter=max_iter)
            if not got.converged:
                at(centre)
                raise ValueError(
                    f"the fit with {name} held at {value:g}, one bar of the theory from its "
                    "centre, did not end: its bar cannot be carried"
                )
            ends.append(got.shared)
        at(centre)
        moved[name] = 0.5 * np.abs(ends[1] - ends[0])
    return moved


def correlation(cov: np.ndarray, sd: np.ndarray, aliased=()) -> np.ndarray:
    """The correlations of the parameters whose standard deviation is a positive number, and none of
    the others: one parameter held at a bound, its deviation not a number, made the whole matrix the
    identity, so a pair at -0.9999 got two bars. A pair of `Fit.aliased`, which has no bar, takes
    the correlation of 1 with its sign: the records do not tell the two apart."""
    sd = np.asarray(sd, dtype=float)
    out = np.eye(len(sd))
    free = np.isfinite(sd) & (sd > 0)
    if free.any():
        out[np.ix_(free, free)] = np.asarray(cov, dtype=float)[np.ix_(free, free)] / np.outer(
            sd[free], sd[free]
        )
    for a, b, sign in aliased:
        out[a, b] = out[b, a] = sign
    return out


# the families joined to the fit in the combined estimate, those of least variance at first order
# whose estimate ends on the records: on a draw of the toy 15 of 19 ended and the four that did not
# took 15 to 21 seconds each, and every family is read again on each of its synthetic sets
COMBINED_MOST = 4


def combined(
    problem,
    result,
    centre: str | None = None,
    check: int = 60,
    seed: int | None = None,
    most: int = COMBINED_MOST,
) -> dict:
    """Beside the five parts and not a sixth: one estimate of each shared parameter from every
    family of statistics that gives one, the fit among them, weighted by how they vary together on
    synthetic sets of the fit, `families.together`, with its standard deviation, that over the fit's
    on the same sets, the share of `check` further sets whose interval holds the value that drew
    them, and its gap from the fit in the scatter of their difference, from the fit and at most
    `most` families, those of least variance at first order whose estimate ends on the records.
    Under a right model and normal errors no combination has a smaller variance than the fit, and
    weights read on synthetic sets cost a little: on planted bumps its standard deviation was 1.19
    to 1.23 of the fit's. So it is not a better value but a check: a gap of more than about 3 of
    that scatter says that the families and the fit read the records apart, so that the model lacks
    a term, as the test of two estimators of Hausman (1978) reads it. Empty where fewer than two
    families give an estimate or too few sets end."""
    from .families import catalogue, family, together
    from .linear import Linear
    from .where import seed_of

    lin = Linear(problem, result)
    ranked = []
    for name in catalogue(centre):
        if name == "every sample: the fit":
            continue
        try:
            fam = family(lin, name, centre)
            bounds = fam.bounds()
            # a family whose search does not end on the records is left out of the combination, which
            # one such family would otherwise prevent on every simulated data set
            if bounds["estimator"] and fam.estimate().converged:
                ranked.append((float(bounds["largest_over_the_fit_in_any_direction"]), name))
        except (ValueError, np.linalg.LinAlgError):
            # a family that the records refuse gives no estimate
            continue
    # the fit and the families that carry the most of the shared parameters at first order: first
    # order only chooses them, and every figure is read on synthetic sets
    names = ["every sample: the fit"] + [name for _, name in sorted(ranked)[:most]]
    if len(names) < 2:
        return {}
    try:
        got = together(
            lin,
            names,
            centre,
            draws=4 * len(names),
            check=check,
            seed=seed_of(problem) if seed is None else seed,
        )
    except (ValueError, np.linalg.LinAlgError):
        return {}
    return {
        name: {
            "value": float(got["estimate"][j]),
            "standard_deviation": float(got["standard_deviation"][j]),
            "over_the_fit": float(got["over_the_fit"][j]),
            "holds_the_truth": float(got["holds_the_truth"][j]),
            "sets": int(got["further_sets"]),
            "families": len(names),
            "differs_from_the_fit_in_its_scatters": float(
                got["difference_from_the_fit_in_its_scatters"][j]
            ),
        }
        for j, name in enumerate(problem.shared)
    }


def uncertainty(
    problem,
    result,
    sets: int = 100,
    held: dict | None = None,
    alike=(),
    seed: int | None = None,
    start: str = "problem",
    max_iter: int = 80,
    workers: int = 1,
    centre: str | None = None,
) -> dict:
    """The five parts of the uncertainty of each shared parameter of a fit. `held`: the values of
    theory that the model holds, {name: (centre, bar, at)}. `alike`: the models that the records
    cannot tell apart from this one, each as (name, the names of its shared parameters, their
    values). `sets`, `seed`, `start`, `max_iter` and `workers` go to the admission of the twin,
    which needs 30 sets that end."""
    # uncertainty: drawn from the records, the old seed its salt
    seed = seed_of(problem, 31) if seed is None else seed
    sd = result.sd
    corr = correlation(result.cov, sd, getattr(result, "aliased", ()))
    twin = admission(
        problem, result, sets=sets, seed=seed, start=start, max_iter=max_iter, workers=workers
    )
    moved = theory_moves(result, held, max_iter)
    joined = combined(problem, result, centre)
    out = {
        "admitted_on_the_twin": twin["admitted"],
        "rule_of_the_twin": twin["rule"],
        "sets_of_the_twin": twin["sets"],
        # 27 of 30, which best.md did not say
        "searches_that_ended": int(round(twin["ended"] * twin["sets"])),
        "parameters": {},
    }
    for j, name in enumerate(problem.shared):
        partners = [
            problem.shared[k] for k in range(len(sd)) if k != j and abs(corr[j, k]) > TOLD_APART
        ]
        cell = twin["parameters"].get(name) or {}
        bias = cell.get("bias_over_spread")
        bias = (
            None
            if bias is None or cell.get("spread_over_bound") is None
            else float(bias * cell["spread_over_bound"])
        )
        values = [float(result.shared[j])] + [
            float(dict(zip(names, vals))[name]) for _, names, vals in alike if name in names
        ]
        theory = {k: float(v[j]) for k, v in moved.items()}
        out["parameters"][name] = {
            "value": float(result.shared[j]),
            "bar_of_the_fit": None if partners else float(sd[j]),
            "not_told_apart_from": partners,
            "coverage_on_the_twin": cell.get("coverage"),
            "passes_on_the_twin": cell.get("passes"),
            "at_a_bound_on_the_twin": cell.get("held_at_a_bound_on"),
            "bias_on_the_twin_in_bars": bias,
            "value_less_the_bias_of_the_twin": None
            if bias is None or partners
            else float(result.shared[j] - bias * sd[j]),
            "bar_of_theory": {
                "together": float(math.sqrt(sum(v * v for v in theory.values()))),
                "of_each": theory,
            },
            "spread_over_the_models": float(0.5 * (max(values) - min(values))),
            "models_not_told_apart": [m for m, names, _ in alike if name in names],
            "absent_from": [m for m, names, _ in alike if name not in names],
            # a size of a term that a model not told apart lacks: the spread of 0 read as agreement
            "combined_estimate": joined.get(name),
        }
    # what the records tell apart of the parameters correlated beyond 0.9
    out["apart"] = held_apart(problem, result, sets=30, max_iter=max_iter)
    out["ladder"] = ladder(Linear(problem, result))  # the window as an independent variable
    return out


def own_bars(problem, result) -> list:
    """The own parameters of each record with their bars: for each record, {name: (value, bar)}. The
    bar is marginal over the shared parameters: the inverse of the record's own block, M, widened by
    what the shared ones leave uncertain, M^-1 + M^-1 B'A C A'B M^-1, with A and B the whitened
    columns of the shared and the own parameters and C the covariance of the shared ones. A record
    whose own block cannot be inverted gives no bar. A declared correlation of the noise is in the
    bars: with X = M^-1 B', R the correlation matrix and S the shared columns less what the own ones
    follow, the first part is X R X', and X R S C0 A'X' and its transpose are taken off, C0 being
    the covariance for independent samples. A researcher of eclipses wanted the centre of each
    curve, the time of each eclipse, and no output held it."""
    from .fit import correlated_sums, reduced

    out, C = [], np.asarray(result.cov, dtype=float)
    # the covariance of the shared ones for independent samples, for the part that a curve and the
    # shared parameters have in common under a correlated noise
    white = np.asarray(C if result.cov_white is None else result.cov_white, dtype=float)
    shared = np.asarray(result.shared, dtype=float)
    parts = [derivatives_of(problem, k, shared, result) for k in range(len(problem.records))]
    held = reduced(problem, shared, np.asarray(result.own, dtype=float)) if C.size else []
    for k, (rec, (_, A, B)) in enumerate(zip(problem.records, parts)):
        try:
            Mi = np.linalg.inv(B.T @ B)
        except np.linalg.LinAlgError:
            out.append({name: (float(v), None) for name, v in zip(problem.own, result.own[k])})
            continue
        X, order = Mi @ B.T, np.argsort(rec.x, kind="stable")
        phi = float(rec.correlation or 0.0)
        cov = X[:, order] @ correlated_sums(X[:, order].T, phi)
        if C.size:
            cov = cov + X @ A @ C @ A.T @ X.T
            if phi:
                Q = held[k][3]
                S = A - Q @ (Q.T @ A)
                cross = X[:, order] @ correlated_sums(S[order], phi) @ white @ A.T @ X.T
                cov = cov - cross - cross.T
        out.append(
            {
                name: (float(v), float(np.sqrt(cov[j, j])) if cov[j, j] > 0 else None)
                for j, (name, v) in enumerate(zip(problem.own, result.own[k]))
            }
        )
    return out


def derivatives_of(problem, k: int, shared, result) -> tuple:
    """The whitened residual of a curve at a fit, and the columns of the shared and of its own
    parameters."""
    from .fit import derivatives

    return derivatives(problem, k, shared, np.asarray(result.own[k], dtype=float))


def best(
    iterations: list,
    sets: int = 100,
    tied: float = TIED,
    seed: int | None = None,
    start: str = "problem",
    max_iter: int = 80,
    workers: int = 1,
    centre: str | None = None,
) -> dict:
    """The output after the iterations: the best model, its terms, its parameters with the five
    parts of their uncertainty, the models that the records cannot tell apart from it, and what each
    iteration tried and refused."""
    if not iterations:
        raise ValueError("no iteration was given: the output is that of at least one fitted model")
    first = iterations[0]["problem"]
    for it in iterations[1:]:
        p = it["problem"]
        if len(p.records) != len(first.records) or any(
            a.x.shape != b.x.shape or not (np.array_equal(a.x, b.x) and np.array_equal(a.y, b.y))
            for a, b in zip(p.records, first.records)
        ):
            raise ValueError(
                f"the model {it['model']} is fitted on other records than "
                f"{iterations[0]['model']}: a criterion compares models on the same records"
            )
    names = [it["model"] for it in iterations]
    if len(set(names)) != len(names):
        raise ValueError(
            "two iterations have one name: the terms of a model are found through the "
            "names of the models that it extends"
        )
    rows = []
    # a correlation of the noise that was read from the residuals is that of the last model for all
    last = next((it for it in reversed(iterations) if not it.get("aside")), iterations[-1])[
        "problem"
    ]
    for i, it in enumerate(iterations):
        p, r = it["problem"], it["result"]
        # the shared and the own parameters that the fit took out of the residuals
        fitted = p.samples - r.dof
        rows.append(
            {
                "model": it["model"],
                "added": it.get("added"),
                "after": it.get("after", names[i - 1] if i else None),
                "chi_square": float(r.chi2),
                "fitted_parameters": int(fitted),
                "criterion": float(judged(p, r, last) + fitted * math.log(p.samples)),
                "ended": bool(r.converged),
                "tried": list(it.get("tried", ())),
                "refused": list(it.get("refused", ())),
                "aside": bool(it.get("aside")),
            }
        )
    ended = [row for row in rows if row["ended"]]
    if not ended:
        raise ValueError("no fit of the iterations ended: there is no best model")
    # a model set aside, a refused term in the place of a kept one, is never the best by a hair: it
    # is held in the spread, or named where it is better by more than tied
    top = min([row for row in ended if not row["aside"]] or ended, key=lambda row: row["criterion"])
    for row in rows:
        row["criterion_less_that_of_the_best"] = row["criterion"] - top["criterion"]
    alike = [
        row["model"]
        for row in ended
        if row is not top and abs(row["criterion"] - top["criterion"]) < tied
    ]
    better = [
        row["model"]
        for row in ended
        if row["aside"] and top["criterion"] - row["criterion"] >= tied
    ]
    terms, at = [], top
    while at is not None:
        if at["added"]:
            terms.insert(0, at["added"])
        at = (
            next((row for row in rows if row["model"] == at["after"]), None)
            if at["after"]
            else None
        )
    chosen = iterations[rows.index(top)]
    others = [
        (it["model"], it["problem"].shared, it["result"].shared)
        for it in iterations
        if it["model"] in alike
    ]
    parts = uncertainty(
        chosen["problem"],
        chosen["result"],
        sets=sets,
        held=chosen.get("held"),
        alike=others,
        seed=seed,
        start=start,
        max_iter=max_iter,
        workers=workers,
        centre=centre,
    )
    return {
        "best": top["model"],
        "terms": terms,
        "models_not_told_apart": alike,
        "better_set_aside": better,
        "iterations": rows,
        "tried_and_refused": [
            dict(refused, iteration=row["model"]) for row in rows for refused in row["refused"]
        ],
        **parts,
    }
