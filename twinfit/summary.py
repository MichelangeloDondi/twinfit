"""The result of a run on one page, `DIR/loop/report.md`, with its figure in `report.png` and in
`report.pdf`.

The page is written for a reader who knows statistics and has not read the manual. It gives the fit,
where the residuals differ from those of simulated measurements, the values with their uncertainties
and the measurement that would improve them. `model_K.md` and `best.md` hold the details, and every
number of the page comes from the JSON files beside them."""

from __future__ import annotations

import math
import re
from pathlib import Path

import numpy as np

from .look import look, own_look, sheet
from .matters import REFUSED
from .twin import ENDED
from .uncertainty import chi_square_sd, no_exponent, squares_vary_read, sum_varies, with_error

# the parts of a curve, in widths from its center, as `where.PLACES` reads them
PARTS = {"core": (0.0, 0.5), "flanks": (0.5, 2.0), "wings": (2.0, math.inf)}
# the statistics of a shape and of the noise, as the figure names them: {name: (question, words)}
SHAPES = {
    "periodic structure": ("shape", "a periodic structure"),
    "slow trend": ("shape", "a slow trend"),
    "local structure": ("shape", "a structure in one place"),
    "dispersive part": ("shape", "a part in quadrature"),
}
NOISES = {
    "noise rising with signal": ("what", "a noise that grows"),
    "correlated noise": ("what", "a noise correlated"),
    "outliers": ("what", "glitches"),
    "skewed noise": ("noise", "a noise skewed"),
    "tails of the noise": ("noise", "a noise with heavy tails"),
}
# what the page says where one of them exceeds the critical value
CONTAIN = {
    "periodic structure": "a periodic structure",
    "slow trend": "a slow trend over the span of each curve",
    "local structure": "a structure at one place",
    "dispersive part": "a dispersive part (the Hilbert transform of the curve)",
}
NOISE_IS = {
    "noise rising with signal": "increases with the signal more than stated",
    "correlated noise": "is correlated between neighboring samples",
    "outliers": "contains outliers",
    "skewed noise": "is skewed",
    "tails of the noise": "has tails that differ from those of a normal distribution",
}
# the changes of the experiment that the package proposes by itself, {kind: words}, by their factor
CHANGES = {
    "noise": lambda f: "half the noise" if f == 0.5 else f"{f:g} times the noise",
    "samples": lambda f: (
        f"{'twice' if f == 2 else f'{f:g} times'} as many samples over the same span"
    ),
    "repeats": lambda f: (
        f"{WORDS[int(f)] if f < len(WORDS) else f'{f:g}'} repetitions of each curve"
    ),
    "span": lambda f: f"a span {f:g} times as wide",
}
COLORS = ("#0A4A75", "#2F93C8", "#7DB8DA", "#E9A15B", "#D9661F", "#8C2D04")
MOST_IN_A_SENTENCE = 4  # more values than this are given in a table
MARKERS = "os^DvPX*"  # of the curves at one value of a setting
# the text names the parts of a curve whose excess is at least this share of the largest one, and the
# change with a setting, or what is common to all curves, from this share of the largest of all
PART, GROUP = 0.2, 0.1
# an excess below so many critical values is called slight, as one in twenty complete models has it
SLIGHT = 1.5
WORDS = "no one two three four five six seven eight nine ten eleven twelve".split()


def times(x: float) -> str:
    """A ratio at two significant digits, with no power of ten."""
    return f"{float(f'{x:.2g}'):,.0f}" if x >= 10.0 else f"{x:.2g}"


def listed(names) -> str:
    """Names as a sentence gives them: a, b and c."""
    names = [str(n).replace("_", " ") for n in names]
    return names[0] if len(names) == 1 else ", ".join(names[:-1]) + " and " + names[-1]


def plain_unit(unit) -> str:
    """The unit of a setting as the text gives it, nothing for one without a dimension."""
    from .steps import micro

    return "" if unit in (None, "none", "1", 1) else micro(unit)


def number(x: float) -> str:
    """An excess: one decimal, and three significant digits from a hundred on."""
    return f"{float(f'{x:.3g}'):,.0f}" if abs(x) >= 100.0 else f"{x:.1f}"


def found(table: dict) -> dict:
    """The excess of each statistic of the report that has a place on the page. `changes`: {setting:
    {part: excess}}. `alike`: {part: excess}, what is the same in every curve. `shapes` and
    `noises`: {name: excess}. `line`: the critical value."""
    where = table["where"]
    out = {
        "line": float(where["largest_excess_on_the_twin"]),
        "changes": {},
        "alike": {},
        "shapes": {},
        "noises": {},
    }
    for a in where["answers"]:
        asked, answer, excess = a["question"], a["answer"], float(a["excess"])
        if not a["beyond_the_twin"]:
            # an answer can be set aside though its excess is large, as a change that is a small
            # part of the misfit
            excess = min(excess, out["line"])
        if asked == "changes along":
            part, _, setting = answer.removeprefix("the ").partition(" along ")
            out["changes"].setdefault(setting, {})[part] = excess
        elif asked == "where":
            out["alike"][answer.removeprefix("the ")] = excess
        for kind, names in (("shapes", SHAPES), ("noises", NOISES)):
            for name, (question, words) in names.items():
                if asked == question and answer.startswith(words):
                    out[kind][name] = max(excess, out[kind].get(name, -math.inf))
    return out


def without_a_place(table: dict) -> dict | None:
    """What the statistics say that belong to no part, shape or setting ("seen by" in the JSON file),
    where one of them exceeds the critical value: the largest of them and its excess, whether that is
    only slightly above (`slight`), and the excess of the prediction of each curve by the fit of the
    others, where it is clearly above (`curves_differ`). Two samples that are compared, or a drift
    from one recording to the next, can be seen by these statistics alone."""
    from .where import LEFT_OUT

    line = float(table["where"]["largest_excess_on_the_twin"])
    rows = {
        a["answer"]: float(a["excess"])
        for a in table["where"]["answers"]
        if a["question"] == "seen by" and a["beyond_the_twin"]
    }
    if not rows:
        return None
    largest, differ = max(rows, key=rows.get), rows.get(LEFT_OUT, 0.0)
    return {
        "largest": largest,
        "excess": rows[largest],
        "count": len(rows),
        "critical_value": line,
        "slight": rows[largest] < SLIGHT * line,
        "curves_differ": differ if differ >= SLIGHT * line else None,
    }


def noise_first(seen: dict) -> str | None:
    """The statistic of the noise that leads: above the critical value, and above every statistic of
    a part, a shape or a setting. The noise is then corrected before a term is added."""
    every = [
        *(v for q in seen["changes"].values() for v in q.values()),
        *seen["alike"].values(),
        *seen["shapes"].values(),
    ]
    first = max(seen["noises"], key=seen["noises"].get, default=None)
    return first if first and seen["noises"][first] > max([seen["line"], *every]) else None


def incomplete_part(table: dict) -> str | None:
    """What the statistics show as incomplete, by the rule of the report: the model of the curves
    ("model"), that of their noise ("noise"), one of the two ("either"), or neither (None)."""
    seen, other = found(table), without_a_place(table)
    if noise_first(seen):
        return "noise"
    every = [q for name in ("alike", "shapes", "noises") for q in seen[name].values()]
    every += [v for q in seen["changes"].values() for v in q.values()]
    if max(every, default=0.0) > seen["line"] or other and other["curves_differ"]:
        return "model"
    # a deviation without a place, or a chi square far from the one that the noise gives
    sd, dof = table.get("reduced_chi_square_sd"), table.get("degrees_of_freedom")
    far = (table["chi_square"] / dof - 1.0) / sd if sd and dof else 0.0
    if far < -3.0:
        return "noise"
    return "either" if far > 3.0 or other and not other["slight"] else None


def strongest(seen: dict) -> str | None:
    """The setting along which the residuals change most, or the only one that was read."""
    changes = seen["changes"]
    return max(changes, key=lambda s: max(changes[s].values()), default=None)


def fit_said(problem, result, terms: list, wider: float = 1.0) -> str:
    """The first paragraph: what was fitted, chi square and what it says of the model. `wider`: by
    how much the correlation of the noise widens the variance of chi square, where the report reads
    the noise itself as correlated and the curves do not declare it."""
    n, shared, own = len(problem.records), list(problem.shared), list(problem.own)
    said = [
        (
            "The curve was"
            if n == 1
            else f"The {WORDS[n] if n < len(WORDS) else n} curves were jointly"
        )
        + f' fitted with the model "{terms[0]}"'
        + (
            f", extended by {listed([chr(34) + t + chr(34) for t in terms[1:]])}"
            if terms[1:]
            else ""
        )
        + "."
    ]
    if n > 1 and shared and own:
        said.append(
            f"The curves share the parameter{'s' * (len(shared) > 1)} {listed(shared)}, and each has "
            f"its own {listed(own)}."
        )
    ratio = result.chi2 / max(result.dof, 1)
    wide = chi_square_sd(problem, result.dof) * math.sqrt(wider)
    far = (ratio - 1.0) / wide
    away = "more than 100" if abs(far) > 100.0 else f"{abs(far):.0f}"
    said.append(f"The fit gives χ² = {result.chi2:.1f} for {result.dof} degrees of freedom.")
    if abs(far) <= 3.0:
        said.append(
            f"The reduced χ² of {ratio:.2f} is consistent with one, which is expected with a standard "
            f"deviation of {wide:.2g}{' for a noise with this correlation' * (wider > 1.0)}."
        )
    else:
        said.append(
            f"The reduced χ² of {ratio:.3g} lies {away} standard deviations "
            + (
                "above one, so the model is incomplete or the noise is underestimated."
                if far > 0.0
                else "below one, so the noise is overestimated."
            )
        )
    return " ".join(said)


def signs(problem, result, parts: list, setting: str, width: float, unit: str) -> str:
    """The sign of the mean residual in the parts that change most, at the lowest and the highest
    value of the setting. Nothing where the sign does not reverse between them."""
    values = sorted({r.design.get(setting) for r in problem.records if setting in r.design})
    if len(values) < 2 or problem.centre is None or not width > 0.0:
        return ""
    seen = {}
    for part in parts:
        if part not in PARTS:
            continue
        low, high = PARTS[part]
        for value in (values[0], values[-1]):
            z = []
            for k, rec in enumerate(problem.records):
                if rec.design.get(setting) == value:
                    away = (
                        np.abs(rec.x - problem.centre_of(k, result.shared, result.own[k])) / width
                    )
                    r = problem.whitened(k, result.shared, result.own[k])
                    z.append(r[(away >= low) & (away < high)])
            z = np.concatenate(z)
            seen.setdefault(part, []).append(z.mean() * math.sqrt(z.size) if z.size else 0.0)
    clear = {p: v for p, v in seen.items() if v[0] * v[1] < 0.0 and min(map(abs, v)) > 2.0}
    if not clear:
        return ""
    first = next(iter(clear))
    low, high = (f"{v:g} {unit}" if unit else f"{setting} {v:g}" for v in (values[0], values[-1]))
    said = (
        f"In the {first} they are {'positive' if clear[first][0] > 0 else 'negative'} at {low} and "
        f"{'positive' if clear[first][1] > 0 else 'negative'} at {high}"
    )
    other = [p for p in clear if clear[p][0] * clear[first][0] < 0.0]
    return said + (f", and in the {listed(other)} the signs are reversed" if other else "") + "."


def deviation_said(
    problem,
    result,
    seen: dict,
    width: float,
    figure: bool,
    units: dict,
    unread: list | None = None,
    other: dict | None = None,
) -> tuple:
    """The second paragraph: where the residuals differ from those of the simulations, and what that
    says of the term that is missing. Also what is incomplete, the model of the curves or that of
    their noise, or None. One large deviation raises many statistics, so the leading ones are named
    and the others are mentioned. `unread`: the settings that vary and along which no change was
    tested. `other`: what `without_a_place` returns."""
    line, at = seen["line"], " (Fig. 1b)" if figure else ""
    every = [
        *(v for q in seen["changes"].values() for v in q.values()),
        *seen["alike"].values(),
        *seen["shapes"].values(),
    ]
    beyond = [v for v in (*every, *seen["noises"].values()) if v > line]
    if not beyond and other and not other["slight"]:
        said = (
            f"No statistic of the position, the shape or the noise exceeds the critical value of "
            f"{line:.1f}{at}. "
        )
        if other["curves_differ"]:
            return said + (
                "The prediction of each curve by the fit of the others does, with an excess of "
                f"{number(other['curves_differ'])}. The curves therefore differ from each other, and no "
                "linear change with a tested setting describes this. The difference can follow a setting "
                "in another form, or a condition that is not given as a setting."
            ), "model"
        return said + (
            f"Other statistics do, the largest with an excess of {number(other['excess'])}. The model is "
            "therefore incomplete, or the noise differs from the stated one, in a way that has no clear "
            "place on the curves."
        ), "model"
    if not beyond:
        return (
            f"No statistic of the position, the shape or the noise exceeds the critical value of "
            f"{line:.1f}{at}. "
            + ("The tests that were possible" if unread else "The data")
            + " give no evidence for a further term. A term much smaller than the noise can still be missing."
            + (
                f" One other statistic lies slightly above this value, with an excess of "
                f"{number(other['excess'])}, as happens for some complete models."
                if other and other["count"] == 1
                else f" {other['count']} other statistics lie slightly above this value, the largest with "
                f"an excess of {number(other['excess'])}. Some complete models show this, and a small "
                "missing term does too."
                if other
                else ""
            )
        ), None

    def leading(q: dict, share: float = PART) -> list:
        """The names in the order of their excess, those over the critical value and over this share
        of the largest."""
        top = max(q.values(), default=0.0)
        return sorted((n for n, v in q.items() if v > max(line, share * top)), key=lambda n: -q[n])

    def excess(names: list, q: dict) -> str:
        return (
            f"with {'excesses' if len(names) > 1 else 'an excess'} of "
            f"{listed([number(q[n]) for n in names])}"
        )

    noises = leading(seen["noises"])
    noisy = (
        f"The noise {listed([NOISE_IS[n] for n in noises])}, {excess(noises, seen['noises'])}"
        if noises
        else ""
    )
    if noise_first(seen):
        more = any(v > line for v in every)
        return (
            f"{noisy}{at}, above the critical value of {line:.1f}. The model of the noise has to be "
            "corrected before a term is added to that of the curves, unless the curves have a structure as "
            "fine as a few samples."
            + (
                " The curves deviate too, with smaller excesses that can follow from the noise."
                * more
            )
        ), "noise"
    said, named = [], []
    top = max(
        [v for q in seen["changes"].values() for v in q.values()] + [*seen["alike"].values()],
        default=0.0,
    )
    groups = [(name, q) for name, q in seen["changes"].items()] + [(None, seen["alike"])]
    deviate = []  # the parts of the curves that are named, by the setting along which they change
    # the largest excess with which each part changes with a setting
    moves = {
        n: max([0.0, *(c.get(n, 0.0) for c in seen["changes"].values())]) for n in seen["alike"]
    }
    for name, q in sorted(groups, key=lambda g: -max(g[1].values(), default=0.0)):
        parts = leading(q)
        if name is None:  # a change with a setting also leaves something in the sum over all curves
            parts = [n for n in parts if q[n] >= moves[n]]
        if not parts or q[parts[0]] < GROUP * top:
            continue
        named += [q[n] for n in parts]
        whole = f"{excess(parts, q)}{at if not said else ''}."
        if name is None:
            alike = seen["changes"] and not unread and all(moves[n] <= line for n in parts)
            line_of = (
                " No linear change of this deviation with a setting is found." if alike else ""
            )
            curve = "curves" if len(problem.records) > 1 else "curve"
            said.append(
                f"The {listed(parts)} of the {curve} deviate{'s' * (parts in (['core'], ['asymmetry']))}, {whole}{line_of}"
            )
        else:
            said.append(
                f"The residuals in the {listed(parts)} of the curves change with {name}, {whole}"
            )
            said.append(signs(problem, result, parts, name, width, units.get(name, "")))
        deviate.append((name, parts))
    shapes = leading(seen["shapes"], 1.0 - 1e-9)[:1]
    if shapes and seen["shapes"][shapes[0]] > 0.5 * top:
        named.append(seen["shapes"][shapes[0]])
        said.append(
            f"Among the shapes {CONTAIN[shapes[0]]} has the largest excess, "
            f"{number(seen['shapes'][shapes[0]])}{at if not said else ''}."
        )
    if noisy and seen["noises"][noises[0]] > PART * max(top, *seen["shapes"].values(), 0.0):
        named += [seen["noises"][n] for n in noises]
        said.append(f"{noisy}, which a deviation of the curves can also cause.")
    said = [s for s in said if s]
    said.append(
        f"No other statistic exceeds the critical value of {line:.1f}."
        if len(named) == len(beyond) and not other
        else f"Other statistics exceed the critical value of {line:.1f} as well, since one deviation "
        "affects many of them."
    )
    shape = CONTAIN[shapes[0]].split(" (")[0] if shapes and seen["shapes"][shapes[0]] > top else ""
    said.append(missing_said(deviate, shape))
    return " ".join(said), "model"


def missing_said(deviate: list, shape: str) -> str:
    """What the deviations say of a missing term. `deviate`: the parts of the curves that are named,
    each group with the setting along which it changes, or None for what all curves have in common.
    `shape`: the form of what they have in common, if no other statistic is larger. The size of one
    term can depend on a setting, and the term then leaves both a common deviation and a change of
    the same parts. Deviations of different parts, or along different settings, can have separate
    causes."""
    common = next((parts for name, parts in deviate if name is None), [])
    moving = [(name, parts) for name, parts in deviate if name]
    form = f", in the form of {shape}" if shape else ""
    apart = moving and ((common and not set(common) & set(moving[0][1])) or (shape and not common))
    if len(moving) < 2 and not apart:
        name, parts = moving[0] if moving else (None, common)
        return (
            "What is missing from the model therefore "
            + (
                f"changes the {listed(parts)} of the curves{f' with {name}' if name else ''}{form}"
                if parts
                else f"has the form of {shape}"
            )
            + ". Its physical origin is to be proposed by the researcher."
        )
    causes = [f"the change of the {listed(parts)} with {name}" for name, parts in moving]
    if common:
        causes = [f"the deviation of the {listed(common)}{form + ',' if form else ''}", *causes]
    elif shape:
        causes = [f"the deviation in the form of {shape}", *causes]
    first = listed(causes)
    return (
        f"At least one term is therefore missing from the model. {first[0].upper()}{first[1:]} can have "
        "separate causes. Their physical origin is to be proposed by the researcher."
    )


def values_said(problem, best: dict, sets: int, incomplete: str | None, units: dict) -> list:
    """The values with their standard errors, and how fits of simulated data recover them."""
    from .loop import _pm

    cells = {n: c for n, c in best["parameters"].items() if c.get("value") is not None}
    given = {n: c for n, c in cells.items() if c.get("bar_of_the_fit")}
    lines, said = [], []
    if not cells:
        return ["The curves share no parameter. The values of each curve are in `best.md`."]
    shown = {n: " ± ".join(_pm(c["value"], c["bar_of_the_fit"])) for n, c in given.items()}
    if len(given) > MOST_IN_A_SENTENCE:
        lines += ["The fit gives, with standard errors:", ""]
        lines += [f"- {n} = {v}" for n, v in shown.items()] + [""]
    elif given:
        said.append(
            f"The fit gives {listed([f'{n} = {v}' for n, v in shown.items()])}, where the "
            f"{'uncertainties are standard errors' if len(given) > 1 else 'uncertainty is the standard error'}"
            " of the fit."
        )
    for g in best.get("per_unit") or []:
        value, bar = _pm(g["per_unit"], g["bar"])
        unit = units.get(g["setting"], "")
        said.append(
            f"The {g['parameter']} changes by {value} ± {bar} per "
            f"{unit if unit else 'unit of ' + g['setting']}."
        )
    said += further_parts(given)
    lost = [n for n in cells if n not in given]
    if lost:
        said.append(
            f"No uncertainty is given for {listed(lost)}, since the data determine only a combination of "
            "correlated parameters."
        )
    if incomplete:  # before the simulations, which test the fit of this model and not the model
        said.append(
            "The result is provisional, since the "
            f"model {'of the noise or of the curves ' * (incomplete == 'noise')}is incomplete. "
            f"The standard error{'s do' if len(given) > 1 else ' does'} not contain "
            + (
                "the effect of a noise that differs from the stated one."
                if incomplete == "noise"
                else "the bias that a missing term causes."
            )
        )
    read = [c for c in given.values() if c.get("coverage_on_the_twin") is not None]
    if best.get("admitted_on_the_twin") is False:
        said.append(not_recovered(best, sets))
    elif read:
        held = sorted(100.0 * c["coverage_on_the_twin"] for c in read)
        share = f"{held[0]:.0f}"
        share += f" to {held[-1]:.0f}%" if f"{held[-1]:.0f}" != share else "%"
        few = held[0] < 95.0 - 250.0 * math.sqrt(0.95 * 0.05 / max(sets, 1))
        said.append(
            f"Fits of {sets} simulated data sets recover "
            f"{'them' if len(given) > 1 else 'this value'} without a significant bias, and {share} of "
            f"their 95% confidence intervals contain {'them' if len(given) > 1 else 'it'}"
            f"{', fewer than expected' * few}."
        )
    said.append(noise_said(best["noise"], incomplete))
    return [*lines, " ".join(s for s in said if s)]


def not_recovered(best: dict, sets: int) -> str:
    """The parameters whose uncertainty fits of simulated data do not confirm. One such parameter
    says nothing against the others, which pass the same test."""
    cells = best["parameters"]
    fail = [n for n, c in cells.items() if c.get("passes_on_the_twin") is False]
    made, ended = best.get("sets_of_the_twin") or sets, best.get("searches_that_ended")
    if not fail and ended is not None and ended < made:
        tested = all(c.get("passes_on_the_twin") for c in cells.values())
        return f"Only {ended} of {made} fits of simulated data converged, " + (
            f"where {100.0 * ENDED:.0f}% are required. The uncertainties are confirmed for the fits that "
            "converged."
            if tested
            else "so the uncertainties were not tested. Repeat the run with more simulated data sets."
        )
    if not fail or len(fail) == len(cells):
        return (
            "Fits of data simulated from this model do not return the values from which they were "
            "simulated, so the uncertainties are not valid."
        )
    several = len(fail) > 1
    said = (
        f"Fits of {sets} simulated data sets recover the parameters except {listed(fail)}, whose "
        f"uncertaint{'ies are' if several else 'y is'} not valid."
    )
    for n in fail:
        held = cells[n].get("at_a_bound_on_the_twin") or 0.0
        if held > 0.05:
            said += f" In {100.0 * held:.0f}% of these fits {str(n).replace('_', ' ')} lies at its bound."
    return said


def further_parts(given: dict) -> list:
    """The parts of the uncertainty that the standard errors of the fit do not contain: that of the
    fixed values, and the range over the models that the data do not distinguish."""
    from .loop import _two

    said, fixed, theory, models = [], set(), [], []
    for n, c in given.items():
        sd, part = c["bar_of_the_fit"], c.get("bar_of_theory") or {}
        if part.get("of_each") and part["together"] > 0.05 * sd:
            fixed |= {k for k, v in part["of_each"].items() if v and v > 0.05 * sd}
            theory.append(f"± {_two(part['together'])} to {n}")
        if (c.get("spread_over_the_models") or 0.0) > 0.05 * sd:
            models.append(f"{_two(c['spread_over_the_models'])} for {n}")
    if theory:
        several = len(fixed) > 1
        said.append(
            f"The uncertaint{'ies' if several else 'y'} of the fixed value{'s' * several} of "
            f"{listed(sorted(fixed))} "
            f"contribute{'' if several else 's'} a further {listed(theory)}."
        )
    if models:
        said.append(f"Models that the data do not distinguish differ by up to ± {listed(models)}.")
    return said


def noise_said(noise: dict, incomplete: str | None) -> str:
    """Whether the variance of the residuals is the one stated, by the height of the curve."""
    bands = noise.get("bands") or []
    ratio = [b["mean_squared_residual"] for b in bands]
    out = [
        i
        for i, b in enumerate(bands)
        if abs(ratio[i] - 1.0) > 3.0 * max(b["standard_error"], 1e-12)
    ]
    if not bands:
        return ""
    if noise.get("right", True) or not out:
        return "The variance of the residuals agrees with the stated noise at every height of the curves."
    if len(out) == len(bands):
        return (
            "The variance of the residuals differs from the stated noise at every height of the curves, "
            f"by factors from {times(min(ratio))} to {times(max(ratio))}."
        )
    if out == [len(bands) - 1] or out == [0]:
        place = "near the top" if out != [0] else "at the foot"
        size = f"it is {times(ratio[out[0]])} times the stated one"
    else:
        place = f"in {len(out)} of {len(bands)} intervals of the height"
        low, high = times(min(ratio[i] for i in out)), times(max(ratio[i] for i in out))
        size = f"it is {low}{f' to {high}' * (high != low)} times the stated one"
    why = (
        " A missing term and a wrong estimate of the noise both have this effect."
        if incomplete
        else " The stated noise may be wrong there."
    )
    how = "differs from" if 2 * len(out) > len(bands) else "agrees with"
    return (
        f"The variance of the residuals {how} the stated noise {'except ' * (how[0] == 'a')}{place} of "
        f"the curves, where {size}.{why}"
    )


def terms_said(best: dict, incomplete: str | None = None) -> str:
    """What each term did to the fit, and which were rejected. A model in which a rejected term takes
    the place of a retained one is no step of the way. `incomplete`: what the report calls
    incomplete. While another effect is missing, a right value of a fixed term can increase chi
    square."""
    steps = [
        *(best.get("before") or []),
        *[s for s in best.get("iterations") or [] if not s.get("aside")],
    ]
    said = []
    for before, after in zip(steps, steps[1:], strict=False):
        term, was, now = f'The term "{after["added"]}"', before["chi_square"], after["chi_square"]
        falls, fitted = before["criterion"] - after["criterion"], "fitted_parameters"
        if after.get(fitted) is not None and after.get(fitted) == before.get(fitted):
            said.append(
                f"{term}, fixed at its theoretical value, increases χ² from {was:.1f} to {now:.1f}. "
                + (
                    "While another effect is missing, this does not contradict the value."
                    if incomplete
                    else "The curves contradict this value. Check it or fit its size."
                )
                if falls < -REFUSED
                else f"{term}, fixed at its theoretical value, changes χ² from {was:.1f} to {now:.1f}."
            )
            continue
        said.append(
            f"{term} reduces χ² from {was:.1f} to {now:.1f} and "
            + (
                f"the Bayesian information criterion by {falls:.1f}."
                if falls > 0.0
                else f"increases the Bayesian information criterion by {-falls:.1f}. It is retained "
                "because its file says `keep = True`."
            )
        )
    # a term that was tried on several models is named once
    refused = list(
        dict.fromkeys(
            r["term"]
            for r in [*(best.get("tried_and_refused") or [])]
            + [r for s in steps for r in s.get("refused") or []]
        )
    )
    for k in best.get("consistent_with_zero") or []:
        said.append(
            f'The size of the term "{k["term"]}" is consistent with zero, {with_error(*k["size"])}, so the '
            f"data do not need this term. Repeat the run without `terms/{k['file']}`."
        )
    if refused:
        named = listed([f'"{r}"' for r in refused])
        said.append(
            f"The term{'s' * (len(refused) > 1)} {named} "
            f"{'were' if len(refused) > 1 else 'was'} tested and rejected, for the reasons in `best.md`."
        )
    for new, old in exchanges(best.get("better_set_aside")):
        said.append(
            f"With `terms/{new}` in the place of `terms/{old}` the Bayesian information criterion is "
            f"lower. Repeat the run in a copy of the project without `terms/{old}`."
        )
    return " ".join(said)


def exchanges(rows) -> list:
    """[(the file of a rejected term, the file of the retained one that it improves on)], from the
    names of the models that a run compared."""
    found = [re.search(r"(\d\d\.py) in the place of (\d\d\.py)", str(row)) for row in rows or []]
    return [m.groups() for m in found if m]


def changes_said(table: dict, units: dict | None = None) -> list:
    """The changes of the experiment that reduce the errors, as the simulations give them, and those
    whose effect the simulations do not tell from none."""
    from .proposals import with_fixed_values

    rows = [
        e
        for e in (table.get("proposals") or {}).get("for_the_experiment") or []
        if e.get("error_over_that_under_the_records") is not None
        and e["error_over_that_under_the_records"] < 1.0
    ]
    if not rows:
        return []
    clear, unclear = [], []
    for e in rows:
        less, within = (
            100.0 * (1.0 - e["error_over_that_under_the_records"]),
            100.0 * (e.get("known_within") or 0.0),
        )
        short = CHANGES.get(e.get("kind")) if e.get("from_the_package") else None
        words = short(e.get("factor") or 1.0) if short else e["words"]
        if e.get("from_the_package") and e.get("kind") == "covariate" and e.get("values"):
            unit = (units or {}).get(e["covariate"]) or ""
            values = listed([f"{v:.4g} {unit}".strip() for v in sorted(e["values"])])
            name = e["covariate"].replace("_", " ")
            words = f"curves at a {name} of {values}, outside the measured range"
        (clear if less >= 2.0 * within else unclear).append(
            (words, f"{less:.0f}{f' ± {within:.0f}' if within else ''}%")
        )
    lines = []
    if clear:
        added = ", with the uncertainty of the fixed values added," * with_fixed_values(
            table.get("proposals")
        )
        lines += [f"In the simulations the error of the parameters{added} decreases", ""]
        lines += [f"- by {by} with {words}" for words, by in clear]
    if unclear:
        lines += [""] * bool(clear) + [
            "These simulations are too few to establish the effect of "
            + " or of ".join(f"{words} ({by})" for words, by in unclear)
            + "."
        ]
    return lines


@own_look
def draw(problem, result, seen: dict, width: float, names: dict, path: Path) -> bool:
    """The figure: the residuals by setting, and the excess of each statistic. False where
    matplotlib is not installed."""
    try:
        from matplotlib import rc_context
    except ImportError:
        return False
    setting = strongest(seen)
    values = (
        sorted({r.design[setting] for r in problem.records if setting in r.design})
        if setting
        else []
    )
    if len(values) > len(COLORS):  # the lowest, the middle and the highest of many
        values = [values[0], values[len(values) // 2], values[-1]]
    centered = problem.centre is not None and width > 0.0
    at, whitened, of = [], [], []
    for k, rec in enumerate(problem.records):
        c = problem.centre_of(k, result.shared, result.own[k]) if centered else 0.0
        at.append(np.asarray(rec.x, dtype=float) - c)
        whitened.append(problem.whitened(k, result.shared, result.own[k]))
        of.append(rec.design.get(setting) if setting else None)
    low, high = min(a.min() for a in at), max(a.max() for a in at)
    if centered:
        low, high = max(low, -3.0 * width), min(high, 3.0 * width)
    edges = np.linspace(low, high, 26)
    settings = dict(look(15.0, 13.0), **{"pdf.fonttype": 42})
    with rc_context(settings):
        fig = sheet(11.0, 4.3)
        left, right = (
            fig.add_axes((0.075, 0.155, 0.43, 0.735)),
            fig.add_axes((0.70, 0.155, 0.285, 0.735)),
        )
        groups = values or [None]
        for i, value in enumerate(groups):
            x = np.concatenate(
                [a for a, v in zip(at, of, strict=True) if value is None or v == value]
            )
            z = np.concatenate(
                [w for w, v in zip(whitened, of, strict=True) if value is None or v == value]
            )
            cell = np.digitize(x, edges) - 1
            # the variance of the sum in each interval, over that of one sample
            varies = np.zeros(len(edges) + 1)
            for a, v, rec in zip(at, of, problem.records, strict=True):
                if value is None or v == value:
                    count = np.bincount(np.digitize(a, edges), minlength=len(edges) + 1)
                    varies += [n * sum_varies(int(n), rec.correlation or 0.0) for n in count]
            rows = [
                (
                    0.5 * (edges[q] + edges[q + 1]),
                    z[cell == q].mean(),
                    math.sqrt(varies[q + 1]) / np.sum(cell == q),
                )
                for q in range(len(edges) - 1)
                if np.sum(cell == q) > 1
            ]
            if not rows:
                continue
            color = (
                COLORS[round(i * (len(COLORS) - 1) / max(len(groups) - 1, 1))]
                if value is not None
                else "black"
            )
            unit = names["units"].get(setting, "")
            left.errorbar(
                *np.array(rows).T,
                color=color,
                lw=1.6,
                marker=MARKERS[i % len(MARKERS)],  # settings of equal gray in print
                ms=4.2,
                elinewidth=1.0,
                label=f"{value:g} {unit}".strip() if value is not None else None,
            )
        left.axhline(0.0, color="0.55", lw=0.9, zorder=0)
        most = max(abs(v) for v in left.get_ylim())
        left.set_ylim(-most, 1.35 * most)
        left.set_xlim(low, high)
        unit = f" ({names['unit']})" if names["unit"] else ""
        left.set_xlabel(
            f"distance from the center{unit}" if centered else f"{names['abscissa']}{unit}"
        )
        left.set_ylabel("residual (standard deviations)")
        if values:
            left.legend(
                loc="upper right",
                ncols=2 if len(values) > 2 else 1,
                handlelength=1.3,
                columnspacing=1.0,
            )
        for x, letter in ((0.075, "(a)"), (0.535, "(b)")):
            fig.text(x, 0.915, letter, ha="left", va="baseline")
        _bars(right, seen, setting)
        fig.savefig(path.with_suffix(".png"), dpi=200)
        fig.savefig(path.with_suffix(".pdf"))
    return True


def _bars(ax, seen: dict, setting: str | None):
    """The excess of each statistic as a bar, those of the parts of the curves twice: their change
    with the setting, and what is the same in every curve."""
    parts = ["core", "flanks", "wings", "asymmetry"]
    moves = [seen["changes"].get(setting, {}).get(p, 0.0) for p in parts] if setting else None
    alike = [seen["alike"].get(p, 0.0) for p in parts]
    shapes = [n for n in SHAPES if n in seen["shapes"]]
    others = {n: seen["shapes"][n] for n in shapes}
    others |= {n: seen["noises"][n] for n in NOISES if n in seen["noises"]}
    most = max([*(moves or []), *alike, *others.values(), seen["line"]])
    wide = most > 25.0 * seen["line"]
    least = 0.3 * seen["line"] if wide else 0.0
    cut = lambda v: np.maximum(np.asarray(v, dtype=float), least)  # noqa: E731
    k = np.arange(len(others))
    y, z = -1.25 * np.arange(4.0), -5.35 - 0.95 * k - 0.45 * (k >= len(shapes))
    if moves:
        ax.barh(
            y + 0.24,
            cut(moves) - least,
            0.44,
            left=least,
            color="#D55E00",
            label=f"change with {setting}",
        )
        ax.barh(
            y - 0.24,
            cut(alike) - least,
            0.44,
            left=least,
            color="#0072B2",
            label="all curves together",
        )
    else:
        ax.barh(y, cut(alike) - least, 0.5, left=least, color="#0072B2")
    ax.barh(z, cut(list(others.values())) - least, 0.44, left=least, color="0.6")
    ax.axvline(seen["line"], color="black", ls=(0, (4, 3)), lw=1.3)
    ax.set_yticks([*y, *z], [*parts, *others])
    ax.tick_params(axis="y", length=0)
    ax.set_ylim((z[-1] if len(z) else y[-1]) - 0.7, 0.8)
    if wide:
        ax.set_xscale("log")
        ax.set_xlim(least, 2.0 * most)
    else:
        ax.set_xlim(0.0, 1.12 * most)
    ax.set_xlabel("excess E")
    if moves:
        ax.legend(
            loc="lower right",
            bbox_to_anchor=(1.03, 1.0),
            ncols=2,
            handlelength=1.1,
            handletextpad=0.5,
            columnspacing=1.1,
            borderaxespad=0.1,
        )


def write(out_dir, problem, result, table: dict, best: dict, project: dict) -> Path:
    """The page and its figure in the folder `loop/`, from the last model: its problem and fit, the
    table of its report, what `best.json` holds and the description of the project."""
    out_dir = Path(out_dir)
    about = project.get("problem") or {}
    names = {
        "abscissa": about.get("abscissa") or "abscissa",
        "unit": plain_unit(about.get("abscissa_unit")),
        "units": {
            k: plain_unit(v.get("unit")) for k, v in (project.get("covariates") or {}).items()
        },
    }
    seen, sets = found(table), int(table["where"]["sets"])
    width = float((table.get("proposals") or {}).get("width_of_the_curves") or 0.0)
    figure = draw(problem, result, seen, width, names, out_dir / "report.png")
    # one value in every curve is no setting that could change them
    unread = [
        q
        for q in table["where"].get("cannot_be_read") or []
        if not q.endswith("it takes one value in every record")
    ]
    deviates, incomplete = deviation_said(
        problem, result, seen, width, figure, names["units"], unread, without_a_place(table)
    )
    of_parts = [v for q in (seen["alike"], *seen["changes"].values()) for v in q.values()]
    if (
        incomplete == "model"
        and problem.centre is None
        and max(of_parts, default=0.0) > seen["line"]
    ):
        deviates += (
            " `model.py` names no center, so the parts of the curves are counted from the middle of the "
            "abscissa."
        )
    if unread:
        from .details import not_tested

        deviates += f" A change was not tested for {listed([not_tested(q) for q in unread])}."
    title = about.get("name") or "the project"
    # the noise leads the report and is correlated, and no curve declares it
    correlated = (
        incomplete == "noise" and seen["noises"].get("correlated noise", 0.0) > seen["line"]
    )
    correlated = correlated and not any(rec.correlation for rec in problem.records)
    wider = squares_vary_read(problem, result) if correlated else 1.0
    lines = [f"# Report on {title}", "", fit_said(problem, result, best["terms"], wider)]
    if terms_said(best, incomplete):
        lines[-1] += " " + terms_said(best, incomplete)
    lines.append("")
    if figure:
        unit = f" {names['unit']}" if names["unit"] else ""
        parts = (
            f" The core ends at half a width from the "
            f"{'center of a curve' if problem.centre is not None else 'middle of the abscissa'} "
            f"and the flanks at two widths. "
            f"The width, {width:.2g}{unit}, is that at half of the height above the median of the curve."
            if width
            else ""
        )
        lines += [
            "![The residuals of the fit, and the excess of each of their statistics](report.png)",
            "",
            "**Figure 1.** *(a) Residuals of the fit, averaged over 25 intervals, with their standard "
            "errors. (b) Excess E = (S − m)/(q − m) of each statistic S of the residuals, where m and q "
            f"are its median and its 95th percentile over {sets} simulated data sets. The dashed line is "
            "the critical value. In 95% of the simulations of a correct model the largest excess stays "
            f"below it.{parts}*",
            "",
        ]
    lines += [
        deviates,
        "",
        *values_said(problem, best, int(best["sets_of_the_twin"]), incomplete, names["units"]),
    ]
    more = changes_said(table, names["units"])
    lines += ["", *more] if more else []
    lines += [
        "",
        f"The details are in `{str(best['best']).replace(' ', '_')}.md` and `best.md`, and all the numbers "
        "in the JSON files beside them.",
    ]
    path = out_dir / "report.md"
    # a term has one name on all pages
    page = "\n".join(lines).replace(" changes along ", " changes with ")
    path.write_text(no_exponent(page) + "\n", encoding="utf-8")
    return path
