"""The numbers behind the result of a run, for its check: `model_K.md` with the fit and the statistics
of one model, and `best.md` with the selection of the terms and the parts of each uncertainty.

The result itself is on the page `report.md` (summary.py). The JSON files beside the pages hold the
same numbers for a program. A figure with its caption stands first, then a short text. The figures are
drawn by figures.py where matplotlib is installed, and the text gives the main numbers without
them."""

from __future__ import annotations

import math
import re

import numpy as np

from . import figures
from .twin import ENDED
from .uncertainty import chi_square_sd

METHOD = "https://github.com/MichelangeloDondi/twinfit/blob/main/docs/METHOD.md"
LIMITS = "https://github.com/MichelangeloDondi/twinfit/blob/main/docs/LIMITS.md#retention-of-a-term"
MOST_STATISTICS, MOST_OUTLIERS = 12, 20
# the kinds of statistics, {question of where.py: words}, in the order of the table
KINDS = {
    "changes along": "change with a setting",
    "where": "location",
    "shape": "shape",
    "what": "noise",
    "noise": "distribution of the noise",
    "matched": "terms of the description",
    "seen by": "sensitivity",
}
# the statistics, {name in where.py: words}
NAMES = {
    "a part in quadrature with the line, the Hilbert transform of the fitted curve": "dispersive part "
    "(Hilbert transform of the curve)",
    "a periodic structure along the abscissa": "periodic structure",
    "a periodic structure fixed to the abscissa, in phase from curve to curve": "periodic structure "
    "with the same phase in all curves",
    "a periodic structure on one side of the curves": "periodic structure on one side of the center",
    "a slow trend over the span of each curve": "slow trend over the span",
    "a structure in one place and at one scale, a wavelet of the residuals": "localized structure "
    "(wavelet)",
    "a noise correlated from sample to sample": "correlation of neighboring samples",
    "a noise that grows with the signal": "variance increasing with the signal",
    "glitches": "outliers",
    "a noise skewed to one side": "skewness",
    "a noise with heavy tails": "tails of the noise",
    "Hermite functions about the centre: orders 3 to 8": "Hermite functions, orders 3 to 8",
    "each curve predicted by the fit of the others": "prediction of each curve from the others",
    "every sample: the fit": "all samples with equal weight",
    "moments of the derivative: powers 0 to 8": "moments of the derivative, orders 0 to 8",
    "moments of the running integral: powers 0 to 8": "moments of the integral, orders 0 to 8",
    "moments: cosines and sines": "Fourier moments",
    "moments: exponential and Gaussian kernels": "moments with exponential and Gaussian weights",
    "moments: fractional powers of the distance": "moments of fractional order",
    "moments: inverse and logarithmic kernels": "moments with inverse and logarithmic weights",
    "moments: negative orders of the distance": "moments of negative order",
    "moments: powers 0 to 4": "moments, orders 0 to 4",
    "moments: powers 0 to 8": "moments, orders 0 to 8",
    "ratios of moments of the distance: orders 0.5 to 4 over order 0": "ratios of moments, orders "
    "0.5 to 4",
    "the abscissa against the value: the crossings of nine levels, each side": "positions of nine "
    "levels of the curve",
    "the chi function of Huber": "Huber loss",
    "the chi function: the exponential of half the residual, the side above": "exponential loss of "
    "positive residuals",
    "the chi function: the exponential of half the residual, the side below": "exponential loss of "
    "negative residuals",
    "the chi function: the logarithm of one and the square": "Cauchy loss",
    "the chi functions in cells of position and of the curve's level: every cost in every place where "
    "the curve stands at a height": "loss functions in windows of position and signal",
    "the chi functions in cells of position and of the residual's value: every cost in every band of "
    "the residual's value, place by place": "loss functions in windows of position and residual",
    "the chi functions in windows of position: every cost of the residual in every smooth window, "
    "about the centres or fixed to the abscissa": "loss functions in windows of position",
    "the chi functions in windows of the residual's value: every cost of the residual in every band of "
    "its value": "loss functions in windows of the residual",
    "the fit under every chi function: how far each shared parameter moves from the fit by the square, "
    "in the spread that a right model gives": "change of the parameters with the loss function",
    "the plane of position and residual value: intervals of position by bands of value": "windows of "
    "position and residual",
    "the records together: every record added in bins of the abscissa": "sum of all curves",
    "the running sum of the residuals: its largest excursion along each curve": "cumulative sum of the "
    "residuals",
    "the two sides added: pairs of intervals, the centre held": "windows of position, symmetric part",
    "the two sides subtracted: pairs of intervals": "windows of position, antisymmetric part",
    "windows along the abscissa: pairs of intervals, the two sides added and subtracted": "windows of "
    "position",
    "windows along the value: bands between levels of the height, each side": "windows of the signal",
    "the logarithm of the value: power kernels 0 to 8": "moments of the logarithm of the signal",
    "the reciprocal of the value: power kernels 0 to 8": "moments of the inverse of the signal",
    "the square of the value: power kernels 0 to 8": "moments of the square of the signal",
    "the square root of the value: power kernels 0 to 8": "moments of the square root of the signal",
    "the exponential of the value: power kernels 0 to 8": "moments of the exponential of the signal",
}
# what to do where a statistic of the noise leads
NOISE_ADVICE = {
    "a noise that grows with the signal": "For photon counts write the noise of a counter with `python "
    '-m twinfit counts DIR`. Otherwise state the noise as a function of the signal (`from = "model"`).',
    "a noise correlated from sample to sample": "Keep one sample in several with `python -m twinfit "
    "thin DIR N`, or state the size of the noise and add `correlated = true`. A smooth deviation of the "
    "curves also correlates the residuals.",
    "glitches": "Remove the outliers listed below if they are disturbances of the recording.",
    "a noise skewed to one side": "The simulations assume a normal noise. Check the recording for a "
    "clipped or rectified signal.",
    "a noise with heavy tails": "The simulations assume a normal noise. Check whether the size of the "
    "noise changes along the curves.",
}
# the words of the older messages of the loop, for a reason that has no form of its own here
WORDS = (
    (r"the twin does not admit", "the simulated data sets do not confirm"),
    (r"\bits twin\b", "its simulated data sets"),
    (r"\bthe twin\b", "the simulated data sets"),
    (r"\bsynthetic sets\b", "simulated data sets"),
    (r"\bsynthetic records\b", "simulated curves"),
    (r"\bthe bars? of the fit\b", "the standard error"),
    (r"\bits bar of the fit\b", "its standard error"),
    (r"\bbars\b", "standard errors"),
    (r"\bbar\b", "standard error"),
    (r"\bspreads\b", "standard deviations"),
    (r"\bthe Bayesian criterion\b", "the Bayesian information criterion"),
    (r"\bchi square\b", "χ²"),
    (r"\bthese records\b", "the data"),
    (r"\bthe records\b", "the data"),
    (r"\brecords\b", "curves"),
    (r"\brecord\b", "curve"),
    (r"\bcentre\b", "center"),
    (r"\bneighbouring\b", "neighboring"),
    (r"\bwhitened residuals?\b", "normalized residual"),
)


def in_words(text: str) -> str:
    """An older message of the loop with the terms of the literature."""
    for old, new in WORDS:
        text = re.sub(old, new, text)
    return text


def named(answer: str) -> str:
    """The name of a statistic: that of `NAMES`, or its own with the same terms."""
    if answer in NAMES:
        return NAMES[answer]
    part = re.fullmatch(r"the (\w+)(?: along (.+))?", answer)
    if part and part.group(1) in ("core", "flanks", "wings", "asymmetry"):
        return part.group(1) + (f", with {part.group(2)}" if part.group(2) else "")
    power = re.fullmatch(r"the chi function: the residual to the power ([\d.]+)", answer)
    if power:
        return f"residuals to the power {power.group(1)}"
    of = re.fullmatch(r"(the .+) of the value: power kernels 0 to 8", answer)
    if of:
        return f"moments of {of.group(1)} of the signal, orders 0 to 8"
    return in_words(answer)


def not_tested(said: str) -> str:
    """Why a change with a setting was not tested."""
    fixed = re.fullmatch(r"along (.+): it takes one value in every record", said)
    if fixed:
        return f"{fixed.group(1)}, which has the same value in every curve"
    name = re.fullmatch(r"along (.+): its values are names", said)
    if name:
        return f"{name.group(1)}, whose values are not numbers"
    return in_words(said.removeprefix("along "))


def direction(m: dict) -> str:
    """The name of a direction of the residuals, from the name of its term."""
    text = m["term"]
    held = re.fullmatch(
        r"the shape that the residuals hold in the (\w+)(?:, changing along (.+))?", text
    )
    if held:
        return held.group(1) + (f", changing with {held.group(2)}" if held.group(2) else "")
    local = re.fullmatch(
        r"a structure of ([\d.]+) widths at ([+-][\d.]+) widths from the centre", text
    )
    if local:
        size, at = local.groups()
        return f"localized structure of {size} width{'s' * (float(size) != 1)} at {at} widths from the center"
    return NAMES.get(text, in_words(text).removeprefix("a "))


# what a page says of a model whose curves have a center, and of one that names none
FROM_THE_MIDDLE = (
    ("distance from the center of each curve", "distance from the middle of the abscissa"),
    ("widths from the center of the curves", "widths from the middle of the abscissa"),
    ("widths from its center", "widths from the middle of its abscissa"),
    ("widths from the center", "widths from the middle of the abscissa"),
    ("widths of the center.", "widths of the middle of the abscissa."),
)


def counted_from(page: str, problem) -> str:
    """A page with the place from which the parts of the curves are counted: their center, or the
    middle of the abscissa where the model names no center."""
    for center, middle in FROM_THE_MIDDLE if problem.centre is None else ():
        page = page.replace(center, middle)
    return page


def upper(text: str) -> str:
    return text[:1].upper() + text[1:]


def number(x: float) -> str:
    """An excess: one decimal under 100, and a whole number above."""
    return f"{x:,.0f}" if abs(x) >= 100.0 else f"{x:.1f}"


def of_parameter(problem, result, j: int, value: float, sd: float) -> tuple:
    """A value and its standard error, or the reason why it has none."""
    from .loop import _pm

    if np.isfinite(sd):
        return tuple(_pm(value, sd))
    return f"{float(value):.6g}", in_words(f"none: {result.no_bar(j, problem.shared)}")


def head(title: str, what: str) -> list:
    return [
        f"# {title}",
        "",
        f"The result of the run is in [`report.md`](report.md). This page gives {what} for a check of "
        f"the result, and the [method]({METHOD}) defines the quantities.",
        "",
    ]


# ------------------------------------------------------------------- one model, model_K.md


def model_page(table: dict, problem, result, home=None) -> str:
    """The page `model_K.md` of one model, from its table. `home`: the folder of the page, for its
    figures."""
    lines = head(
        f"Detailed results of {table['model']}",
        "the fit, the simulations and the statistics of this model",
    )
    values = [
        (name, " ± ".join(of_parameter(problem, result, j, v, s)))
        for j, (name, v, s) in enumerate(zip(problem.shared, result.shared, result.sd, strict=True))
    ]
    lines += fit_lines(table, problem, result, values)
    lines += figures.of_the_fit(home, table, values)
    lines += noise_lines(table["noise"], any(rec.correlation for rec in problem.records))
    lines += statistic_lines(table, problem, result, home)
    lines += direction_lines(table, problem)
    lines += next_figure_lines(table, bool(problem.shared), home)
    return tidy(lines)


def tidy(lines: list) -> str:
    """The lines as a page, with one empty line at most between two blocks."""
    return re.sub(r"\n{3,}", "\n\n", "\n".join(lines)).rstrip() + "\n"


def fit_lines(table: dict, problem, result, values: list) -> list:
    chi, dof = table["chi_square"], max(table["degrees_of_freedom"], 1)
    lines = [
        "## Fit",
        "",
        f"χ² = {chi:.1f} for {table['degrees_of_freedom']} degrees of freedom. The reduced χ² is "
        f"{chi / dof:.4g}, where a complete model with the right noise gives 1 with a standard "
        f"deviation of {chi_square_sd(problem, dof):.2g}."
        # under a declared correlation only the differences of best.md hold
        + (
            ""
            if table.get("correlation_of_the_noise")
            else f" The Bayesian information criterion is {table['criterion']:.1f}."
        ),
        "",
    ]
    sim = table.get("simulations") or {}
    if not problem.shared:
        return lines + [
            "The curves share no parameter, so no change with a setting can be tested. The values of "
            "each curve are in `best.md`.",
            "",
        ]
    lines += [*[f"- {name} = {said}" for name, said in values], ""]
    if sim:
        b = sim["limits"]
        limits = (
            f"a bias below {b['bias_over_spread_under']:.3g} standard deviations of the fitted values, a "
            f"standard deviation between {b['spread_over_bound'][0]:.3g} and {b['spread_over_bound'][1]:.3g} "
            f"standard errors, and a coverage of the 95% confidence interval of at least {b['coverage'][0]:.3g}"
        )
        lines += [
            f"{sim['sets']} data sets were simulated from the fit and fitted again. "
            f"{100.0 * sim['converged']:.0f}% of these fits converged. "
            + (
                f"They return every parameter within the [limits]({LIMITS}) for this number of data sets: {limits}."
                if table["admitted_on_the_twin"]
                else f"The [limits]({LIMITS}) require {100.0 * ENDED:.0f}%, so these fits do not confirm the "
                "standard errors of this model."
                if sim["converged"] < ENDED
                else f"They do not return every parameter within the [limits]({LIMITS}), so the standard errors of "
                f"this model are not reliable. The limits are {limits}."
            ),
            "",
        ]
        why = [f"- {upper(in_words(w))}." for w in sim.get("why_not") or []]
        lines += [*why, ""] if why else []
    unit = (table.get("proposals") or {}).get("width_of_the_curves")
    if getattr(problem, "centre", None) is not None and unit and chi > 10.0 * dof:
        at = [
            problem.centre_of(k, result.shared, result.own[k]) for k in range(len(problem.records))
        ]
        if max(at) - min(at) > unit:
            lines += [
                f"The centers of the curves differ by {max(at) - min(at):.3g}, more than the width of a "
                "curve, and the reduced χ² is large. The fits may have started at different features. "
                "Check the starting values in `start_own` before a term is added.",
                "",
            ]
    return lines


def noise_lines(noise: dict, correlated: bool = False) -> list:
    bands = noise.get("bands") or []
    if not bands:
        return []
    of = [b["mean_squared_residual"] for b in bands]
    lines = [
        "## Noise",
        "",
        "The mean square of the residuals, in units of the stated variance, is 1 if the model is "
        "complete and the noise is right. "
        + (
            f"In {len(bands)} intervals of the height of the fitted curve it lies between {min(of):.2f} "
            f"and {max(of):.2f}, with a standard error of {max(b['standard_error'] for b in bands):.2f}. "
            if len(bands) > 1
            else f"It is {of[0]:.2f} ± {bands[0]['standard_error']:.2f}. "
        ),
    ]
    if noise.get("right", True):
        lines[-1] += "All values agree with 1 within three standard errors."
        return [*lines, ""]
    lines[-1] += "Some values differ from 1 by more than three standard errors."
    return [
        *lines,
        "",
        "If the statistics below show a deviation of the curves, correct the model first and read these "
        "values again. If they show none, the stated noise is wrong at these heights, and the standard "
        "errors are wrong by the square root of the mean square."
        + (
            ""
            if correlated  # that noise needs a stated size
            else ' `from = "residuals"` in `description.toml` then estimates the noise from the residuals.'
        ),
        "",
    ]


def statistic_lines(table: dict, problem, result, home=None) -> list:
    from .loop import noise_leads

    rep = table["where"]
    line, answers = rep["largest_excess_on_the_twin"], rep["answers"]
    lines = [
        "## Statistics of the residuals",
        "",
        "The excess of a statistic S is E = (S − m)/(q − m), where m and q are its median and its 95th "
        f"percentile over {rep['sets']} simulated data sets. The critical value is {line:.2f}. In 95% of "
        "the simulations of a complete model the largest excess stays below it.",
        "",
    ]
    lines += figures.of_the_statistics(home, table, MOST_STATISTICS)
    first = {}
    for a in sorted(answers, key=lambda a: -a["excess"]):
        first.setdefault(a["question"], a)
    beyond = [(KINDS[q], first[q]) for q in KINDS if q in first and first[q]["beyond_the_twin"]]
    lines += (
        [
            "The largest excess of each kind that lies above the critical value:",
            "",
            *[f"- {kind}: {named(a['answer'])}, {number(a['excess'])}" for kind, a in beyond],
        ]
        if beyond
        else ["No statistic lies above the critical value."]
    )
    tied = (rep.get("tied_with_the_first") or {}).get("where") or []
    place = (rep.get("first_of_each_question") or {}).get("where")
    if place and tied and not rep.get("where_read_along"):
        lines += [
            "",
            f"The excess of the {named(place)} does not differ significantly from that of the "
            f"{' and the '.join(named(t) for t in tied)}.",
        ]
    unread = rep.get("cannot_be_read") or []
    lines += ["", *[f"A change was not tested for {not_tested(said)}." for said in unread]] * bool(
        unread
    )
    lines += place_lines(answers, problem, result)
    leads = noise_leads(answers)
    correlated = "a noise correlated from sample to sample"
    if any(a["answer"] == correlated and a["beyond_the_twin"] for a in answers):
        lines += correlation_lines(problem, result)
    if leads:
        lines += [
            "",
            f"The noise has the largest excess ({named(leads)}). Correct the model of the noise in a "
            f"copy of the project before a term is added. {NOISE_ADVICE.get(leads, '')}".rstrip(),
        ]
        if leads == "glitches":
            lines += outlier_lines(problem, result)
    return [*lines, ""]


def place_lines(answers: list, problem, result) -> list:
    """Where on the curves the deviation is largest, from the statistics in windows of position and
    the cumulative sum, if they exceed the critical value."""
    from .linear import Linear
    from .where import RUNNING_SUM, WINDOWED, running_sum, windowed_chi

    beyond = {a["answer"] for a in answers if a["beyond_the_twin"]}
    if not beyond & {WINDOWED, RUNNING_SUM}:
        return []
    lin, said = Linear(problem, result), []
    got = windowed_chi(lin) if WINDOWED in beyond else None
    if got:
        fixed = got["frame"] == "fixed to the abscissa"
        said.append(
            "The deviation in windows of position is largest at "
            + (
                f"{got['place'] * got['unit']:+.4g} on the abscissa"
                if fixed
                else f"{got['place']:+.3g} widths from the center of the curves"
            )
            + f", in a window of {got['scale']:g} widths."
        )
    got = running_sum(lin) if RUNNING_SUM in beyond else None
    if got:
        said.append(
            f"The cumulative sum of the residuals deviates most in curve {got['record'] + 1}, at "
            f"{got['place']:+.3g} widths from its center."
        )
    return ["", " ".join(said)] if said else []


def correlation_lines(problem, result) -> list:
    """The correlation of neighboring samples, and over how many of them it falls."""
    from .loop import correlation_span

    rho, span = correlation_span(problem, result)
    if rho is None:
        return []
    return [
        "",
        f"The residuals of neighboring samples have a correlation of {rho:.2f}"
        + (
            f", which falls below 0.05 over {span} samples. `python -m twinfit thin DIR {span}` writes "
            f"copies with one sample in every {span}."
            if span
            else ", which does not fall below 0.05 over 200 samples."
        ),
    ]


def outlier_lines(problem, result) -> list:
    from .loop import glitch_samples

    every = glitch_samples(problem, result, most=None)
    if not every:
        return []
    shown = every[:MOST_OUTLIERS]
    return [
        "",
        f"{len(every)} samples have a residual beyond 5 standard deviations"
        + (f", of which the {len(shown)} largest are shown" if len(shown) < len(every) else "")
        + ":",
        "",
        *[f"- `{name}` at {x + 0.0:.6g}: {v:.1f} standard deviations" for name, x, v in shown],
    ]


def direction_lines(table: dict, problem) -> list:
    from .loop import _pm

    six = table.get("proposals") or {}
    rows = six.get("for_the_model") or []
    lines = [
        "## Directions for the model",
        "",
        "The largest deviations of the residuals, as directions for a new term. Twinfit names no "
        "physical cause. The researcher proposes a term with this location, shape and setting.",
        "",
    ]
    for m in rows:
        said = f"- {upper(direction(m))}, with an excess of {number(m['excess_in_the_report'])}"
        if not m["beyond_the_twin"]:
            said += ", below the critical value"
        if m.get("as_a_term_file"):
            pk = m.get("the_term_of_the_package")
            said += f". As a term: `{m['as_a_term_file']}`"
            if pk and pk["stands"]:
                said += (
                    f", with a fitted {pk['parameter']} of {' ± '.join(_pm(pk['size'], pk['bar']))} and "
                    f"a decrease of χ² by {pk['gain_in_chi_square']:.1f}"
                )
        if m.get("ripple"):
            said += (
                f". The period of {m['ripple']['period']:.4g} comes from a periodogram of the residuals. "
                "Refine it with `scan`"
            )
        if m.get("follows"):
            f = m["follows"]
            said += (
                f". Its size is proportional to the {f['own']} of each curve, with a ratio of "
                f"{' ± '.join(_pm(f['share'], f['bar']))}"
            )
        if m.get("refused_before"):
            said += f". A term of this form was rejected before ({m['refused_before']})"
        lines.append(said + ".")
        moved = [
            f"{name} by {v['without_the_term'][0]:+.1f}"
            for name, v in (m.get("known_parameters") or {}).items()
            if not m.get("cost_is_a_lower_bound")
            and isinstance(v.get("without_the_term"), (list, tuple))
            and v["without_the_term"]
            and isinstance(v["without_the_term"][0], (int, float))
        ]
        if moved:
            lines.append(
                f"  If such a term is present and left out, it biases {', '.join(moved)} standard "
                "deviations in the simulations."
            )
    if not rows:
        lines.append("No statistic of the curves gives a direction.")
    width = six.get("width_of_the_curves")
    if width is not None and any("widths" in direction(m) for m in rows):
        lines += ["", f"The width of the curves is {width:.3g} in the unit of the abscissa."]
    return [*lines, ""]


def unknown_rows(before: dict) -> list:
    """The shared parameters under several treatments of the term that is still unknown, less the
    fit and in its standard errors, as `panels.unknown` draws them."""
    generic = (before.get("term") or {}).get("name")
    kinds = {"free_of_the_class": "insensitive to a slow trend"}
    if generic:
        kinds["with_a_generic_term"] = (
            f"with the term “{generic.replace(' changes along ', ' changes with ')}”"
        )
    rows = []
    for name, row in (before.get("parameters") or {}).items():
        fit = row.get("the_fit") or {}
        if fit.get("value") is None or not fit.get("bar"):
            continue
        got = [
            (words, (e["value"] - fit["value"]) / fit["bar"], (e.get("bar") or 0.0) / fit["bar"])
            for k, words in kinds.items()
            if (e := row.get(k)) and e.get("value") is not None
        ]
        if got:
            rows.append((name, got))
    return rows


def changes_of(table: dict, most: int = 6) -> list:
    """The changes of the experiment that were simulated: (words, relative error, uncertainty), the
    best first."""
    six = table.get("proposals") or {}
    chosen = six.get("for_the_experiment") or []
    names = {e["lever"] for e in chosen}
    rows = chosen + [e for e in six.get("every_lever") or [] if e["lever"] not in names]
    got = [
        (
            in_words(e.get("words") or e["lever"]).removesuffix(" with the same step"),
            e["error_over_that_under_the_records"],
            e.get("known_within"),
        )
        for e in rows
        if e.get("error_over_that_under_the_records") is not None
    ]
    return sorted(got, key=lambda q: q[1])[:most]


def next_figure_lines(table: dict, shared: bool, home=None) -> list:
    """What the missing term does to the parameters, and the changes of the experiment."""
    from .proposals import with_fixed_values

    six = table.get("proposals") or {}
    rows, changes = unknown_rows(table.get("known_before_the_name") or {}), changes_of(table)
    if not rows and not changes:
        return []
    lines = [
        "## Missing term and changes of the experiment"
        if rows and changes
        else "## Missing term"
        if rows
        else "## Changes of the experiment",
        "",
    ]
    if rows:
        lines += [
            "A missing term can bias the parameters. The fit is compared with estimates that are affected "
            "differently by such a term. If they agree, the deviation does not bias the parameters in the "
            "directions that were tried.",
            "",
        ]
    if changes:
        term = " which contain the first deviation of the list above," * bool(
            six.get("the_term_in_the_twin_of_the_levers")
        )
        lines += [
            f"Each change of the experiment was applied to the simulated data sets,{term} and these were "
            "fitted again. A relative error below 1 is an improvement."
            if term
            else "Each change of the experiment was applied to the simulated data sets, and these were fitted "
            "again. A relative error below 1 is an improvement.",
            "",
        ]
        if with_fixed_values(six):
            lines[-2] += " The uncertainty of the fixed values is added to each error."
    drawn = figures.of_the_next(home, table, rows, changes, shared)
    if drawn:
        return [*lines, *drawn]
    lines += [
        f"- {name}, {words}: {d:+.1f} ± {sd:.1f} standard errors"
        for name, got in rows
        for words, d, sd in got
    ]
    lines += [
        f"- {words}: relative error of {ratio:.2f}" + (f" ± {within:.2f}" if within else "")
        for words, ratio, within in changes
    ]
    return [*lines, ""]


# ------------------------------------------------------------------- the final model, best.md


def best_page(
    output: dict,
    noise: dict,
    plain: dict,
    refused: list,
    nxt,
    sets: int = 30,
    kept=(),
    quiet: bool = False,
    home=None,
    units: dict | None = None,
) -> str:
    """The page `best.md`: the final model, the selection of its terms and the parts of the
    uncertainty of each parameter. `home`: the folder of the page, for its figures. `units`: those
    of the settings."""
    lines = head(
        "Detailed results of the final model",
        "the selection of the terms and the parts of each uncertainty",
    )
    lines += chosen_lines(output, plain, refused, kept, home)
    lines += uncertainty_lines(output, noise, plain, sets, home)
    lines += setting_lines(plain, units or {}, home)
    lines += check_lines(output, home)
    lines += apart_lines(output.get("apart") or {})
    lines += rejected_lines(refused, kept, sets)
    lines += remark_lines(output, plain, kept)
    lines += next_lines(plain, nxt, quiet, sets)
    return tidy(lines)


def chosen_lines(output: dict, plain: dict, refused: list, kept, home=None) -> list:
    from .loop import TIED, twin_alone

    lines = [
        "## Model",
        "",
        f'The final model is {output["best"]}, "{output["terms"][0]}"'
        + (", extended by" if len(output["terms"]) > 1 else ".")
        + (" these terms:" if len(output["terms"]) > 1 else ""),
        "",
    ]
    why = {k["term"]: k for k in kept}
    for term in output["terms"][1:]:
        k = why.get(term) or {}
        said = f"- {term.replace(' changes along ', ' changes with ')}"
        said += f" (`{k['file']}`)" if k.get("file") else ""
        said += f": {k['why']}" if k.get("why") else ""
        if "held_at" in k:
            said += (
                f". It is fixed at its theoretical value of {k['held_at']:g} ± "
                f"{k['bar_of_the_theory']:g}"
            )
        lines.append(said + ".")
    if plain.get("generic"):
        lines += [
            "",
            "The project contains no model, so the generic one of the package was fitted, a Gaussian "
            "peak with its own height, center and baseline. Write the model of your curves in "
            "`model.py` and name it under `[addenda]`.",
        ]
    rows = [r for r in output.get("iterations", []) if r["ended"]]
    top = next((r for r in rows if r["model"] == output["best"]), None)
    every = [r for r in output.get("before", []) if r["ended"]] + rows
    lines += ["", "## Selection of the terms", ""]
    if top:
        lines += [
            f"The final model has χ² = {top['chi_square']:.1f} with {top['fitted_parameters']} fitted parameters and "
            f"a Bayesian information criterion of {top['criterion']:.1f}."
            + (
                " ΔBIC is the difference from this value. The data do not distinguish models with a ΔBIC below "
                f"{TIED:g}."
                if len(every) > 1 or refused
                else ""
            ),
            "",
        ]
        shown = []
        for r in every:
            added = (
                (r["added"] or "").replace(" changes along ", " changes with ")
                if r.get("after")
                else ""
            )
            words = f"{r['model']}: {added}" if added else r["model"]
            shown.append((words, r["criterion"] - top["criterion"], False))
            shown += [
                (
                    f"rejected on {r['model']}: {q['term'].replace(' changes along ', ' changes with ')}",
                    r["criterion"] - q["criterion_falls"] - top["criterion"],
                    True,
                )
                for q in refused
                if q.get("on") == r["model"] and isinstance(q.get("criterion_falls"), (int, float))
            ]
        drawn = figures.of_the_selection(home, shown, output["best"])
        lines += drawn or [*[f"- {w}: ΔBIC = {d:.1f}" for w, d, _ in shown if len(shown) > 1], ""]
    while lines and lines[-1] == "":
        lines.pop()
    if output.get("before"):
        lines += [
            "",
            "The models before a term that is fixed at its theoretical value, or kept by `keep = True`, "
            "are not compared with the final model, since they lack this term.",
        ]
    ties = [r for r in refused if r.get("in_place") and abs(r["in_place"]["criterion_less"]) < TIED]
    lines += [
        "",
        *[
            f'- "{r["term"]}" (`{r["file"]}`) in the place of "{r["in_place"]["term"]}" gives an equal '
            f"criterion, within {abs(r['in_place']['criterion_less']):.1f}. The data do not distinguish "
            "the two causes."
            for r in ties
        ],
    ] * bool(ties)
    alone = twin_alone(refused)
    better = [
        r
        for r in refused
        if r.get("in_place") and r["in_place"]["criterion_less"] >= TIED and r not in alone
    ]
    lines += [
        "",
        *[
            f'- "{r["term"]}" (`{r["file"]}`) in the place of "{r["in_place"]["term"]}" lowers the '
            f"criterion by {r['in_place']['criterion_less']:.1f}. Repeat the run in a copy of the "
            "project with this term first."
            for r in better
        ],
    ] * bool(better)
    lines += [
        "",
        *[
            f'- "{r["term"]}" (`{r["file"]}`) lowers the criterion, but fits of simulated data do not '
            "return its parameters. The final model is the best one of those that pass this test."
            + (
                f' In the place of "{r["in_place"]["term"]}" (`{r["in_place"]["of"]}`) it lowers the '
                f"criterion by {r['in_place']['criterion_less']:.1f}. Repeat the run in a copy of the "
                f"project without `{r['in_place']['of']}`."
                if r.get("in_place") and r["in_place"]["criterion_less"] >= TIED
                else ""
            )
            for r in alone
        ],
    ] * bool(alone)
    unread = [r for r in refused if r.get("not_fitted_in_place")]
    lines += [
        "",
        *[
            f'- "{r["term"]}" (`{r["file"]}`) was not compared with '
            f'"{r["not_fitted_in_place"]["term"]}", since too few fits of simulated data converged. '
            "Compare the two in a copy of the project."
            for r in unread
        ],
    ] * bool(unread)
    left = plain.get("chi_square_per_degree")
    if left is not None and left > 10.0:
        lines += [
            "",
            f"The reduced χ² of the final model is {left:.3g}. The missing term may have a form that no "
            "term of the package has, and the present values are then not reliable.",
        ]
    return [*lines, ""]


def uncertainty_lines(output: dict, noise: dict, plain: dict, sets: int, home=None) -> list:
    from .loop import _pm, _two, back_from_offset

    pars = output["parameters"]
    if not pars:
        return [
            "## Parameters",
            "",
            "The curves share no parameter. The values of each curve are below.",
            "",
        ]
    lines = ["## Parameters and their uncertainties", ""]
    values, notes, further = {}, [], False
    for name, c in pars.items():
        sd = c["bar_of_the_fit"]
        if sd is None or not math.isfinite(sd):
            values[name] = f"{c['value']:.6g}"
            others = c.get("not_told_apart_from") or []
            notes.append(
                f"- {name} has no standard error, since the data determine only its combination with "
                f"{' and '.join(others)}."
                if others
                else f"- {name} has no standard error, since it is at a bound or not determined by the "
                "data."
            )
        else:
            values[name] = " ± ".join(_pm(c["value"], sd))
        theory, spread = c["bar_of_theory"], c["spread_over_the_models"]
        parts = []
        if theory["of_each"] and theory["together"] > 1e-3 * (sd or 0.0):
            parts.append(f"± {_two(theory['together'])} from the fixed theoretical values")
        if spread:
            parts.append(f"± {_two(spread)} from the models that the data do not distinguish")
        further = further or bool(parts)
        lines.append(f"- {name} = {values[name]}" + (", " + ", ".join(parts) if parts else ""))
        if c.get("absent_from"):
            notes.append(
                f"- {', '.join(c['absent_from'])} does not contain {name}, and the data do not "
                "distinguish it from the final model."
            )
        shifted = back_from_offset(c, plain) if name in plain.get("places", []) else ""
        if shifted:
            value, bar = _pm(c["value"] + plain["abscissa_offset"], sd)
            unit = f" {plain['abscissa_unit']}" if plain.get("abscissa_unit") else ""
            notes.append(
                f"- {name} is given relative to the offset of the abscissa of "
                f"{plain['abscissa_offset']:g}. With the offset it is {value} ± {bar}{unit}."
            )
    lines += [
        "",
        "The standard error follows from the curvature of χ² at its minimum."
        + (
            " The part of the fixed theoretical values is half the change of the parameter if each of them is "
            "moved by its uncertainty in both directions. The part of the models is half the range over the "
            "models that the data do not distinguish. The parts are independent and can be added in quadrature."
            if further
            else ""
        ),
        "",
    ]
    drawn = figures.of_the_parameters(home, pars, values, sets)
    lines += drawn
    read = {n: c for n, c in pars.items() if c["coverage_on_the_twin"] is not None}
    if read and not drawn:
        low = min(c["coverage_on_the_twin"] for c in read.values())
        most = max(abs(c["bias_on_the_twin_in_bars"] or 0.0) for c in read.values())
        lines += [
            f"In {sets} simulated data sets the largest bias is {most:.2f} standard errors, and the 95% confidence "
            f"intervals contain the simulated value in "
            + ("all" if low >= 0.995 else f"at least {100.0 * low:.0f}%")
            + " of them.",
            "",
        ]
    lines += [*notes, ""] if notes else []
    while lines and lines[-1] == "":
        lines.pop()
    if any(c.get("admitted_on_the_twin") is False for c in pars.values()):
        from .summary import listed, not_recovered

        fail = [str(n) for n, c in pars.items() if c.get("passes_on_the_twin") is False]
        some = 0 < len(fail) < len(pars)
        lines += [
            "",
            not_recovered(output, sets)
            if not fail
            else f"Fits of simulated data do not return {listed(fail) if some else 'the parameters of this model'} "
            f"within the [limits]({LIMITS}), so "
            + (
                f"{'their standard errors are' if len(fail) > 1 else 'its standard error is'} not reliable. "
                "The other parameters are within them."
                if some
                else "its standard errors are not reliable."
            ),
        ]
    elif not noise.get("right", True):
        lines += [
            "",
            "The variance of the residuals does not agree with the stated noise, so the standard "
            "errors, the bias and the coverage are not reliable.",
        ]
    if plain.get("the_last_report_asks"):
        lines += [
            "",
            "One statistic of the last report is slightly above its critical value, as happens for some "
            "complete models. State this together with the values."
            if plain.get("quoted_with_that_said")
            else "The values are provisional, since the last report still shows a deviation, and a "
            "further term can change them.",
        ]
    return [*lines, ""]


def setting_lines(plain: dict, units: dict, home=None) -> list:
    """The shared parameters that change with a setting, and the parameters of each curve."""
    from .loop import _pm

    shared = [g for g in plain.get("per_unit") or [] if len(g.get("at") or []) > 1]
    rows, trends = plain.get("own_parameters") or [], plain.get("own_trends") or []
    own = [k for k in rows[0] if k not in ("record", "settings")] if rows else []
    if not shared and not own:
        return []
    lines = ["## Parameters at the settings", ""]
    for g in shared:
        rate = f"{g['per_unit']:.6g}"
        if g.get("bar"):
            rate = " ± ".join(_pm(g["per_unit"], g["bar"]))
        of = units.get(g["setting"]) or f"unit of {g['setting']}"
        said = (
            f"The {g['parameter']} changes by {rate} per {of}. The value above holds at the mean of the "
            f"{g['setting']}, {g['mean']:.6g}. The parameter “{g['chain'][0]}” is its relative change for one "
            f"standard deviation of the {g['setting']} over the curves, {g['deviation']:.4g}."
        )
        zero = g.get("at_zero")
        if zero and 0.0 not in [s for s, _, _ in g["at"]]:
            value = " ± ".join(_pm(*zero)) if zero[1] else f"{zero[0]:.6g}"
            said += f" The linear term extrapolates to {value} at 0, where another form of the term can differ."
        lines += [said, ""]
    seen = list(dict.fromkeys((t["own"], t["setting"]) for t in trends if t.get("setting")))
    varied = [
        k
        for k in (rows[0].get("settings") or {} if rows else {})
        if len(
            {r["settings"].get(k) for r in rows if isinstance(r["settings"].get(k), (int, float))}
        )
        > 1
    ]
    if not seen and varied and own:
        seen = [(n, varied[0]) for n in own]
    label = lambda q: f"{q} ({units[q]})" if units.get(q) else str(q)  # noqa: E731
    lines += figures.of_the_settings(home, shared, seen, rows, label)
    if own:
        lines += [
            f"Each curve has its own {' and '.join([', '.join(own[:-1]), own[-1]] if own[1:] else own)}. The values "
            "are in `best.json` under `own_parameters`.",
            "",
        ]
    if trends:
        lines += [
            "Some of these values change from curve to curve by more than their uncertainties. The "
            "report does not test such a change. If the physics gives its form, write it into `model.py` "
            "with shared parameters.",
            "",
        ]
    lines += [
        f"- {t['own']}: {' ± '.join(_pm(t['slope'], t['bar']))} per {units.get(t['setting']) or 'unit of ' + t['setting']}, "
        f"with χ² = {t['chi_square']:.1f} for {t['degrees_of_freedom']} degrees of freedom of a line"
        if t["setting"] is not None
        else f"- {t['own']}: no linear change with a setting, χ² = {t['chi_square']:.1f} for "
        f"{t['degrees_of_freedom']} degrees of freedom of a constant"
        for t in trends
    ]
    return [*lines, ""]


def check_lines(output: dict, home=None) -> list:
    """The parameters from the other statistics, and from windows of the curves."""
    pars, ladder = output["parameters"], output.get("ladder") or []
    joined = {n: c["combined_estimate"] for n, c in pars.items() if c.get("combined_estimate")}
    if not joined and not ladder:
        return []
    lines, families = ["## Checks of the fit", ""], 0
    if joined:
        families = next(iter(joined.values()))["families"]
        far = {n: j["differs_from_the_fit_in_its_scatters"] for n, j in joined.items()}
        most = max(far, key=lambda n: abs(far[n]))
        lines += [
            f"The parameters were also estimated from {families} families of statistics together, "
            "with weights from their covariance in simulated data. For a complete model this estimate "
            "agrees with the fit. A difference above 3 standard deviations indicates a missing term "
            "(J. A. Hausman, Econometrica 46, 1251, 1978). The largest one is "
            f"{abs(far[most]):.1f}, for the {most}.",
            "",
        ]
    if ladder:
        least = min(ladder, key=lambda r: r["level"])
        where = (
            f"{'within' if least['kind'] == 'within' else 'beyond'} {least['half_width']:g} widths"
        )
        lines += [
            "The fit was repeated with the samples inside or outside a distance from the center of each "
            "curve, in widths of the curve. A significant difference from the whole fit shows the part of "
            "the curve on which a missing term acts. The smallest probability for a complete model is "
            + ("p < 0.001" if least["level"] < 1e-3 else f"p = {least['level']:.2g}")
            + f", from the samples {where} of the center.",
            "",
        ]
    return [*lines, *figures.of_the_checks(home, pars, ladder, families)]


def apart_lines(apart: dict) -> list:
    """The strongly correlated parameters: their combinations and the intervals of each."""
    from .loop import _two

    if not apart.get("groups"):
        return []
    lines = [
        "## Correlated parameters",
        "",
        f"Parameters with a correlation above {apart['near']:g} are given with their combinations, from "
        "the eigenvectors of the covariance matrix. The interval of a parameter is the range in which χ² "
        "rises by less than 1 if all other parameters are fitted again.",
    ]
    for g in apart["groups"]:
        names = " and ".join([", ".join(g["parameters"][:-1]), g["parameters"][-1]])
        lines += ["", f"The correlation of {names} is {g['largest_correlation']:.3f}.", ""]
        for c in g["combinations"] if g.get("told_apart", True) else []:
            product = c["kind"].startswith("a product")
            said = (
                " × ".join(n if abs(p - 1.0) < 5e-3 else f"{n}^{p:.2f}" for n, p in c["of"].items())
                if product
                else " + ".join(
                    n if abs(p - 1.0) < 5e-3 else f"{p:.2f} {n}" for n, p in c["of"].items()
                ).replace("+ -", "− ")
            )
            if not c.get("held", True):
                lines.append(f"- {said} is not determined")
                continue
            size = c["bar"] if c.get("bar_to_quote") is None else c["bar_to_quote"]
            cover = c.get("holds_the_truth")
            lines.append(
                f"- {said} = {c['value']:.6g} ± {f'{100.0 * size:.2g}%' if product else _two(size)}"
                + ("" if cover is None else f", with a coverage of {cover:.2f}")
            )
        for name, c in g["intervals"].items():
            both = c["low"] is not None and c["high"] is not None
            lines.append(
                f"- {name} alone: from {c['low']:.6g} to {c['high']:.6g}"
                if both
                else f"- {name} alone: not limited by the data on both sides"
            )
    return [*lines, ""]


def reason(r: dict) -> str:
    """Why a term was rejected, in one sentence or two."""
    from .loop import _pm

    why = r["why"]
    moved = re.match(r"the Bayesian criterion (rises by|falls by only) (-?[\d.]+)", why)
    if moved:
        up = moved.group(1) == "rises by"
        return (
            f"the Bayesian information criterion {'increases by' if up else 'decreases by only'} "
            f"{moved.group(2)}, where a decrease by more than 2 is required"
        )
    if why.startswith("the twin does not admit"):
        said = why.split(": ", 1)[-1].split(". ", 1)[0]
        said = re.sub(
            r"a bias of ([+-]?[\d.]+) of its spread, not under ([\d.]+)",
            r"bias of \1 standard deviations (limit \2)",
            said,
        )
        said = re.sub(
            r"a spread of ([\d.]+) of its bar of the fit, outside ([\d.]+) to ([\d.]+)",
            r"standard deviation of \1 standard errors (limits \2 to \3)",
            said,
        )
        said = re.sub(
            r"an interval that holds the truth on ([\d.]+) of the sets, outside ([\d.]+) to ([\d.]+)",
            r"coverage of \1 (limit \2)",
            said,
        )
        out = (
            "fits of data simulated from the extended model do not return its parameters "
            f"({in_words(said)})"
        )
        if r.get("criterion_falls") is not None:
            out += f". The Bayesian information criterion decreases by {r['criterion_falls']:.1f} with it"
        if r.get("size") is not None:
            out += f", and its fitted size is {' ± '.join(_pm(r['size'], r['bar']))}"
        return out
    return in_words(why)


def rejected_lines(refused: list, kept, sets: int) -> list:
    if not refused:
        return []
    lines = ["## Rejected terms", ""]
    lines += [
        f"- {r['term'].replace(' changes along ', ' changes with ')} (`{r['file']}`): "
        f"{reason(r).rstrip('.')}."
        for r in refused
    ]
    if sets < 100 and any(r["why"].startswith("the twin does not admit") for r in refused):
        lines += [
            "",
            f"The test on simulated data used {sets} data sets. Repeat it with `--sets 100` before the "
            "term is given up.",
        ]
    if [r for r in refused if kept and r["file"] > min(k["file"] for k in kept)]:
        lines += [
            "",
            "A term can also be rejected because a term that was added before it has a similar form. To "
            "test it alone, copy the project and keep only its file in `terms/`, renamed `01.py`.",
        ]
    return [*lines, ""]


def remark_lines(output: dict, plain: dict, kept) -> list:
    """Remarks on single terms and on the project."""
    from .loop import numbered, small_kept

    pars, lines = output["parameters"], []
    for k in small_kept(kept, output):
        lines.append(
            f"- {k['parameter']} lies within two standard errors of zero. Repeat the run without "
            f"`{k['file']}` in a copy of the project."
        )
    for k in kept:
        if k.get("asked") is False and "held_at" not in k and k["term"] in output["terms"]:
            lines.append(
                "- No statistic was above the critical value when "
                f'"{k["term"].replace(" changes along ", " changes with ")}" was added, so the '
                "deviation did not require it. Give the values of the model without this term too."
            )
    for name, c in pars.items():
        if name.startswith(("tail ", "pedestal ", "second component at ")) and c["value"] < 0:
            lines.append(f"- {name} is negative, so the term may stand for another effect.")
    chosen = [
        n
        for n in pars
        if n.startswith(
            ("tail ", "pedestal ", "second component at ", "cosine of period ", "sine of period ")
        )
        and re.search(r"\d", n)
    ]
    chosen += [
        k["parameter"]
        for k in kept
        if k.get("parameter") in pars
        and k["parameter"] not in chosen
        and "held_at" not in k
        and numbered(str(k["parameter"]), list(pars))
    ]
    if chosen:
        lines.append(
            f"- The number in the name of {', '.join(chosen)} was chosen and not fitted. `scan` gives "
            "the range that the data allow."
        )
    for name in pars:
        if re.fullmatch(r"level power \d+", name) and plain.get("level_unit"):
            low, half = plain["level_unit"]
            lines.append(
                f"- {name} is the coefficient of ((x − {low:.6g})/{half:.6g})^{name.split()[-1]}."
            )
    for name in plain.get("held_that_moves_nothing") or []:
        lines.append(f"- The fixed value {name} changes no parameter of this model.")
    if plain.get("seen_by_beyond") and plain.get("noise_from_a_column"):
        lines.append(
            "- The size of the noise comes from a column of the data files. If this column was "
            "calculated from the measured values, it is correlated with their noise. Calculate it from "
            "the fitted curve."
        )
    order = plain.get("order")
    lines.append(
        f"- The curves were recorded in this order: {str(order).rstrip('.')}. A change with a setting "
        "that followed the time cannot be distinguished from a drift."
        if order and not str(order).strip().lower().startswith(("not known", "unknown"))
        else "- The order in which the curves were recorded is not stated (`order` under `[problem]`). A "
        "change with a setting cannot be distinguished from a drift if the setting followed the time."
    )
    for name, value in (plain.get("setup") or {}).items():
        lines.append(f"- {upper(str(name).replace('_', ' '))}: {setup_words(value)}.")
    for said in plain.get("not_read") or []:
        lines.append(f"- Not used: {in_words(said)}.")
    return ["## Remarks", "", *lines, ""]


def setup_words(item) -> str:
    """A property of the apparatus: its words, its value and how it is known."""
    from .loop import _pm

    if not isinstance(item, dict):
        return str(item).rstrip(".")
    said = str(item.get("words", "")).rstrip(".")
    if "value" in item:
        number = f"{item['value']:g}"
        if item.get("uncertainty"):
            number = " ± ".join(_pm(item["value"], item["uncertainty"]))
        said += f", {number}" + (f" {item['unit']}" if item.get("unit") else "")
    known = item.get("known")
    return said + (f" ({known})" if known and known != "set" else "")


def next_lines(plain: dict, nxt, quiet: bool, sets: int) -> list:
    from .summary import exchanges

    leads, other = plain.get("noise_leads"), plain.get("without_a_place")
    if not nxt and not leads:
        return []
    if leads:
        said = (
            f"The largest statistic of the last report belongs to the noise ({named(leads)}). "
            f"{NOISE_ADVICE.get(leads, '')} Then run the loop again on a copy of the project."
        )
    elif exchanges(plain.get("better_set_aside")):
        said = " ".join(
            f"Repeat the run in a copy of the project without `terms/{old}`, since `terms/{new}` "
            "describes the curves better."
            for new, old in exchanges(plain["better_set_aside"])
        )
    elif plain.get("one_answer_just_past"):
        said = (
            "One statistic of the last report is slightly above its critical value, as happens for some "
            "complete models. "
            + (
                f"Repeat the report with `--sets {100 if sets < 100 else 500}`."
                if sets < 500
                else "It remains above it with 500 simulated data sets, so a term may be missing."
            )
        )
    elif quiet and other and not other["slight"]:
        said = (
            "The curves differ from each other, and no linear change with a tested setting describes this. "
            "Give a condition that changed between them as a setting, or write a term with another "
            f"dependence on a setting as `{nxt}`."
            if other["curves_differ"]
            else "Statistics without a clear place on the curves exceed the critical value. Check the "
            f"noise, then write the next term as `{nxt}`."
        )
    elif plain.get("consistent_with_zero") and (plain.get("no_term_worth") or quiet):
        small = plain["consistent_with_zero"]
        said = (
            "The data do not need every term. Repeat the run without "
            + " and without ".join(f"`terms/{k['file']}`" for k in small)
            + f", whose size{'s are' if len(small) > 1 else ' is'} consistent with zero."
        )
    elif plain.get("no_term_worth") or quiet:
        said = (
            "The data give no evidence for a further term. An effect that is known from theory can be "
            f"added in `{nxt}` with its theoretical value and `hold = True`."
        )
    else:
        said = f"Write the next term as `{nxt}` and run the loop again."
    return ["## Next step", "", said, ""]


# ------------------------------------------------------------------- the terminal


def run_said(out: dict, folder) -> str:
    """The summary of a run for the terminal: the final model, the pages with the result, and the next
    step."""
    from pathlib import Path

    named_as = lambda term: f'"{term.replace(" changes along ", " changes with ")}"'  # noqa: E731
    loop, output, terms = Path(folder) / "loop", out.get("output") or {}, out.get("terms") or []
    lines = [
        f"Final model: {out['best']}"
        + "".join(f", {named_as(q)}" for q in terms[:1])
        + (f" with {' and '.join(named_as(q) for q in terms[1:])}" if terms[1:] else "")
        + "."
    ]
    if out["refused"]:
        lines.append(
            "Rejected: "
            + ", ".join(f"{named_as(r['term'])} ({r['file']})" for r in out["refused"])
            + "."
        )
    if (loop / "report.md").is_file():
        lines.append(f"Result: {loop / 'report.md'}")
    lines.append(f"Details: {loop / 'best.md'} and {loop / out['report']}")
    from .summary import noise_said, not_recovered

    if output.get("admitted_on_the_twin") is False:
        lines.append(not_recovered(output, max(out["sets"], 30)))
    elif not out["noise"]["right"] and not out.get("noise_leads"):
        lines.append(
            noise_said(
                out["noise"],
                None
                if out.get("nothing_beyond_the_twin")
                and (out.get("without_a_place") or {"slight": True})["slight"]
                else "model",
            )
        )
    if out.get("ties"):
        lines.append(
            f"The data do not distinguish two causes ({', '.join(out['ties'])}), as best.md describes."
        )
    if out.get("better_set_aside"):
        lines.append(
            f"A rejected term is better than a retained one ({', '.join(out['better_set_aside'])})."
        )
    close = [r for r in out["refused"] if r.get("by_a_hair")]
    if close:
        lines.append(
            f"{' and '.join(named_as(r['term']) for r in close)} missed the test on simulated data by "
            "less than its statistical error. Repeat the run with --sets 500 before it is given up."
        )
    else:
        step = next_lines(out, out["write_next"], out.get("nothing_beyond_the_twin"), out["sets"])
        if step:
            lines.append(f"Next step: {step[2].replace('`', '')}")
    return "\n".join(lines)


def span_of(lo: float, hi: float) -> tuple:
    """Two ends of a range, each with the digits that two significant digits of its half width give."""
    half = abs(hi - lo) / 2.0
    if not half > 0.0 or not math.isfinite(half):
        return f"{lo:g}", f"{hi:g}"
    d = max(0, 1 - int(math.floor(math.log10(half))))
    return f"{lo:.{d}f}", f"{hi:.{d}f}"


FITS = {
    "ended": "converged",
    "did not end": "not converged",
    "at a bound of its size": "size at its bound",
    "not determined": "size not determined",
    "no fit": "no fit",
    "held already by a term file": "already in the model",
}


def scan_said(out: dict, project) -> str:
    """The result of `scan` for the terminal: the fits at each value, the minimum of the information
    criterion and the next step."""
    from .best import TIED
    from .loop import _one, _pm
    from .summary import listed

    rows, b = out["rows"], out["best"]
    lines = [
        f"Fits of {project} with the term {out['expression']}, added to "
        + (f"the model with {listed(out['beside'])}" if out["beside"] else "the first model")
        + ". ΔBIC is the change of the Bayesian information criterion by the term.",
        "",
        "| x | ΔBIC | size of the term | standard error | fit |",
        "|---|---|---|---|---|",
    ]
    for r in rows:
        fall = r["fall_of_the_criterion"]
        size = (r["size"], r["bar"])
        read = size[0] is not None and r["how"] != "not determined"
        size = " | ".join(_pm(*size)) if read else " | "
        lines.append(
            f"| {r['x']:.12g} | {'' if fall is None else _one(-fall)} | {size} | "
            f"{FITS.get(r['how'], r['how'])} |"
        )
    lines.append("")
    none = [r for r in rows if r["how"] == "no fit"]
    if none:
        at = listed([f"{r['x']:.12g}" for r in none])
        lines += [f"No fit was made at x = {at}: {none[0]['why_not']}.", ""]
    # the same fit gives the same numbers. A tolerance in parts of the fall, which can be 1e5 and
    # more, took close values of x for a term that does not depend on it
    fits = [(r["fall_of_the_criterion"], r["size"]) for r in rows if r.get("ended")]
    fits = [f for f in fits if f[0] is not None]
    if len(fits) >= 2 and len(set(fits)) == 1:
        lines.append(
            "All these values of x give the same fit. "
            + (
                "The size of the term is not determined, since the other parameters of the model can "
                "give the same curves."
                if all(r["how"] == "not determined" for r in rows if r.get("ended"))
                else "The term does not depend on x, or not between these values. A term of your own is "
                "scanned through a function term_at(x) in its file. A number that it reads from HELD is "
                "not changed by the scan."
            )
        )
        return "\n".join(lines)
    if b is None:
        bound = [f"{r['x']:.12g}" for r in rows if r["how"] == "at a bound of its size"]
        lines.append(
            "No fit converged inside its bounds."
            + (
                f" At x = {listed(bound)} the size of the term is at its bound. If the physics allows a "
                "size beyond it, give `lower=` or `upper=` in the term."
                if bound
                else ""
            )
        )
        return "\n".join(lines)
    if b["fall_of_the_criterion"] <= TIED:
        lines.append(
            f"At none of these values does the criterion decrease by more than {TIED:g}, so the data do "
            "not require this term."
        )
        return "\n".join(lines)
    found = out["minimum"]
    if not found["determined"]:
        left, right = found["between"]
        listed_x = lambda values: listed([f"{v:.12g}" for v in values])  # noqa: E731
        said = f"Of the scanned values the criterion is smallest at x = {found['x']:.12g}"
        if found["why"] == "end":
            said += ", the end of the scan. Extend the scan beyond it."
        elif found["why"] == "failed":
            how = {r["x"]: FITS.get(r["how"], r["how"]) for r in rows}
            lost = listed([f"{v:.12g} ({how[v]})" for v in found["failed"]])
            said += (
                f". It has no result at x = {lost}, so the scan does not determine the minimum and its "
                f"uncertainty. Repeat it between {left:.12g} and {right:.12g} with other values."
            )
        elif found["why"] == "same":
            said = (
                f"All values from x = {found['same'][0]:.12g} to {found['same'][1]:.12g} give the same fit, "
                "the one with the smallest criterion of the scan. The curves do not determine the "
                "position within this range."
            )
        elif found["why"] == "several":
            said += (
                f", and at x = {listed_x(found['others'])} it is higher by less than 1. The scan does not "
                "determine one position. Scan around each of them with smaller steps and compare the "
                "criterion."
            )
        elif found["why"] == "edge":
            said += (
                ". Up to the end of the scan the criterion rises by less than 1, so the scan does not "
                f"determine the uncertainty. Extend it beyond x = {listed_x(found['ends'])}."
            )
        else:
            lo, hi = found["within_one"]
            said += (
                ". The steps are too wide to determine the position of the minimum. Repeat the scan "
                f"between {left:.12g} and {right:.12g} with smaller steps, down to about "
                f"{float(f'{(hi - lo) / 2.0:.1g}'):g} near the minimum."
            )
        return "\n".join([*lines, said])
    lo, hi = found["within_one"]
    said = (
        f"The criterion is smallest at x = {found['x']:.12g}, the minimum of a parabola through three "
        f"values. It lies within 1 of its minimum from {' to '.join(span_of(lo, hi))}, which corresponds "
        "to one standard error of x if the model is otherwise complete."
    )
    lines.append(said)
    done = sorted((r for r in rows if r.get("ended") and r.get("shared")), key=lambda r: r["x"])
    moved = {
        n: tuple(
            float(np.interp(v, [r["x"] for r in done], [r["shared"][n] for r in done]))
            for v in (lo, hi)
        )
        for n in (done[0]["shared"] if done else {})
    }
    if moved:
        lines.append(
            "Over this range the other parameters change: "
            + listed([f"{n} from {' to '.join(span_of(*v))}" for n, v in moved.items()])
            + ". Half of each change is a further part of the uncertainty."
        )
    own = str(out["expression"]).endswith(".py")
    lines.append(
        f"Next step: write `{found['line']}` in {out['expression'] if own else 'the next term file'} and run "
        "the loop, which tests the term on simulated data."
    )
    return "\n".join(lines)
