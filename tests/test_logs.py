"""What the slides and the figures say of cases that the worked examples do not hold: a noise that is
declared as correlated, a model without a center, many parameters, a model that needs no cause."""

import tomllib
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from twinfit import (
    Problem,
    Record,
    compare,
    details,
    figures,
    fit,
    mechanisms,
    slides,
    steps,
    summary,
    turnlog,
    turns,
    twin,
)
from twinfit.mechanisms import Mechanism
from twinfit.together import smallest_set
from twinfit.where import where


def test_averaged_residuals_have_unit_scatter_under_a_declared_correlation():
    """In standard errors that take the samples as independent they scattered by more than two."""
    x, rng = np.linspace(-10.0, 10.0, 801), np.random.default_rng(3)
    curves = [
        Record(x, 1.0 + 0.01 * twin.drawn(rng, x, 0.8), 0.01, {}, f"curve {k}", correlation=0.8)
        for k in range(6)
    ]
    problem = Problem(
        curves, lambda x, shared, own, design: own[0] + 0 * x, [], ["level"], [], [[1.0]] * 6
    )
    seen = compare.pooled(problem, fit(problem))["deviations"]
    assert 0.7 < np.std(seen) < 1.3


def curves_of(table: dict) -> steps.Curves:
    x = np.linspace(0.0, 10.0, 101)
    y = np.exp(-x)
    run = {
        "residuals": {0: {"a": np.column_stack([x, y, y, 0 * x, 0 * x + 0.01])}},
        "tables": {0: {"proposals": {"width_of_the_curves": 1.0}} | table},
        "settings": {},
        "units": {},
        "problem": {"abscissa": "time", "abscissa_unit": "ns"},
    }
    run["tables"][0]["where"] = {"first_of_each_question": {}}
    return steps.Curves(run, 0)


def test_the_parts_of_a_curve_without_a_center_are_counted_from_the_middle():
    """The statistics count them so. The slides marked the core at the start of a decay."""
    decay = curves_of({"names_a_center": False, "centers": {"a": 5.0}})
    assert decay.at["a"] == 5.0 and decay.distance() == "from the middle of the abscissa (widths)"
    line = curves_of({"names_a_center": True, "centers": {"a": 0.3}})
    assert line.at["a"] == 0.3 and line.distance() == "distance from the center (widths)"


def test_ten_parameters_are_judged_together():
    """Nine have room on the slide, and the one that fails is among them."""
    one = {"bias": 0.0, "spread_over_standard_error": 1.0, "coverage": 0.95, "passes": True}
    parameters = {f"p{k}": dict(one) for k in range(10)}
    parameters["p9"]["passes"] = False
    book, seen = slides.Book(), []
    book.add = lambda fig, title, caption: seen.append(caption)
    drawn, steps.panels.recovery = (
        steps.panels.recovery,
        lambda axes, sim, names: seen.append(names),
    )
    try:
        steps.slide_simulations(
            book, {"tables": {0: {"simulations": {"sets": 30, "parameters": parameters}}}}, 0, ""
        )
    finally:
        steps.panels.recovery = drawn
    names, caption = seen
    assert "p9" in names and len(names) == 9
    assert "The parameters in orange fail. Shown are 9 of 10 parameters." in caption


def test_the_caption_of_the_selection_names_an_exchange_of_terms(tmp_path):
    rows = [("model 0", 40.0, False), ("model 1", 0.0, False)]
    assert "terms of the one before" in figures.of_the_selection(tmp_path, rows, "model 1")[2]
    rows.append(("model 1 with 02.py in the place of 01.py", 3.0, True))
    said = figures.of_the_selection(tmp_path, rows, "model 1")[2]
    assert "terms of the one before" not in said and "Crosses are rejected terms." in said


def test_a_model_that_is_as_good_without_a_cause_needs_none():
    """Under a correlated noise the best set often holds a cause that is absent, also beside a term
    of the model that is needless itself."""
    row = {"in_the_model": False, "tested": False, "margin": 0.0, "state": "needed"}
    rows = {k: dict(row, name=k) for k in ("slope", "bow")}
    table = {"chi_square": 95.0, "degrees_of_freedom": 100, "whole": True, "close": 9.0}
    table |= {"rows": rows, "as_good": [{"keys": ["slope", "bow"]}, {"keys": ["bow"]}]}
    table["every_set"] = "fitted"
    alone = [dict(name="bow", falls_in_all=-1.0, criterion_falls=-1.0, chi_square_falls=3.0)]
    far = table | {"without_new": {"keys": [], "criterion": 12.0}}
    said = " ".join(compare._together_said(far, []))
    assert "slope and bow can be replaced" in said and "therefore called needed" not in said
    assert "Another set found within the limit is bow" in said
    assert "only together" in " ".join(compare._said(alone, far))
    # no limit is named where none is known
    unknown = " ".join(compare._together_said(far | {"limit_is_known": False}, []))
    assert "within the limit" not in unknown
    table["without_new"] = {"keys": [], "criterion": 8.0}
    said = " ".join(compare._together_said(table, []))
    assert "rises by 8.0, which is less than the limit of 9.0. None of them" in said
    ranked = " ".join(compare._together_said(table | {"every_set": "ranked"}, []))
    assert "rises by at most 8.0, which is less than the limit" in ranked
    assert "therefore called needed" in said and "can be replaced" not in said
    assert "only together" not in " ".join(compare._said(alone, table))
    # a term of the model is called needless where the best set without a cause does without it, and
    # not where a cause takes its place in the best set
    rows["tail"] = dict(row, name="tail", in_the_model=True, state="not needed")
    table["without_new"]["keys"] = ["tail"]
    assert "no longer needed" not in " ".join(compare._together_said(table, []))
    table["without_new"]["keys"] = []
    for state in ("needed", "not needed"):
        rows["tail"]["state"] = state
        said = " ".join(compare._together_said(table, []))
        assert "tail of the model is no longer needed" in said
    # and a cause that is not needed has no place that another one could take
    rows["step"] = dict(row, name="step", state="same", same_as="bow")
    assert "step" not in " ".join(compare._together_said(table, []))


def test_no_term_of_the_model_is_called_needless_while_an_effect_is_missing():
    """Causes that are present are then often left out of the best set, where others stand for a part
    of the missing effect."""
    row = {"in_the_model": False, "tested": False, "margin": 0.0}
    rows = {"slope": dict(row, name="slope", state="needed")}
    rows["tail"] = dict(row, name="tail", state="not needed", in_the_model=True)
    table = {"chi_square": 950.0, "degrees_of_freedom": 100, "whole": False, "leaves": 850.0}
    table |= {"rows": rows, "as_good": [{"keys": ["slope"]}], "every_set": None}
    said = " ".join(compare._together_said(table, []))
    assert "An effect is missing from the list" in said and "no longer needed" not in said
    said = " ".join(compare._together_said(table | {"whole": True, "chi_square": 95.0}, []))
    assert "tail of the model is no longer needed" in said


def test_a_set_with_a_lower_criterion_that_changes_the_model_is_named_with_the_rule():
    """The search charges 6 where a new cause takes the place of a term of the model."""
    row = {"in_the_model": False, "tested": False, "margin": None, "state": "not needed"}
    rows = {n: dict(row, name=n) for n in ("slope", "bow")}
    rows["tail"] = dict(row, name="tail", in_the_model=True)
    table = {"chi_square": 95.0, "degrees_of_freedom": 100, "whole": True, "leaves": 0.0}
    table |= {"close": 7.0, "rows": rows, "every_set": "fitted"}
    better = {"keys": ["slope", "bow"], "criterion": -3.3}
    # the set that was chosen is not on the list where a part of it does as well
    for listed in ([{"keys": [], "criterion": 0.0}, better], [better]):
        said = " ".join(compare._together_said(table | {"as_good": listed}, []))
        assert "set of slope and bow leaves out tail of the model and lowers B = χ²" in said
        assert "by 3.3. A set with a new cause and without a term of the present model is" in said
    better["criterion"] = 3.3
    said = " ".join(compare._together_said(table | {"as_good": [better]}, []))
    assert "leaves out" not in said


def test_the_method_page_has_the_rule_for_a_set_that_changes_the_model():
    page = Path(__file__).parents[1] / "docs/METHOD.md"
    if not page.is_file():
        pytest.skip("the page is in the public repository")
    rule = f"is taken only if its $B$ is lower by more than {compare.CLOSE:g}"
    assert rule in page.read_text(encoding="utf-8")


def test_causes_beside_a_missing_effect_are_not_said_to_act_together():
    """Two causes that are absent stood for a part of the missing effect."""
    row = {"in_the_model": False, "state": "needed"}
    table = {"rows": {k: dict(row, name=k) for k in ("slope", "bow")}}
    for whole in (True, False):
        said = compare._said([], table | {"whole": whole})[0]
        assert ("they act together" in said) is whole
        assert said.startswith("Alone, no candidate has a fit that converged")


def test_the_page_says_how_far_the_search_went_also_where_it_found_causes():
    """The sentence stood only where the best set held no new cause."""
    row = {"in_the_model": False, "tested": False, "margin": 0.0}
    rows = {"slope": dict(row, name="slope", state="needed")}
    rows["bow"] = dict(row, name="bow", state="not needed")
    table = {"chi_square": 95.0, "degrees_of_freedom": 100, "whole": True, "rows": rows}
    table["as_good"] = [{"keys": ["slope"]}]
    how = {
        "fitted": "All 4 sets of the causes were fitted.",
        "ranked": "All 4 sets of the causes were ranked at first order",
        None: "The search did not go through every set, so a better one may exist.",
    }
    for every, sentence in how.items():
        for state in ("needed", "not needed"):
            rows["slope"]["state"] = state
            assert sentence in compare._together_said(table | {"every_set": every}, [])[0]


def test_the_search_gives_the_distance_of_the_model_without_a_cause_from_its_best_set():
    """A present cause brings it far above the limit, and an absent one under a correlated noise does
    not."""
    x = np.linspace(-1.0, 1.0, 101)
    offered = [("b", straight("slope", 1)), ("c", straight("bow", 2))]
    for size, absent in ((0.0, True), (0.2, False)):
        noise = 0.01 * twin.drawn(np.random.default_rng([9, 22]), x, 0.8)
        curve = Record(x, 2.0 + size * x + noise, 0.01, {}, "a", correlation=0.8)
        first = Problem(
            [curve], lambda x, shared, own, design: own[0] + 0 * x, [], ["level"], [], [[2.0]]
        )
        out = smallest_set(first, [], first, fit(first), offered)
        assert (compare._without_causes(out) is not None) is absent
        assert compare.singled_out(out["rows"]["b"], out) is not absent


@pytest.mark.parametrize("seed", (22, 270))
def test_the_best_set_without_a_new_cause_can_leave_out_a_term_of_the_model(seed):
    """Under a declared correlation it can lie between the limit for independent samples and the
    higher one. The page gave the distance of the present model in its place."""
    x = np.linspace(-1.0, 1.0, 101)
    y = 2.0 + 0.01 * twin.drawn(np.random.default_rng([9, seed]), x, 0.8)
    level = Problem(
        [Record(x, y, 0.01, {}, "a", correlation=0.8)],
        lambda x, shared, own, design: own[0] + 0 * x,
        [],
        ["level"],
        [],
        [[2.0]],
    )
    wave = Mechanism(
        "wave",
        "a cause",
        "wave",
        0.0,
        lambda model, problem, n: lambda x, s, o, d: model(x, s[:n], o, d) + s[n] * np.cos(9 * x),
    )
    model = wave.extend(level, fit(level))
    offered = [("b", straight("slope", 1)), ("c", straight("bow", 2))]
    out = smallest_set(level, [wave], model, fit(model), offered)
    forms = {0: np.cos(9 * x), "b": x, "c": x**2}

    def criterion(keys) -> float:
        columns = np.column_stack([np.ones_like(x), *(forms[k] for k in keys)]) / 0.01
        rest = y / 0.01 - columns @ np.linalg.lstsq(columns, y / 0.01, rcond=None)[0]
        return float(rest @ rest) + (np.log(x.size) + 2.0) * len(keys)

    chosen = [k for k, v in out["rows"].items() if v["state"] == "needed"]
    least = min(((), (0,)), key=criterion)
    assert out["without_new"]["keys"] == list(least)
    assert abs(out["without_new"]["criterion"] - criterion(least) + criterion(chosen)) < 1e-3


def test_a_model_without_a_report_has_its_chi_square_on_the_slide():
    """The iteration that removes a term leaves the model before it without a report, and its slide
    gave a reduced chi square of zero."""
    x = np.linspace(0.0, 10.0, 101)
    y = np.exp(-x)
    run = {
        "residuals": {0: {"a": np.column_stack([x, y, y, 0 * x, 0 * x + 0.01])}},
        "tables": {},
        "fits": {
            0: {"chi_square": 370.9, "degrees_of_freedom": 398, "reduced_chi_square_sd": 0.07}
        },
        "settings": {},
        "units": {},
        "problem": {"abscissa": "time", "abscissa_unit": "ns"},
    }
    book, seen = slides.Book(), []
    book.add = lambda fig, title, caption: seen.append(caption)
    steps.slide_fit(book, run, 0, "")
    assert "is 0.93, while 1.00 ± 0.07 is expected" in seen[0]


def test_the_model_before_a_quick_fit_is_divided_by_its_own_degrees_of_freedom():
    """With twelve samples its reduced chi square depended on how many terms were tried."""
    row = {"terms": ["tail"], "model": 0, "known": None, "ended": True, "criterion_falls": 1.0}
    row |= {"values": {}, "chi_square_before": 64.4, "degrees_of_freedom_before": 11}
    row |= {"chi_square": 21.0, "degrees_of_freedom": 10}
    assert "| tail | 5.855 to 2.1 |" in turns.said_of([row])
    # a try that an earlier version has stored holds the degrees of freedom of the fit alone
    del row["degrees_of_freedom_before"]
    assert "| tail | 6.44 to 2.1 |" in turns.said_of([row])


def drawn_by(run: SimpleNamespace, stage: str, *of) -> tuple:
    """The axes and the caption of one slide of the log of iterations."""
    book, seen = turnlog.Book(SimpleNamespace(read={"problem": {}}, **vars(run))), []
    book.slides.add = lambda fig, title, caption: seen.append((fig.axes[0], caption))
    getattr(book, stage)(*of)
    return seen[0]


def test_only_a_negligible_term_is_gray_on_the_slide_of_the_relevance():
    """A term that shows in the residuals and moves no parameter was called negligible there."""
    row = {"own_moves": {}, "weighed_at": None}
    terms = [
        dict(row, term="slope", moves={"width": 0.07}, verdict="visible"),
        dict(row, term="ripple", moves={"width": 0.01}, verdict="negligible"),
    ]
    ax, caption = drawn_by(SimpleNamespace(matters={"terms": terms}), "relevance")
    circles = [q.get_color() for q in ax.lines if q.get_marker() == "o"]
    assert circles == [slides.BLUE, slides.GRAY]
    assert "visible in the residuals" in [q.get_text() for q in ax.texts]
    assert "Largest change of a shared parameter without each term" in caption
    assert "Gray circles: terms negligible for the shared parameters." in caption
    # where the model names its result, only these parameters are read
    both = {"ended": True, "moves": {"width": 0.02}, "own_moves": {}}
    asked = {"terms": terms, "targets": ["width"], "together": both}
    ax, caption = drawn_by(SimpleNamespace(matters=asked), "relevance")
    assert ax.get_xlabel() == "largest change (std. errors)"
    assert "Together these change them by at most" in caption
    assert "Largest change of width without each term" in caption
    assert "terms negligible for these parameters" in caption


def test_the_words_beside_a_change_of_the_experiment_name_the_fixed_values(tmp_path):
    """The uncertainty of a fixed value is added to the error before and after the change, so half
    the noise does not halve the error, and the words named the simulated data alone."""
    of_each = {"width": {"error": 1.0, "bar_of_theory_under_the_records": 0.0}}
    change = {
        "lever": "less noise",
        "error_over_that_under_the_records": 0.7,
        "words": "less noise",
    }
    change["with_the_working_model"] = {"known_parameters": of_each}
    table = {"model": "model 0", "proposals": {"for_the_experiment": [change]}}
    words = "the uncertainty of the fixed values"
    for bar in (0.0, 0.004):
        of_each["width"]["bar_of_theory_under_the_records"] = bar
        page = " ".join(details.next_figure_lines(table, True, tmp_path)).lower()
        report = " ".join(summary.changes_said(table))
        assert (page.count(words) == 2) is (words in report) is (bar > 0.0)


def test_the_changes_of_the_page_of_turn_say_that_known_values_are_counted():
    x = np.linspace(-1.0, 1.0, 101)
    y = 2.0 + 0.3 * x + 0.01 * np.random.default_rng(4).normal(size=x.size)
    problem = Problem(
        [Record(x, y, 0.01, {}, "a")], lambda q, s, o, d: o[0] + s[0] * q, ("slope",), ("level",),
        [0.3], lambda r: [2.0],
    )  # fmt: skip
    # a value of a term that the model does not hold yet is not in the numbers
    for known in ({}, {"wave": (0.05, 0.004)}, {"slope": (0.3, 0.002)}):
        rows, counted = turns.improvements(problem, fit(problem), known=known), "slope" in known
        assert rows and all(r["with_known_values"] is counted for r in rows)
        # the ratio of a value that is known better is the mean of the others
        better = [r for r in rows if r["kind"] == "characterization"]
        assert [turns.for_others(r) for r in better] == [True] * counted


def test_a_known_value_without_an_uncertainty_is_refused_by_its_name():
    good = {"slope": (0.021, 0.004)}
    assert turns.known_of(SimpleNamespace(KNOWN=good)) == good
    assert turns.known_of(SimpleNamespace()) == {}
    for wrong in (0.021, (0.021, 0.0), (0.021, -0.001), (0.021,), ("a", 1.0)):
        with pytest.raises(ValueError, match=r'KNOWN\["slope"\]'):
            turns.known_of(SimpleNamespace(KNOWN={"slope": wrong}))


def scanned(values, rise, failed=()) -> tuple:
    """The minimum that a scan of these values gives, and what the command says."""
    from twinfit.loop import minimum_of, profile_top

    rows = [
        {"x": x, "fall_of_the_criterion": None if x in failed else 1e4 - rise(x), "size": 0.1}
        | {"bar": 0.01, "how": "did not end" if x in failed else "ended", "ended": x not in failed}
        | {"shared": {"width": 2 * x}, "line": f"term = f({x})", "why_not": ""}
        for x in values
    ]
    out = {"rows": rows, "best": profile_top(rows, values, str)[0], "expression": "f(x)"}
    out |= {"minimum": minimum_of(rows, lambda v: f"term = f({v:.12g})"), "beside": []}
    return out["minimum"], details.scan_said(out, "a project")


def parabola(x: float) -> float:
    return ((x - 12.015) / 0.0157) ** 2


def test_a_scan_gives_the_minimum_only_where_its_steps_determine_it():
    """With values far from the minimum a parabola gave a position 14 standard errors away."""
    for step in (0.031, 0.02, 0.013, 0.001):
        for start in (12.0, 12.01, 12.0163):
            grid = [start + step * k for k in range(-90, 91)]
            found, said = scanned(grid, parabola)
            assert found["determined"] and found["x"] == 12.015, (step, start, found)
            assert found["within_one"] == pytest.approx((11.9993, 12.0307), abs=2e-4)
            assert "Next step: write `term = f(12.015)`" in said
            assert "width from 23.99" in said
    for grid, words in (
        ([1, 12.02, 50], "between 1 and 50 with smaller steps"),
        ([11.9, 12, 12.1], "between 11.9 and 12.1 with smaller steps, down to about 0.02 near"),
        # close values at the minimum with a wide gap beside them, on both sides or on one
        ([0.5, 12.014, 12.016, 12.018, 14], "between 0.5 and 14 with smaller steps"),
        ([10.387, 12.015, 12.016], "smallest at x = 12.015. Up to the end of the scan"),
        ([11.96, 11.98, 12, 12.02, 14], "between 11.98 and 14 with smaller steps"),
        ([11.98, 12, 12.02], "smallest at x = 12.02, the end of the scan. Extend the scan"),
        ([12.005, 12.01, 12.015, 12.02], "beyond x = 12.005 and 12.02."),
    ):
        found, said = scanned(grid, parabola)
        assert not found["determined"] and words in said, (grid, said)
        assert "Next step: write" not in said and "standard error of x" not in said
    # close values of a strong term are different fits, and equal ones are the same
    assert "the same fit" not in scanned([12.012, 12.014, 12.016], parabola)[1]
    assert "The term does not depend on x, or not between" in scanned([1, 2, 3], lambda x: 0.0)[1]


def test_a_scan_names_a_second_position_that_describes_the_curves_as_well():
    grid = [2 + 0.05 * k for k in range(41)]
    ripple = lambda x: min(((x - 3.36) / 0.04) ** 2, 0.2 + ((x - 2.6) / 0.03) ** 2)  # noqa: E731
    found, said = scanned(grid, ripple)
    assert found["why"] == "several" and found["others"] == [pytest.approx(2.6)]
    assert "and at x = 2.6 it is higher by less than 1" in said and "Next step: write" not in said


def test_a_scan_of_a_position_between_two_samples_says_that_the_fits_are_the_same():
    grid = [4.81 + 0.02 * k for k in range(25)]
    found, said = scanned(grid, lambda x: 0.0 if 5.0 < x < 5.1 else 40.0)
    assert found["why"] == "same" and "All values from x = 5.01 to 5.09 give the same fit" in said
    assert "Next step: write" not in said
    # the same values up to an end of the scan, and up to a fit that failed
    step = lambda x: 0.0 if 5.0 < x < 5.1 else 40.0  # noqa: E731
    assert "Extend it beyond x = 5.07." in scanned([4.99, 5.01, 5.03, 5.05, 5.07], step)[1]
    assert (
        "smallest at x = 5.01, the end of the scan." in scanned([5.01, 5.03, 5.05, 5.11], step)[1]
    )
    said = scanned([4.99, 5.01, 5.03, 5.05, 5.07, 5.12], step, (5.07,))[1]
    assert "no result at x = 5.07 (not converged)" in said


def test_a_scan_writes_a_wavelength_with_its_digits():
    grid = [993.4152 + 5e-5 * k for k in range(11)]
    found, said = scanned(grid, lambda x: ((x - 993.415441) / 4.8e-5) ** 2)
    assert found["x"] == 993.415441 and "smallest at x = 993.415441, the minimum" in said
    assert "| 993.41525 |" in said and "from 993.415393 to 993.415489" in said


def test_a_scan_is_not_interpolated_across_a_fit_that_failed():
    grid = [-3, -0.7, -0.2, 0, 0.2, 1.5]
    for failed in ((-0.7,), (-0.2,), (0.2,)):
        found, said = scanned(grid, lambda x: x * x, failed)
        assert found["why"] == "failed" and f"no result at x = {failed[0]} (not converged)" in said
        assert "Next step: write" not in said


def test_the_range_of_a_scan_follows_a_minimum_that_is_no_parabola():
    # a rise of 1 at half and at twice the position of the minimum
    grid = [0.1 * k for k in range(3, 31)]
    found, _ = scanned(grid, lambda x: np.log2(x) ** 2)
    assert found["determined"] and found["x"] == pytest.approx(1.0, abs=0.05)
    assert found["within_one"] == (pytest.approx(0.5, abs=0.02), pytest.approx(2.0, abs=0.05))


def test_an_error_near_its_target_is_no_sign_of_a_fit_that_is_not_linear():
    from twinfit import traces

    read = {"bias": 0.0, "scatter": 1.0}
    row = {"target": 1.0, "bar_of_the_fit": 1.9, "times": 4, "traces": 4, "by_the_law": 0.95}
    row |= {"sets": 50, "tolerance": 0.1, "standard_error": 0.1, "holds": False}
    words = {
        0.95: "meets the target",
        1.2: "is consistent with the target",
        1.5: "not linear enough",
    }
    for error, sentence in words.items():
        page = traces.page({"width": row | {"on_the_twin": read | {"error": error}}}, 1, [])
        assert [w in page for w in words.values()] == [w == sentence for w in words.values()]


def test_thin_states_the_correlation_of_the_samples_that_it_keeps(tmp_path, capsys):
    """One sample in three of a noise whose neighbors correlate by 0.6 correlates by 0.216. The
    copies stated 0.6, and their standard errors were 1.6 times too large."""
    from twinfit.__main__ import main, thin

    x = np.linspace(0.0, 1.0, 400)
    lines = '# correlated = 0.6\n[noise]\nfrom = "value"\nvalue = 0.01\ncorrelated = {}\n'
    one = '# correlated = 0.6\nnoise = {{ from = "value", value = 0.01, correlated = {} }}\n'
    asked = (
        ("0.6", 0.216, lines),
        ("true", True, lines),
        ("0.01", False, lines),
        ("0.6", 0.216, one),
    )
    for k, (given, kept, noise) in enumerate(asked):
        folder = tmp_path / f"stated_{k}"
        folder.mkdir()
        np.savetxt(folder / "1.csv", np.column_stack([x, x]), delimiter=",", header="t,y")
        (folder / "description.toml").write_text(
            noise.format(given) + '\n[[trace]]\nfile = "1.csv"\n'
        )
        copies = thin(folder, 3)
        assert len(copies) == 3
        for copy in copies:
            read = tomllib.loads((copy / "description.toml").read_text())["noise"]["correlated"]
            assert read is kept if isinstance(kept, bool) else read == pytest.approx(kept)
    for every, words in (
        ("4", "states the correlation of its own neighbors, 0.13."),
        ("20", "takes"),
    ):
        assert main(["thin", str(tmp_path / "stated_0"), every]) == 0
        assert f"Its description {words}" in capsys.readouterr().out


def test_the_tables_of_matrix_name_a_correlation_that_they_do_not_count():
    from twinfit.loop import matrix_page

    out = {"folder": "p", "beside": [], "readings": {}, "noise": {"skewed": 0.0, "tails": 0.0}}
    said = [matrix_page(out | {"correlation": phi}) for phi in (0.0, 0.6)]
    words = (
        "with up to 0.60 between neighboring samples. The tables take the samples as independent"
    )
    assert [words in page for page in said] == [False, True]


def test_a_term_that_needs_a_center_is_refused_by_the_name_of_its_file():
    x = np.linspace(0.0, 1.0, 50)
    curve = Record(x, 2.0 * x, 0.01, {}, "a line")
    problem = Problem([curve], lambda x, s, own, design: s[0] * x, ["slope"], [], [1.0], [[]])
    asked = [("candidates/01/b.py", mechanisms.periodic(0.2), "a ripple", False)]
    with pytest.raises(ValueError, match=r"^b\.py: a periodic term is placed about the center"):
        compare.compare(problem, fit(problem), asked)


def test_a_slide_without_room_for_all_its_rows_says_so():
    """The rows with the largest change stay, so the negligible terms are the ones that are cut."""
    row = {"own_moves": {}, "weighed_at": None}
    terms = [dict(row, term=f"t{k}", moves={"width": 1.0 + k}, verdict="needed") for k in range(9)]
    terms.append(dict(row, term="fine", moves={"width": 0.01}, verdict="negligible"))
    both = {"ended": True, "moves": {"width": 0.01}, "own_moves": {}}
    run = SimpleNamespace(matters={"terms": terms, "together": both})
    _, caption = drawn_by(run, "relevance")
    assert "Gray circles" not in caption and "Together these" not in caption
    assert "The negligible terms together change them by at most" in caption
    assert caption.endswith("Shown: nine of ten terms.")
    assert steps.part_of(9, 9, "terms") == ""


def test_a_margin_of_zero_has_no_bar_on_the_slide_of_the_best_set():
    """The bar was the rise of chi square where the fit without a cause had not ended."""
    row = {"in_the_model": False, "state": "needed", "tested": True, "value": 1.0, "bar": 0.1}
    row |= {"name": "tail", "margin": 0.0, "chi_square_rises": 47.2}
    table = {"rows": {"a": row | {"rises_in_the_whole_table": None}}, "close": 8.6, "whole": True}
    table |= {"chi_square": 95.0, "degrees_of_freedom": 100}
    run = SimpleNamespace(candidates=lambda turn: {"together": table})
    ax, _ = drawn_by(run, "together", 1)
    assert [q.get_width() for q in ax.patches] == [0.0]
    assert any("no convergence without it" in q.get_text() for q in ax.texts)
    table["rows"]["a"]["rises_in_the_whole_table"] = 47.2
    ax, _ = drawn_by(run, "together", 1)
    assert any("as good without it" in q.get_text() for q in ax.texts)


def test_the_final_model_alone_is_green_in_the_selection(tmp_path, monkeypatch):
    """A term that is kept on demand leaves an earlier model with a lower criterion, and this one was
    green too."""
    seen = []
    monkeypatch.setattr(figures.Figure, "lines", lambda self, *said: seen.append(self.fig) or [])
    rows = [
        ("model 0", 400.0, False),
        ("model 1: tail", -30.0, False),
        ("model 2: a step", 0.0, False),
    ]
    figures.of_the_selection(tmp_path, rows, "model 2")
    marks = [q.get_color() for q in seen[0].axes[0].lines if q.get_marker() == "o"]
    assert [q == slides.GREEN for q in marks] == [False, False, True]


def straight(name: str, power: int) -> Mechanism:
    """A cause of the form of a power of the abscissa."""

    def wrap(model, problem, n):
        return lambda x, s, o, d: model(x, s[:n], o, d) + s[n] * x**power

    return Mechanism(name, "a cause", name, 0.0, wrap)


def test_the_slides_judge_a_model_as_its_report_does():
    """A chi square that is too high, or a deviation without a place, can come from the model or from
    the noise. The last slide said that such a model describes the data, or that a term is missing."""
    table = {"chi_square": 1030.0, "degrees_of_freedom": 1000, "reduced_chi_square_sd": 0.045}
    table["where"] = {"largest_excess_on_the_twin": 3.0, "answers": []}
    assert summary.incomplete_part(table) is None
    assert summary.incomplete_part(table | {"chi_square": 1200.0}) == "either"
    assert summary.incomplete_part(table | {"chi_square": 800.0}) == "noise"
    seen = {"question": "seen by", "answer": "a loss", "excess": 20.0, "beyond_the_twin": True}
    table["where"] = {"largest_excess_on_the_twin": 3.0, "answers": [seen]}
    assert summary.incomplete_part(table) == "either"
    table["where"]["answers"] = [dict(seen, question="where", answer="the core")]
    assert summary.incomplete_part(table) == "model"


def test_a_uniform_noise_has_no_heavy_tails():
    """The statistic reads the kurtosis without its sign, as the rounding of a digitizer lowers it."""
    x, rng = np.linspace(-10.0, 10.0, 3001), np.random.default_rng(5)
    curve = Record(x, 1.0 + 0.01 * np.sqrt(12.0) * (rng.random(x.size) - 0.5), 0.01, {}, "a")
    problem = Problem(
        [curve], lambda x, shared, own, design: own[0] + 0 * x, [], ["b"], [], [[1.0]]
    )
    result = fit(problem)
    report = where(problem, result, sets=30)
    seen = summary.found({"where": report})
    assert seen["noises"]["tails of the noise"] > seen["line"]
    said, _ = summary.deviation_said(problem, result, seen, 0.0, False, {})
    assert "tails that differ from those of a normal distribution" in said and "heavy" not in said
