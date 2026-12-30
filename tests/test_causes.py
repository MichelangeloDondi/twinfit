"""Tests of the search over sets of causes, on curves whose causes are known.

python -m pip install pytest
python -m pytest tests
"""

import importlib.util
import json
import sys
from dataclasses import replace
from itertools import permutations
from pathlib import Path

import numpy as np
import pytest

from twinfit.fit import fit
from twinfit.mechanisms import Mechanism
from twinfit.problem import Problem, Record
from twinfit.together import close, smallest_set

X = np.linspace(-1.0, 1.0, 41)
U, V = X, X**2 - np.mean(X**2)
NOISE = 0.01


def shape(name, z):
    """A cause that adds the shape z times its size to the curve."""
    return Mechanism(
        name,
        "a shape",
        f"size of {name}",
        0.05,
        lambda model, problem, n: (
            lambda x, shared, own, design: model(x, shared[:n], own, design) + float(shared[n]) * z
        ),
        lower=0.0,
        upper=2.0,
    )


def told(target, causes, seed=0):
    """What the search says of a curve, for every order in which the causes are offered: those
    needed, and the groups of which one is needed."""
    y = 2.0 + target + np.random.default_rng(seed).normal(0.0, NOISE, X.size)
    base = Problem(
        [Record(X, y, np.full(X.size, NOISE), {}, "curve")],
        lambda x, shared, own, design: own[0] + 0.0 * x,
        (),
        ("level",),
        [],
        lambda record: [2.0],
    )
    result, answers = fit(base), []
    for order in permutations(causes):
        out = smallest_set(
            base, [], base, result, [(name, shape(name, causes[name])) for name in order]
        )
        needed = {
            k
            for k, row in out["rows"].items()
            if row["state"] == "needed" and (row.get("margin") or 0.0) > out["close"]
        }
        answers.append(
            (
                frozenset(needed),
                frozenset(frozenset(group["keys"]) for group in out["one_of"]),
                out["whole"],
            )
        )
    assert len(set(answers)) == 1, "the answer changes with the order of the causes"
    return answers[0]


@pytest.mark.parametrize("seed", range(5))
def test_two_causes_that_do_the_same_are_one_group(seed):
    needed, groups, whole = told(0.4 * U, {"a": U, "b": U}, seed)
    assert whole and not needed and groups == {frozenset("ab")}


@pytest.mark.parametrize("seed", range(5))
def test_causes_of_different_shapes_are_each_needed(seed):
    needed, groups, whole = told(0.4 * U + 0.3 * V, {"a": U, "b": V, "c": U * V}, seed)
    assert whole and needed == {"a", "b"} and not groups


@pytest.mark.parametrize("seed", range(5))
def test_one_cause_that_does_what_two_others_do_together_gives_two_groups(seed):
    needed, groups, whole = told(0.4 * (U + V), {"a": U + V, "b": U, "c": V}, seed)
    assert whole and not needed and groups == {frozenset("ab"), frozenset("ac")}


@pytest.mark.parametrize("seed", range(5))
def test_a_right_model_needs_no_cause(seed):
    needed, groups, whole = told(0.0 * U, {"a": U, "b": V}, seed)
    assert whole and not needed and not groups


def test_where_the_right_cause_is_not_offered_something_is_missing():
    needed, groups, whole = told(0.4 * U + 0.3 * V, {"a": U, "c": U * V})
    assert not whole and not groups


def test_a_cause_that_acts_only_through_another_is_found_with_it():
    """Neither of the two changes a curve alone: the slope is their product."""
    rng = np.random.default_rng(796)
    records = [
        Record(
            X,
            k + 0.3 * X + rng.normal(0.0, NOISE, X.size),
            np.full(X.size, NOISE),
            {},
            f"curve {k}",
        )
        for k in range(3)
    ]
    base = Problem(
        records,
        lambda x, shared, own, design: own[0] + design.get("a", 0.0) * design.get("b", 0.0) * x,
        (),
        ("level",),
        [],
        lambda record: [float(np.mean(record.y))],
    )

    def factor(name):
        return Mechanism(
            name,
            "a factor",
            f"size of {name}",
            0.3,
            lambda model, problem, n: (
                lambda x, shared, own, design: model(
                    x, shared[:n], own, {**design, name: float(shared[n])}
                )
            ),
            lower=0.0,
            upper=1.0,
        )

    out = smallest_set(base, [], base, fit(base), [("a", factor("a")), ("b", factor("b"))])
    assert out["whole"] and {k for k, row in out["rows"].items() if row["state"] == "needed"} == {
        "a",
        "b",
    }


def test_the_distance_between_two_sets_grows_with_the_number_of_causes():
    assert close(1) == 6.0 and close(20) == pytest.approx(10.83, abs=0.01)


def of_the_repository(*parts):
    """A program of the public repository as a module."""
    path = Path(__file__).resolve().parents[1].joinpath(*parts)
    if not path.is_file():
        pytest.skip("the program is in the public repository")
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_the_example_with_two_causes_gives_its_three_answers(tmp_path, monkeypatch):
    example = of_the_repository("examples", "two-causes", "two_causes.py")
    monkeypatch.setattr(example, "RUNS", tmp_path)
    monkeypatch.setenv(
        "PYTHONPATH", str(Path(sys.modules["twinfit"].__file__).resolve().parents[1])
    )
    example.run()
    page = {
        name: (tmp_path / name / "turns" / "page.md").read_text()
        for name in ("one-density", "three-densities", "without-collisions")
    }
    assert (
        "One of collisions between the atoms and a foreign gas in the cell is "
        "needed" in page["one-density"]
    )
    assert (
        "Collisions between the atoms and a foreign gas in the cell are needed: without any one of them "
        "no set" in page["three-densities"]
    )
    assert "An effect is missing from the list" in page["without-collisions"]
    # the page of the example quotes them word for word
    of_the_example = Path(example.__file__).with_name("README.md").read_text(encoding="utf-8")
    quoted = [line[2:] for line in of_the_example.splitlines() if line.startswith("> ")]
    assert quoted and all(any(q in said for said in page.values()) for q in quoted), quoted
    # its noise has a stated size, so what is left is no question of the noise
    assert not any("neighboring samples correlate" in said for said in page.values())


def test_the_counts_of_the_page_are_those_of_the_answers():
    """docs/CAUSES.md: 965 effects shown, 775 named alone, 144 in a group and 46 neither,
    and what is said with one cause left off, counted again from the answer for each spectrum."""
    import importlib.util
    import json

    home = Path(__file__).resolve().parents[1]
    if not (home / "validation" / "causes" / "answers.json").is_file():
        pytest.skip("the answers are in the public repository")
    spec = importlib.util.spec_from_file_location(
        "count_of_the_causes", home / "validation" / "causes" / "count.py"
    )
    count = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(count)
    got, held = (
        count.counted(json.loads((count.HERE / "answers.json").read_text())),
        json.loads(count.FIGURE.read_text()),
    )
    assert got["on the list"] == held["on the list"] and got["off the list"] == held["off the list"]
    seen = got["the sums of neighboring residuals"]
    assert seen == held["the sums of neighboring residuals"]
    wrong, warned = (
        sum(c[k] for c in seen["one spectrum"].values()) for k in ("wrong names", "with a warning")
    )
    page = (home / "docs" / "CAUSES.md").read_text(encoding="utf-8")
    assert f"warns in {warned} of the {wrong} fits with a wrong name" in page
    assert [
        sum(c[k] for c in got["on the list"].values())
        for k in (
            "effects that the spectrum shows",
            "named alone",
            "one of a group",
            "absent effect named",
        )
    ] == [965, 775, 144, 0]
    single, joint = (
        got["off the list"]["one spectrum"],
        [
            got["off the list"][k]
            for k in ("five equal spectra", "twenty spectra at four temperatures")
        ],
    )
    off, wrongly = (
        [sum(c[k] for c in single.values()), sum(c[k] for j in joint for c in j.values())]
        for k in ("fits", "names a wrong effect")
    )
    for file, spectra in (("README.md", "spectra"), ("docs/LIMITS.md", "simulated spectra")):
        said = f"a wrong one was named in {wrongly[0]} of {off[0]} {spectra} and in {wrongly[1]} of {off[1]} joint fits"
        assert said in (home / file).read_text(encoding="utf-8"), said
    assert [single[n]["fits"] for n in single] == [36] * 4 and [
        sum(j[n]["fits"] for j in joint) for n in single
    ] == [12] * 4
    assert [single[n]["says that an effect is missing"] for n in ("0.0001", "1")] == [33, 0] and [
        sum(j[n]["says that an effect is missing"] for j in joint) for n in ("0.0001", "1")
    ] == [12, 0]
    assert [single[n]["names a wrong effect"] for n in ("0.01", "0.1", "1")] == [16, 18, 5] and [
        sum(j[n]["names a wrong effect"] for j in joint) for n in ("0.01", "0.1", "1")
    ] == [8, 4, 1]
    page = (home / "docs" / "CAUSES.md").read_text(encoding="utf-8")
    assert (
        "in 33 of the 36 single spectra and in all twelve joint fits" in page
        and "16 and 18 of the 36 single spectra and eight and four of the twelve joint fits" in page
    )


def test_the_page_says_where_the_fit_without_a_cause_did_not_end():
    """A cause whose test has no answer is not named, and the page gives the reason."""
    from twinfit.compare import _together_said

    row = {"state": "needed", "in_the_model": False, "tested": True}
    rows = {
        k: dict(row, name=k, margin=m, rises_in_the_whole_table=r)
        for k, m, r in (("first", 40.0, 40.0), ("second", 0.0, None), ("third", 2.0, 2.0))
    }
    group = {"keys": ["fourth", "fifth"], "margin": 30.0, "rises_in_the_whole_table": None}
    rows |= {k: {"name": k, "state": "not needed", "in_the_model": False} for k in group["keys"]}
    table = {"chi_square": 100.0, "degrees_of_freedom": 100, "whole": True, "close": 9.0}
    table["every_set"] = "fitted"
    said = "\n".join(_together_said(table | {"rows": rows, "one_of_refused": [group]}, []))
    assert "first is needed: without it no set" in said
    ranked = table | {"rows": rows, "every_set": "ranked"}
    assert "first is needed: without it no fitted set" in "\n".join(_together_said(ranked, []))
    assert "the fit of all the other causes without it did not converge" in said
    assert "so this group is not called needed" in said and "nearly as well" not in said


def test_an_exchange_is_named_only_where_the_set_without_both_does_not_do_better():
    """A straight line and a parabola can replace each other beside a third cause that is a mixture
    of both. Alone they have different effects, so the page speaks of an exchange in the best set. Of
    two weak effects neither may be needed, and then there is no place to exchange."""
    from twinfit.compare import _together_said

    row = {"in_the_model": False, "tested": False, "margin": None}
    rows = {k: dict(row, name=k, state="needed") for k in ("slope", "skewed slope")}
    rows["bow"] = dict(row, name="bow", state="same", same_as="slope")
    table = {"chi_square": 100.0, "degrees_of_freedom": 100, "whole": True, "close": 9.0}
    exchange = "In the best set bow can take the place of slope, and the curves do not distinguish"
    for beside in ([], ["skewed slope"]):
        here = {k: v for k, v in rows.items() if k in ("slope", "bow", *beside)}
        best, other, without = ({"keys": [*k, *beside]} for k in (["slope"], ["bow"], []))
        said = "\n".join(_together_said(table | {"rows": here, "as_good": [best, other]}, []))
        assert exchange in said and "same effect" not in said
        said = "\n".join(_together_said(table | {"rows": here, "as_good": [best, without]}, []))
        assert exchange not in said


@pytest.mark.parametrize("seed", range(4))
def test_an_absent_cause_that_equals_several_present_ones_is_not_named(seed):
    """Five causes are present, and a sixth, absent one has the form of their sum. It is the
    smaller set and stands in every set that the search finds best, and the five describe the
    curve as well: neither it nor any of them is named. Where half of its form is its own and
    it is present alone, it is named."""
    x = (np.arange(256) + 0.5) / 256
    waves = np.cos(np.pi * x[:, None] * np.arange(1, 7)) * np.sqrt(2.0 / 256)
    total = waves[:, :5].sum(axis=1) / np.sqrt(5.0)
    noise = np.random.default_rng(seed).normal(0.0, 0.1, 256)
    for own, truth, right in (
        (0.0, waves[:, :5].sum(axis=1), set()),
        (1.0, 2.2 * (total + waves[:, 5]) / np.sqrt(2.0), {"sixth"}),
    ):
        sixth = (total + own * waves[:, 5]) / np.sqrt(1.0 + own**2)
        shapes = {**{f"wave {k}": waves[:, k] for k in range(5)}, "sixth": sixth}
        base = Problem(
            [Record(x, 2.0 + truth + noise, 0.1)],
            lambda x, shared, own, design: own[0] + 0.0 * x,
            (),
            ("level",),
            [],
            lambda record: [2.0],
        )
        causes = [(name, replace(shape(name, z), upper=8.0)) for name, z in shapes.items()]
        out = smallest_set(base, [], base, fit(base), causes)
        named = {k for k, r in out["rows"].items() if (r.get("margin") or 0.0) > out["close"]}
        assert out["whole"] and named == right
        if not own and out["rows"]["sixth"]["state"] == "needed":
            assert out["rows"]["sixth"]["rises_in_the_whole_table"] < 0.1


def test_the_two_tests_of_a_cause_name_an_absent_one_as_rarely_as_the_page_says():
    """docs/CAUSES.md: the limit for twenty causes, the 1.7% in which the second test names an
    absent one whether the causes overlap or not, and the look-alike that the first test names."""
    import importlib.util

    home = Path(__file__).resolve().parents[1]
    if not (home / "validation" / "causes" / "limit.py").is_file():
        pytest.skip("the program is in the public repository")
    spec = importlib.util.spec_from_file_location(
        "limit_of_the_causes", home / "validation" / "causes" / "limit.py"
    )
    limit = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(limit)
    assert abs(limit.limit(20) - close(20)) < 1e-9 and abs(limit.limit(6) - close(6)) < 1e-9
    sizes, page = [1.5] * 4 + [0.0] * 16, (home / "docs" / "CAUSES.md").read_text(encoding="utf-8")
    for columns in (limit.waves(20), limit.overlapping(20)):
        share, error = limit.second_test(columns, sizes, 100000)
        assert abs(share - 0.0167) < 5 * error < 0.0025 and share < 2 * limit.LEVEL
    first, both = limit.look_alike(4000)
    assert abs(first - 0.83) < 0.04 and both == 0.0
    assert "in 1.7% of the simulations" in page and "in 83% of the simulations" in page


@pytest.mark.parametrize("rho", (0.0, 0.8))
def test_the_page_warns_where_neighboring_samples_share_their_noise(rho):
    """The limit for a name holds for samples with independent noise."""
    from twinfit.compare import _together_said

    x = np.linspace(-1.0, 1.0, 400)
    noise = np.random.default_rng(802).normal(size=x.size)
    for i in range(1, x.size):
        noise[i] = rho * noise[i - 1] + (1.0 - rho**2) ** 0.5 * noise[i]
    base = Problem(
        [Record(x, 1.0 + 0.3 * x + NOISE * noise, NOISE)],
        lambda x, shared, own, design: own[0] + 0.0 * x,
        (),
        ("level",),
        [],
        lambda record: [1.0],
    )
    offered = [("a", shape("slope", x)), ("b", shape("wave", np.cos(9.0 * x)))]
    out = smallest_set(base, [], base, fit(base), offered)
    said = "\n".join(_together_said(out, []))
    assert "slope is needed: without it no set" in said
    assert ("neighboring samples correlate at 0." in said) == (rho > 0.0)
    assert ("python -m twinfit thin DIR" in said) == (rho > 0.0)


def test_a_shared_noise_that_was_read_too_small_is_named_beside_the_missing_effect():
    """Read from neighboring samples that share it, the noise comes out too small, and the right set
    leaves something. The page then names both possibilities."""
    from twinfit.compare import _together_said

    x = np.linspace(-1.0, 1.0, 400)
    noise = np.random.default_rng(803).normal(size=x.size)
    for i in range(1, x.size):
        noise[i] = 0.8 * noise[i - 1] + 0.6 * noise[i]
    base = Problem(
        [Record(x, 1.0 + 0.3 * x + NOISE * noise, 0.45 * NOISE)],
        lambda x, shared, own, design: own[0] + 0.0 * x,
        (),
        ("level",),
        [],
        lambda record: [1.0],
    )
    out = smallest_set(base, [], base, fit(base), [("a", shape("slope", x))])
    said = "\n".join(_together_said(out, []))
    assert not out["whole"] and "An effect is missing from the list" in said
    assert "Such a noise also correlates where the curve is flat" in said and "thin" not in said


def test_a_turn_on_other_curves_finds_its_margins_again(tmp_path, monkeypatch):
    """What a turn keeps holds for its curves. With other curves in the same files a turn gives the
    margins that it gives in a fresh folder."""
    from twinfit.__main__ import main

    example = of_the_repository("examples", "two-causes", "two_causes.py")
    monkeypatch.setattr(example, "RUNS", tmp_path)
    densities, offered = example.PLANS["three-densities"], ("collisions", "gas", "laser")

    def tested(folder, seed):
        home = example.write(folder, densities, offered, seed)
        main(["turn", str(home), "--alone"])
        return json.loads((home / "turns" / "together.json").read_text())[0]["tested"][0]

    first = tested("used", 4)
    monkeypatch.setattr(example, "GAS", 0.04)
    after, fresh = tested("used", 11), tested("fresh", 11)
    assert after["set"] == fresh["set"] == first["set"]
    # a fit ends where a further step promises less than a tenth of chi square
    assert after["margins"] == pytest.approx(fresh["margins"], rel=1e-3, abs=0.2)
    assert after["margins"] != pytest.approx(first["margins"], rel=1e-3)


def test_a_weak_slow_noise_is_seen_in_the_sums_of_neighboring_residuals():
    """It correlates two neighbors at 0.15 alone. The page warns on repeated curves, on a line in a
    wide scan and on five scans that share it, and keeps silent on independent samples."""
    correlated = of_the_repository("validation", "causes", "correlated.py")
    for curves, draws in (("5", 6), ("line", 6), ("lines", 3)):
        slow = [correlated.named("slow", 1, curves, s) for s in range(draws)]
        assert all(warned for _, _, warned, _, _ in slow), curves
        # what passes the higher limit was named before
        assert all(still <= wrong and kept <= right for wrong, right, _, still, kept in slow)
        assert sum(row[4] for row in slow) < sum(row[1] for row in slow)
        assert not any(correlated.named("0", 1, curves, s)[2] for s in range(draws)), curves


def test_the_page_says_which_causes_pass_the_higher_limit():
    """With a shared noise the limit grows with the variance of the sums of neighboring residuals."""
    from twinfit.compare import _together_said

    correlated = of_the_repository("validation", "causes", "correlated.py")
    x = np.linspace(-1.0, 1.0, 400)
    records = [
        Record(x, 1.0 + 0.3 * x + NOISE * correlated.shared(400, "slow", s), NOISE, {}, f"run {s}")
        for s in range(4)
    ]
    base = Problem(
        records,
        lambda x, shared, own, design: own[0] + 0.0 * x,
        (),
        ("level",),
        [],
        lambda r: [1.0],
    )
    out = smallest_set(base, [], base, fit(base), [("a", shape("slope", x))])
    said = "\n".join(_together_said(out, []))
    assert out["whole"] and out["noise_ratio"] > 1.5
    assert "times the variance of independent samples" in said and "correlate at" not in said
    assert "every answer above passes it" in said
    # the same answer with a margin between the two limits
    out["rows"]["a"]["margin"] = 1.2 * out["close"]
    said = "\n".join(_together_said(out, []))
    assert "Without slope the model does not" in said and "and slope does not pass it" in said


def test_a_disturbance_that_is_the_same_in_every_curve_is_read_over_all_of_them():
    """Weak in each curve it adds up over the curves. The page says so, and raises its limit more
    than for a noise of the same size that is new in each curve."""
    correlated = of_the_repository("validation", "causes", "correlated.py")
    x = np.linspace(-1.0, 1.0, 600)
    slow = correlated.noise(600, 0.97, 5)
    found = {}
    for same in (True, False):
        white = [np.random.default_rng(90 + s).normal(size=600) for s in range(6)]
        added = [slow if same else correlated.noise(600, 0.97, 40 + s) for s in range(6)]
        records = [
            Record(x, 1.0 + 0.3 * x + NOISE * (0.944 * w + 0.33 * a), NOISE, {}, f"run {s}")
            for s, (w, a) in enumerate(zip(white, added))
        ]
        base = Problem(
            records, lambda x, shared, own, design: own[0] + 0 * x, (), ("l",), [], lambda r: [1.0]
        )
        out = smallest_set(base, [], base, fit(base), [("a", shape("slope", x))])
        assert out["whole"]
        found[same] = out["noise_ratio"], out["of_the_noise"]
    assert found[True][0] > 1.5 * found[False][0]
    assert "of all the curves together" in found[True][1]
    assert "A disturbance that is the same in every curve" in found[True][1]
    assert "the same in every curve" not in found[False][1]


def test_a_noise_that_neighbors_share_names_an_absent_cause_as_often_as_the_page_says():
    """The counts of docs/figures/correlated.json, which docs/CAUSES.md quotes."""
    correlated = of_the_repository("validation", "causes", "correlated.py")
    docs = Path(__file__).resolve().parents[1] / "docs"
    page = (docs / "CAUSES.md").read_text(encoding="utf-8")
    counted = {
        (r["noise"], r["one sample in"], r["curves"]): r
        for r in json.loads((docs / "figures" / "correlated.json").read_text())["cases"]
    }
    for (kind, keep, curves), wide in {
        ("0.9", 1, "1"): 0.19,
        ("0.8", 10, "1"): 0.06,
        ("slow", 1, "line"): 0.24,
    }.items():
        found = [correlated.named(kind, keep, curves, s) for s in range(36)]
        row = counted[kind, keep, curves]
        for k, field in ((0, "an absent cause named"), (3, "still named at the higher limit")):
            assert abs(np.mean([f[k] for f in found]) - row[field] / row["draws"]) < wide
    row = counted["slow", 1, "line"]
    low, high = (
        100 * row[k] / row["draws"]
        for k in ("still named at the higher limit", "an absent cause named")
    )
    assert f"leads to a wrong name in {high:.0f}% of the simulations" in page
    assert f"passes the higher limit in {low:.1f}% of those with one scan" in page


def test_the_page_quotes_the_random_problems_and_their_rows_are_made_again():
    """validation/causes/search.jsonl, in which every set of causes was fitted beside the search."""
    search = of_the_repository("validation", "causes", "search.py")
    stored = search.rows()
    of = search.counts(list(stored.values()))
    page = (search.ROWS.parents[2] / "docs" / "CAUSES.md").read_text(encoding="utf-8")
    assert of["the best set found"] == of["problems"] == 4000
    assert "In 4000 random problems" in page and "the best set in all 4000 problems" in page
    assert of["problems with an absent cause called needed"] == 0
    named = of["present causes called needed"]
    assert f"Of the {of['present causes']} present causes {named} are called needed" in page
    for kind in search.KINDS:
        for number in (0, 400, 800):
            made, kept = search.solved(kind, number), stored[(kind, number)]
            above = [r.pop("above the best") for r in (made, kept)]
            assert made == kept and abs(above[0] - above[1]) < 0.05


def test_a_researcher_compares_causes_with_term_files_alone(tmp_path, monkeypatch, capsys):
    """The command of the tutorial, with candidates that name no effect and with no notes."""
    from twinfit.__main__ import main

    example = of_the_repository("examples", "two-causes", "two_causes.py")
    monkeypatch.setattr(example, "RUNS", tmp_path)
    home = example.write(
        "plain", example.PLANS["three-densities"], ("collisions", "gas", "laser"), 4
    )
    for file in (home / "candidates" / "01").glob("*.py"):
        lines = file.read_text(encoding="utf-8").splitlines(keepends=True)
        file.write_text("".join(q for q in lines if not q.startswith("effect =")), encoding="utf-8")
    for file in (home / "notes").glob("*.toml"):
        file.unlink()
    assert main(["turn", str(home), "--alone"]) == 0
    said = capsys.readouterr().out
    assert "REFUSED" not in said and "needed" in said
    term = sorted((home / "candidates" / "01").glob("*.py"))[0]
    assert main(["try", str(home), str(term)]) == 1 and "REFUSED" in capsys.readouterr().out
    assert main(["try", str(home), str(term), "--alone"]) == 0
    assert "REFUSED" not in capsys.readouterr().out
    assert "of_a_deviation" in json.loads((home / "turns" / "tries.json").read_text())[-1]


def test_the_statistics_of_a_better_model_do_not_prove_a_further_effect(
    tmp_path, monkeypatch, capsys
):
    """A slope is the whole truth, and the present model is a level, on whose simulations a statistic
    of the value is constant. The page said that a further effect is missing."""
    from twinfit.compare import still_beyond

    x = np.linspace(-1.0, 1.0, 201)
    y = 2.0 + 0.1 * x + 0.01 * np.random.default_rng(5).normal(size=x.size)
    line = Problem(
        [Record(x, y, 0.01)],
        lambda x, shared, own, design: own[0] + shared[0] * x,
        ("slope",),
        ("level",),
        [0.0],
        lambda record: [2.0],
    )
    got = fit(line)
    from twinfit.where import _read

    seen, _ = _read(line, got)
    key = max((k for k in seen if k[0] == "seen by"), key=lambda k: abs(seen[k]))
    constant = {"median": 0.0, "95th percentile": 0.0}
    answer = {"question": key[0], "answer": key[1], "on_the_twin": constant}
    report = {"answers": [answer], "largest_excess_on_the_twin": 3.0}
    assert abs(seen[key]) > 0.0 and still_beyond(line, got, report) == []
    answer["on_the_twin"] = {"median": 0.0, "95th percentile": 1e-3 * abs(seen[key])}
    assert len(still_beyond(line, got, report)) == (seen[key] > 0.0)


def test_a_share_is_given_only_of_a_deviation_above_the_noise():
    """Of a right and of a wrong candidate the page said that they remove 100% of the deviation,
    where chi square lay within its standard deviation of the degrees of freedom."""
    from twinfit.compare import part_taken

    x = np.linspace(-1.0, 1.0, 401)
    for size, clear in ((0.002, False), (0.05, True)):
        y = 1.0 + size * x + 0.01 * np.random.default_rng(7).normal(size=x.size)
        level = Problem(
            [Record(x, y, 0.01)],
            lambda x, s, o, d: o[0] + 0.0 * x,
            (),
            ("level",),
            [],
            lambda r: [1.0],
        )
        line = Problem(
            [Record(x, y, 0.01)],
            lambda x, s, o, d: o[0] + s[0] * x,
            ("slope",),
            ("level",),
            [0.0],
            lambda r: [1.0],
        )
        assert part_taken(fit(level), fit(line), line)["of_a_deviation"] == clear
