"""Tests of the search over sets of causes, on curves whose causes are known.

python -m pip install pytest
python -m pytest tests
"""

import importlib.util
import json
import re
import sys
from dataclasses import replace
from itertools import permutations
from pathlib import Path

import numpy as np
import pytest
import twinfit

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
        for name in ("one-density", "three-densities", "without-self-broadening")
    }
    assert "One of self-broadening and broadening by a foreign gas is needed" in page["one-density"]
    assert (
        "Self-broadening and broadening by a foreign gas are needed: without any one of them "
        "no set" in page["three-densities"]
    )
    assert "An effect is missing from the list" in page["without-self-broadening"]
    # the page of the example quotes them word for word
    of_the_example = Path(example.__file__).with_name("README.md").read_text(encoding="utf-8")
    first_part = of_the_example.split("## A drift of the frequency axis")[0]
    quoted = [line[2:] for line in first_part.splitlines() if line.startswith("> ")]
    assert quoted and all(any(q in said for said in page.values()) for q in quoted), quoted
    # its noise has a stated size, so what is left is no question of the noise
    assert not any("neighboring samples correlate" in said for said in page.values())


def test_a_drift_of_the_frequency_axis_takes_the_place_of_self_broadening(tmp_path, monkeypatch):
    """The second part of the example: self-broadening that is absent is called needed where the
    density rises with the drift, and the drift is named where it is offered."""
    two_causes = of_the_repository("examples", "two-causes", "two_causes.py")
    monkeypatch.setitem(sys.modules, "two_causes", two_causes)
    example = of_the_repository("examples", "two-causes", "calibration.py")
    monkeypatch.setattr(two_causes, "RUNS", tmp_path)
    monkeypatch.setenv(
        "PYTHONPATH", str(Path(sys.modules["twinfit"].__file__).resolve().parents[1])
    )
    example.run()
    said = {n: example.answer(n) for n in ("rising", "rising-drift", "balanced", "balanced-drift")}
    gas, collisions, drift = (
        "broadening by a foreign gas",
        "self-broadening",
        example.WORDS,
    )
    assert set(said["rising"]["called_needed"]) == {gas, collisions}
    assert said["rising"]["describes_the_spectra"] and not said["balanced"]["describes_the_spectra"]
    assert said["rising-drift"]["called_needed"] == [gas]
    assert [set(g) for g in said["rising-drift"]["one_of"]] == [{collisions, drift}]
    assert set(said["balanced-drift"]["called_needed"]) == {gas, drift}
    # the numbers of the page, and its quotation
    page = Path(example.__file__).with_name("README.md").read_text(encoding="utf-8")
    size, error = said["rising"]["values"][collisions]
    assert f"with a width of {size:.4f} ± {error:.4f} MHz" in page
    assert f"This is {size / error:.0f} standard errors from zero" in page
    reduced = said["rising"]["chi_square"] / said["rising"]["degrees_of_freedom"]
    assert f"the reduced χ² is {reduced:.2f}." in page
    size, error = said["balanced-drift"]["values"][drift]
    assert f"gives {size:.2f} ± {error:.2f}% for the error of 2%" in page
    text = (tmp_path / "rising-drift" / "turns" / "page.md").read_text(encoding="utf-8")
    quoted = [
        q[2:] for q in page.splitlines() if q.startswith("> One of self-broadening and a drift")
    ]
    assert len(quoted) == 1 and quoted[0] in text
    assert (
        "such as an error of the calibration, may replace them" in text or "may replace it" in text
    )


def test_the_counts_of_the_page_are_those_of_the_answers():
    """docs/CAUSES.md: 965 effects shown, 774 named alone, 148 in a group and 43 neither,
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
    assert f"warns in {warned} of the {wrong} fits with a wrong identification" in page
    assert [
        sum(c[k] for c in got["on the list"].values())
        for k in (
            "effects that the spectrum shows",
            "named alone",
            "one of a group",
            "absent effect named",
        )
    ] == [965, 774, 148, 0]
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
    rows = json.loads((count.HERE / "answers.json").read_text())
    good = named_wrongly = 0  # the fits that name a wrong cause, and those of them with a good χ²
    for r in rows:
        right = set(r["in the spectrum"]) - {r["left off the list"]}
        named = any(k not in right for k in r["named alone"]) or any(
            not right & set(group) for group in r["one of"]
        )
        if r["left off the list"] and named and not r["says that an effect is missing"]:
            named_wrongly += 1
            free = r["degrees of freedom"]
            good += abs(r["chi square"] - free) <= 2 * (2 * free) ** 0.5
    assert named_wrongly == sum(wrongly)
    fits = f"{wrongly[0]} of {off[0]} {{}} and in {wrongly[1]} of {off[1]} joint fits"
    for file, verb, spectra, chance in (
        (
            "README.md",
            "named a wrong cause in",
            "spectra",
            f"with a good χ² in {good} of these {named_wrongly}",
        ),
        (
            "docs/LIMITS.md",
            "a wrong one was named in",
            "simulated spectra",
            f"In {good} of these {named_wrongly} fits χ² lies within two standard deviations",
        ),
    ):
        text, said = (home / file).read_text(encoding="utf-8"), f"{verb} {fits.format(spectra)}"
        assert said in text and chance in text, said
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
    assert f"In {good} of the {named_wrongly} fits χ² lies within two standard deviations" in page
    one = [r for r in rows if r["recordings"] == "one spectrum" and not r["left off the list"]]
    unseen = [r for r in one if r["new to the program"]]
    assert (
        f"Of the {len(one)} spectra {len(unseen)} had not been used during the development of the "
        f"program, {sum(r['noise'] == 1 for r in unseen)} of them at the full noise"
    ) in page
    # five equal spectra beside twenty at four temperatures, at 1% and 10% of the noise
    equal, temperatures = joint
    assert sum(equal[n]["says that an effect is missing"] for n in ("0.01", "0.1")) == 0
    assert temperatures["0.01"]["says that an effect is missing"] == 2
    assert temperatures["0.1"]["names a wrong effect"] == 4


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
    assert f"leads to a wrong identification in {high:.0f}% of the simulations" in page
    assert f"passes the raised limit in {low:.1f}% of those with one scan" in page
    single = counted["slow", 1, "1"]
    passes = 100 * single["still named at the higher limit"] / single["draws"]
    assert f"passes the raised limit in {passes:.1f}% of all simulations" in page


def test_the_page_quotes_the_random_problems_and_their_rows_are_made_again():
    """validation/causes/search.jsonl, in which every set of causes was fitted beside the search."""
    search = of_the_repository("validation", "causes", "search.py")
    stored = search.rows()
    of = search.counts(list(stored.values()))
    page = (search.ROWS.parents[2] / "docs" / "CAUSES.md").read_text(encoding="utf-8")
    assert of["the best set found"] == of["problems"] == 5000
    assert "In 5,000 random problems" in page and "the best set in all 5,000 problems" in page
    assert of["problems with an absent cause called needed"] == 0
    assert of["causes called needed that another set replaces"] == 0
    named = of["present causes called needed"]
    assert f"Of the {of['present causes']:,} present causes {named:,} are called needed" in page
    for kind in search.KINDS:
        for number in (0, 400, 800):
            made, kept = search.solved(kind, number), stored[(kind, number)]
            above = [r.pop("above the best") for r in (made, kept)]
            assert made == kept and abs(above[0] - above[1]) < 0.05


def test_the_page_quotes_the_problems_with_thirteen_causes():
    """validation/causes/search_13.jsonl, in which every one of the 8192 sets was fitted."""
    search = of_the_repository("validation", "causes", "search.py")
    stored = search.rows(search.LONG_ROWS)
    of = search.counts(list(stored.values()))
    page = (search.ROWS.parents[2] / "docs" / "CAUSES.md").read_text(encoding="utf-8")
    near = of["problems"] - of["further above it than the limit"]
    assert of["problems"] == 1000 and of["problems with an absent cause called needed"] == 0
    assert f"It found the best set in {of['the best set found']} of them, and in {near:,}" in page
    needed = of["present causes called needed"]
    replaced = of["causes called needed that another set replaces"]
    hard = sum(len(r["replaceable"]) for (kind, _), r in stored.items() if kind == "above zero")
    assert (
        f"Of the {needed:,} causes that are called needed, {replaced} do not fulfill the first "
        f"condition, since the search missed a set without them within this limit. Of these {hard} "
        "stand in the 200 problems in which no size can be zero."
    ) in page
    for kind in search.KINDS:
        made, kept = search.solved(kind, 7, search.LONG), stored[(kind, 7)]
        above = [r.pop("above the best") for r in (made, kept)]
        assert made == kept and abs(above[0] - above[1]) < 0.05


def test_the_design_study_gives_its_controls_and_its_page():
    """examples/probe-line: a second cloud in the place of the atom, and a jitter for each."""
    study = of_the_repository("examples", "probe-line", "probe_line.py")
    page = of_the_repository("examples", "probe-line", "make_page.py")
    held = json.loads((Path(study.__file__).with_name("controls.json")).read_text())
    made = study.controls()
    for key in held:
        assert np.allclose(made[key], held[key], rtol=1e-3), key
    # with the same shots only the single atom gives the size of the cloud
    assert held["two_clouds"][1] > 10 * page.other["bars"][1]
    assert page.PAGE == Path(study.__file__).with_name("README.md").read_text(encoding="utf-8")


def test_a_cause_is_called_needed_only_if_no_set_within_the_limit_does_without_it():
    """With a declared correlation the limit is higher. For seven and more causes the sets were
    looked through only up to twice the lower limit, and in these problems 1.0.0 called a cause
    needed that another set replaces."""
    search = of_the_repository("validation", "causes", "search.py")
    for number in (55, 102):
        made = search.solved("correlated", number)
        assert made["causes"] > 6 and made["above the best"] <= 0.05
        assert made["replaceable"] == []


def first_pages() -> list:
    """The first page of the repository, and that of PyPI, which the package holds."""
    home = Path(__file__).resolve().parents[1]
    return [home / "README.md", Path(twinfit.__file__).with_name("PAGE.md")]


def test_the_location_study_is_quoted_with_the_rate_of_a_random_choice():
    """Both first pages and docs/VALIDATION.md, from the rows of validation/version-1.0."""
    home = Path(__file__).resolve().parents[1]
    held = home / "validation" / "version-1.0"
    if not (held / "rates.json").is_file():
        pytest.skip("the rows are in the public repository")
    hidden = [r for r in json.loads((held / "rates.json").read_text()) if r["term"]]
    named = first = at_random = n = 0
    for r in hidden:
        file = held / "rows" / (r["case"].replace(" ", "_").replace(",", "") + ".jsonl")
        for row in map(json.loads, file.read_text().splitlines()):
            place = r["right place"]["1.0.0"]
            given = {row["first"]["where"], *((row["tied"] or {}).get("where") or [])} - {None}
            n += 1
            named += place in given
            first += row["first"]["where"] == place
            at_random += len(given) / 4
    core = sum(r["realizations"] for r in hidden if r["right place"]["1.0.0"] == "the core")
    moving = [r for r in hidden if r["term"] in ("collisions", "transit")]
    of = sum(r["realizations"] for r in moving)
    setting = sum(r["1.0.0"]["setting"][0] * r["realizations"] for r in moving) / of
    for page in first_pages():
        said = page.read_text(encoding="utf-8")
        for words in (
            f"in {100 * named / n:.0f}% of {n:,} simulated measurements",
            f"A random choice of as many locations would contain it in {100 * at_random / n:.0f}%",
            f"the constant answer *core* would be right in {100 * core / n:.0f}%",
            f"The location listed first is right in {100 * first / n:.0f}%",
            f"is ranked first in {100 * setting:.0f}% of {of} simulated measurements",
        ):
            assert words in said, (page, words)
    said = (home / "docs/VALIDATION.md").read_text(encoding="utf-8")
    assert f"contain the right one in {100 * at_random / n:.1f}%" in said
    assert f"The right location is listed first in {100 * first / n:.1f} ±" in said


def test_the_recorded_spectra_are_quoted_from_their_two_reports():
    """docs/figures/recorded_report.json: the report on the recorded spectra, and the same with a
    drift of the laser in the simulated data sets, both with 100 of them."""
    home = Path(__file__).resolve().parents[1]
    file = home / "docs" / "figures" / "recorded_report.json"
    if not file.is_file():
        pytest.skip("the numbers are in the public repository")
    held = json.loads(file.read_text(encoding="utf-8"))
    drift = held["with a drift of the laser in the simulated sets"]
    assert held["sets"] == drift["sets"] == 100
    line = held["recorded"]["critical value"]
    at = {a["answer"]: a["excess"] for a in held["recorded"]["answers"] if "along" in a["answer"]}
    core, flanks = at["the core along P"], at["the flanks along P"]
    less = [drift[f"excess of the {part} along P"] for part in ("core", "flanks")]
    assert core > flanks > line and max(less) < drift["critical value"]
    for page in first_pages():
        said = page.read_text(encoding="utf-8")
        assert f"of {core:.1f} and {flanks:.1f} against a critical value of {line:.1f}" in said, (
            page
        )
        hold = f"The values {core:.1f}, {flanks:.1f} and {line:.1f} hold for a noise that is independent"
        fell = f"they are {less[0]:.1f}, {less[1]:.1f} and {drift['critical value']:.1f}, so"
        assert hold in said and fell in said, page
    still = [a for a in drift["answers"] if a["excess"] > drift["critical value"]]
    assert len(still) == 4 and all(a["question"] in ("seen by", "noise") for a in still)
    said = (home / "docs" / "LIMITS.md").read_text(encoding="utf-8")
    assert "four of the 62 statistics still exceed the critical value" in said
    assert f"with up to {max(a['excess'] for a in still):.1f}." in said
    alone = drift["sets with a core along P at least as large"]
    any_one = drift["sets with any statistic as large as the core along P"]
    assert f"occurs in {alone} of the 100 simulated data sets. In {any_one} of the 100" in said
    above = sum(a["excess"] > core for a in held["recorded"]["answers"])
    many = {2: "Two", 3: "Three", 4: "Four"}[above]
    rubidium = Path(twinfit.__file__).with_name("RUBIDIUM.md").read_text(encoding="utf-8")
    assert f"{many} statistics have an excess above {core:.1f}." in rubidium
    # the direction: the line becomes narrower, and no page offers an effect that broadens it
    wide = held["full width of all recordings of this line at 130 degrees"]
    for power in (25, 75, 225):
        k = wide["power in mW"].index(power)
        width, error = wide["mean in MHz"][k], wide["standard error of the mean in MHz"][k]
        assert f"{width:.3f} ± {error:.3f} MHz" in said and f"{width:.3f} ± {error:.3f}" in rubidium
    slopes = list(wide["slope in MHz per 100 mW"].values())
    assert slopes[0][0] < -3 * slopes[0][1] and all(slope < 0 for slope, _ in slopes)
    for text in (said, rubidium):
        assert all(f"−{-slope:.3f} ± {error:.3f}" in text for slope, error in slopes)
    at, widths = np.repeat(wide["power in mW"], 5) / 100, np.ravel(wide["widths in MHz"])
    line, spread = np.polyfit(at, widths, 1, cov=True)  # every recording with the same weight
    plain = f"−{-line[0]:.3f} ± {spread[0, 0] ** 0.5:.3f} MHz per 100 mW"
    assert f"Without weights the slope is {plain}" in said
    # the light shift and the saturation would broaden the line by as much as it becomes narrower
    low, high = (wide["power in mW"].index(p) for p in (75, 225))
    mean, error = wide["mean in MHz"], wide["standard error of the mean in MHz"]
    less = mean[low] - mean[high], (error[low] ** 2 + error[high] ** 2) ** 0.5
    broader = wide["calculated width with the light shift and the saturation"]
    rise, shift = (
        broader[k][high] - broader[k][low] for k in ("width in MHz", "with the light shift alone")
    )
    assert f"by {less[0]:.3f} ± {less[1]:.3f} MHz between 75 and 225 mW" in said
    assert f"increase the width by {rise:.3f} MHz" in said and abs(rise - less[0]) < less[1]
    assert f"The light shift alone gives {shift:.3f} MHz" in said
    assert f"by {rise:.2f} MHz between 75 and 225 mW according to" in rubidium
    for page in first_pages():
        part = 100 * less[0] / mean[low], 100 * less[1] / mean[low]
        words = f"by {part[0]:.2f} ± {part[1]:.2f}% between 75 and 225 mW"
        rises = 100 * rise / broader["width in MHz"][low]
        both = f"together would broaden the line by {rises:.1f}% between these powers"
        text = page.read_text(encoding="utf-8")
        assert words in text and both in text, page
    steady = wide[
        "slope if the scan rate changes steadily from the ruler before to the one after,"
        " in MHz per 100 mW"
    ]
    four = [f"−{-slope:.3f}" for slope, _ in steady.values()]
    assert f"the four slopes are {', '.join(four[:3])} and {four[3]} MHz per 100 mW" in said
    volts = wide["the four lines together"]["signal of each line at 225 mW in V"]
    volts = np.array(list(volts.values()))

    def together(rows, by):
        """The best common factor of four slopes, its standard error and chi square."""
        slope, error = np.array(rows).T
        weight = (by / error) ** 2
        factor = np.sum(slope * by / error**2) / weight.sum()
        return factor, weight.sum() ** -0.5, np.sum(((slope - factor * by) / error) ** 2)

    apart = together(list(wide["slope in MHz per 100 mW"].values()), np.ones(4))
    alike = together(list(steady.values()), np.ones(4))
    assert f"with χ² = {alike[2]:.1f} for three degrees of freedom ({apart[2]:.1f} without" in said
    assert f"Their mean is −{-alike[0]:.3f} ± {alike[1]:.3f} MHz per 100 mW" in said
    detector = together(list(steady.values()), volts)[2]
    assert f"with χ² = {detector:.1f} for three degrees of freedom, so a nonlinear" in said
    assert ", ".join(f"{v:.1f}" for v in volts[:3]) + f" and {volts[3]:.1f} V at 225 mW" in said
    for text in (said, rubidium, *(page.read_text(encoding="utf-8") for page in first_pages())):
        named = [
            q for q in re.split(r"(?<=[.])\s", text) if "light shift" in q and "saturation" in q
        ]
        says = ("would broaden", "the width calculated with the light shift and the saturation")
        assert named and all(any(w in q for w in says) for q in named) and "narrower" in text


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


def test_the_figures_of_the_pages_give_the_numbers_of_their_text():
    """docs/figures/pages.json, written by make_pages.py with the figures: the method, the limits,
    the guide of the validation programs and the derivation quote it."""
    home = Path(__file__).resolve().parents[1]
    file = home / "docs" / "figures" / "pages.json"
    if not file.is_file():
        pytest.skip("the numbers are in the public repository")
    held = json.loads(file.read_text(encoding="utf-8"))

    def said(page: str) -> str:
        return (home / page).read_text(encoding="utf-8")

    s = held["statistics"]
    assert (
        f"S = {s['statistic']:.1f}, m = {s['median']:.1f} and q = {s['95th percentile']:.1f} give "
        f"E = {s['excess']:.1f}, above the critical value of {s['critical value']:.1f}"
    ) in said("docs/METHOD.md") and s["sets"] == 300
    assert (
        abs((s["statistic"] - s["median"]) / (s["95th percentile"] - s["median"]) - s["excess"])
        < 1e-9
    )
    walk = 1e3 * held["drift"]["change of the frequency in 60 ms in MHz"]
    words = f"The standard deviation of its change in 60 ms is {walk:.0f} kHz."
    assert words in said("docs/LIMITS.md")
    names = json.loads((home / "tests" / "interface.json").read_text(encoding="utf-8"))["python"]
    listed = {n.rpartition(".")[2] for n in names if ".mechanisms." in n} - {"Mechanism"}
    assert set(held["terms"]["functions"]) == listed  # the figure shows every term of the package
    guide = home / "validation" / "toy"
    if not (guide / "README.md").is_file():
        return
    full = held["line"]["full width at half maximum in MHz"]["130"]
    own, gas_and_atoms, gas, noise, all_five = full
    assert (
        f"the transit adds {all_five - noise:.2f} MHz to the width of the line, the laser noise "
        f"{noise - gas:.2f} MHz, the self-broadening {gas_and_atoms - own:.2f} MHz and the gas "
        f"{gas - gas_and_atoms:.2f} MHz"
    ) in (guide / "README.md").read_text(encoding="utf-8")
    page, n = (guide / "DERIVATION.md").read_text(encoding="utf-8"), held["density"]
    assert f"which is {n['Lorentzian width at 130 degrees in MHz']:.2f} MHz at 130 °C" in page
    ratio = n["density per cubic centimeter"]["130"] / n["density per cubic centimeter"]["70"]
    assert f"increases by a factor of {ratio:.0f} from 70 to 130 °C" in page
    assert (
        f"the self-broadening is then {n['self-broadening at 130 degrees in MHz']:.2f} MHz" in page
    )
