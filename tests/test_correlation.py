"""Tests of a noise that correlates neighboring samples and that a curve declares: it stays with the
curve, the simulations draw it, and the pages say what it changes.

    python -m pip install pytest
    python -m pytest tests
"""

import ast
import importlib.util
import json
import math
from dataclasses import replace
from itertools import combinations
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from twinfit import loop, matched, noise, plane, together, twin
from twinfit.compare import _together_said, compare, singled_out
from twinfit.fit import fit
from twinfit.linear import Linear
from twinfit.mechanisms import Mechanism
from twinfit.problem import Problem, Record
from twinfit.uncertainty import judged


def two_curves(given, seed=805):
    """A broad line in two curves of different settings, the second on uneven steps, with the noise
    correlated as each curve declares."""
    rng = np.random.default_rng(seed)

    def model(x, shared, own, design):
        return own[0] + shared[0] * design["power"] * np.exp(-0.5 * ((x - 105.0) / 12.0) ** 2)

    steps = (np.arange(220.0), np.cumsum(rng.uniform(0.5, 1.5, 210)))
    records = []
    for x, power, name, phi in zip(steps, (1.0, 2.0), ("one", "two"), given):
        y = model(x, [5.0], [2.0], {"power": power}) + twin.drawn(rng, x, phi)
        records.append(Record(x, y, 1.0, {"power": power}, name, phi))
    return Problem(records, model, ("height",), ("offset",), [4.0], lambda record: [1.0])


def growing(mean, record, own):
    """A variance that grows with the signal."""
    return 1.0 + 0.1 * np.clip(mean - own[0], 0.0, None)


@pytest.mark.parametrize("given", [(0.6, 0.3), (None, 0.6), (0.0, None)])
def test_a_curve_with_new_weights_keeps_all_the_rest(given):
    """The weights of a law, those read from the residuals and those of the search for causes. The
    simulations then draw the correlation, set for set as for curves made by hand."""
    problem = two_curves(given)
    result = fit(problem)
    made = {
        "with_law": noise.with_law(problem, result, growing),
        "settle": noise.settle(problem, growing)[0],
        "noise_from_residuals": loop.noise_from_residuals(problem, result)[0],
        "the search for causes": together._with_its_noise(problem, result),
    }
    for what, other in made.items():
        for new, old, phi in zip(other.records, problem.records, given):
            assert new.correlation == old.correlation == phi, what
            assert new.name == old.name and new.design == old.design, what
            assert np.array_equal(new.x, old.x) and np.array_equal(new.y, old.y), what
            assert np.all(new.sd > 0.0) and np.ptp(new.sd) > 0.0 and np.all(old.sd == 1.0), what
        got = fit(other, result.shared, result.own)
        assert got.correlated == any(given), what
        by_hand = other.with_records(
            [Record(r.x, r.y, r.sd, r.design, r.name, phi) for r, phi in zip(other.records, given)]
        )
        sets = zip(twin.replicas(other, got, 2, seed=1), twin.replicas(by_hand, got, 2, seed=1))
        for one, two in sets:
            assert all(np.array_equal(a.y, b.y) for a, b in zip(one.records, two.records)), what
    with pytest.raises(ValueError, match="one positive variance"):
        noise.with_law(problem, result, lambda mean, record, own: 0.0 * mean)


def test_the_simulations_draw_what_a_curve_declares(monkeypatch):
    """After `noise.settle` they drew independent noise, and two studies did so whatever a curve
    declares."""
    settled, result, _ = noise.settle(two_curves((0.6, 0.6)), growing)
    assert result.correlated

    def of_neighbors(sets):
        """The correlation of neighboring samples in the first curve over the sets."""
        mean = settled.predict(0, result.shared, result.own[0])
        e = np.array([(one.records[0].y - mean) / one.records[0].sd for one in sets])
        return float(np.mean(e[:, 1:] * e[:, :-1]) / np.mean(e * e))

    assert abs(of_neighbors(twin.replicas(settled, result, 200, seed=181)) - 0.6) < 0.03
    sets, asked = [], []
    monkeypatch.setattr(
        plane, "_columns_of_one_set", lambda job: sets.append(job[0]) or dict.fromkeys(plane.KINDS)
    )
    plane.columns(settled, result, sets=200, errors="normal")
    assert abs(of_neighbors(sets) - 0.6) < 0.03
    # residuals drawn again one by one lose it
    with pytest.raises(ValueError, match="lose the correlation"):
        plane.columns(settled, result, sets=200)
    monkeypatch.setattr(
        matched, "drawn", lambda rng, x, phi: asked.append(phi) or twin.drawn(rng, x, phi)
    )
    matched.match(Linear(settled, result), "bands of value", draws=4, for_the_covariance=60)
    assert len(asked) == 2 * (4 + 60) and set(asked) == {0.6}


def test_the_first_fit_of_a_project_says_that_its_noise_is_correlated():
    """`correlated = true` in a description. The first model is fitted before the correlation is
    read, and its fit said that no curve declares one. Its standard errors then contain the
    correlation, as those of a fit that knew it from the start."""
    project = SimpleNamespace(noise={"from": "value", "value": 1.0, "correlated": True})
    for phi in (0.6, 0.0):
        curves = two_curves((phi, phi))
        curves = curves.with_records([replace(r, correlation=0.0) for r in curves.records])
        first = fit(curves)
        settled, result = loop.noise_settled(project, curves, first, None)
        assert result.correlated == fit(settled).correlated == (phi > 0.0)
        assert not first.correlated and np.allclose(result.sd, fit(settled).sd, rtol=1e-9)
        assert result.sd[0] > 1.5 * first.sd[0] if phi else np.array_equal(first.sd, result.sd)


def test_no_module_makes_a_curve_from_another_one_without_its_correlation():
    """Fourteen places did. `dataclasses.replace` keeps every part of a record, and a call of
    Record that copies the abscissa of another one has to give the correlation too."""
    found, package = [], Path(twin.__file__).parent
    for path in sorted(package.rglob("*.py")):
        for call in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if not isinstance(call, ast.Call) or not call.args:
                continue
            of = call.func.func if isinstance(call.func, ast.Call) else call.func
            copies = isinstance(call.args[0], ast.Attribute) and call.args[0].attr == "x"
            given = len(call.args) > 5 or any(k.arg == "correlation" for k in call.keywords)
            if getattr(of, "id", "") in ("Record", "type") and copies and not given:
                found.append(f"{path.relative_to(package)}:{call.lineno}")
    assert found == []


def slope_offered(given, seed=0):
    """What the search for causes says of a slope in curves that declare these correlations. Their
    noise is independent, so that the residuals show nothing."""
    x = np.linspace(-1.0, 1.0, 120)
    records = [
        Record(
            x,
            1.0 + 0.2 * x + np.random.default_rng(seed + k).normal(0.0, 0.01, x.size),
            0.01,
            {},
            f"run {k}",
            phi,
        )
        for k, phi in enumerate(given)
    ]
    base = Problem(
        records, lambda x, shared, own, design: own[0] + 0 * x, (), ("level",), [], lambda r: [1.0]
    )

    def wrap(model, problem, n):
        return lambda x, shared, own, design: model(x, shared[:n], own, design) + shared[n] * x

    slope = Mechanism("slope", "a shape", "size", 0.05, wrap, lower=0.0, upper=2.0)
    return together.smallest_set(base, [], base, fit(base), [("a", slope)])


def test_a_declared_correlation_raises_the_limit_for_a_cause():
    """By (1 + phi) / (1 - phi): no weighted sum of samples that correlate at phi has a larger
    variance over that of independent ones."""
    lags = np.abs(np.subtract.outer(np.arange(80), np.arange(80)))
    assert 2.9 < np.linalg.eigvalsh(0.5**lags)[-1] < 3.0
    out, plain = slope_offered((0.5, 0.2)), slope_offered((0.0, None))
    assert plain["whole"] and plain["for_the_noise"] == 1.0 and not plain["of_the_noise"]
    assert out["whole"] and out["for_the_noise"] == pytest.approx(3.0)
    assert out["close"] == pytest.approx(3.0 * plain["close"])
    said = "\n".join(_together_said(out, []))
    assert "given as correlated, at up to 0.50 between neighbors" in said
    assert "the limit of these answers is 3 times as high" in said
    assert "slope" in said and "called needed" not in said
    assert singled_out(out["rows"]["a"], out)
    # the residuals show nothing, so nothing is said to give it
    assert "gives this" not in said
    # over the limit for independent samples alone, the page called an absent cause needed
    out["rows"]["a"]["margin"] = 0.6 * out["close"]
    said = "\n".join(_together_said(out, []))
    assert "slope is in the best set, but such a noise can bring it in" in said
    assert "Without slope" not in said and not singled_out(out["rows"]["a"], out)


def of_columns(phi, columns, y):
    """A curve of 401 samples with a declared correlation, a model with a height and a background,
    and a term for each further column."""
    x = np.linspace(-20.0, 20.0, 401)
    line = 1.0 / (1.0 + (x / 2.0) ** 2)

    def adds(name, column):
        def wrap(model, problem, n):
            return lambda x, shared, own, design: (
                model(x, shared[:n], own, design) + (shared[n] * column(x))
            )

        return Mechanism(name, "a shape", f"size of {name}", 0.0, wrap)

    base = Problem(
        [Record(x, y(x, line), 0.01, {}, "1", phi)],
        lambda x, shared, own, design: own[0] * line + own[1],
        (),
        ("height", "background"),
        [],
        lambda record: [1.0, 0.1],
    )
    return base, {name: adds(name, column) for name, column in columns.items()}


SHAPES = {
    "bump": lambda x: np.exp(-0.5 * ((x - 8.0) / 2.5) ** 2),
    "broad": lambda x: np.exp(-0.5 * (x / 8.0) ** 2),
}


@pytest.mark.parametrize("phi", [0.0, 0.9])
def test_the_criterion_of_a_model_is_that_of_the_declared_noise(phi):
    """The fall of chi square was judged as for independent samples. With a correlation of 0.9 the
    loop kept an absent term in 46% of the simulations and printed its size as zero within one or two
    of its standard errors."""
    kept = 0
    for seed in range(60):
        rng = np.random.default_rng(seed)
        base, terms = of_columns(
            phi, SHAPES, lambda x, line: line + 0.1 + 0.01 * twin.drawn(rng, x, phi)
        )
        larger = terms["bump"].extend(base)
        first, second = fit(base), fit(larger)
        falls = loop._gain(base, first, larger, second)
        kept += falls > loop.TIED
    assert kept <= 3
    # the least chi square with the inverse of the correlation matrix, from the whole matrix
    x, y = base.records[0].x, base.records[0].y
    inverse = np.linalg.inv(phi ** np.abs(np.subtract.outer(np.arange(x.size), np.arange(x.size))))
    columns = [1.0 / (1.0 + (x / 2.0) ** 2), np.ones_like(x), SHAPES["bump"](x)]
    for problem, result, count in ((base, first, 2), (larger, second, 3)):
        A = np.column_stack(columns[:count])
        r = y - A @ np.linalg.solve(A.T @ inverse @ A, A.T @ inverse @ y)
        least = float(r @ inverse @ r) / 0.01**2
        assert judged(problem, result) == pytest.approx(least, rel=1e-6)
        assert loop._criterion(problem, result) == pytest.approx(
            least + count * np.log(x.size), rel=1e-6
        )
    row = compare(base, first, [("a", terms["bump"], "an example of a cause", False)])["candidates"]
    assert row[0]["criterion_falls"] == pytest.approx(falls, abs=1e-6)


@pytest.mark.parametrize("phi", [0.0, 0.8])
def test_a_model_has_one_criterion_in_whatever_order_its_terms_were_added(phi):
    """It was the sum of the falls on the way, and two orders of the same terms differed by up to
    18."""
    rng = np.random.default_rng(3)

    def y(x, line):
        both = 0.03 * SHAPES["bump"](x) + 0.05 * SHAPES["broad"](x)
        return line + 0.1 + both + 0.01 * twin.drawn(rng, x, phi)

    base, terms = of_columns(phi, SHAPES, y)
    ends, falls = [], []
    for order in (("bump", "broad"), ("broad", "bump")):
        problem, result, fall = base, fit(base), 0.0
        for name in order:
            larger = terms[name].extend(problem)
            bigger = fit(larger)
            fall += loop._gain(problem, result, larger, bigger)
            problem, result = larger, bigger
        ends.append(loop._criterion(problem, result)), falls.append(fall)
    assert ends[0] == pytest.approx(ends[1], abs=1e-4)
    assert falls[0] == pytest.approx(falls[1], abs=1e-4)
    assert falls[0] == pytest.approx(loop._criterion(base, fit(base)) - ends[0], abs=1e-4)


def test_no_cause_is_called_needed_where_a_strong_correlation_was_read():
    """At a true correlation of 0.99 it is read as 0.95 at most, and an absent constant passed the
    limit in 59 of 200 simulations."""
    x, passed = np.arange(1000.0), 0
    constant = Mechanism(
        "constant",
        "a shape",
        "size",
        0.1,
        lambda model, problem, n: (
            lambda x, shared, own, design: model(x, shared[:n], own, design) + shared[n]
        ),
        lower=-50.0,
        upper=50.0,
    )
    for seed in range(12):
        y = twin.drawn(np.random.default_rng(seed), x, 0.99)
        first = Problem(
            [Record(x, y, 1.0)], lambda x, shared, own, design: 0 * x, (), (), [], lambda record: []
        )
        result = fit(first)
        first = twin.correlated(first, result)
        out = together.smallest_set(
            first, [], first, result, [("a", constant)], correlation_read=True
        )
        row = out["rows"]["a"]
        over = row["state"] == "needed" and (row["margin"] or 0.0) >= out["close"]
        if over and not out["limit_is_known"]:
            passed += 1
            assert not singled_out(row, out)
            said = "\n".join(_together_said(out, []))
            assert "No cause is therefore called needed" in said
            assert "constant is in the best set, but such a noise can bring it in" in said
            assert "is needed" not in said and "Without constant" not in said
    assert passed >= 2


def test_the_page_of_the_causes_quotes_the_count_with_a_declared_correlation():
    """docs/figures/correlated.json holds it, and validation/causes/correlated.py makes it."""
    home = Path(__file__).resolve().parents[1]
    program = home / "validation" / "causes" / "correlated.py"
    if not program.is_file():
        pytest.skip("the program is in the public repository")
    spec = importlib.util.spec_from_file_location("correlated", program)
    correlated = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(correlated)
    stored = json.loads((home / "docs" / "figures" / "correlated.json").read_text())
    for row in stored["declared by the curve"] + stored["read from the residuals"]:
        # twice the chance of the limit, of all the absent causes together
        assert row["still named at the higher limit"] < 2 * together.CHANCE * row["draws"]
    known, read = stored["declared by the curve"][0], stored["read from the residuals"][0]
    first, kept, kept_if_read = (
        100 * row[k] / (4 * row["draws"])
        for row, k in (
            (known, "present causes named"),
            (known, "present causes at the higher limit"),
            (read, "present causes at the higher limit"),
        )
    )
    page = (home / "docs" / "CAUSES.md").read_text(encoding="utf-8")
    named = f"named in {known['an absent cause named']} at the limit for independent samples"
    last = (
        f"in {known['still named at the higher limit']} at the limit for the declared correlation"
    )
    assert f"{named} and {last}" in page
    assert known["still named at the higher limit"] == read["still named at the higher limit"]
    said = f"from {first:.0f}% to {kept:.0f}% if ρ is known and to {kept_if_read:.0f}% if it is"
    assert said in page
    plain = [correlated.named(known["noise"], 1, "1", s) for s in range(24)]
    for told, share in (("declared", kept), ("read", kept_if_read)):
        found = [correlated.named(known["noise"], 1, "1", s, told) for s in range(24)]
        assert [f[:2] for f in found] == [p[:2] for p in plain] and all(f[2] for f in found)
        assert not any(f[3] for f in found)
        assert abs(sum(f[4] for f in found) / 96 - share / 100) < 0.2


def test_a_running_mean_is_not_read_as_a_correlation_of_one():
    """The mean of two neighbors correlates them at 0.5, and a sum of its samples varies twice as much
    as one of independent samples. It was read as 0.95, for which the factor is 39. A noise whose
    correlation falls by the same factor a sample is read as before."""
    x = np.arange(4000.0)

    def flat(noise):
        return Problem(
            [Record(x, noise, 1.0)],
            lambda x, shared, own, design: own[0] + 0 * x,
            (),
            ("offset",),
            [],
            lambda record: [0.0],
        )

    white = np.random.default_rng(3).normal(size=x.size + 1)
    curve = flat((white[1:] + white[:-1]) / np.sqrt(2.0))
    assert 0.45 < twin.correlation_of(curve, fit(curve))[0] < 0.56
    for phi in (0.0, 0.5, 0.8):
        curve = flat(twin.drawn(np.random.default_rng(4), x, phi))
        assert abs(twin.correlation_of(curve, fit(curve))[0] - phi) < 0.05


@pytest.mark.parametrize("seed", (57, 105, 117, 130))
def test_a_group_is_compared_with_every_set_that_was_fitted(seed):
    """Under a declared correlation the limit is higher. The group was compared with the set at the
    end of one search, and a closer one that had been fitted did not count."""
    rng, count = np.random.default_rng(seed), 5
    x = np.linspace(-3.0, 3.0, 180)
    line = 1.0 / (1.0 + x**2)
    shapes = np.column_stack([line, line**2, x * line, x * line**2, line**1.5])
    shapes = shapes @ np.linalg.qr(rng.normal(size=(count, count)))[0]
    shapes = shapes / np.linalg.norm(shapes, axis=0)
    sizes = rng.choice([0.0, 6.0, 12.0], count) * rng.choice([-1.0, 1.0], count)
    y = 1.0 + shapes @ sizes + twin.drawn(rng, x, 0.3)

    def cause(k):
        def wrap(model, problem, n):
            def new(x, shared, own, design):
                return model(x, shared[:n], own, design) + shared[n] * shapes[:, k]

            return new

        return Mechanism(f"cause {k}", "shape", f"size {k}", 1.0, wrap)

    curve = Record(x, y, 1.0, {}, correlation=0.3)
    level = Problem([curve], lambda x, s, own, d: own[0] + 0.0 * x, [], ["level"], [], [[1.0]])
    found = together.smallest_set(
        level, [], level, fit(level), [(k, cause(k)) for k in range(count)]
    )

    def chi2(keys) -> float:
        columns = np.column_stack([np.ones(x.size), shapes[:, keys]])
        rest = y - columns @ np.linalg.lstsq(columns, y, rcond=None)[0]
        return float(rest @ rest)

    best, pays = (
        [k for k, v in found["rows"].items() if v["state"] == "needed"],
        math.log(x.size) + 2.0,
    )
    assert found["one_of"] or found["one_of_refused"]
    for group in found["one_of"]:
        others = [k for k in range(count) if k not in group["keys"]]
        for keys in (list(q) for n in range(len(others) + 1) for q in combinations(others, n)):
            far = together.apart(chi2(keys), len(keys), chi2(best), len(best), pays)
            assert far > found["close"] - 1e-6
