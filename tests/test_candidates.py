"""The comparison of causes with terms as a researcher writes them: terms that start at zero, that use
the center of a curve or a parameter of the first model, that act only together or that start far from
their size. And what the page says of a cause, of the noise and of a change of the experiment."""

import math

import numpy as np
import pytest

from twinfit import Problem, Record, fit, mechanisms, turns
from twinfit.compare import _said, _together_said, singled_out
from twinfit.matters import matters
from twinfit.mechanisms import Mechanism
from twinfit.noise import from_neighbours
from twinfit.seeds import drawn
from twinfit.together import begins_at, smallest_set
from twinfit.traces import traces_for
from twinfit.turns import improvements, misstated, scatter
from twinfit.twin import correlated
from twinfit.uncertainty import bars_on
from twinfit.where import where

NOISE = 0.01
X = np.linspace(-1.0, 1.0, 201)
BOW = 3.0 * X**2 - 1.0


def term(name: str, form, start: float = 0.05, **bounds) -> Mechanism:
    """A term that adds its parameter times `form(x)`."""

    def wrap(model, problem, n):
        return lambda x, s, o, d: model(x, s[:n], o, d) + s[n] * form(x)

    return Mechanism(name, "a shape", f"size of {name}", start, wrap, **bounds)


def level(x, shared, own, design):
    return own[0] + 0.0 * x


def curves(mean, seed: int, n: int = 1, phi: float = 0.0, x=X, noise: float = NOISE) -> list:
    rng = np.random.default_rng(seed)
    return [
        Record(x, mean(x) + noise * drawn(rng, x, phi), NOISE, {}, f"run {k}", phi)
        for k in range(n)
    ]


def flat(records) -> Problem:
    return Problem(records, level, (), ("level",), [], lambda r: [float(r.y.mean())])


def answer(problem, offered: list, **more) -> tuple:
    out = smallest_set(problem, [], problem, fit(problem), offered, **more)
    return out, "\n".join(_together_said(out, []))


# ------------------------------------------------------------------- what the search has to find


@pytest.mark.parametrize("start", [0.0, 0.05])
def test_a_term_that_starts_at_zero_is_tried(start):
    problem = flat(curves(lambda x: 1.0 + 0.1 * x, 1))
    out, said = answer(
        problem,
        [("a", term("slope", lambda x: x, start)), ("b", term("bow", lambda x: x**2, start))],
    )
    assert out["whole"] and [k for k, r in out["rows"].items() if r["state"] == "needed"] == ["a"]
    assert singled_out(out["rows"]["a"], out) and "missing" not in said


def test_the_terms_of_the_package_are_tried():
    """Seven of its terms start at zero, and three of them use the center of the curve."""
    x = np.linspace(-10.0, 10.0, 301)

    def line(x, shared, own, design):
        return own[0] / (1.0 + ((x - own[1]) / shared[0]) ** 2) + own[2]

    def made(term, size, seed):
        rng = np.random.default_rng(seed)
        blank = [Record(x, x * 0.0, 0.002, {"power": p}, f"{p}") for p in (1.0, 2.0, 3.0)]
        problem = Problem(
            blank, line, ("width",), ("height", "center", "level"), [1.0],
            lambda r: [1.0, 0.0, 0.0], lambda s, o, d: o[1], bounds_shared=([0.1], [10.0]),
        )  # fmt: skip
        whole = term.extend(problem)
        records = [
            Record(
                x,
                whole.predict(k, [1.0, size], [1.0, 0.0, 0.0])
                + 0.002 * rng.standard_normal(x.size),
                0.002,
                rec.design,
                rec.name,
            )
            for k, rec in enumerate(blank)
        ]
        return problem.with_records(records)

    for k, (one, size) in enumerate(
        (
            (mechanisms.along("width", "power"), 0.05),
            (mechanisms.pedestal(4.0), 0.03),
            (mechanisms.second(4.0), 0.03),
            (mechanisms.tail(3.0, "upper"), 0.05),
        )
    ):
        assert one.start == 0.0
        out, _ = answer(made(one, size, 20 + k), [("the term", one)])
        assert out["rows"]["the term"]["state"] == "needed" and out["whole"], one.name


def test_a_term_that_reads_the_first_model_replaces_a_cause_of_its_form():
    """It was put aside, and the absent cause of the same form was then named alone."""

    def slope(x, shared, own, design):
        return own[0] + shared[0] * x

    def wrap(model, problem, n):
        return lambda x, s, o, d: model(x, s[:n], o, d) + s[n] * s[0] * (3.0 * x**2 - 1.0)

    share = Mechanism("a share of the slope", "a shape", "share", 0.2, wrap, 0.0, 2.0)
    for seed in range(5):
        records = curves(lambda x: 2.0 + 0.5 * x + 0.1 * (3.0 * x**2 - 1.0), seed)
        problem = Problem(records, slope, ("slope",), ("level",), [0.4], lambda r: [2.0])
        out, said = answer(
            problem, [("a", share), ("b", term("bow", lambda x: 3.0 * x**2 - 1.0, 0.1))]
        )
        assert out["rows"]["a"]["state"] != "aside"
        assert [sorted(g["keys"]) for g in out["one_of"]] == [["a", "b"]]
        assert "One of a share of the slope and bow is needed" in said


def test_three_causes_that_act_only_together_are_found():
    forms = (
        lambda x: np.cos(math.pi * x),
        lambda x: np.cos(2 * math.pi * x),
        lambda x: 0.1 * np.cos(3 * math.pi * x) - np.cos(math.pi * x) - np.cos(2 * math.pi * x),
    )
    problem = flat(curves(lambda x: 1.0 + 0.2 * sum(f(x) for f in forms), 3))
    out, said = answer(
        problem, [(k, term(f"cause {k}", f)) for k, f in zip("abc", forms, strict=True)]
    )
    assert out["whole"] and out["whole_list"]["leaves"] == 0.0
    assert all(out["rows"][k]["state"] == "needed" for k in "abc") and "is missing" not in said


def test_a_missing_effect_is_said_after_the_fit_of_the_whole_list():
    problem = flat(curves(lambda x: 1.0 + 0.1 * np.sin(9.0 * x), 4))
    offered = [
        ("a", term("slope", lambda x: x)),
        ("b", term("bow", lambda x: x**2)),
        ("c", term("cube", lambda x: x**3)),
    ]
    out, said = answer(problem, offered)
    assert not out["whole"] and out["whole_list"]["leaves"] > 0.0
    assert "The fit with all proposed causes does not describe the curves either" in said


def test_a_term_that_starts_far_from_its_size_is_found_from_its_fit_alone():
    x = np.linspace(-20.0, 20.0, 401)

    def line(x, shared, own, design):
        return own[0] / (1.0 + ((x - own[1]) / 2.0) ** 2)

    def wide(model, problem, n):
        return lambda x, s, o, d: o[0] / (1.0 + ((x - o[1]) / (2.0 + s[n] ** 4)) ** 2)

    one = Mechanism("a width", "a width", "width", 3.0, wide, 0.0, 10.0)
    records = curves(lambda q: 1.0 / (1.0 + (q / 3.0) ** 2), 6, 2, x=x)
    problem = Problem(records, line, (), ("height", "center"), [], lambda r: [1.0, 0.0])
    alone = fit(one.extend(problem), [1.0], [[1.0, 0.0]] * 2)
    out, _ = answer(problem, [("a", one)], alone={"a": float(alone.shared[0])})
    assert out["whole"] and out["rows"]["a"]["state"] == "needed"


def test_the_size_at_which_a_term_from_zero_is_read():
    problem = flat(curves(lambda x: 1.0 + 0.0 * x, 7))
    got = fit(problem)
    for scale in (1e-6, 1.0, 1e6):
        one = term("slope", lambda x, scale=scale: scale * x, 0.0)
        size = begins_at(problem, got.shared, got.own, one, 5.0)
        moved = size * scale * np.linalg.norm(X) / NOISE
        assert 4.4 < moved < 5.6
    assert begins_at(problem, got.shared, got.own, term("slope", lambda x: x, 0.3), 5.0) == 0.3
    assert (
        begins_at(problem, got.shared, got.own, term("nothing", lambda x: 0.0 * x, 0.0), 5.0) == 1.0
    )


# ------------------------------------------------------------------- what the page says


def test_a_cause_of_the_best_set_is_needed_only_where_it_is_singled_out():
    broad = lambda x: np.exp(-((x / 0.6) ** 2) / 2.0)  # noqa: E731
    offered = [
        (n, term(n, f))
        for n, f in (("slope", lambda x: x), ("curvature", lambda x: x**2), ("broad", broad))
    ]
    seen = 0
    for seed in range(12):
        problem = flat(curves(lambda x: 1.0 + 0.3 * x + 0.02 * broad(x), seed, 3))
        out, _ = answer(problem, offered)
        row = out["rows"]["curvature"]
        seen += row["state"] == "needed"
        assert not singled_out(row, out)
    assert seen  # it stands in the best set of some of them, since it has nearly the same form


def test_the_sentences_of_each_alone_agree_with_the_set():
    row = lambda name, falls, **more: dict(  # noqa: E731
        file=name, name=name, falls_in_all=falls, criterion_falls=falls, chi_square_falls=falls + 5.0,
        leaves=0.0, still_beyond=[], **more,
    )  # fmt: skip
    needed = lambda name: dict(name=name, state="needed", in_the_model=False)  # noqa: E731
    together = {"whole": True, "rows": {k: needed(k) for k in ("slope", "bow")}}
    said = " ".join(_said([row("slope", 6763.0), row("decoy", 10382.0)], together))
    assert (
        "decoy lowers the Bayesian information criterion most, by 10382.0" in said
        and "do not distinguish it" not in said
    )
    said = " ".join(_said([row("bow", 0.8), row("slope", -5.0)], together))
    assert "The causes describe the curves only together." in said
    assert "they act together" in _said([], together)[0]
    assert "they act together" not in _said([], None)[0]


def test_a_noise_that_is_stated_a_little_too_small_is_named():
    x = np.linspace(-1.0, 1.0, 2000)
    problem = flat(curves(lambda q: 1.0 + 0.3 * q, 8, 8, x=x, noise=1.04 * NOISE))
    out, said = answer(problem, [("a", term("slope", lambda q: q))])
    assert not out["whole"] and "larger than the one given leads to the same chi square" in said


# ------------------------------------------------------------------- the noise


def test_a_short_curve_beside_long_ones_keeps_its_own_noise():
    rng = np.random.default_rng(9)
    long = [rng.standard_normal(400) for _ in range(2)]
    for size in (12, 20, 40, 50):
        short = 10.0 * rng.standard_normal(size)
        assert 4.0 < np.median(from_neighbours([*long, short])[2]) < 25.0, size


@pytest.mark.parametrize("phi", [0.0, 0.3, 0.55, 0.8])
def test_the_scatter_of_neighboring_samples_knows_the_correlation(phi):
    for seed in range(8):
        problem = flat(curves(lambda x: 1.0 + 0.0 * x, seed, 3, phi))
        assert misstated(scatter(problem, fit(problem)), correlated=phi > 0.0) is None
    # at 0.8 the correlation is known too poorly on these curves to see less than that
    smaller = 0.15 if phi == 0.8 else 0.4
    problem = flat(curves(lambda x: 1.0 + 0.0 * x, 1, 3, phi, noise=smaller * NOISE))
    said = misstated(scatter(problem, fit(problem)), correlated=phi > 0.0)
    assert "State it again, smaller" in said and ('"residuals"' in said) == (phi == 0.0)


def test_a_correlated_noise_needs_a_stated_size(tmp_path):
    from twinfit.description import read
    from twinfit.examples import gallery

    gallery.write("filter", tmp_path / "filter")
    path = tmp_path / "filter" / "description.toml"
    text = path.read_text(encoding="utf-8")
    assert 'from = "value"' in text
    path.write_text(text.replace("[noise]\n", "[noise]\ncorrelated = true\n"), encoding="utf-8")
    assert read(path).noise["correlated"]
    path.write_text(
        text.replace("[noise]\n", "[noise]\ncorrelated = true\n").replace(
            'from = "value"', 'from = "neighbours"'
        ),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="needs the size of the noise"):
        read(path)


def test_an_absent_term_is_not_needed_under_a_declared_correlation():
    broad = term("broad", lambda x: np.exp(-((x / 0.6) ** 2) / 2.0))
    for seed in range(12):
        records = curves(lambda x: 1.0 + 0.3 * x, seed, 3, 0.8)
        problem = Problem(
            records,
            lambda x, s, o, d: o[0] + s[0] * x,
            ("slope",),
            ("level",),
            [0.3],
            lambda r: [1.0],
        )
        whole = broad.extend(problem)
        got = matters(problem, [(broad, False)], whole, fit(whole))["terms"][0]
        assert got["verdict"] != "needed", seed


def test_the_correlation_is_read_again_under_the_set():
    """What the first model leaves correlates by itself. Under the right set the noise is white."""
    ripple = lambda x: np.cos(40.0 * x)  # noqa: E731
    problem = flat(curves(lambda x: 1.0 + 0.2 * ripple(x), 13, 3))
    first = correlated(problem, fit(problem))
    assert max(r.correlation for r in first.records) > 0.9
    out, said = answer(first, [("a", term("ripple", ripple))], correlation_read=True)
    assert out["whole"] and out["rows"]["a"]["state"] == "needed"
    assert out["noise_ratio"] < 1.5 and "0.9" not in said


# ------------------------------------------------------------------- changes of the experiment


def test_the_uncertainty_under_a_correlated_noise_is_the_one_of_simulations():
    line = lambda x: np.exp(-0.5 * (x / 0.06) ** 2)  # noqa: E731

    def problem_of(n: int, phi: float) -> Problem:
        x = np.linspace(-1.0, 1.0, n)
        return Problem(
            [Record(x, 0.0 * x, NOISE, {}, "one", phi)],
            lambda x, s, o, d: o[0] + s[0] * line(x), ("height",), ("level",), [0.0], lambda r: [0.0],
        )  # fmt: skip

    for n, phi in ((400, 0.9), (800, math.sqrt(0.9)), (400, 0.0)):
        problem = problem_of(n, phi)
        x, rng = problem.records[0].x, np.random.default_rng(n)
        A = np.column_stack([line(x), np.ones(n)])
        fits = [(np.linalg.pinv(A) @ (NOISE * drawn(rng, x, phi)))[0] for _ in range(2000)]
        got = fit(problem)
        assert bars_on(problem, got)[0] == pytest.approx(np.std(fits), rel=0.06)


def test_more_samples_help_less_where_neighbors_share_their_noise():
    """Twice the samples in the same span: 0.71 for a white noise, and nearly nothing for a noise that
    stays the same over many samples."""
    x, line = np.linspace(-1.0, 1.0, 400), lambda q: np.exp(-0.5 * (q / 0.06) ** 2)
    twice = {"name": "more samples", "kind": "samples", "factor": 2}
    ratio = {}
    for phi in (0.0, 0.9):
        records = [
            Record(x, 2.0 + 0.3 * line(x), NOISE, {"run": float(k)}, f"{k}", phi) for k in range(3)
        ]
        problem = Problem(
            records, lambda q, s, o, d: o[0] + s[0] * line(q), ("height",), ("level",), [0.3],
            lambda r: [2.0],
        )  # fmt: skip
        rows = improvements(problem, fit(problem), [twice])
        ratio[phi] = next(r["ratio"] for r in rows if r["kind"] == "samples")
    assert ratio[0.0] == pytest.approx(math.sqrt(0.5), rel=0.02) and 0.97 < ratio[0.9] < 1.02


def test_the_number_of_repetitions_counts_the_correlation():
    records = curves(lambda x: 1.0 + 0.3 * x, 11, 3, 0.8)
    problem = Problem(
        records, lambda x, s, o, d: o[0] + s[0] * x, ("slope",), ("level",), [0.3], lambda r: [1.0]
    )
    got = fit(problem)
    white = float(np.sqrt(got.cov_white[0, 0]))  # of independent samples
    row = traces_for(problem, got, {"slope": white}, sets=30)["slope"]
    # a slope hardly changes from one sample to the next: (1 + phi) / (1 - phi) is 9
    assert 7 <= row["times"] <= 9 and row["holds"]


def test_a_center_that_ran_away_asks_for_no_large_array():
    x = np.linspace(-10.0, 10.0, 101)
    rng = np.random.default_rng(12)
    records = [
        Record(x, a / (1.0 + x**2) + 0.02 * rng.standard_normal(x.size), 0.02, {"power": k}, f"{k}")
        for k, a in ((1.0, 1.0), (2.0, 1.0), (3.0, 0.0))
    ]
    problem = Problem(
        records, lambda x, s, o, d: o[0] / (1.0 + ((x - o[1]) / s[0]) ** 2), ("half width",),
        ("height", "center"), [1.0], lambda r: [float(np.ptp(r.y)), 0.0], lambda s, o, d: o[1],
    )  # fmt: skip
    got = fit(problem)
    got.own[2][1] = 1e15
    assert where(problem, got, sets=30)["answers"]


def test_corrected_sizes_are_another_question(tmp_path):
    """The largest size of a cause comes from the notes. After a correction there, the sets of the turn
    before are only where the search begins, and the page equals that of a new folder."""
    shapes = {"sum": "x + (3 * x**2 - 1) / 2 + np.cos(9 * x)", "slope": "x"}
    shapes |= {"bow": "(3 * x**2 - 1) / 2", "wave": "np.cos(9 * x)"}
    rng = np.random.default_rng(3)
    y = 2.0 + 0.1 * eval(shapes["sum"], {"np": np, "x": X}) + NOISE * rng.standard_normal(X.size)

    def project(name: str, size: float):
        home = tmp_path / name
        for sub in ("traces", "candidates/01", "terms", "notes"):
            (home / sub).mkdir(parents=True)
        np.savetxt(home / "traces/1.csv", np.column_stack([X, y]), delimiter=",", header="place,signal", comments="")  # fmt: skip
        (home / "description.toml").write_text(PROJECT, encoding="utf-8")
        (home / "model.py").write_text(LEVEL, encoding="utf-8")
        for k, (cause, form) in enumerate(shapes.items()):
            (home / f"candidates/01/{'abcd'[k]}.py").write_text(
                CAUSE.replace("NAME", cause).replace("FORM", form), encoding="utf-8"
            )
        notes(home, size)
        return home

    def notes(home, size: float) -> None:
        rows = [
            f'[[effects]]\nname = "{c}"\nphysics = "a disturbance of this form"\nsource = "a textbook"\n'
            f'size = {0.1 if c == "sum" else size}\nunit = "V"\nestimate = "from the maker"\n'
            for c in shapes
        ]
        (home / "notes/01.toml").write_text("\n".join(rows), encoding="utf-8")

    def groups(home) -> list:
        turns.run(home, sets=20, reviews=False)
        page = (home / "turns/page.md").read_text(encoding="utf-8")
        return sorted(line for line in page.splitlines() if line.startswith("- One of "))

    used = project("used", 0.001)
    assert groups(used) == []
    notes(used, 0.1)
    assert groups(used) == groups(project("new", 0.1)) and len(groups(used)) == 3
    page = (used / "turns/page.md").read_text(encoding="utf-8")
    assert "In the comparison of sets: in a group of which one is needed." in page


def test_a_candidate_that_raises_the_criterion_is_said_to_raise_it():
    row = {"name": "wave", "falls_in_all": -3.8, "criterion_falls": -3.8, "chi_square_falls": 1.4}
    assert "The best, wave, raises it by 3.8." in " ".join(_said([row]))
    row |= {"falls_in_all": -0.04, "criterion_falls": -0.04}
    assert "The best, wave, changes it by less than 0.1." in " ".join(_said([row]))


PROJECT = """[problem]
name = "sizes"
what = "a simulated curve"
abscissa = "place"
abscissa_unit = "mm"
value = "signal"
value_unit = "V"

[covariates.setting]
unit = "1"

[[trace]]
file = "traces/1.csv"
columns = ["place", "signal"]
setting = 1.0

[noise]
from = "value"
value = 0.01

[addenda]
model = "model.py"
"""
LEVEL = """SHARED, OWN = (), ("level",)
START_SHARED = []
NAME = "a level"


def model(x, shared, own, design):
    return own[0] + 0.0 * x


def start_own(record):
    return [float(record.y.mean())]
"""
CAUSE = """import numpy as np
from twinfit.mechanisms import Mechanism


def wrap(model, problem, n):
    return lambda x, s, o, d: model(x, s[:n], o, d) + s[n] * (FORM)


term = Mechanism("NAME", "a shape", "size of NAME", 0.05, wrap, lower=0.0, upper=2.0)
effect = "NAME"
why = "a disturbance of the form NAME is possible in this apparatus"
"""


def test_the_moments_of_a_displacement_and_of_a_tail_are_those_of_their_docstrings():
    """The asymmetry of `displaced` was said to point to larger abscissas, and `tail` to add the
    relative area a."""
    from twinfit import mechanisms

    x = np.linspace(-60.0, 60.0, 12001)

    def curve(x, shared, own, design):
        return own[0] * np.exp(-0.5 * ((x - own[1]) / 3.0) ** 2)

    record = Record(x, curve(x, (), (1.0, 0.0), {}), 1.0)
    base = Problem(
        [record],
        curve,
        (),
        ("height", "center"),
        [],
        lambda r: [1.0, 0.0],
        center=lambda s, o, d: o[1],
    )

    def moments(term, a):
        f = term.wrap(base.model, base, 0)(x, np.array([a]), np.array([1.0, 0.0]), {})
        area = np.trapezoid(f, x)
        mean = np.trapezoid(f * x, x) / area
        second, third = (np.trapezoid(f * (x - mean) ** k, x) / area for k in (2, 3))
        return area / np.trapezoid(record.y, x), mean, second, third

    _, mean, second, third = moments(mechanisms.displaced(6.0), 1.0)
    assert abs(mean) < 1e-6 and second == pytest.approx(9.0 + 6.0**2 / 18.0, rel=1e-4)
    assert third == pytest.approx(-(6.0**3) / 135.0, rel=1e-3)
    assert moments(mechanisms.tail(), 0.1)[0] == pytest.approx(1.05, rel=1e-3)
    assert moments(mechanisms.tail(side="lower"), 0.1)[3] < 0.0 < moments(mechanisms.tail(), 0.1)[3]
