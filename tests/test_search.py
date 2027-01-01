"""Tests of the search over sets of causes against every set fitted one by one."""

import math
from itertools import combinations, permutations

import numpy as np
import pytest
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import minimize_scalar, nnls

from twinfit.fit import fit
from twinfit.mechanisms import Mechanism, gaussian_width, level, second, tail
from twinfit.problem import Problem, Record
from twinfit.together import smallest_set

SD = 0.1


def level_of(records):
    return Problem(
        records,
        lambda x, shared, own, design: own[0] + 0 * x,
        (),
        ("level",),
        [],
        lambda record: [float(np.mean(record.y))],
    )


def needed(out) -> set:
    return {row["name"] for row in out["rows"].values() if row["state"] == "needed"}


@pytest.mark.parametrize("kind", ["linear", "square"])
def test_the_set_is_the_best_of_all_sets(kind):
    """Causes that add a column times their size, or times its square. The least chi square of every
    set is then that of a linear problem with bounds. The search changes two causes at once at most,
    so in one of these problems it ends in a set that is worse than the best by less than the
    limit."""
    x, right = np.linspace(-1.0, 1.0, 300), 0
    for seed in range(12):
        r = np.random.default_rng(seed)
        count = int(r.integers(4, 7))
        columns = np.column_stack(
            [
                sum(
                    r.normal() * np.exp(-0.5 * ((x - r.uniform(-1, 1)) / r.uniform(0.08, 0.6)) ** 2)
                    for _ in range(3)
                )
                for _ in range(count)
            ]
        )
        columns -= columns.mean(axis=0)
        columns /= np.linalg.norm(columns, axis=0)
        amount = np.where(r.random(count) < 0.5, SD * np.exp(r.uniform(1.1, 3.7, count)), 0.0)
        square = r.random(count) < 0.5 if kind == "square" else np.zeros(count, dtype=bool)
        y = 2.0 + columns @ amount + SD * r.normal(size=x.size)

        def term(k):
            def wrap(model, problem, n):
                return lambda x, shared, own, design: (
                    model(x, shared[:n], own, design)
                    + (shared[n] ** 2 if square[k] else shared[n]) * columns[:, k]  # noqa: B023
                )

            return Mechanism(str(k), "a shape", f"size {k}", 0.5, wrap, lower=0.0, upper=30.0)

        first = level_of([Record(x, y, SD)])
        out = smallest_set(first, [], first, fit(first), [(k, term(k)) for k in range(count)])
        z, pays, criterion = (y - y.mean()) / SD, math.log(x.size) + 2.0, {}
        for m in range(count + 1):
            for keys in combinations(range(count), m):
                left = nnls(columns[:, keys] / SD, z)[1] ** 2 if keys else float(z @ z)
                criterion[keys] = left + pays * m
        right += needed(out) == {str(k) for k in min(criterion, key=criterion.get)}
        over = out["chi_square"] + pays * len(needed(out)) - min(criterion.values())
        assert over < out["close"], seed
    assert right >= 11


# causes that act on the curve before them, so that their order matters: how each changes a curve y at
# its size s, where it starts and its bounds
AT = np.linspace(-10.0, 10.0, 401)
CAUSES = {
    "broadening": (
        lambda y, s: gaussian_filter1d(y, abs(s) / (AT[1] - AT[0]), mode="nearest") if s else y,
        (0.6, 0.0, 5.0),
    ),
    "gain slope": (lambda y, s: y * (1.0 + s * AT / 10.0), (0.1, -0.9, 0.9)),
    "saturation": (lambda y, s: y / (1.0 + s * y), (0.1, 0.0, 5.0)),
    "pedestal": (lambda y, s: y + s * np.exp(-0.5 * (AT / 3.0) ** 2), (0.05, -1.0, 1.0)),
}


def acting(name):
    act, (start, lower, upper) = CAUSES[name]

    def wrap(model, problem, n):
        return lambda x, shared, own, design: act(model(x, shared[:n], own, design), shared[n])

    return Mechanism(name, "a shape", f"size of {name}", start, wrap, lower=lower, upper=upper)


@pytest.mark.parametrize(
    "present",
    [
        {"gain slope": 0.125, "broadening": 0.51},
        {"broadening": 0.36, "gain slope": -0.098, "pedestal": 0.084},
        {"broadening": 1.43},
        {"gain slope": 0.2, "pedestal": 0.06},
    ],
)
def test_the_order_in_which_the_causes_are_listed_changes_nothing(present):
    """The present causes act on the line in this order. A broadening of the line and a slope of the
    gain give other curves in the other order, and a set fitted in one order alone left a misfit that
    absent causes took."""

    def line(width, own):
        return own[0] / (1.0 + ((AT - own[1]) / (0.5 * width)) ** 2) + own[2]

    y = line(2.0, (1.0, 0.1, 0.02))
    for name, size in present.items():
        y = CAUSES[name][0](y, size)
    noise = np.random.default_rng(4).normal(size=AT.size)
    first = Problem(
        [Record(AT, y + 0.004 * noise, 0.004)],
        lambda x, shared, own, design: line(shared[0], own),
        ("width",),
        ("height", "center", "base"),
        [2.0],
        lambda record: [float(np.max(record.y)), 0.0, 0.0],
    )
    for names in (list(CAUSES), list(CAUSES)[::-1]):
        out = smallest_set(first, [], first, fit(first), [(name, acting(name)) for name in names])
        assert needed(out) == set(present) and out["whole"], names
        # a fit in the right order leaves no more than the true curve does
        assert out["chi_square"] < float(noise @ noise), names


def test_two_terms_of_the_package_that_do_not_commute_are_named_in_either_order():
    """A line with a tail on one side that a Gaussian broadens. With the broadening first in the list
    two absent causes were called needed."""
    x = np.linspace(-20.0, 20.0, 401)

    def lorentzian(x, center, width):
        return 1.0 / (1.0 + ((x - center) / width) ** 2)

    fine = np.arange(-80.0, 80.01, 0.02)
    tailed = lorentzian(fine, 0.0, 2.0) + 0.15 * np.where(
        fine > 0.0, lorentzian(fine, 0.0, 6.0), lorentzian(fine, 0.0, 2.0)
    )
    y = 0.1 + np.interp(x, fine, gaussian_filter1d(tailed, 1.5 / 0.02))
    first = Problem(
        [Record(x, y + 0.01 * np.random.default_rng(2).normal(size=x.size), 0.01)],
        lambda x, shared, own, design: own[0] * lorentzian(x, own[1], 2.0) + own[2],
        (),
        ("height", "center", "background"),
        [],
        lambda record: [1.0, 0.0, 0.1],
        centre=lambda shared, own, design: own[1],
    )
    terms = [gaussian_width(), tail(3.0, "upper"), second(6.0), level(3)]
    for listed in (terms, terms[::-1]):
        out = smallest_set(first, [], first, fit(first), list(enumerate(listed)))
        assert needed(out) == {terms[0].name, terms[1].name} and out["whole"]
        assert all(
            row["margin"] > out["close"] for row in out["rows"].values() if row["state"] == "needed"
        )


@pytest.mark.parametrize(
    "of_size, start, lower, upper, size",
    [
        (lambda a: a, 0.05, 0.02, 0.2, 0.03),
        (lambda a: a, 0.5, 0.001, 1.0, 0.03),
        (lambda a: -a, -0.05, -0.2, -0.02, -0.03),
        (lambda a: (a - 290.0) / 300.0, 300.0, 270.0, 320.0, 281.0),  # absent at 290
        (lambda a: 0.03 / a, 3.0, 0.05, np.inf, 1.0),  # weaker the larger the size
    ],
)
def test_a_cause_whose_size_cannot_be_zero_is_found(of_size, start, lower, upper, size):
    """The search promised such a cause a fall of chi square at first order with its size held inside
    limits that hold for a change in proportion to the size. It then left the cause out, and the page
    said that nothing was needed."""
    x = np.linspace(-20.0, 20.0, 401)
    line = 1.0 / (1.0 + (x / 2.0) ** 2)

    def adds(name, center, f, start, lower, upper):
        def wrap(model, problem, n):
            return lambda x, shared, own, design: (
                model(x, shared[:n], own, design) + f(shared[n]) * np.exp(-0.5 * (x - center) ** 2)
            )

        return Mechanism(name, "a shape", f"size of {name}", start, wrap, lower=lower, upper=upper)

    y = line + of_size(size) * np.exp(-0.5 * (x - 6.0) ** 2)
    first = Problem(
        [Record(x, y + 0.01 * np.random.default_rng(1).normal(size=x.size), 0.01)],
        lambda x, shared, own, design: own[0] * line + own[1],
        (),
        ("height", "background"),
        [],
        lambda record: [1.0, 0.0],
    )
    causes = [
        ("a", adds("bump at 6", 6.0, of_size, start, lower, upper)),
        ("b", adds("bump at -9", -9.0, lambda a: a, 0.05, 0.0, 0.2)),
    ]
    out = smallest_set(first, [], first, fit(first), causes)
    assert needed(out) == {"bump at 6"} and out["rows"]["a"]["margin"] > out["close"]
    assert abs(of_size(out["rows"]["a"]["value"]) - of_size(size)) < 0.01


def test_a_cause_that_acts_only_through_another_one_is_found_with_a_size_above_zero():
    """A pedestal, and its width, which changes nothing where the model has no pedestal. The width
    cannot be zero, and the search kept it at a bound where the two together were worse than none."""
    x = np.linspace(-20.0, 20.0, 401)
    line = 1.0 / (1.0 + (x / 2.0) ** 2)

    def model(x, shared, own, design):
        wide = np.exp(-0.5 * (x / (4.0 * design.get("width", 1.0))) ** 2)
        return own[0] * line + own[1] + design.get("pedestal", 0.0) * wide

    def sets(key, start, lower, upper):
        return Mechanism(
            key,
            "a shape",
            f"size of {key}",
            start,
            lambda model, problem, n: (
                lambda x, shared, own, design: model(
                    x, shared[:n], own, dict(design, **{key: float(shared[n])})
                )
            ),
            lower=lower,
            upper=upper,
        )

    y = model(x, [], [1.0, 0.1], {"pedestal": 0.05, "width": 1.6})
    y = y + 0.01 * np.random.default_rng(0).normal(size=x.size)
    first = Problem(
        [Record(x, y, 0.01)], model, (), ("height", "background"), [], lambda record: [1.0, 0.1]
    )
    causes = [("a", sets("width", 1.0, 0.3, 4.0)), ("b", sets("pedestal", 0.03, 0.0, 1.0))]
    out = smallest_set(first, [], first, fit(first), causes)
    assert out["whole"] and needed(out) == {"width", "pedestal"}
    assert abs(out["rows"]["a"]["value"] - 1.6) < 0.3


def acts(name, act, start=1.0):
    """A term that changes the curve that it is given: `act` of the curve, the abscissa and its size."""

    def wrap(model, problem, n):
        return lambda x, shared, own, design: act(
            np.asarray(model(x, shared[:n], own, design), dtype=float), x, shared[n]
        )

    return Mechanism(name, "a shape", f"size of {name}", start, wrap, lower=0.0, upper=4.0)


def in_every_listing(x, model, y, sd, causes):
    """The best set for each order in which the causes are listed."""
    first = Problem([Record(x, y, sd)], model, (), (), [], lambda record: [])
    for names in permutations(causes):
        listed = [(name, causes[name]) for name in names]
        yield names, smallest_set(first, [], first, fit(first), listed)


@pytest.mark.parametrize("noise", [0.0, 0.01])
def test_two_terms_that_agree_at_their_starting_sizes_alone_are_fitted_in_both_orders(noise):
    """With a squared they give the same curve in both orders at a size of one, where they begin. The
    search then left one order out: chi square was 0 in one listing and 9167 in the other."""
    x = np.linspace(-1.0, 1.0, 101)
    causes = {
        "a": acts("a", lambda y, x, a: (1 + a) * y + a**2),
        "b": acts("b", lambda y, x, b: (1 + b * x) * y + b * x),
    }
    y = 3.0 * x**2 + 4.0
    y = (1 + 0.5 * x) * y + 0.5 * x + noise * np.random.default_rng(0).normal(size=x.size)
    for names, out in in_every_listing(x, lambda x, *_: x**2 + 0 * x, y, 0.01, causes):
        assert out["whole"] and needed(out) == {"a", "b"}, names
        assert out["chi_square"] < (1e-3 if not noise else 130.0), names


def test_a_term_that_needs_two_others_before_it_is_found_in_every_listing():
    """Every two of the three commute on the first model. The third adds the product of what the two
    others made, so only the orders in which it comes last describe the curve."""
    x, parts = np.arange(100.0), [slice(25 * k, 25 * (k + 1)) for k in range(4)]

    def adds(part):
        def act(y, x, size):
            out = y.copy()
            out[parts[part]] += size
            return out

        return act

    def product(y, x, size):
        out = y.copy()
        out[parts[2]] += size
        out[parts[3]] += size * y[parts[0]].mean() * y[parts[1]].mean()
        return out

    causes = {"a": acts("a", adds(0)), "b": acts("b", adds(1)), "c": acts("c", product)}
    y = np.ones(100) + 0.01 * np.random.default_rng(1).normal(size=100)
    for names, out in in_every_listing(x, lambda x, *_: 0 * x, y, 0.01, causes):
        assert out["whole"] and needed(out) == {"a", "b", "c"}, names


def test_two_terms_that_do_nothing_on_the_first_model_are_fitted_in_both_orders():
    """A line, its detector that saturates and its slow detector. On a flat curve the two detectors do
    nothing, so nothing there says that their order matters."""
    x = np.linspace(-10.0, 10.0, 401)

    def slow(y, x, time):
        decay = np.exp(-(x[1] - x[0]) / max(time, 1e-6))
        out = y.copy()
        for k in range(1, x.size):
            out[k] = decay * out[k - 1] + (1.0 - decay) * y[k]
        return out

    causes = {
        "line": acts("line", lambda y, x, size: y + size / (1.0 + x**2)),
        "saturation": acts("saturation", lambda y, x, size: y / (1.0 + size * y), 0.3),
        "slow detector": acts("slow detector", slow, 0.3),
    }
    truth = {"line": 1.0, "saturation": 0.5, "slow detector": 0.4}
    rng = np.random.default_rng(4)
    for last in (("saturation", "slow detector"), ("slow detector", "saturation")):
        y = 0.0 * x
        for name in ("line", *last):
            y = causes[name].wrap(lambda x, *_, y=y: y, None, 0)(x, [truth[name]], [], {})
        y = y + 0.002 * rng.normal(size=x.size)
        for names, out in in_every_listing(x, lambda x, *_: 0 * x, y, 0.002, causes):
            assert out["whole"] and needed(out) == set(causes), (last, names)
            assert [name for name in out["in_order"] if name != "line"] == list(last), names


@pytest.mark.parametrize("seed", [1, 4, 6, 7, 11])
def test_three_causes_that_nearly_cancel_are_found_behind_two_others(seed):
    """The first three causes are there. The third takes back most of the first two, and the rest
    looks like the fourth and the fifth together, which describe the curve within its noise. No step
    of the search leads from the two to the three, since it changes two causes at once at most."""
    r, x = np.random.default_rng(seed), np.linspace(-1.0, 1.0, 150)
    u = np.linalg.qr(np.column_stack([np.ones(x.size), r.normal(size=(x.size, 6))]))[0][:, 1:]
    columns = u.copy()
    columns[:, 2] = 0.28 * u[:, 2] - 0.7 * (u[:, 0] + u[:, 1])
    columns[:, 3] = 0.84 * u[:, 2] + 0.54 * u[:, 3]
    columns[:, 4] = 0.84 * u[:, 2] - 0.54 * u[:, 3] + 0.6 * u[:, 4]
    y = 2.0 + SD * (columns @ [32.0, 32.0, 46.0, 0.0, 0.0, 0.0] + r.normal(size=x.size))

    def term(k):
        def wrap(model, problem, n):
            return lambda x, shared, own, design: (
                model(x, shared[:n], own, design) + SD * shared[n] * columns[:, k]
            )

        return Mechanism(f"cause {k}", "shape", f"size of cause {k}", 1.0, wrap, 0.0, 100.0)

    left, pays, least = (y - y.mean()) / SD, math.log(x.size) + 2.0, {}
    for n in range(7):
        for keys in combinations(range(6), n):
            least[keys] = (nnls(columns[:, keys], left)[1] if n else np.linalg.norm(left)) ** 2
    best = min(least, key=lambda keys: least[keys] + pays * len(keys))
    problem = level_of([Record(x, y, SD, {}, "a")])
    out = smallest_set(problem, [], problem, fit(problem), [(k, term(k)) for k in range(6)])
    assert best == (0, 1, 2)
    assert needed(out) == {f"cause {k}" for k in best}
    assert out["chi_square"] == pytest.approx(least[best], abs=1e-6)
    assert out["every_set"] == "fitted"


@pytest.mark.parametrize("seed", [2, 7, 27, 65, 106])
def test_a_shift_is_found_on_its_own_side_of_zero(seed):
    """A line that is shifted, and two or three shapes that can be there too, the first of them the
    shift at first order. Chi square then has a least value on each side of zero, and a fit that
    begins on the wrong side stays there: it says that an effect is missing, or takes more causes.
    The reference follows the shift through its range, the other sizes by linear least squares."""
    r, x, noise = np.random.default_rng(seed), np.linspace(-4.0, 4.0, 81), 0.025
    strength = (0.3, 0.7, 1.0)

    def line(p, t):
        return p / (1.0 + (x - p * t) ** 2)

    shapes = [
        np.array([p**2 * 2 * x / (1 + x**2) ** 2, p**2 / (1 + x**2) ** 2, p * x / (1 + x**2)])
        for p in strength
    ]
    amount, t = r.uniform(-0.3, 0.3, 3) * (r.random(3) < 0.5), r.uniform(-0.85, 0.85)
    records = [
        Record(
            x,
            line(p, t) + 0.1 * p + amount @ s + noise * r.normal(size=x.size),
            noise,
            {"strength": p, "place": i},
            str(i),
        )
        for i, (p, s) in enumerate(zip(strength, shapes))
    ]
    problem = Problem(
        records,
        lambda x, shared, own, design: line(design["strength"], 0.0) + own[0],
        (),
        ("level",),
        [],
        lambda record: [0.0],
    )

    def term(k):
        def wrap(model, problem, n):
            def new(x, shared, own, design):
                p, more = design["strength"], shared[n] * shapes[design["place"]][k - 1]
                more = line(p, shared[n]) - line(p, 0.0) if k == 0 else more
                return model(x, shared[:n], own, design) + more

            return new

        reach = 1.0 if k == 0 else 10.0
        return Mechanism(f"cause {k}", "shape", f"size of cause {k}", 0.1, wrap, -reach, reach)

    def left_by(t, others):
        a = np.vstack(
            [
                np.column_stack([np.outer(np.ones(x.size), np.eye(3)[i]), s[list(others)].T])
                for i, s in enumerate(shapes)
            ]
        )
        b = np.concatenate([rec.y - line(p, t) for p, rec in zip(strength, records)])
        rest = b - a @ np.linalg.lstsq(a, b, rcond=None)[0]
        return float(rest @ rest) / noise**2

    grid, least = np.linspace(-1.0, 1.0, 81), {}
    for n in range(4):
        for others in combinations(range(3), n):
            keys = tuple(k + 1 for k in others)
            least[keys] = left_by(0.0, others)
            at = np.array([left_by(t, others) for t in grid])
            least[(0, *keys)] = min(
                minimize_scalar(
                    left_by,
                    args=(others,),
                    bounds=(grid[max(j - 1, 0)], grid[min(j + 1, 80)]),
                    method="bounded",
                    options={"xatol": 1e-9},
                ).fun
                for j in np.argsort(at)[:3]
            )
    pays = math.log(3 * x.size) + 2.0
    best = min(least, key=lambda keys: least[keys] + pays * len(keys))
    out = smallest_set(problem, [], problem, fit(problem), [(k, term(k)) for k in range(4)])
    assert out["whole"]
    assert needed(out) == {f"cause {k}" for k in best}
    assert out["chi_square"] == pytest.approx(least[best], abs=1e-3)


@pytest.mark.parametrize("seed", range(5))
def test_two_causes_that_replace_a_third_are_found_when_one_is_at_its_bound(seed):
    """One cause is there, and two others together do the same. Each of the two alone stops at the
    bound of its size, and the second then differs from the first by 3% of its change. With the size
    of the first read as free the second promised next to nothing beside it, and twelve small causes
    were tried before it. So the causes that replace the one that is there were not named."""
    r, x, size = np.random.default_rng(seed), np.linspace(-1.0, 1.0, 400), 30.0 * SD
    bumps = [np.exp(-0.5 * ((x - c) / 0.05) ** 2) for c in np.linspace(-0.9, 0.9, 14)]
    u = np.linalg.qr(np.column_stack([np.ones(x.size), *bumps]))[0][:, 1:]
    second_half = math.sqrt(1.0 - 0.03**2) * u[:, 0] + 0.03 * u[:, 1]
    columns = {"present": u[:, 0] + second_half, "first half": u[:, 0], "second half": second_half}
    columns |= {f"small {j}": u[:, j] for j in range(2, 14)}
    y = 1.0 + size * columns["present"] + SD * r.normal(size=x.size)
    y += 2.2 * SD * u[:, 2:].sum(axis=1)  # each small cause is worth less than its parameter

    def term(name):
        def wrap(model, problem, n):
            return lambda x, shared, own, design: (
                model(x, shared[:n], own, design) + shared[n] * columns[name]
            )

        most = size if name.endswith("half") else 10.0 * size
        return Mechanism(name, "shape", f"size of {name}", 0.3 * size, wrap, 0.0, most)

    problem = level_of([Record(x, y, SD)])
    out = smallest_set(problem, [], problem, fit(problem), [(k, term(k)) for k in columns])
    groups = [set(group["keys"]) for group in out["one_of"]]
    assert out["every_set"] is None  # more causes than are ranked
    assert {"present", "first half"} in groups and {"present", "second half"} in groups
    assert any({"first half", "second half"} <= set(v["keys"]) for v in out["as_good"])
