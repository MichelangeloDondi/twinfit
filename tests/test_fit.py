"""Tests of the fit on problems in which the data do not determine a parameter, or determine it
weakly, and of the search beside such a parameter. Six of them are controls, in which the data
determine the parameter and its standard deviation must stay. They need the package and pytest only:

    python -m pip install pytest
    python -m pytest tests
"""

import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from twinfit import twin
from twinfit.fit import fit
from twinfit.problem import Problem, Record

T = np.linspace(-4, 4, 101)


def three_lines(kind, noise=0.01, seed=42):
    """Three Lorentzian lines with a shared half width and one more parameter for each line: an
    extra width that adds to the shared one (`extra`), or a level (`level`). The shared width lies
    in [0.1, 2], the other parameter in [0, 2]."""
    rng = np.random.default_rng(seed)

    def model(x, shared, own, design):
        if kind == "extra":
            return 1 / (1 + (x / (shared[0] + own[0])) ** 2)
        return 1 / (1 + (x / shared[0]) ** 2) + own[0]

    records = [
        Record(T, model(T, [1], [0], {}) + noise * rng.normal(size=T.size), 0.01) for _ in range(3)
    ]
    return Problem(
        records,
        model,
        ["common width"],
        ["extra width" if kind == "extra" else "level"],
        [1.0],
        [[0.0]] * 3,
        bounds_shared=([0.1], [2.0]),
        bounds_own=([0.0], [2.0]),
    )


def chi_square(problem, shared, own):
    return sum(
        float(np.sum(problem.whitened(k, shared, own[k]) ** 2)) for k in range(len(problem.records))
    )


@pytest.mark.parametrize("noise", [0.0, 0.01])
def test_a_common_width_beside_an_extra_width_of_each_line_has_no_standard_deviation(noise):
    """The data determine the three sums and not the common width. The versions from 0.0.7 to 0.2.7
    returned 0.99713 ± 0.00326 for it."""
    problem = three_lines("extra", noise)
    result = fit(problem)
    assert not np.isfinite(result.sd[0])
    assert result.no_bar(0, problem.shared).startswith(
        "not told apart from the extra width of each record"
    )
    assert result.interchangeable == ((0, ("extra width",)),)
    ((j, low, high),) = result.unchanged_between
    sums = result.shared[0] + result.own[:, 0]
    # down to its bound, up until one extra width reaches zero
    assert j == 0 and abs(low - 0.1) < 1e-9 and abs(high - sums.min()) < 1e-6
    for value in (low, 0.5 * (low + high), high):  # chi square is the same along the whole interval
        own = (sums - value).reshape(-1, 1)
        assert abs(chi_square(problem, np.array([value]), own) - result.chi2) < 1e-7
    assert result.dof == problem.samples - 3  # three fitted widths


def test_the_fit_of_a_common_width_beside_extra_widths_ends_for_every_seed_of_the_noise():
    """An earlier search ended on five of these twelve sets, and said on the seven others that it
    had not ended."""
    for seed in range(12):
        problem = three_lines("extra", seed=seed)
        result = fit(problem)
        assert (
            result.converged
            and not np.isfinite(result.sd[0])
            and result.interchangeable == ((0, ("extra width",)),)
        ), seed
        assert result.dof == problem.samples - 3, seed


@pytest.mark.parametrize("unit", [1e-6, 1e4, 1e9])
def test_the_common_width_is_reported_as_undetermined_in_every_unit_of_the_abscissa(unit):
    """With the abscissa and the widths in hertz, of order 1e9, an earlier code returned the common
    width with a standard deviation: the derivative by an extra width at zero was taken with a step
    of 1e-8 in every unit, where the model does not change. This is one test for three units."""
    rng = np.random.default_rng(0)
    x = T * unit

    def model(x, shared, own, design):
        return 1 / (1 + (x / (shared[0] + own[0])) ** 2)

    records = [
        Record(x, model(x, [unit], [0.0], {}) + 0.01 * rng.normal(size=x.size), 0.01)
        for _ in range(3)
    ]
    result = fit(
        Problem(
            records,
            model,
            ["common width"],
            ["extra width"],
            [0.9 * unit],
            [[0.0]] * 3,
            bounds_shared=([0.1 * unit], [3 * unit]),
            bounds_own=([0.0], [2 * unit]),
        )
    )
    assert (
        result.converged
        and not np.isfinite(result.sd[0])
        and result.interchangeable == ((0, ("extra width",)),)
    )


def test_a_fit_that_is_linear_in_every_parameter_ends_at_the_least_squares():
    """Three records, each a polynomial of degree 7 with its own coefficients and one shared
    coefficient of the next power, on an abscissa of half width 0.2. The best point is that of a
    linear least squares, which numpy gives. An earlier search stopped at a chi square of 28.8 and
    reported nonconvergence. The best chi square is 6.27."""
    degree, points, half = 7, 14, 0.2
    x = np.linspace(-half, half, points)
    rng = np.random.default_rng(0)

    def model(x, shared, own, design):
        return sum(own[i] * x**i for i in range(degree + 1)) + shared[0] * x ** (degree + 1)

    start = [[0.3 * k + 1.0 / (i + 1) for i in range(degree + 1)] for k in range(3)]
    records = [
        Record(x, model(x, [2.0], start[k], {}) + 0.01 * rng.normal(size=points), 0.01)
        for k in range(3)
    ]
    result = fit(
        Problem(
            records,
            model,
            ["shared coefficient"],
            [f"coefficient {i}" for i in range(degree + 1)],
            [1.0],
            start,
        )
    )
    powers = np.vander(x / half, degree + 2, increasing=True)
    columns = np.zeros((3 * points, 3 * (degree + 1) + 1))
    for k in range(3):
        columns[k * points : (k + 1) * points, k * (degree + 1) : (k + 1) * (degree + 1)] = powers[
            :, : degree + 1
        ]
        columns[k * points : (k + 1) * points, -1] = powers[:, degree + 1]
    y = np.concatenate([record.y for record in records])
    best = np.linalg.lstsq(columns, y, rcond=None)[0]
    chi_square_best = float(np.sum((y - columns @ best) ** 2)) / 0.01**2
    assert result.converged and abs(result.chi2 - chi_square_best) < 1e-6 * chi_square_best


def test_a_level_of_each_line_leaves_the_common_width_determined():
    problem = three_lines("level")
    result = fit(problem)
    assert result.converged and result.no_bar(0, problem.shared) is None
    assert abs(result.shared[0] - 1.0) < 0.01 and 0.001 < result.sd[0] < 0.006


def test_a_reference_line_determines_the_common_width():
    """The extra width acts on two lines of three. The third fixes the common width."""
    rng = np.random.default_rng(3)

    def model(x, shared, own, design):
        return 1 / (1 + (x / (shared[0] + own[0] * design["own"])) ** 2)

    records = [
        Record(
            T,
            model(T, [1.0], [0.0], {"own": 0.0}) + 0.01 * rng.normal(size=T.size),
            0.01,
            {"own": float(k > 0)},
        )
        for k in range(3)
    ]
    problem = Problem(
        records,
        model,
        ["common width"],
        ["extra width"],
        [1.0],
        [[0.0]] * 3,
        bounds_shared=([0.1], [2.0]),
        bounds_own=([0.0], [2.0]),
    )
    result = fit(problem)
    assert (
        result.converged
        and result.no_bar(0, problem.shared) is None
        and abs(result.shared[0] - 1.0) < 0.02
        and 0.001 < result.sd[0] < 0.006
    )


def test_a_standard_deviation_beside_a_parameter_at_a_bound_is_given_again_with_the_bound_free():
    """Two lines 1000 times more precise than a third, each with an extra width that is zero in
    truth and cannot be negative. The third line determines the common width to 0.0033. This fit
    ends with one extra width at zero: `sd` holds it there and gives 3.3e-6, and `sd_released` gives
    the standard deviation with the bound free."""
    rng = np.random.default_rng(3)

    def model(x, shared, own, design):
        return 1 / (1 + (x / (shared[0] + own[0] * design["own"])) ** 2)

    records = []
    for k in range(3):
        sd = 0.01 / (1000.0 if k < 2 else 1.0)
        design = {"own": 1.0 if k < 2 else 0.0}
        records.append(
            Record(T, model(T, [1.0], [0.0], design) + sd * rng.normal(size=T.size), sd, design)
        )
    problem = Problem(
        records,
        model,
        ["common width"],
        ["extra width"],
        [1.0],
        [[0.0]] * 3,
        bounds_shared=([0.1], [2.0]),
        bounds_own=([0.0], [2.0]),
    )
    result = fit(problem)
    assert result.converged and result.held == 2 and result.own[0, 0] == 0.0
    assert 3.2e-6 < result.sd[0] < 3.3e-6 and 0.0032 < result.sd_released[0] < 0.0033


def test_an_area_beside_such_a_width_keeps_its_standard_deviation():
    """Three lines of unit area and half width common + extra. The common width has no standard
    deviation, and the area keeps that of the fit in which the extra widths may be negative, so that
    none is held at its bound."""
    rng = np.random.default_rng(3)

    def model(x, shared, own, design):
        width = shared[0] + own[0]
        return shared[1] / (width * (1 + (x / width) ** 2))

    records = [
        Record(T, model(T, [0.8, 1.0], [0.0], {}) + 0.01 * rng.normal(size=T.size), 0.01)
        for _ in range(3)
    ]
    area = []
    for lowest in (0.0, -0.5):
        problem = Problem(
            records,
            model,
            ["common width", "area"],
            ["extra width"],
            [0.8, 1.0],
            [[0.0]] * 3,
            bounds_shared=([0.05, 0.1], [3.0, 3.0]),
            bounds_own=([lowest], [2.0]),
        )
        area.append(fit(problem).sd[1])
    assert abs(area[0] - 0.0016683) < 2e-7 and abs(area[0] - area[1]) < 1e-7


@pytest.mark.parametrize("kind", ["offset", "slope", "rate"])
@pytest.mark.parametrize("curves", [1, 3])
def test_a_shared_parameter_that_each_curve_replaces_is_not_counted(kind, curves):
    """A shared parameter and a parameter of each curve that enter by their sum, with no bounds. An
    earlier code returned a standard deviation of more than 1e12 times the value, and counted one
    fitted parameter too many."""
    x = np.linspace(-1, 1, 31)

    def model(x, shared, own, design):
        z = shared[0] + own[0]
        return z + 0 * x if kind == "offset" else z * x if kind == "slope" else np.exp(z * x)

    problem = Problem(
        [Record(x, model(x, [1], [1], {}), 0.1) for _ in range(curves)],
        model,
        ["common"],
        ["local"],
        [1.0],
        [[1]] * curves,
    )
    result = fit(problem)
    assert result.converged and not np.isfinite(result.sd[0])
    assert result.no_bar(0, problem.shared).startswith(
        "not told apart from the local of each record"
    )
    assert result.dof == curves * (x.size - 1)


def test_a_fit_with_bounds_does_not_evaluate_the_model_outside_them():
    """An earlier code evaluated a centre bounded to [0, 2] at -1e-8, in a second search without
    bounds."""
    x = np.linspace(-1, 1, 31)
    outside = []
    for kind in ("linear", "exponential", "lorentzian"):

        def curve(x, a, kind=kind):
            return (
                a * x
                if kind == "linear"
                else np.exp(a * x)
                if kind == "exponential"
                else 1 / (1 + ((x - a) / 0.1) ** 2)
            )

        def model(x, shared, own, design, kind=kind, curve=curve):
            if not 0.0 <= shared[0] <= 2.0:
                outside.append((kind, float(shared[0])))
                raise RuntimeError("outside the domain of the model")
            return curve(x, shared[0])

        for start in (0.0, 0.01, 0.5, 1.9, 2.0):
            for truth in (-1, 0, 0.2, 1.9, 2, 2.2, 5):
                result = fit(
                    Problem(
                        [Record(x, curve(x, truth), 0.1)],
                        model,
                        ["a"],
                        [],
                        [start],
                        [[]],
                        bounds_shared=([0.0], [2.0]),
                    )
                )
                assert 0.0 <= result.shared[0] <= 2.0
    assert outside == []


def test_a_record_refuses_a_noise_that_the_simulation_does_not_support():
    x = np.linspace(-1, 1, 31)
    for sd, correlation in (
        (np.inf, 0.0),
        (np.nan, 0.0),
        (1.0, 1.1),
        (1.0, np.nan),
        (1.0, -0.8),
        (1.0, 1.0),
        (1.0, True),
    ):
        with pytest.raises(ValueError):
            Record(x, x, sd, correlation=correlation)
    with pytest.raises(ValueError):
        twin.drawn(np.random.default_rng(16), np.arange(50), -0.8)
    drawn = twin.drawn(np.random.default_rng(16), np.arange(50000.0), 0.8)
    assert abs(float(np.corrcoef(drawn[:-1], drawn[1:])[0, 1]) - 0.8) < 0.02


def test_a_noise_of_one_size_is_given_for_every_sample():
    """A short straight curve gave one number in place of one value for each sample."""
    from twinfit import noise

    rng = np.random.default_rng(3)
    for y in (np.linspace(0.0, 1.0, 50), 1.0 + 0.1 * rng.standard_normal(30)):
        size = noise.from_neighbours([y])[0]
        assert size.shape == y.shape and np.all(size > 0.0)


def test_the_standard_deviation_of_a_mean_contains_a_declared_correlation():
    """The mean of 100 samples of unit noise: 0.100 for independent samples, 0.415 for an AR(1)
    coefficient of 0.9."""
    t = np.arange(100.0)
    for correlation in (0.0, 0.9):
        problem = Problem(
            [Record(t, np.ones(100), 1.0, correlation=correlation)],
            lambda x, shared, own, design: shared[0] + 0 * x,
            ["offset"],
            [],
            [1.0],
            [[]],
        )
        result = fit(problem)
        mean = float(np.sqrt(np.mean(correlation ** np.abs(t[:, None] - t))))
        assert abs(mean - {0.0: 0.1, 0.9: 0.414729}[correlation]) < 1e-6
        assert abs(result.sd[0] - mean) < 1e-9 and result.correlated == (correlation > 0)


def test_the_example_of_the_notes_on_which_parameters_the_data_determine():
    path = Path(__file__).resolve().parents[1] / "docs" / "NUMERICS.md"
    if not path.is_file():
        pytest.skip("the notes are in the public repository")
    page = path.read_text(encoding="utf-8")
    # the first example after the heading
    section = page[page.index("## Which parameters the data determine") :]
    code, shown = re.search(
        r"```python\n(.*?)```\n\n```\n(.*?)```", section, flags=re.DOTALL
    ).groups()
    ran = subprocess.run(
        [sys.executable, "-W", "ignore", "-c", code], capture_output=True, text=True, check=False
    )
    assert ran.returncode == 0, ran.stderr[-600:]
    got, want = ran.stdout.splitlines(), shown.splitlines()
    assert got[:3] == want[:3]  # at one density the two widths are not told apart
    number = re.compile(r"(\d+\.\d+) ± (\d+\.\d+)")
    # at three densities both are determined, to the digits that the page shows
    for a, b in zip(got[4:], want[4:]):
        (va, sa), (vb, sb) = [tuple(map(float, number.search(line).groups())) for line in (a, b)]
        assert abs(va - vb) <= 0.002 and abs(sa - sb) <= 0.002, (a, b)


def two_heights(separation, sigma, half, seed):
    """Three spectra y_k(x) = 100 + (a + b_k) x + h1 / (1 + x^2) + h2 / (1 + (x / (1 +
    separation))^2) on a symmetric grid: the shared slope a and the slope b_k of each curve add, so
    a is not determined, and the two heights are determined weakly, by the separation of their
    widths. The slope is odd and the heights are even, so the first leaves the bars of the others as
    they are: that of h2 is read from the even columns alone. Were the noisiest column to set the
    cut of every direction, the weak direction of the two heights would be left out, and h2 would
    keep a bar 4e5 times too small."""
    width = 1.0 + separation

    def model(x, shared, own, design):
        return (
            100.0
            + (shared[0] + own[0]) * x
            + shared[1] / (1.0 + x**2)
            + shared[2] / (1.0 + (x / width) ** 2)
        )

    x = np.linspace(-half, half, 101)
    rng = np.random.default_rng(seed)
    records = [
        Record(
            x,
            model(x, [0.0, 1.0, 1.0], [0.0], {}) + sigma * rng.standard_normal(x.size),
            np.full(x.size, sigma),
            {},
            f"curve {k}",
        )
        for k in range(3)
    ]
    problem = Problem(records, model, ("a", "h1", "h2"), ("b",), [0.0, 0.5, 0.5], lambda rec: [0.0])
    even = np.column_stack([np.tile(1 / (1 + x**2), 3), np.tile(1 / (1 + (x / width) ** 2), 3)])
    return problem, sigma * np.sqrt(np.linalg.inv(even.T @ even)[1, 1]), 3 * x.size - 5


def ended_from_four_starts(problem, starts):
    """The fits of `problem` from each of the four starts that end. These cases sit at the rounding
    of the derivatives, and whether the search ends there follows the rounding of the machine:
    GitHub's runners did not see some of them end that end on a Mac. The standard deviation of a fit
    that ends is what the tests read, and at least one must end."""
    ended = [out for out in (fit(problem, shared0=start) for start in starts) if out.converged]
    assert ended, "no search of the four ended"
    return ended


@pytest.mark.parametrize(
    "separation, sigma, half, seed",
    [(1e-5, 1e-6, 5.0, 2), (1e-5, 1e-6, 2.0, 1), (3e-6, 1e-6, 5.0, 1)],
)
def test_a_weak_pair_of_heights_beside_a_slope_that_each_curve_replaces_keeps_its_standard_deviation(
    separation, sigma, half, seed
):
    problem, sd_h2, dof = two_heights(separation, sigma, half, seed)
    for out in ended_from_four_starts(
        problem, ([0.0, 0.5, 0.5], [0.1, 0.6, 0.4], [0.0, 0.9, 1.1], [-0.2, 0.3, 0.8])
    ):
        # and not from h1 and h2
        assert out.no_bar(0, problem.shared).startswith("not told apart from the b of each record")
        assert np.isfinite(out.sd[2]) and abs(out.sd[2] / sd_h2 - 1.0) < 0.01, (out.sd[2], sd_h2)
        assert out.dof == dof


def test_with_the_bounds_free_a_parameter_that_the_curves_do_not_fix_has_no_standard_deviation():
    """y_k = (a + b_k) x, b_k in [0, 0.3]: the first curve holds b_1 at 0 and the second b_2 at 0.3,
    so a has a standard deviation with them held. With every bound free a + b_k is all that the
    curves fix: `sd_released` is infinite for a, and not a finite number that the rounding of the
    derivatives makes."""
    x = np.linspace(-1.0, 1.0, 51)

    def model(x, shared, own, design):
        return (shared[0] + own[0]) * x

    rng = np.random.default_rng(4)
    records = [
        Record(
            x,
            model(x, [1.0], [b], {}) + 0.01 * rng.standard_normal(x.size),
            np.full(x.size, 0.01),
            {},
            f"curve {k}",
        )
        for k, b in enumerate((-0.5, 0.5, 0.1))
    ]
    out = fit(
        Problem(
            records,
            model,
            ("a",),
            ("b",),
            [0.8],
            lambda rec: [0.1],
            bounds_shared=([-5.0], [5.0]),
            bounds_own=lambda rec: ([0.0], [0.3]),
        )
    )
    assert out.converged and np.isfinite(out.sd[0])
    assert out.sd_released[0] == np.inf


@pytest.mark.parametrize(
    "separation, sigma, half, seed", [(3e-6, 1e-6, 2.0, 2), (3e-6, 1e-6, 5.0, 4)]
)
def test_a_weak_pair_of_heights_beside_two_shared_slopes_that_add_keeps_its_standard_deviation(
    separation, sigma, half, seed
):
    """The spectra of `two_heights` with the slope shared twice, (a1 + a2) x, and no parameter of
    each curve: a1 and a2 are not told apart, and the two heights are. The rounding of the slopes
    must not cut the weak direction of the heights too, which would then be said not told apart from
    each other, with one degree of freedom too many."""
    width = 1.0 + separation

    def model(x, shared, own, design):
        return (
            100.0
            + (shared[0] + shared[1]) * x
            + shared[2] / (1.0 + x**2)
            + shared[3] / (1.0 + (x / width) ** 2)
        )

    x = np.linspace(-half, half, 101)
    rng = np.random.default_rng(seed)
    records = [
        Record(
            x,
            model(x, [0.0, 0.0, 1.0, 1.0], [], {}) + sigma * rng.standard_normal(x.size),
            np.full(x.size, sigma),
            {},
            f"curve {k}",
        )
        for k in range(3)
    ]
    problem = Problem(
        records, model, ("a1", "a2", "h1", "h2"), (), [0.0, 0.0, 0.5, 0.5], lambda rec: []
    )
    even = np.column_stack([np.tile(1 / (1 + x**2), 3), np.tile(1 / (1 + (x / width) ** 2), 3)])
    sd_h2 = sigma * np.sqrt(np.linalg.inv(even.T @ even)[1, 1])
    for out in ended_from_four_starts(
        problem,
        ([0.0, 0.0, 0.5, 0.5], [0.1, -0.1, 0.6, 0.4], [0.0, 0.0, 0.9, 1.1], [-0.2, 0.0, 0.3, 0.8]),
    ):
        assert out.no_bar(0, ("a1", "a2", "h1", "h2")) == "not told apart from a2"
        assert np.isfinite(out.sd[3]) and abs(out.sd[3] / sd_h2 - 1.0) < 0.01, (out.sd[3], sd_h2)
        assert out.dof == 3 * x.size - 3


def slope_and_offset(eps, sigma, seed):
    """One spectrum y(x) = (a + b) x + eps b + c on 65 points of [-1, 1], with a + b = 2 and c =
    0.1. The curve is unchanged by (a, b, c) -> (a + t, b - t, c + eps t) for every t, so the data
    fix a + b and c + eps b, and c only where eps = 0. With its offset c, such a model stands for a
    small response eps b of a parameter whose main effect another parameter compensates. Returns the
    problem and the four starts, each at the least-squares line with a different split of the
    slope."""
    x = np.linspace(-1.0, 1.0, 65)

    def model(x, shared, own, design):
        return (shared[0] + shared[1]) * x + (eps * shared[1] + shared[2])

    rng = np.random.default_rng(seed)
    y = 2.0 * x + eps + 0.1 + sigma * rng.standard_normal(x.size)
    slope, offset = np.linalg.lstsq(np.c_[x, np.ones_like(x)], y, rcond=None)[0]
    problem = Problem(
        [Record(x, y, np.full(x.size, sigma), {}, "curve")],
        model,
        ("a", "b", "c"),
        (),
        [slope - 1.0, 1.0, offset - eps],
        lambda rec: [],
    )
    starts = [[slope - 1.0 + s, 1.0 - s, offset - eps * (1.0 - s)] for s in (0.0, 0.3, -0.5, 0.9)]
    return problem, starts


@pytest.mark.parametrize("eps, sigma", [(1e-7, 1e-9), (1e-8, 1e-6), (1e-10, 1e-11)])
def test_an_offset_that_moves_with_two_slopes_that_add_has_no_standard_deviation(eps, sigma):
    """Read on the directions that the data fix, c would keep the standard deviation of c + eps b,
    sigma / sqrt(65), however small its share of the direction that they do not fix: at eps = 1e-7
    and a noise of 1e-9, a move of t = 0.5 changes c by 403 such standard deviations with the curve
    unchanged."""
    problem, starts = slope_and_offset(eps, sigma, 0)
    for out in ended_from_four_starts(problem, starts):
        assert not np.isfinite(out.sd[2]), out.sd
        assert out.no_bar(2, problem.shared) == "not told apart from a, b"
        assert out.dof == 65 - 2


def test_an_offset_beside_two_slopes_that_add_keeps_its_standard_deviation_where_the_data_fix_it():
    """The control: at eps = 0 the data fix c, and its standard deviation is sigma / sqrt(65)."""
    problem, starts = slope_and_offset(0.0, 1e-9, 0)
    for out in ended_from_four_starts(problem, starts):
        assert np.isfinite(out.sd[2]) and abs(out.sd[2] / (1e-9 / np.sqrt(65)) - 1.0) < 0.01, out.sd
        assert out.dof == 65 - 2


def line_near_zero(seed):
    """65 points from -1 to 1 of the line 0.001 with a noise of 0.001, and its least squares slope
    and offset."""
    x = np.linspace(-1.0, 1.0, 65)
    y = 0.001 + 0.001 * np.random.default_rng(seed).standard_normal(x.size)
    slope, offset = np.linalg.lstsq(np.c_[x, np.ones_like(x)], y, rcond=None)[0]
    return x, y, slope, offset


@pytest.mark.parametrize("origin", [0.0, 1.0])
def test_an_offset_that_moves_with_two_slopes_that_add_has_no_standard_deviation_whatever_their_origin(
    origin,
):
    """y = ((a - o) + (b - o)) x + c + 0.01 (b - o), fitted with a and b near o: (a + t, b - t, c +
    0.01 t) leaves the curve unchanged, so the data fix a + b and c + 0.01 b and not c. Versions
    0.2.8 to 0.2.11 moved along that direction in the size of the values, so at o = 0, where b is
    near zero, the largest move took c by 1e-8 of its standard deviation and c kept that of c + 0.01
    b, sigma / sqrt(65), while at o = 1 it had none."""
    for seed in range(4):
        x, y, slope, offset = line_near_zero(seed)

        def model(x, shared, own, design):
            return (
                ((shared[0] - origin) + (shared[1] - origin)) * x
                + shared[2]
                + 0.01 * (shared[1] - origin)
            )

        problem = Problem(
            [Record(x, y, np.full(x.size, 0.001), {}, "curve")],
            model,
            ("a", "b", "c"),
            (),
            [slope + origin, origin, offset],
            lambda rec: [],
        )
        out = fit(problem)
        assert out.converged and out.dof == 65 - 2
        assert (
            not np.isfinite(out.sd[2])
            and out.no_bar(2, problem.shared) == "not told apart from a, b"
        ), out.sd


@pytest.mark.parametrize("k", [0.1, 0.01, 0.0])
def test_an_offset_that_a_curvature_moves_with_two_slopes_that_add_has_no_standard_deviation(k):
    """y = (a + b) x + c + k b^2, fitted at b = 0: the direction (1, -1, 0) that the data do not fix
    does not move c at first order, but the curve is unchanged by (a + b - s, s, c + k (b^2 - s^2))
    for every s, so the data do not fix c. Versions 0.2.8 to 0.2.11 gave c the standard deviation of
    c + k b^2. The control: at k = 0 the data fix c, and its standard deviation is sigma /
    sqrt(65)."""
    for seed in range(4):
        x, y, slope, offset = line_near_zero(seed)

        def model(x, shared, own, design):
            return (shared[0] + shared[1]) * x + shared[2] + k * shared[1] ** 2

        problem = Problem(
            [Record(x, y, np.full(x.size, 0.001), {}, "curve")],
            model,
            ("a", "b", "c"),
            (),
            [slope, 0.0, offset],
            lambda rec: [],
        )
        out = fit(problem)
        assert out.converged and out.dof == 65 - 2
        if k:
            assert (
                not np.isfinite(out.sd[2])
                and out.no_bar(2, problem.shared) == "not told apart from a, b"
            ), out.sd
        else:
            assert abs(out.sd[2] / (0.001 / np.sqrt(65)) - 1.0) < 1e-5, out.sd


def three_slopes_and_offsets(eps, bounded):
    """Three spectra y_k(x) = (a + b) x + eps b + c + q_k x^2 with a curvature q_k of each curve, a
    = b = 1, c = 0.1 and a noise of 1e-6, with or without the bounds [0, 2] on a, b and c. Within
    the bounds a move of a and b by up to 1 each way leaves the curves unchanged, and moves c by up
    to eps."""
    x = np.linspace(-1.0, 1.0, 65)
    rng = np.random.default_rng(0)

    def model(x, shared, own, design):
        return (shared[0] + shared[1]) * x + (eps * shared[1] + shared[2]) + own[0] * x * x

    start = [1.0, 1.0, 0.1]
    records = [
        Record(
            x,
            model(x, start, [0.13], {}) + 1e-6 * rng.standard_normal(x.size),
            np.full(x.size, 1e-6),
            {},
            f"curve {k}",
        )
        for k in range(3)
    ]
    bounds = {"bounds_shared": ([0.0] * 3, [2.0] * 3)} if bounded else {}
    return Problem(records, model, ("a", "b", "c"), ("q",), start, lambda rec: [0.13], **bounds)


@pytest.mark.parametrize("bounded", [False, True])
def test_an_offset_beside_two_slopes_that_add_and_a_curvature_of_each_curve_has_no_standard_deviation(
    bounded,
):
    """With the bounds, the data leave c within an interval of +-1e-7 about the fitted value, wider
    than the 1.07e-7 of the standard deviation of c + eps b."""
    problem = three_slopes_and_offsets(1e-7, bounded)
    for out in ended_from_four_starts(
        problem, ([1.0, 1.0, 0.1], [1.2, 0.8, 0.1], [0.7, 1.3, 0.1], [1.5, 0.5, 0.1])
    ):
        assert not np.isfinite(out.sd[2]), out.sd
        assert out.no_bar(2, problem.shared) == "not told apart from a, b"


def test_an_offset_beside_two_slopes_that_add_and_a_curvature_of_each_curve_keeps_its_standard_deviation_where_the_data_fix_it():
    """The control of the case above, at eps = 0."""
    problem = three_slopes_and_offsets(0.0, True)
    for out in ended_from_four_starts(
        problem, ([1.0, 1.0, 0.1], [1.2, 0.8, 0.1], [0.7, 1.3, 0.1], [1.5, 0.5, 0.1])
    ):
        assert np.isfinite(out.sd[2])


def test_two_shared_slopes_that_add_have_no_standard_deviation():
    """Three spectra 100 + (a1 + a2) x + h / (1 + x^2) with a noise of 0.01: the data fix a1 + a2
    and h. Read from the normal matrix alone, a fit from a1 = 0.1, a2 = -0.1 gives a1 and a2 a
    standard deviation near 1900 and counts one degree of freedom too few, because the rounding of
    the normal matrix hides that the two columns are the same. The standard deviation of h is
    checked here too."""
    x = np.linspace(-2.0, 2.0, 101)

    def model(x, shared, own, design):
        return 100.0 + (shared[0] + shared[1]) * x + shared[2] / (1.0 + x**2)

    rng = np.random.default_rng(1)
    records = [
        Record(
            x,
            model(x, [0.2, 0.0, 1.0], [], {}) + 0.01 * rng.standard_normal(x.size),
            np.full(x.size, 0.01),
            {},
            f"curve {k}",
        )
        for k in range(3)
    ]
    problem = Problem(records, model, ("a1", "a2", "h"), (), [0.1, -0.1, 0.5], lambda rec: [])
    sd_h = 0.01 / np.sqrt(3 * np.sum(1.0 / (1.0 + x**2) ** 2))
    for out in ended_from_four_starts(
        problem, ([0.1, -0.1, 0.5], [-0.3, -0.1, 0.5], [0.0, 0.0, 0.5], [1.0, 0.5, 0.5])
    ):
        assert out.no_bar(0, problem.shared) == "not told apart from a2"
        assert abs(out.sd[2] / sd_h - 1.0) < 0.01, out.sd
        assert out.dof == 3 * x.size - 2
