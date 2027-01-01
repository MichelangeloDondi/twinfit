"""Which settings make the parameters of a line identifiable: a probe atom beside an ensemble that
holds one excitation.

The excitation sits on one atom of a Gaussian cloud whose center stands at a distance d from the
probe, or on one point-like partner at a known distance whose position jitters from shot to shot.
The probe's line is a Lorentzian moved by C / r^6, so that the line of many shots is the mixture of
Lorentzians over the distribution of shifts. The question is which plan of curves, at one number of
shots, holds the interaction coefficient C, the size of the cloud and the jitter of the distance,
and what it leaves undetermined. The bars are first order, from the Fisher information of binomial
counts at the true line, and are checked by fits to drawn counts.

Nothing here is a recorded datum. The program uses numpy, scipy and matplotlib and not the package.

    python probe_line.py first           writes first.json, the first-order bars of the plans
    python probe_line.py fits [N]        writes fits.json, N fits to drawn counts a plan, 200 by
                                         default (about 15 minutes on one core)
    python probe_line.py figure          writes probe_line.png from the two
    python probe_line.py free            the bars with the center, the width and the distances free,
                                         free.json
    python probe_line.py controls        controls.json: a second cloud in the place of the single
                                         atom, and a jitter of its own for the cloud and for the atom
    python probe_line.py check           the quadrature of the cloud's line against atoms drawn at
                                         random, a second route, and prints the largest difference
"""

import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
DELTA = np.linspace(-6.0, 6.0, 61)  # the detunings, in widths of the line
# the coefficient, the cloud's size, the jitter, in units where the cloud's rms size along each axis
# is one and the width of the line is one: the shift at a distance of 4 is one width
C0, S0, J0 = 4.0**6, 1.0, 0.25
# the height and the offset of a line, the shots at each detuning of one unit of exposure
AMP, OFF, M = 0.45, 0.03, 400
TRUTH = np.array([math.log(C0), S0, J0])
# the same number of shots in all, five units of 400 a detuning
PLANS = {
    "five distances of one cloud": [("cloud", d, 1.0) for d in (2.5, 3.5, 4.5, 5.5, 6.5)],
    "one cloud and one point-like partner": [("cloud", 2.75, 2.5), ("point", 3.5, 2.5)],
}


def shape_cloud(logC, sigma, jitter, d, nodes=(1600, 64)):
    """The mean line of the mixture over the Gaussian cloud: the axial coordinate has variance
    sigma^2 + jitter^2, the transverse two sigma^2 each. The density of the distance is integrated
    on a grid, atoms closer than 0.4 sigma left out."""
    nr, nx = nodes
    sa = math.sqrt(sigma**2 + jitter**2)
    r = 0.4 + (np.arange(nr) + 0.5) * (d + 9.0 * sa - 0.4) / nr
    g, gw = np.polynomial.legendre.leggauss(nx)
    x = r[:, None] * g[None, :]
    w = r[:, None] * gw[None, :]
    p = (
        w
        * np.exp(-0.5 * ((x - d) / sa) ** 2 - 0.5 * (r[:, None] ** 2 - x**2) / sigma**2)
        * (r[:, None] / sigma**2)
        / (math.sqrt(2 * np.pi) * sa)
    ).sum(axis=1)
    p /= p.sum()
    shift = np.exp(logC) / r**6
    return (p[None, :] / (1.0 + 4.0 * (DELTA[:, None] - shift[None, :]) ** 2)).sum(axis=1)


def shape_point(logC, jitter, d):
    """The mean line beside one point-like partner whose distance jitters by `jitter` about d."""
    z = np.linspace(-6.0, 6.0, 1201)
    r, w = d + jitter * z, np.exp(-0.5 * z**2)
    w = w / w.sum()
    shift = np.exp(logC) / np.maximum(r, 0.3) ** 6
    return (w[None, :] / (1.0 + 4.0 * (DELTA[:, None] - shift[None, :]) ** 2)).sum(axis=1)


def line(kind, p, d):
    return OFF + AMP * (
        shape_cloud(p[0], p[1], p[2], d) if kind == "cloud" else shape_point(p[0], p[2], d)
    )


def information(kind, d, shots):
    """The Fisher matrix of (log C, sigma, jitter) of one curve with its height and offset free."""
    cols = []
    for i, step in enumerate((1e-3, 1e-3, 1e-3)):
        a, b = TRUTH.copy(), TRUTH.copy()
        a[i] += step
        b[i] -= step
        cols.append((line(kind, a, d) - line(kind, b, d)) / (2 * step))
    y = line(kind, TRUTH, d)
    q = np.clip(y, 1e-4, 1 - 1e-4)
    w = shots / (q * (1 - q))
    A, B = np.array(cols).T, np.array([(y - OFF) / AMP, np.ones_like(y)]).T
    Fss, Fso, Foo = A.T @ (w[:, None] * A), A.T @ (w[:, None] * B), B.T @ (w[:, None] * B)
    F = Fss - Fso @ np.linalg.solve(Foo, Fso.T)
    return 0.5 * (F + F.T)


def lineshape(kind, p, d, center=0.0, width=1.0, distance=1.0):
    """The line of the mixture with the center and the width of the probe's own line, the distance
    of the curve scaled by `distance`."""
    if kind == "cloud":
        nr, nx = 1600, 64
        sa = math.sqrt(p[1] ** 2 + p[2] ** 2)
        r = 0.4 + (np.arange(nr) + 0.5) * (d * distance + 9.0 * sa - 0.4) / nr
        g, gw = np.polynomial.legendre.leggauss(nx)
        x = r[:, None] * g[None, :]
        w = r[:, None] * gw[None, :]
        q = (
            w
            * np.exp(
                -0.5 * ((x - d * distance) / sa) ** 2 - 0.5 * (r[:, None] ** 2 - x**2) / p[1] ** 2
            )
            * (r[:, None] / p[1] ** 2)
        ).sum(axis=1)
        q /= q.sum()
    else:
        z = np.linspace(-6.0, 6.0, 1201)
        r = d * distance + p[2] * z
        q = np.exp(-0.5 * z**2)
        q /= q.sum()
        r = np.maximum(r, 0.3)
    shift = np.exp(p[0]) / r**6
    return (
        q[None, :] / (1.0 + 4.0 * ((DELTA[:, None] - center - shift[None, :]) / width) ** 2)
    ).sum(axis=1)


def free_bars() -> dict:
    """The bar of C of the plan of one cloud and one point-like partner at one number of shots, with
    what its fit holds: the center and the width of the probe's line, shared by the curves, and the
    distance of each curve known to a share."""
    out = {}
    T = np.array([*TRUTH, 0.0, 1.0])
    for label, free, share in (
        ("the center and the width held", [0, 1, 2], None),
        ("the center free", [0, 1, 2, 3], None),
        ("the center and the width free", [0, 1, 2, 3, 4], None),
        ("the same, each distance to 1%", [0, 1, 2, 3, 4], 0.01),
        ("the same, each distance to 5%", [0, 1, 2, 3, 4], 0.05),
    ):
        tot = np.zeros((7, 7))
        for j, (kind, d, units) in enumerate(PLANS["one cloud and one point-like partner"]):
            f = lambda v: OFF + AMP * lineshape(kind, v[:3], d, v[3], v[4])  # noqa: E731
            cols = []
            for i in range(5):
                a, b = T.copy(), T.copy()
                a[i] += 1e-3
                b[i] -= 1e-3
                cols.append((f(a) - f(b)) / 2e-3)
            dd = (
                AMP
                * (
                    lineshape(kind, TRUTH, d, 0.0, 1.0, 1.001)
                    - lineshape(kind, TRUTH, d, 0.0, 1.0, 0.999)
                )
                / 2e-3
            )
            cols += [dd if m == j else np.zeros_like(dd) for m in range(2)]
            y = f(T)
            q = np.clip(y, 1e-4, 1 - 1e-4)
            w = M * units / (q * (1 - q))
            A, B = np.array(cols).T, np.array([(y - OFF) / AMP, np.ones_like(y)]).T
            tot += A.T @ (w[:, None] * A) - (A.T @ (w[:, None] * B)) @ np.linalg.solve(
                B.T @ (w[:, None] * B), B.T @ (w[:, None] * A)
            )
        keep = list(free)
        if share is not None:
            for m in range(2):
                tot[5 + m, 5 + m] += 1.0 / share**2
            keep += [5, 6]
        c = np.linalg.inv(tot[np.ix_(keep, keep)])
        out[label] = {
            "C": float(np.sqrt(c[0, 0])),
            "size": float(np.sqrt(c[1, 1]) / S0),
            "jitter": float(np.sqrt(c[2, 2]) / J0),
        }
    return out


def controls() -> dict:
    """Two questions about the plan of one cloud and one point-like partner. Does the partner make
    the difference? Its bars with a second cloud in the place of the partner, at the same distances
    and with the same shots. And what if the two distances do not jitter alike? Its bars with one
    jitter for each, and the size of the cloud from a fit that takes the jitter of the partner for
    both, where that of the cloud is another one."""
    (cloud, near, some), (point, far, others) = PLANS["one cloud and one point-like partner"]
    scale = np.array([1.0, S0, J0, J0])
    twice = information(cloud, near, M * some) + information(cloud, far, M * others)
    of_each = np.zeros((4, 4))  # log C, the size, the jitter of the cloud, that of the partner
    of_each[:3, :3] += information(cloud, near, M * some)
    of_each[np.ix_([0, 3], [0, 3])] += information(point, far, M * others)[np.ix_([0, 2], [0, 2])]
    bars = lambda F: (np.sqrt(np.diag(np.linalg.inv(F))) / scale[: len(F)]).tolist()  # noqa: E731

    def size(times: float) -> float:
        """The size that is fitted to the line of a cloud whose distance jitters so many times as
        much as that of the partner."""
        y = line(cloud, np.array([TRUTH[0], S0, times * J0]), near)
        error = np.sqrt(y * (1.0 - y) / (M * some))
        left = lambda v: (v[2] + v[1] * shape_cloud(TRUTH[0], v[0], J0, near) - y) / error  # noqa: E731
        return float(least_squares(left, [S0, AMP, OFF], x_scale=[0.1, 0.05, 0.02]).x[0])

    ratios = [0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0]
    return {
        "two_clouds": bars(twice),
        "a_jitter_for_each": bars(of_each),
        "jitter_of_the_cloud_over_that_of_the_partner": ratios,
        "size_with_one_jitter_fitted": [size(r) for r in ratios],
    }


def drawn_line(p, d, n: int = 400000, seed: int = 1) -> np.ndarray:
    """The line of the mixture by atoms drawn at random, a second route to the quadrature of
    `shape_cloud`, with the same cut at 0.4 sigma."""
    rng = np.random.default_rng(seed)
    x = d + math.sqrt(p[1] ** 2 + p[2] ** 2) * rng.normal(size=n)
    rho2 = p[1] ** 2 * rng.chisquare(2, size=n)
    r = np.sqrt(x**2 + rho2)
    r = r[r > 0.4 * p[1]]
    shift = np.exp(p[0]) / r**6
    return np.array([np.mean(1.0 / (1.0 + 4.0 * (v - shift) ** 2)) for v in DELTA])


def check() -> dict:
    return {
        f"{d:g}": float(np.max(np.abs(drawn_line(TRUTH, d) - shape_cloud(*TRUTH, d))))
        for d in (2.5, 3.5, 5.0, 6.5)
    }


def first() -> dict:
    out = {
        "shots_a_detuning_of_a_unit": M,
        "detunings": int(DELTA.size),
        "truth": {"C": C0, "size": S0, "jitter": J0},
        "plans": {},
    }
    for name, curves in PLANS.items():
        F = sum(information(kind, d, M * units) for kind, d, units in curves)
        cov = np.linalg.inv(F)
        bars = np.sqrt(np.diag(cov)) / np.array([1.0, S0, J0])
        corr = cov / np.sqrt(np.outer(np.diag(cov), np.diag(cov)))
        out["plans"][name] = {
            "curves": [[k, d, u] for k, d, u in curves],
            "bars": bars.tolist(),
            "correlation_of_C_and_size": float(corr[0, 1]),
            "correlation_of_size_and_jitter": float(corr[1, 2]),
        }
    out["point_alone"] = {
        "bars": (
            np.sqrt(
                np.diag(np.linalg.inv(information("point", 3.5, M * 5.0)[np.ix_([0, 2], [0, 2])]))
            )
            / np.array([1.0, J0])
        ).tolist()
    }
    return out


def one_fit(plan: str, seed: int) -> dict:
    rng = np.random.default_rng(
        int(hashlib.sha256(f"probe {plan} {seed}".encode()).hexdigest()[:12], 16)
    )
    data = []
    for kind, d, units in PLANS[plan]:
        m = int(round(M * units))
        p = np.clip(line(kind, TRUTH, d), 1e-4, 1 - 1e-4)
        data.append((kind, d, m, rng.binomial(m, p) / m))

    def residuals(v):
        out = []
        for i, (kind, d, m, y) in enumerate(data):
            mean = v[4 + 2 * i] + v[3 + 2 * i] * (
                shape_cloud(v[0], v[1], v[2], d) if kind == "cloud" else shape_point(v[0], v[2], d)
            )
            q = np.clip(mean, 1e-3, 1 - 1e-3)
            out.append((y - mean) / np.sqrt(q * (1 - q) / m))
        return np.concatenate(out)

    n = len(data)
    start = np.concatenate([[TRUTH[0] + 0.02, S0 * 1.03, J0 * 1.1], np.tile([AMP, OFF], n)])
    lo, hi = (
        np.concatenate([[TRUTH[0] - 3, 0.2, 0.01], np.tile([0.05, -0.2], n)]),
        np.concatenate([[TRUTH[0] + 3, 4.0, 2.0], np.tile([1.5, 0.3], n)]),
    )
    sol = least_squares(
        residuals,
        start,
        bounds=(lo, hi),
        x_scale=np.concatenate([[0.1, 0.1, 0.1], np.tile([0.05, 0.02], n)]),
        max_nfev=400,
    )
    cov = np.linalg.pinv(sol.jac.T @ sol.jac)
    bars = np.sqrt(np.maximum(np.diag(cov)[:3], 0.0))
    return {
        "error": (sol.x[:3] - TRUTH).tolist(),
        "bar": bars.tolist(),
        "on_a_bound": bool(np.any(np.minimum(sol.x[:3] - lo[:3], hi[:3] - sol.x[:3]) < 1e-6)),
        "ended": bool(sol.success),
    }


def fits(n: int = 200) -> dict:
    out = {"draws": n}
    for plan in PLANS:
        rows = [one_fit(plan, s) for s in range(4001, 4001 + n)]
        scale = np.array([1.0, S0, J0])
        err, bar = (
            np.array([r["error"] for r in rows]) / scale,
            np.array([r["bar"] for r in rows]) / scale,
        )
        with np.errstate(invalid="ignore", divide="ignore"):
            inside = np.abs(err) <= 1.96 * bar
        out[plan] = {
            "scatter": err.std(axis=0, ddof=1).tolist(),
            "median_bar": np.median(bar, axis=0).tolist(),
            "share_inside_1.96_bars": inside.mean(axis=0).tolist(),
            "fits_on_a_bound": int(sum(r["on_a_bound"] for r in rows)),
            "fits_not_ended": int(sum(not r["ended"] for r in rows)),
        }
    return out


def figure():
    """lines.png, the lines that the probe shows under the two plans and the uncertainty of each,
    and nuisance.png, what the second plan loses when the line, the distances or the jitter of the
    cloud are not known."""
    import sys as system

    system.path.insert(0, str(HERE.parents[1] / "docs" / "figures"))
    import style
    import matplotlib.pyplot as plt

    f, free, held = (
        json.loads((HERE / n).read_text()) for n in ("fits.json", "free.json", "controls.json")
    )
    fig = plt.figure(figsize=(style.WIDE, 4.5))
    axes = [
        fig.add_axes(box)
        for box in (
            [0.065, 0.15, 0.245, 0.68],
            [0.365, 0.15, 0.245, 0.68],
            [0.765, 0.15, 0.23, 0.68],
        )
    ]
    shades = {"cloud": plt.get_cmap("Oranges"), "point": plt.get_cmap("Blues")}
    for axis, letter, head, (name, curves) in zip(
        axes[:2], "ab", ("one cloud at five distances", "one cloud, one single atom"), PLANS.items()
    ):
        for k, (kind, d, units) in enumerate(curves):
            color = (
                style.BLUE
                if kind == "point"
                else style.ORANGE
                if len(curves) == 2
                else shades["cloud"](0.95 - 0.14 * k)
            )
            y = line(kind, TRUTH, d)
            axis.plot(DELTA, y, color=color, lw=2.2)
            top = int(np.argmax(y))
            if len(curves) == 2:
                axis.text(
                    DELTA[top] + (0.8 if kind == "point" else -0.65),
                    y[top] * (0.98 if kind == "point" else 0.92),
                    "atom,\nd = 3.5" if kind == "point" else "cloud,\nd = 2.75",
                    color=color,
                    va="center",
                    ha="left" if kind == "point" else "right",
                    fontsize=13,
                )
            elif k in (0, len(curves) - 1):
                axis.text(
                    2.55 if not k else 1.0,
                    0.125 if not k else y[top] * 0.93,
                    f"d = {d:g}",
                    color=color,
                    fontsize=13,
                    va="center",
                )
        axis.set(xlim=(-6, 6), xticks=[-5, 0, 5], xlabel="detuning, in linewidths")
        axis.set_ylim(0, None)
        style.letter(axis, letter)
        # the probe, and beside it what shifts its line
        sketch = axis.inset_axes([0.02, 0.6, 0.4, 0.36])
        sketch.set(xlim=(-0.5, 5), ylim=(-1.7, 1.7), aspect="equal")
        sketch.axis("off")
        for kind, y in (
            (("cloud", 0.0),) if len(curves) > 2 else (("cloud", 0.95), ("point", -0.95))
        ):
            sketch.plot(0, y, "o", color=style.INK, ms=8)
            sketch.annotate(
                "",
                xy=(2.35 if kind == "cloud" else 2.85, y),
                xytext=(0.45, y),
                arrowprops={
                    "arrowstyle": "<->",
                    "color": style.GRAY,
                    "lw": 1.2,
                    "shrinkA": 0,
                    "shrinkB": 0,
                },
            )
            sketch.text(1.4, y + 0.12, "d", ha="center", va="bottom", fontsize=12, color="#555555")
            if kind == "cloud":
                spots = np.random.default_rng(6).normal(size=(60, 2)) * (
                    0.42 if len(curves) > 2 else 0.3
                )
                sketch.plot(3.3 + spots[:, 0], y + spots[:, 1], ".", color=style.AMBER, ms=4, mew=0)
                sketch.plot(3.3 + spots[7, 0], y + spots[7, 1], "o", color=style.ORANGE, ms=6)
            else:
                sketch.plot(3.3, y, "o", color=style.BLUE, ms=8)
    axes[0].set_yticks([0, 0.2, 0.4])
    axes[1].set_yticks([0, 0.1, 0.2])
    axes[0].set_ylabel("excited fraction")
    names, right = ("interaction $C_6$", "cloud size", "distance jitter"), axes[2]
    for y in range(3):
        many, few = (100 * f[name]["scatter"][y] for name in PLANS)
        right.plot([few, many], [2 - y, 2 - y], color=style.SOFT, lw=3, zorder=1)
        right.plot(many, 2 - y, "o", color=style.ORANGE, ms=11)
        right.plot(few, 2 - y, "o", color=style.BLUE, ms=11)
        right.text(few, 2 - y + 0.2, f"{few:.1f}%", color=style.BLUE, ha="center", fontsize=13)
        right.text(
            many,
            2 - y + 0.2,
            f"{many:.0f}%" if many < 100 else f"{round(many, -1):.0f}%",
            color=style.ORANGE,
            ha="center",
            fontsize=13,
        )
    right.set_xscale("log")
    right.set(
        xlim=(0.7, 400),
        ylim=(-0.5, 2.6),
        yticks=[2, 1, 0],
        yticklabels=names,
        xticks=[1, 10, 100],
        xticklabels=["1", "10", "100"],
        xlabel="uncertainty (% of the true value)",
    )
    right.minorticks_off()
    right.tick_params(axis="y", length=0)
    style.letter(right, "c")
    style.save(fig, HERE / "lines.png")

    fig = plt.figure(figsize=(style.WIDE, 3.9))
    axis = fig.add_axes([0.075, 0.2, 0.565, 0.68])
    shift = fig.add_axes([0.75, 0.2, 0.24, 0.68])
    steps = (
        "line\nknown",
        "center\nfree",
        "and width\nfree",
        "distances\nto 1%",
        "distances\nto 5%",
    )
    for key, words, color in (
        ("C", "interaction $C_6$", style.BLUE),
        ("size", "cloud size", style.GREEN),
        ("jitter", "distance jitter", style.ORANGE),
    ):
        values = [100 * v[key] for v in free.values()]
        axis.plot(range(5), values, "o-", color=color, lw=2, ms=7)
        axis.text(4.12, values[-1], words, color=color, va="center")
    axis.set_yscale("log")
    axis.set(
        xlim=(-0.4, 5.75),
        ylim=(1, 40),
        xticks=range(5),
        xticklabels=steps,
        yticks=[1, 3, 10, 30],
        yticklabels=["1", "3", "10", "30"],
        ylabel="uncertainty (%)",
    )
    axis.minorticks_off()
    ratio = held["jitter_of_the_cloud_over_that_of_the_partner"]
    moved = [100 * (v / S0 - 1.0) for v in held["size_with_one_jitter_fitted"]]
    bar = 100 * free["the center and the width held"]["size"]
    shift.axhspan(-bar, bar, color=style.PALE, lw=0, zorder=0)
    shift.axhline(0, color=style.GRAY, lw=0.8)
    shift.plot(ratio, moved, "o-", color=style.GREEN, lw=2, ms=7)
    shift.text(0.08, bar - 0.25, "uncertainty", color="#555555", va="top")
    shift.set(
        xlim=(-0.1, 2.1),
        ylim=(-4.5, 7.5),
        xticks=[0, 1, 2],
        yticks=[-4, 0, 4],
        xlabel="jitter, cloud / atom",
        ylabel="shift of the size (%)",
    )
    style.letter(axis, "a")
    style.letter(shift, "b")
    style.save(fig, HERE / "nuisance.png")


if __name__ == "__main__":
    word = sys.argv[1] if len(sys.argv) > 1 else ""
    if word == "first":
        (HERE / "first.json").write_text(json.dumps(first(), indent=1) + "\n")
        print(json.dumps(first(), indent=1)[:1500])
    elif word == "fits":
        (HERE / "fits.json").write_text(
            json.dumps(fits(int(sys.argv[2]) if len(sys.argv) > 2 else 200), indent=1) + "\n"
        )
        print((HERE / "fits.json").read_text())
    elif word == "figure":
        figure()
    elif word == "free":
        (HERE / "free.json").write_text(json.dumps(free_bars(), indent=1) + "\n")
        print((HERE / "free.json").read_text())
    elif word == "controls":
        (HERE / "controls.json").write_text(json.dumps(controls(), indent=1) + "\n")
        print((HERE / "controls.json").read_text())
    elif word == "check":
        print(json.dumps(check(), indent=1))
    else:
        print(__doc__)
        sys.exit(1)
