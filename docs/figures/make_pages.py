"""The figures of the pages on the method, the limits, the numerical notes and the interface, and
those of the rubidium line: the experiment, the density of the vapor and the contributions to the
line. Every curve is calculated here, from the package or from the formula of its page. The recorded
spectra enter only through the numbers of recorded_report.json.

    python docs/figures/make_pages.py            writes all of them in about a minute
    python docs/figures/make_pages.py terms      writes one: statistics, drift, terms, valley,
                                                 density, line or experiment

The numbers of the captions are written into pages.json beside this file.
"""

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(HERE), str(ROOT), str(ROOT / "validation")]
import style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.patches import Ellipse, Rectangle  # noqa: E402

from twinfit import Problem, Record, fit, mechanisms, where  # noqa: E402

BLUE, ORANGE, GREEN, SKY, AMBER, PINK = (
    style.BLUE,
    style.ORANGE,
    style.GREEN,
    style.SKY,
    style.AMBER,
    style.PINK,
)
INK, GRAY, SOFT, PALE = style.INK, style.GRAY, style.SOFT, style.PALE
SIGMA = 0.02  # the noise of the simulated line of Fig. 1 of the first page
SCAN = 85.0  # MHz of the transition frequency in one second of a scan of the recorded spectra
FOUR = (70, 90, 110, 130)  # the temperatures of the recorded spectra


def lorentzian(x, height, center, width, level=0.0):
    """A Lorentzian line with its full width at half maximum."""
    return height / (1 + 4 * ((x - center) / width) ** 2) + level


def one_width(x, shared, own, design):
    """One width for all curves, and a height, a center and a level for each."""
    return lorentzian(x, own[0], own[1], shared[0], own[2])


def problem_of(records) -> Problem:
    return Problem(
        records,
        one_width,
        ("width",),
        ("height", "center", "level"),
        [1.0],
        lambda record: [1.0, 0.0, 0.0],
        center=lambda shared, own, design: own[1],
        bounds_shared=([0.1], [5.0]),
    )


def rubidium() -> tuple:
    """The model of the recorded line, validation/toy/model.py, with its values."""
    from toy import model

    const, config = model.load()
    return model, const, config, model.truth(config)


def statistics() -> dict:
    """docs/METHOD.md: the statistic of the asymmetry on the simulated line of Fig. 1 of the first
    page, its distribution over 300 simulated data sets, and the largest excess of each set."""
    x = np.linspace(-5, 5, 401)
    y = lorentzian(x, 1, 0, 1) + lorentzian(x, 0.035, 0.9, 1.0)
    y = y + np.random.default_rng(680).normal(0, SIGMA, x.size)
    problem = problem_of([Record(x, y, np.full(x.size, SIGMA), {}, "line")])
    result = fit(problem)
    sets = where.twin_sets(problem, result, 300, centre="center")
    report = where.where(problem, result, null=sets, centre="center")
    found = next(a for a in report["answers"] if a["answer"] == "the asymmetry")
    drawn = np.array([s[found["question"], found["answer"]] for s in sets])
    m, q = np.quantile(drawn, [0.5, 0.95])
    names = [k for k in sets[0] if all(k in s for s in sets)]
    table = np.array([[s[k] for k in names] for s in sets])
    largest = []
    for j in range(len(sets)):
        low, high = np.quantile(np.delete(table, j, axis=0), [0.5, 0.95], axis=0)
        largest.append(float(np.max((table[j] - low) / np.maximum(high - low, 1e-12))))
    critical = float(report["largest_excess_on_the_twin"])

    fig, (a, b, c) = plt.subplots(
        1,
        3,
        figsize=(style.WIDE, 4.2),
        gridspec_kw={"width_ratios": [1.5, 1.1, 1.1], "wspace": 0.34},
    )
    far = (x - result.own[0][1]) / result.shared[0]
    r = (y - one_width(x, result.shared, result.own[0], {})) / SIGMA
    edges = np.linspace(-5, 5, 41)
    k = np.clip(np.digitize(far, edges) - 1, 0, 39)
    z = np.array([r[k == j].sum() / np.sqrt(max((k == j).sum(), 1)) for j in range(40)])
    for low, high, shade, word, at in (
        (0, 0.5, "#CFCFCF", "core", 5.8),
        (0.5, 2, "#E6E6E6", "flanks", 4.9),
        (2, 5, "#F6F6F6", "wings", 4.9),
    ):
        for side in (1, -1):
            a.axvspan(side * low, side * high, color=shade, lw=0, zorder=0)
            if word != "core":
                a.text(side * (low + high) / 2, at, word, ha="center", fontsize=14)
    a.text(0, 5.8, "core", ha="center", fontsize=14)
    a.axhline(0, color=GRAY, lw=0.8)
    middle = (edges[1:] + edges[:-1]) / 2
    a.plot(middle[:20], z[:20], "o-", color=BLUE, ms=5, lw=1.4)
    a.plot(middle[20:], z[20:], "o-", color=ORANGE, ms=5, lw=1.4)
    a.set(
        xlim=(-5, 5),
        ylim=(-4.6, 6.6),
        xticks=[-4, -2, 0, 2, 4],
        xlabel="distance from the center, in widths",
        ylabel="residual, in standard errors",
    )
    most = b.hist(drawn, bins=np.arange(0, 30, 1.5), color=SOFT)[0].max()
    for at, word, color, wide, ls in (
        (m, "$m$", INK, 1.2, "--"),
        (q, "$q$", INK, 1.2, "--"),
        (found["statistic"], "$S$", ORANGE, 2.4, "-"),
    ):
        b.plot([at, at], [0, 1.3 * most], color=color, lw=wide, ls=ls)
        b.text(at, 1.34 * most, word, ha="center", fontsize=15, color=color)
    b.annotate(
        "",
        (found["statistic"], 0.8 * most),
        (m, 0.8 * most),
        arrowprops={"arrowstyle": "<->", "color": ORANGE, "shrinkA": 0, "shrinkB": 0},
    )
    b.text(33, 0.85 * most, r"$E\,(q-m)$", ha="center", fontsize=15, color=ORANGE)
    b.set(xlim=(0, 62), ylim=(0, 1.55 * most), xlabel="statistic of the asymmetry")
    b.set_ylabel("simulated data sets")
    most = c.hist(largest, bins=np.arange(0.4, 5.0, 0.2), color=SOFT)[0].max()
    c.plot([critical] * 2, [0, 1.12 * most], color=INK, lw=1.4, ls="--")
    c.text(critical, 1.17 * most, "critical value", fontsize=14, ha="center")
    c.plot([found["excess"]] * 2, [0, 1.12 * most], color=ORANGE, lw=2.4)
    c.text(found["excess"], 1.17 * most, "$E$", ha="center", fontsize=15, color=ORANGE)
    c.set(xlim=(0, 7.4), ylim=(0, 1.35 * most), xticks=[0, 2, 4, 6])
    c.set_xlabel("largest excess of a set")
    for ax, word in zip((a, b, c), "abc"):
        style.letter(ax, word)
    style.save(fig, HERE / "statistics.png")
    return {
        "sets": len(sets),
        "statistic": found["statistic"],
        "median": float(m),
        "95th percentile": float(q),
        "excess": found["excess"],
        "critical value": critical,
    }


def drift() -> dict:
    """docs/LIMITS.md: the width of the recorded line along the power, a random walk of the laser
    frequency during a scan, what the joint fit of the eight spectra leaves of it at 225 mW and 130
    degrees, and the excesses of the recorded spectra without and with it. The widths and the size
    of the walk are those of recorded_report.json."""
    from toy import analysis, draws, fits

    _, const, config, _ = rubidium()
    detail, free = draws.models(5, config)[0]
    rows = fits.synthetic(5, const, config)
    problem, result, _ = analysis.at(detail, rows, const, config, free)
    held = json.loads((HERE / "recorded_report.json").read_text(encoding="utf-8"))
    after = held["with a drift of the laser in the simulated sets"]
    size = after["change of the frequency in 60 ms in MHz"]
    rng, moved, walks = np.random.default_rng(0), [], []  # a walk of ordinary size
    for k, rec in enumerate(problem.records):
        steps = 0.060 * SCAN / (rec.x[1] - rec.x[0])  # the samples of 60 ms
        walk = np.cumsum(rng.normal(size=rec.x.size)) * size / np.sqrt(steps)
        walks.append(walk - walk[rec.x.size // 2])
        mean = problem.predict(k, result.shared, result.own[k])
        y = mean + np.gradient(mean, rec.x) * walks[-1]
        moved.append(Record(rec.x, y, rec.sd, rec.design, rec.name))
    only = problem.with_records(moved)  # the walk alone, without other noise
    refit = fit(only, result.shared, result.own)
    k = next(
        k for k, r in enumerate(problem.records) if (r.design["P"], r.design["T"]) == (225, 130)
    )
    nu, left = problem.records[k].x, only.whitened(k, refit.shared, refit.own[k])
    groups = np.array_split(np.arange(nu.size), 100)
    mean = np.array([left[g].sum() / np.sqrt(g.size) for g in groups])
    at = np.array([nu[g].mean() for g in groups])

    wide = held["full width of all recordings of this line at 130 degrees"]
    power, width = wide["power in mW"], np.array(wide["widths in MHz"])
    fig, ((w, a), (b, c)) = plt.subplots(
        2, 2, figsize=(style.WIDE, 8.0), gridspec_kw={"wspace": 0.34, "hspace": 0.42}
    )
    level = wide["width of the joint fit in MHz"]
    spread = wide["standard deviation from the walk in MHz"]
    w.axhspan(level - spread, level + spread, color=BLUE, alpha=0.18, lw=0)
    w.axhline(level, color=BLUE, lw=1.4)
    for p, row in zip(power, width):
        w.plot([p - 6] * len(row), row, "o", color=SOFT, ms=5)
    error = wide["standard error of the mean in MHz"]
    w.errorbar(power, wide["mean in MHz"], error, fmt="o", color=INK, ms=7, capsize=3)
    # what the light shift and the saturation would do to the width
    broader = wide["calculated width with the light shift and the saturation"]["width in MHz"]
    w.plot(power, broader, color=ORANGE, lw=1.8, ls=(0, (5, 2)))
    words = "calculated, with light\nshift and saturation"
    w.text(246, 5.593, words, color=ORANGE, fontsize=13, ha="right", va="top", linespacing=1.05)
    w.set(xlabel="power (mW)", xlim=(0, 250), ylim=(5.25, 5.6))
    w.set_ylabel("full width at\nhalf maximum (MHz)")
    a.plot(nu, 1e3 * walks[k], color=BLUE, lw=1.4)
    a.axhline(0, color=GRAY, lw=0.8)
    a.set(xlabel="detuning (MHz)", ylabel="walk of the frequency (kHz)", xlim=(-25, 25))
    a.tick_params(axis="x", top=False)
    # the same axis in the time of the scan, whose middle is the line
    time = a.secondary_xaxis("top", functions=(lambda v: 1e3 * v / SCAN, lambda s: 1e-3 * s * SCAN))
    time.set_xticks([-150, 0, 150])
    time.set_xlabel("time (ms)", labelpad=8)
    b.axhspan(-1, 1, color=PALE, lw=0)
    b.axhline(0, color=GRAY, lw=0.8)
    b.plot(at, mean, "o-", color=BLUE, ms=4, lw=1.4)
    b.set(xlabel="detuning (MHz)", ylabel="residual, in standard errors")
    b.set(xlim=(-25, 25), ylim=(-5, 5))
    for y, place in ((1, "the core along P"), (0, "the flanks along P")):
        for up, part, color in ((0.18, held["recorded"], ORANGE), (-0.18, after, BLUE)):
            e = next(r["excess"] for r in part["answers"] if r["answer"] == place)
            c.barh(y + up, e, height=0.3, color=color)
            c.plot([part["critical value"]] * 2, [y + up - 0.17, y + up + 0.17], color=INK, lw=2)
            c.text(
                e - 0.12, y + up, f"{e:.1f}", ha="right", va="center", fontsize=14, color="white"
            )
    c.text(0.4, 2.0, "independent noise", color=ORANGE, fontsize=14, va="center")
    c.text(0.4, 1.68, "with the walk", color=BLUE, fontsize=14, va="center")
    c.set(xlim=(0, 10.5), ylim=(-0.55, 2.3), yticks=[1, 0], xlabel="excess $E$")
    c.set_yticklabels(["core", "flanks"])
    style.names(c)
    for ax, word in zip((w, a, b, c), "abcd"):
        style.letter(ax, word)
    style.save(fig, HERE / "drift.png")
    return {
        "change of the frequency in 60 ms in MHz": size,
        "largest residual": float(np.abs(mean).max()),
    }


def terms() -> dict:
    """docs/INTERFACE.md: the effect of each term of twinfit.mechanisms on one line."""
    x = np.linspace(-6, 6, 601)
    y = one_width(x, [1.0], [1.0, 0.0, 0.0], {})
    noise = np.full(x.size, 0.01)
    problem = problem_of([Record(x, y, noise, {"T": t}) for t in (1.0, 2.0, 3.0)])
    cases = [
        ("gaussian_width", mechanisms.gaussian_width(), 0.6),
        ("lorentzian_width", mechanisms.lorentzian_width(), 1.0),
        ("exponential_width", mechanisms.exponential_width(), 0.6),
        ("widened", mechanisms.widened(), 0.6),
        ("displaced", mechanisms.displaced(), 3.0),
        ("tail", mechanisms.tail(3.0), 0.5),
        ("pedestal", mechanisms.pedestal(8.0), 1.0),
        ("second", mechanisms.second(3.0), 0.3),
        ("periodic", mechanisms.periodic(2.0, "cosine"), 0.08),
        ("level", mechanisms.level(2), 0.25),
        ("bent", mechanisms.bent(), 0.8),
        ("along", mechanisms.along("width", "T"), 0.6),
    ]
    grid = {"wspace": 0.06, "hspace": 0.1}
    fig, axes = plt.subplots(
        3, 4, figsize=(style.WIDE, 6.6), sharex=True, sharey=True, gridspec_kw=grid
    )
    for ax, (name, term, size) in zip(axes.flat, cases):
        new = term.wrap(one_width, problem, 1)
        own = [1.0, 3.0 if name == "bent" else 0.0, 0.0]
        ax.plot(x, one_width(x, [1.0], own, {}), color=GRAY, lw=1.6, ls="--")
        for t, color in ((1.0, SKY), (3.0, BLUE)) if name == "along" else ((2.0, BLUE),):
            ax.plot(x, new(x, [1.0, size], own, {"T": t}), color=color)
        ax.text(
            0.03, 0.93, name, transform=ax.transAxes, fontsize=13.5, va="top", family="monospace"
        )
        ax.set(xlim=(-6, 6), ylim=(-0.12, 1.45), yticks=[0, 0.5, 1])
    fig.supxlabel("position, in units of the linewidth", y=0.02, fontsize=16)
    fig.supylabel("signal", x=0.06, fontsize=16)
    style.save(fig, HERE / "terms.png")
    return {"functions": [name for name, _, _ in cases]}


def valley() -> dict:
    """docs/NUMERICS.md: the regions allowed for b and c in y = (a + b) x + c + k b^2, with a
    fitted."""
    points, sigma = 65, 0.01
    sd = sigma / np.sqrt(points)
    b, c = np.linspace(-0.3, 0.3, 601), np.linspace(-9, 5, 561)
    grid = {"wspace": 0.08}
    fig, axes = plt.subplots(1, 2, figsize=(style.WIDE, 4.3), sharey=True, gridspec_kw=grid)
    for ax, k, word in zip(axes, (0.0, 0.1), "ab"):
        rise = (c[:, None] + k * b[None, :] ** 2 / sd) ** 2
        ax.contourf(b, c, rise, levels=[0, 1, 4, 9], colors=["#0072B2", "#6FB1D9", "#C6E0F0"])
        ax.plot(0, 0, "+", color="white", ms=13, mew=2.2)
        ax.set(xlabel="$b$", xlim=(-0.3, 0.3), ylim=(-9, 5), xticks=[-0.2, 0, 0.2])
        ax.text(0.96, 0.9, f"$k = {k:g}$", transform=ax.transAxes, ha="right", fontsize=16)
        style.letter(ax, word)
    axes[0].set_ylabel("$c$, in standard errors")
    style.save(fig, HERE / "valley.png")
    return {"samples": points, "noise": sigma}


def density() -> dict:
    """validation/toy/DERIVATION.md: the density of the vapor and the Lorentzian width with it."""
    model, const, config, values = rubidium()
    warm, four = np.linspace(40, 140, 201), np.array(FOUR)
    n = np.array([model.density(t, const) for t in warm])
    n4 = np.array([model.density(t, const) for t in four])
    known = {name: entry["uncertainty"] for name, entry in config["parameter"].items()}
    own, gas, k = values["natural_width"], values["gas_width"], values["collisions"] / 1e15
    fig, (a, b) = plt.subplots(1, 2, figsize=(style.WIDE, 4.3), gridspec_kw={"wspace": 0.28})
    a.semilogy(warm, n, color=BLUE)
    a.semilogy(four, n4, "o", color=BLUE, ms=7)
    for t, v in zip(four, n4):
        p = int(np.floor(np.log10(v)))
        words = rf"${v / 10**p:.2g}\times10^{{{p}}}$"
        a.text(t - 2.2, v * 1.3, words, fontsize=14, ha="right")
    a.set(xlabel="temperature (°C)", ylabel="density of the vapor (cm$^{-3}$)")
    a.set(xlim=(40, 140), ylim=(3e10, 1e14))
    steps = (
        ("natural linewidth", 0 * n, 0 * n, GRAY, 3.445),
        ("and foreign gas", 0 * n + gas, 0 * n + known["gas_width"], AMBER, 3.565),
        (
            "and self-broadening",
            gas + k * n,
            np.hypot(known["gas_width"], known["collisions"] / 1e15 * n),
            BLUE,
            3.67,
        ),
    )
    for name, more, error, color, at in steps:
        error = np.hypot(known["natural_width"], error)
        b.fill_between(warm, own + more - error, own + more + error, color=color, alpha=0.22, lw=0)
        b.plot(warm, own + more, color=color)
        b.text(63, at, name, color=color, fontsize=14)
    b.plot(four, own + gas + k * n4, "o", color=BLUE, ms=7)
    b.set(xlabel="temperature (°C)", ylabel="Lorentzian width (MHz)")
    b.set(xlim=(60, 140), ylim=(3.42, 3.82))
    for ax, word in zip((a, b), "ab"):
        style.letter(ax, word)
    style.save(fig, HERE / "density.png")
    return {
        "density per cubic centimeter": dict(zip(map(str, FOUR), n4.tolist())),
        "self-broadening at 130 degrees in MHz": float(k * n4[-1]),
        "Lorentzian width at 130 degrees in MHz": float(own + gas + k * n4[-1]),
    }


def line() -> dict:
    """validation/toy/README.md: the factors of C(t), the line with one and with five contributions,
    and its full width at half maximum after each of them."""
    model, const, config, values = rubidium()
    t = const["time"]["step_us"] * np.arange(const["time"]["points"])
    near = t <= 0.42
    c_of = {d: model.correlation(d, 130, values, const)[near] for d in (3, 4, 5)}
    fig = plt.figure(figsize=(style.WIDE, 4.3))
    left = fig.add_gridspec(1, 2, left=0.07, right=0.6, wspace=0.28)
    a, b = (fig.add_subplot(left[0, k]) for k in range(2))
    c = fig.add_subplot(fig.add_gridspec(1, 1, left=0.77, right=0.98)[0, 0])
    for name, f, color, at in (
        ("Lorentzian widths", c_of[3], BLUE, (0.02, 1.32)),
        ("laser noise", c_of[4] / c_of[3], GREEN, (0.02, 1.2)),
        ("transit", c_of[5] / c_of[4], ORANGE, (0.02, 1.08)),
    ):
        a.plot(t[near], f, color=color)
        a.text(*at, name, color=color, fontsize=14)
    a.plot(t[near], c_of[5], color=INK, ls="--")
    a.text(0.24, 1.08, "product", fontsize=14)
    a.set(xlabel="time (µs)", ylabel="factor of $C(t)$")
    a.set(xlim=(0, 0.4), ylim=(0, 1.46), xticks=[0, 0.1, 0.2, 0.3], yticks=[0, 0.5, 1])
    nu = np.linspace(-12, 12, 961)
    for detail, color, ls, name, at in (
        (1, GRAY, "--", "natural linewidth", 1.32),
        (5, BLUE, "-", "five contributions", 1.2),
    ):
        s = model.shape(detail, nu, 130, values, const)
        b.plot(nu, s / s.max(), color=color, ls=ls)
        b.text(-11.2, at, name, color=color, fontsize=14)
    b.set(xlabel="detuning (MHz)", ylabel="signal")
    b.set(xlim=(-12, 12), ylim=(0, 1.46), yticks=[0, 0.5, 1])
    names = (
        "natural linewidth",
        "+ self-broadening",
        "+ foreign gas",
        "+ laser noise",
        "+ transit",
    )
    full = {w: [model.fwhm(d, w, values, const) for d in range(1, 6)] for w in (70, 130)}
    for warm, color, up in ((70, SKY, 0.19), (130, BLUE, -0.19)):
        for y, w in zip(range(4, -1, -1), full[warm]):
            c.barh(y + up, w, height=0.36, color=color)
            c.text(w + 0.14, y + up, f"{w:.2f}", va="center", fontsize=13)
    c.text(0.2, 4.85, "70 °C", color=SKY, fontsize=14)
    c.text(3.0, 4.85, "130 °C", color=BLUE, fontsize=14)
    c.set(xlim=(0, 7.4), ylim=(-0.6, 5.4), xlabel="full width (MHz)")
    c.set_yticks(range(4, -1, -1), names, fontsize=14)
    style.names(c)
    for ax, word in zip((a, b, c), "abc"):
        style.letter(ax, word)
    style.save(fig, HERE / "line.png")
    return {"full width at half maximum in MHz": {str(k): v for k, v in full.items()}}


def arrow(ax, start: tuple, end: tuple, color: str, wide: float, head: str = "-|>") -> None:
    """An arrow from one point to another, which touches both."""
    of = {"arrowstyle": head, "color": color, "lw": wide, "shrinkA": 0, "shrinkB": 0}
    ax.annotate("", end, start, arrowprops=of)


def experiment() -> dict:
    """twinfit/RUBIDIUM.md: the levels, the beam in the cell and the paths of atoms through it. The
    energies are to scale, but the splitting of 5P is drawn larger."""
    fig, (a, b, c) = plt.subplots(
        1,
        3,
        figsize=(style.WIDE, 4.2),
        gridspec_kw={"width_ratios": [1.25, 1.5, 1], "wspace": 0.12},
    )
    ground, top, half, one, three = 0.0, 20.13, 10.07, 12.1, 13.2
    for y, x0, x1, name, right in (
        (ground, 0.0, 13.2, "$5S_{1/2}$", False),
        (top, 0.0, 7.0, "$6S_{1/2}$", False),
        (one, 6.6, 12.8, "$5P_{1/2}$", True),
        (three, 8.4, 12.8, "$5P_{3/2}$", True),
    ):
        a.plot([x0, x1], [y, y], color=INK, lw=2.4)
        up = {one: -0.45, three: 0.35}.get(y, 0.0)
        a.text(
            x1 + 0.25 if right else -0.25,
            y + up,
            name,
            ha="left" if right else "right",
            va="center",
            fontsize=15,
        )
    a.plot([2.6, 5.4], [half, half], color=GRAY, lw=1.2, ls="--")
    for x0, y0, y1 in ((3.6, ground, half), (4.5, half, top)):
        arrow(a, (x0, y0), (x0, y1), PINK, 2.6)
        a.text(3.2, (y0 + y1) / 2, "993 nm", color=PINK, fontsize=14, va="center", ha="right")
    arrow(a, (5.8, top), (7.1, one), AMBER, 1.6)
    arrow(a, (6.5, top), (9.4, three), GRAY, 1.2)
    arrow(a, (7.2, one), (6.5, ground), ORANGE, 2.6)
    arrow(a, (12.0, three), (12.0, ground), GRAY, 1.2)
    a.text(7.3, 5.6, "795 nm", color=ORANGE, fontsize=14, va="center")
    a.set(xlim=(-2.6, 15.8), ylim=(-1.6, 21.8))

    z = np.linspace(0.6, 13.4, 641)
    beam = np.sqrt(0.1**2 + (0.13 * np.minimum(np.abs(z - 7), 4.6)) ** 2)
    b.fill_between(z, -beam, beam, color=PINK, alpha=0.38, lw=0)
    b.add_patch(Rectangle((4.0, -1.5), 6.0, 3.0, fill=False, ec=INK, lw=1.8))
    for x0 in (2.4, 11.6):
        b.add_patch(Ellipse((x0, 0), 0.42, 2.4, fc="#DCEBF5", ec=BLUE, lw=1.4))
        b.text(x0, 1.5, "lens", ha="center", fontsize=14)
    b.add_patch(Rectangle((13.4, -1.2), 0.28, 2.4, fc=INK))
    b.text(13.5, -1.95, "mirror", ha="center", fontsize=14)
    arrow(b, (0.4, 1.0), (1.8, 1.0), PINK, 2.2)
    arrow(b, (1.8, -1.0), (0.4, -1.0), PINK, 2.2)
    for lean in (-0.9, -0.45, 0.0, 0.45, 0.9):
        arrow(b, (7 + 0.2 * lean, -0.3), (7 + lean, -3.3), ORANGE, 1.6)
    b.add_patch(Rectangle((5.2, -4.6), 3.6, 1.2, fc="#F1F1F1", ec=INK, lw=1.6))
    b.text(7, -4.02, "detector", ha="center", va="center", fontsize=14)
    b.text(8.3, -2.4, "795 nm", color=ORANGE, fontsize=14, va="center")
    b.text(7, 1.8, "rubidium vapor", ha="center", fontsize=14)
    b.set(xlim=(0, 14.6), ylim=(-5.0, 3.1))

    across = np.linspace(-90, 90, 361)
    u, v = np.meshgrid(across, across)
    shade = LinearSegmentedColormap.from_list("beam", ["white", PINK])
    waist = 43.0
    light = np.exp(-2 * (u**2 + v**2) / waist**2)
    c.imshow(light, extent=(-90, 90, -90, 90), cmap=shade, vmax=1.1)
    turn = np.linspace(0, 2 * np.pi, 181)
    c.plot(waist * np.cos(turn), waist * np.sin(turn), color=INK, lw=1.1, ls="--")
    for start, end, color in (
        ((-78, -52), (76, 22), BLUE),
        ((-34, 80), (6, -80), SKY),
        ((80, -70), (30, 82), GREEN),
    ):
        arrow(c, start, end, color, 2.2)
        c.plot(*start, "o", color=color, ms=9)
    arrow(c, (0, 0), (0, waist), INK, 1.4, "<->")
    c.text(4, 20, "$w_0$", fontsize=15)
    c.set(xlim=(-90, 90), ylim=(-90, 90), aspect="equal", xticks=[-50, 0, 50], yticks=[])
    c.set_xlabel("position (µm)")
    c.set_anchor("N")
    for ax in (a, b):
        ax.axis("off")
    for ax, word in zip((a, b, c), "abc"):
        style.letter(ax, word)
    style.save(fig, ROOT / "twinfit/examples/rubidium/0_experiment.png", dpi=150, vector=False)
    return {"waist in micrometers": waist}


FIGURES = {
    "statistics": statistics,
    "drift": drift,
    "terms": terms,
    "valley": valley,
    "density": density,
    "line": line,
    "experiment": experiment,
}
if __name__ == "__main__":
    file = HERE / "pages.json"
    numbers = json.loads(file.read_text(encoding="utf-8")) if file.is_file() else {}
    for name in sys.argv[1:] or FIGURES:
        numbers[name] = FIGURES[name]()
        print(f"written {name}")
    file.write_text(json.dumps(numbers, indent=1) + "\n", encoding="utf-8")
