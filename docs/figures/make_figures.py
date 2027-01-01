"""The figures of the README but that of the recorded spectra: the procedure on one simulated
experiment, what a fit absorbs of an effect that its model lacks and what it leaves, which
parameters the data determine, and the results on simulated data, read from the tables of
validation/. The first three are computed here with numpy and scipy, and no function of the package.

    python docs/figures/make_figures.py      writes method.png, absorbed.png, determined.png,
                                             results.png and figures.json, the numbers of their
                                             captions, beside this file
"""

import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.optimize import least_squares  # noqa: E402

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
BLUE, ORANGE, GRAY, INK, SOFT = style.BLUE, style.ORANGE, style.GRAY, style.INK, style.SOFT
x = np.linspace(-5, 5, 401)
SIGMA, NAMES = 0.02, ("height", "center", "width", "background")
# height, center, full width, background of the model: the width is the unit of x
BASE = (1.0, 0.0, 1.0, 0.0)
SAT = (0.035, 0.9, 1.0)  # height, center and full width of the satellite that the model lacks


def lor(p, x=x):
    h, c, w, b = p
    return h / (1 + 4 * ((x - c) / w) ** 2) + b


def fit(y):
    return least_squares(lambda p: lor(p) - y, BASE, x_scale=(1, 1, 1, 0.1))


missing = SAT[0] / (1 + 4 * ((x - SAT[1]) / SAT[2]) ** 2)
clean = fit(lor(BASE) + missing)
absorbed = lor(clean.x) - lor(BASE)
left = missing - absorbed
J = fit(lor(BASE)).jac
cov = SIGMA**2 * np.linalg.inv(J.T @ J)
bias = (clean.x - np.array(BASE)) / np.sqrt(np.diag(cov))
rng = np.random.default_rng(680)
data = lor(BASE) + missing + rng.normal(0, SIGMA, x.size)
first = fit(data)
chi = float(np.sum(first.fun**2) / SIGMA**2 / (x.size - 4))
BINS = 16
edges = np.array_split(np.arange(x.size), BINS)
# the mean residual of a bin, in its standard error for white noise
stat = lambda r: np.array([r[i].mean() for i in edges]) / (SIGMA / np.sqrt([len(i) for i in edges]))  # noqa: E731
res = stat(data - lor(first.x))
twin = np.empty((200, BINS))
for k in range(200):
    y = lor(first.x) + rng.normal(0, SIGMA, x.size)
    twin[k] = stat(y - lor(fit(y).x))
band = np.percentile(twin, (2.5, 97.5), axis=0)
# one line for the 16 bins, the familywise one
crit = float(np.percentile(np.abs(twin).max(axis=1), 95))
mid = np.array([x[i].mean() for i in edges])
NUMBERS = {
    "chi": chi,
    "bias_in_standard_errors": dict(zip(NAMES, bias.tolist())),
    "share_of_the_effect_absorbed": float(np.sum(absorbed**2) / np.sum(missing**2)),
    "largest_statistic": float(np.abs(res).max()),
    "critical": crit,
    "seed": 680,
    "sigma": SIGMA,
}

fig, (a, b) = plt.subplots(
    1, 2, figsize=(style.WIDE, 4.5), gridspec_kw={"width_ratios": [1.7, 1], "wspace": 0.36}
)
a.axhspan(-SIGMA, SIGMA, color=style.PALE, lw=0, zorder=0)
a.axhline(0, color=GRAY, lw=0.8)
a.text(
    4.8,
    -SIGMA + 0.0014,
    "noise of one sample",
    va="bottom",
    ha="right",
    color="#555555",
    fontsize=14.5,
)
a.plot(x, missing, color="#555555", lw=1.8, ls="--")
a.plot(x, absorbed, color=BLUE)
a.plot(x, left, color=ORANGE)
a.text(1.5, 0.0312, "missing satellite", color="#555555")
a.text(-0.2, 0.0272, "absorbed\nby the fit", color=BLUE, ha="right", va="center")
a.text(0.74, -0.0122, "left in the residuals", color=ORANGE, va="center")
a.set(
    xlabel="frequency, in units of the linewidth",
    ylabel="signal, in units of the line height",
    xlim=(-5, 5),
    ylim=(-0.024, 0.038),
    yticks=[-0.02, 0, 0.02],
)
style.letter(a, "a")
y = np.arange(len(NAMES))[::-1]
b.axvspan(-1, 1, color=style.PALE, lw=0, zorder=0)
b.barh(y, bias, color=BLUE, height=0.42)
b.axvline(0, color=GRAY, lw=0.8)
b.set(
    yticks=y,
    yticklabels=NAMES,
    xlabel="bias, in standard errors",
    xlim=(-1.5, 5),
    xticks=[0, 2, 4],
    ylim=(-0.6, 3.6),
)
style.names(b)
style.letter(b, "b")
style.save(fig, OUT / "absorbed.png")

# ---------------------------------------------------------------- the procedure, on one simulated
# experiment


def procedure():
    """One Lorentzian line at five powers whose center moves in proportion to the power, fitted with
    one center for all. Each column is one step: the joint fit, what the fit leaves of data
    simulated from it, what it leaves of the measurement, and what is left once the shift is a term
    of the model. Returns the numbers of its caption."""
    powers, noise, shift, half = np.array([1.0, 2.0, 3.0, 4.0, 5.0]), 0.03, 0.03, 4.0
    f = np.linspace(-half, half, 201)
    draw = np.random.default_rng(749)
    curve = lambda c, w: 1.0 / (1.0 + 4.0 * ((f - c) / w) ** 2)  # noqa: E731

    def joint(ys, moves):
        """The joint fit: a width and a center for all the curves, with `moves` a shift for each
        unit of power, and a height and a level of each curve, solved in closed form."""

        def left(p):
            out = []
            for y, power in zip(ys, powers):
                A = np.c_[curve(p[1] + (p[2] * power if moves else 0.0), p[0]), np.ones_like(f)]
                out.append(y - A @ np.linalg.lstsq(A, y, rcond=None)[0])
            return np.concatenate(out) / noise

        got = least_squares(left, [1.0, 0.0, 0.0] if moves else [1.0, 0.0])
        return got.x, got.fun.reshape(len(powers), -1), 2.0 * got.cost

    truth = [curve(shift * p, 1.0) for p in powers]
    ys = [t + noise * draw.normal(size=f.size) for t in truth]
    bins = np.array_split(np.arange(f.size), 25)
    mid = np.array([f[b].mean() for b in bins])
    # the mean residual of each bin over its standard error
    binned = lambda r: np.array([[row[b].sum() / np.sqrt(len(b)) for b in bins] for row in r])  # noqa: E731
    p0, r0, chi0 = joint(ys, False)
    p1, r1, chi1 = joint(ys, True)
    model = [curve(p0[1], p0[0]) for _ in powers]
    sets = np.array(
        [
            binned(joint([m + noise * draw.normal(size=f.size) for m in model], False)[1])
            for _ in range(200)
        ]
    )
    low, high = np.percentile(sets, (2.5, 97.5), axis=0)
    # the fall of the Bayesian information criterion with one parameter more
    fall = chi0 - chi1 - np.log(f.size * len(powers))

    show = (4, 2, 0)  # the highest, the middle and the lowest power
    fig = plt.figure(figsize=(style.WIDE, 5.9))
    left_edges, width = [0.066, 0.335, 0.569, 0.803], 0.19
    for col, (x0, head, under) in enumerate(
        zip(
            left_edges,
            (
                "(1) joint fit",
                "(2) simulation and refit",
                "(3) comparison",
                "(4) test of a new term",
            ),
            (
                "one width, one center",
                "residuals by chance alone",
                "residuals of the data",
                "center shifts with power",
            ),
        )
    ):
        fig.text(x0, 0.955, head, fontsize=16, va="center")
        fig.text(x0, 0.905, under, fontsize=14.5, color="#555555", va="center")
        for row, k in enumerate(show):
            ax = fig.add_axes([x0, 0.665 - 0.232 * row, width, 0.205])
            if col == 0:
                ax.plot(f, ys[k], ".", color=style.GRAY, ms=3.2, alpha=0.75, mew=0)
                ax.plot(f, model[k], color=style.BLUE, lw=1.8)
                ax.set(ylim=(-0.16, 1.22), yticks=[0, 1])
                ax.text(
                    0.04,
                    0.9,
                    f"$P = {powers[k]:g}$",
                    transform=ax.transAxes,
                    fontsize=14.5,
                    va="top",
                )
                if row == 1:
                    ax.set_ylabel("signal")
            else:
                ax.axhline(0, color=style.GRAY, lw=0.8)
                ax.set(ylim=(-7.5, 7.5), yticks=[-5, 0, 5])
                if col == 1:
                    ax.plot(mid, sets[:40, k].T, color=style.BLUE, lw=0.6, alpha=0.25)
                else:
                    ax.fill_between(mid, low[k], high[k], color=style.BLUE, alpha=0.22, lw=0)
                    ax.plot(
                        mid,
                        binned(r0 if col == 2 else r1)[k],
                        "o-",
                        color=style.ORANGE if col == 2 else style.GREEN,
                        lw=1.6,
                        ms=4,
                    )
                if col > 1:
                    ax.set_yticklabels([])
                elif row == 1:
                    ax.set_ylabel("residual, in standard errors", labelpad=4, fontsize=15)
            ax.set(xlim=(-half, half), xticks=[-3, 0, 3])
            ax.tick_params(labelbottom=row == 2)
    fig.text(
        0.535, 0.118, "frequency, in units of the linewidth", fontsize=16, ha="center", va="center"
    )
    arrow = {
        "arrowstyle": "-|>",
        "mutation_scale": 16,
        "color": style.INK,
        "lw": 1.2,
        "shrinkA": 0,
        "shrinkB": 0,
    }
    line = fig.add_axes([0, 0, 1, 1], zorder=-1)
    line.set(xlim=(0, 1), ylim=(0, 1))
    line.axis("off")
    line.plot(
        [0.898, 0.898, 0.161, 0.161],
        [0.118, 0.04, 0.04, 0.06],
        color=style.INK,
        lw=1.2,
        solid_capstyle="butt",
        solid_joinstyle="miter",
    )
    line.annotate("", xy=(0.161, 0.118), xytext=(0.161, 0.045), arrowprops=arrow)
    line.text(
        0.535,
        0.04,
        "repeated with the larger model until the residuals agree with the simulations",
        fontsize=15,
        ha="center",
        va="center",
        bbox={"fc": "white", "ec": "none", "pad": 5},
    )
    style.save(fig, OUT / "method.png")
    return {
        "seed": 749,
        "powers": powers.tolist(),
        "noise": noise,
        "shift_for_each_unit_of_power": shift,
        "fitted_shift": float(p1[2]),
        "fall_of_the_bayesian_criterion": float(fall),
        "chi_square_per_degree_without": float(chi0 / (f.size * len(powers) - 12)),
        "chi_square_per_degree_with": float(chi1 / (f.size * len(powers) - 13)),
        "sets": 200,
    }


# ---------------------------------------------------------------- which parameters the data
# determine


def determined():
    """The example of the first page as a map: chi square over the width at zero density and the
    width per unit density, the height and the level of each curve solved, for three curves at one
    density and for three densities."""
    grid0, grid1 = np.linspace(0.45, 0.75, 121), np.linspace(0.25, 0.55, 121)
    fig, axes = plt.subplots(
        1, 2, figsize=(style.WIDE, 4.7), sharey=True, gridspec_kw={"wspace": 0.09}
    )
    held = {}
    for ax, name, densities, words in (
        (axes[0], "a", (1.0, 1.0, 1.0), "one density"),
        (axes[1], "b", (0.5, 1.0, 2.0), "three densities"),
    ):
        draw, t = np.random.default_rng(2), np.linspace(-10.0, 10.0, 201)
        ys = [
            1.0 / (1.0 + (t / (0.6 + 0.4 * d)) ** 2) + 0.01 * draw.standard_normal(t.size)
            for d in densities
        ]
        chi = np.zeros((grid1.size, grid0.size))
        for y, d in zip(ys, densities):
            widths = np.unique(
                np.round(grid0[None, :] + grid1[:, None] * d, 9), return_inverse=True
            )
            cost = (
                np.array(
                    [
                        np.sum(
                            (
                                y
                                - (A := np.c_[1.0 / (1.0 + (t / w) ** 2), np.ones_like(t)])
                                @ np.linalg.lstsq(A, y, rcond=None)[0]
                            )
                            ** 2
                        )
                        for w in widths[0]
                    ]
                )
                / 0.01**2
            )
            chi += cost[widths[1]].reshape(chi.shape)
        rise = chi - chi.min()
        ax.contourf(
            grid0,
            grid1,
            rise,
            levels=[0, 2.30, 6.18, 11.83],
            colors=[style.BLUE, "#5BA3D0", "#B9D7EA"],
        )
        ax.plot(
            0.6, 0.4, "+", color="white" if name == "a" else style.INK, ms=13, mew=2.2, zorder=5
        )
        ax.set(
            xlabel="width at zero density (arb. units)",
            xlim=(grid0[0], grid0[-1]),
            ylim=(grid1[0], grid1[-1]),
            xticks=[0.5, 0.6, 0.7],
            yticks=[0.3, 0.4, 0.5],
        )
        ax.text(0.96, 0.94, words, transform=ax.transAxes, ha="right", va="top")
        style.letter(ax, name)
        inside = np.where(rise < 1.0)
        held[words] = {
            "range_of_the_width_at_zero_density_within_one": [
                float(grid0[inside[1]].min()),
                float(grid0[inside[1]].max()),
            ]
        }
    axes[0].set_ylabel("width per unit density (arb. units)")
    style.save(fig, OUT / "determined.png")
    return held


# ---------------------------------------------------------------- the results on simulated data


def results():
    """The three results of the first page, read from the tables of the studies in validation/."""
    tables = ROOT / "validation"
    # beside the pages in the public repository, or one folder up where the pages are written
    toy = tables / "toy"
    if not (toy / "pointing.json").is_file():
        toy = ROOT.parent / "toy"
    cases = json.loads((toy / "pointing.json").read_text())["cases"]
    chosen = json.loads((toy / "chosen.json").read_text())["summary"]
    tests = json.loads((tables / "standard-tests" / "confirm.json").read_text())
    names = {
        "laser_noise": "laser noise",
        "transit": "transit time",
        "gas_width": "foreign gas",
        "collisions": "self-broadening",
    }
    fig = plt.figure(figsize=(style.WIDE, 5.2))
    a, b, c = (
        fig.add_axes(box)
        for box in (
            [0.135, 0.15, 0.185, 0.68],
            [0.475, 0.15, 0.225, 0.68],
            [0.842, 0.15, 0.15, 0.68],
        )
    )

    found = {
        v["term"]: v["place"]
        for k, v in cases.items()
        if " hidden under " in k and "at 0.5" not in k
    }
    again = tables / "version-1.0" / "rates.json"  # the same study on the code of 1.0.0
    if again.is_file():
        found = {
            r["term"]: {
                "share": r["1.0.0"]["place"][0],
                "standard_error": r["1.0.0"]["place"][1],
                "of": r["realizations"],
                "first": r["1.0.0"]["the places given"]["the first of the report"][0],
                "at random": r["1.0.0"]["the places given"]["at random"],
            }
            for r in json.loads(again.read_text())
            if r["term"] and not r["half size"]
        }
    order = sorted(found, key=lambda k: found[k]["share"])
    for y, k in enumerate(order):
        if "at random" in found[k]:  # a random choice of as many places as the report gives
            a.plot(100 * found[k]["at random"], y, "|", color=style.GRAY, ms=19, mew=3.0, zorder=1)
        a.plot(100 * found[k]["share"], y, "o", ms=9, color=style.BLUE, clip_on=False, zorder=3)
    for y, mark, words in (
        (-0.95, {"marker": "o", "color": style.BLUE, "ms": 9}, "Twinfit"),
        (-1.5, {"marker": "|", "color": style.GRAY, "ms": 15, "mew": 3.0}, "random choice"),
    ):
        a.plot(8, y, ls="", **mark)
        a.text(16, y, words, va="center", fontsize=14.5)
    a.set(
        xlim=(0, 107),
        ylim=(-1.9, 3.5),
        yticks=range(4),
        yticklabels=[names[k] for k in order],
        xticks=[0, 50, 100],
        xlabel="right location named (%)",
    )

    said = {
        "width": "pressure\nbroadening",
        "osc": "trap oscillation",
        "tof": "time of flight",
        "tof_colored": "time of flight,\ncorrelated noise",
        "loss": "trap loss",
        "flop": "Rabi flopping",
        "ramsey": "Ramsey fringes",
    }
    rank = sorted(said, key=lambda k: tests[k]["difference"])
    errors = [100 * v["standard_error"] for v in found.values()]  # of (a), then those of (b)
    for y, k in enumerate(rank):
        ours, best = 100 * tests[k]["power_twinfit"], 100 * max(tests[k]["power_rivals"].values())
        clear = tests[k]["interval"][0] > 1e-9
        if clear:  # the difference whose interval stays above zero
            b.axhspan(y - 0.42, y + 0.42, color=style.PALE, lw=0, zorder=0)
        # the two rows stand a little apart
        b.plot(best, y - 0.13, "o", mfc="white", mec=style.INK, mew=1.4, ms=8, zorder=2)
        b.plot(ours, y + 0.13, "o", color=style.BLUE, ms=8, zorder=3)
        # the standard error of a rate over the realizations with the effect
        errors += [math.sqrt(r * (100.0 - r) / tests[k]["effects"]) for r in (best, ours)]
    b.plot([], [], "o", color=style.BLUE, ms=9, label="Twinfit")
    b.plot([], [], "o", mfc="white", mec=style.INK, mew=1.4, ms=9, label="best of seven tests")
    b.legend(
        loc="lower right",
        bbox_to_anchor=(1.07, 0.985),
        ncol=2,
        handletextpad=0.1,
        columnspacing=0.8,
        borderpad=0.2,
    )
    b.set(
        xlim=(0, 105),
        ylim=(-0.6, 6.6),
        yticks=range(7),
        yticklabels=[said[k] for k in rank],
        xticks=[0, 50, 100],
        xlabel="detected (%)",
    )

    kept = [("absent term", 0.0)] + [
        (names[k], 100 * chosen["kept"][k])
        for k in order  # as in (a)
    ]
    for y, (k, share) in enumerate(kept):
        c.plot(
            share,
            y,
            "o",
            color=style.BLUE if share else style.ORANGE,
            ms=9,
            clip_on=False,
            zorder=3,
        )
    c.set(
        xlim=(-7, 107),
        ylim=(-0.6, 4.6),
        yticks=range(5),
        yticklabels=[k for k, _ in kept],
        xticks=[0, 50, 100],
        xlabel="retained (%)",
    )
    for ax, x0, n in ((a, 0.012, "a"), (b, 0.346, "b"), (c, 0.722, "c")):
        style.names(ax)
        fig.text(x0, 0.848, f"({n})", va="bottom")
    style.save(fig, OUT / "results.png")
    n = sum(v["of"] for v in found.values())
    mean = lambda q: sum(v[q] * v["of"] for v in found.values()) / n  # noqa: E731
    return {
        "located_pooled": mean("share"),
        "located_first_pooled": mean("first"),
        "located_at_random": mean("at random"),
        "of": n,
        "all_four_kept": chosen["reached_the_fifth"],
        "selections": chosen["draws"],
        "absent_term_refused": chosen["refused_the_absent"],
        "largest_standard_error_in_percent": max(errors),
    }


if __name__ == "__main__":
    NUMBERS["method"] = procedure()
    NUMBERS["determined"] = determined()
    NUMBERS["results"] = results()
    (OUT / "figures.json").write_text(json.dumps(NUMBERS, indent=1) + "\n")
    print(json.dumps(NUMBERS, indent=1))
