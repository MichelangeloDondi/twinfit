"""The panels of the figures that a run draws, from the numbers that it stored. Each function draws one
panel on the axes that it is given. The slides of the visual log and the detailed pages share them."""

from __future__ import annotations

import math
import textwrap

import numpy as np

from .slides import BLUE, GRAY, GREEN, INK, ORANGE, PALE, colors

LIMIT = 1.96  # of a normal distribution, for 95% of the values


def folded(name: str, width: int, lines: int = 3) -> str:
    """A name on a few lines of nearly equal length. A longer one ends at its last comma that fits,
    or is shortened."""
    name = str(name).replace("_", " ")
    got = textwrap.wrap(name, width) or [""]
    while len(got) > lines and ", " in name:
        name = name.rpartition(", ")[0]
        got = textwrap.wrap(name, width)
    if len(got) > lines:
        rest = textwrap.shorten(" ".join(got[lines - 1 :]), width, placeholder=" …")
        return "\n".join([*got[: lines - 1], rest])
    for narrower in range(width - 1, width // 2, -1):
        tried = textwrap.wrap(name, narrower)
        if len(tried) > len(got):
            break
        got = tried
    return "\n".join(got)


def rows_of(ax, names: list, width: int = 22, size: float | None = None) -> None:
    """The names of the rows of a panel, the first at the top."""
    lines = 3 if len(names) <= 5 else 2
    ax.set_yticks(range(len(names)), [folded(n, width, lines) for n in names])
    ax.set_ylim(len(names) - 0.4, -0.6)
    ax.tick_params(axis="y", length=0, **({"labelsize": size} if size else {}))


def one_in(n: int, room: int) -> int:
    """The step of the numbers under an axis of `n` models with room for so many."""
    return max(1, math.ceil(n / room))


def round_below(v: float) -> float:
    """The largest of 1, 2 and 5 times a power of ten that is not above `v`."""
    ten = 10.0 ** math.floor(math.log10(v))
    return max(m * ten for m in (1.0, 2.0, 5.0) if m * ten <= v * (1 + 1e-9))


def plain(v: float) -> str:
    """A value of a scale of powers of ten in plain numbers, from 100,000 on as a power."""
    if v == 0:
        return "0"
    said = f"{abs(v):,.0f}" if abs(v) < 1e5 else rf"$10^{{{round(math.log10(abs(v)))}}}$"
    return ("−" if v < 0 else "") + said


def scaled(y, sd, name: str) -> tuple:
    """Values with their errors in numbers that an axis can show, less a constant where they differ
    in the last digits alone and in a power of ten where they are small or large. Returns the
    values, the errors, the function that takes a value to them, and the label with both."""
    y, sd = np.asarray(y, dtype=float), np.asarray(sd, dtype=float)
    spread = float(np.max(y + sd) - np.min(y - sd)) if y.size else 0.0
    less = 0.0
    if spread > 0 and float(np.max(np.abs(y))) > 300.0 * spread:
        less = round(float(np.mean(y)), -int(math.floor(math.log10(spread))) - 1)
    most = float(np.max(np.abs(y - less) + sd)) if y.size else 0.0
    power = int(math.floor(math.log10(most))) if most > 0 and not 1e-2 <= most < 1e5 else 0
    back = lambda v: (v - less) / 10.0**power  # noqa: E731
    label = name + (f" − {less:g}" if less > 0 else f" + {-less:g}" if less else "")
    if power:
        label += rf" ($10^{{{power}}}$)"
    return (back(y), sd / 10.0**power, back), label


def scale_of_decades(ax, axis: str = "x") -> None:
    """Few ticks on a logarithmic axis, in plain numbers where these are short."""
    from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter

    of = ax.xaxis if axis == "x" else ax.yaxis
    low, high = ax.get_xlim() if axis == "x" else ax.get_ylim()
    wide = math.log10(max(high, 1e-300) / max(low, 1e-300))
    of.set_major_locator(
        LogLocator(subs=(1.0, 2.0, 5.0) if wide < 1.3 else (1.0,), numticks=6 if wide > 6 else 12)
    )
    of.set_minor_formatter(NullFormatter())
    of.set_major_formatter(
        FuncFormatter(
            lambda v, _: f"{v:g}" if 1e-3 <= v < 1e5 else rf"$10^{{{round(math.log10(v))}}}$"
        )
    )


def recovery(axes, simulations: dict, names: list) -> None:
    """How fits of simulated data return the parameters: the bias in standard deviations of the
    fitted values, this standard deviation in standard errors, and the coverage of the 95% interval.
    The accepted range is white."""
    limits, of = simulations["limits"], simulations["parameters"]
    bias = limits["bias_over_spread_under"]
    for ax, key, low, high, least, most, label in (
        (axes[0], "bias_over_spread", -bias, bias, -2 * bias, 2 * bias, "bias / std. deviation"),
        (
            axes[1],
            "spread_over_bound",
            *limits["spread_over_bound"],
            0.0,
            2.0,
            "std. deviation / std. error",
        ),
        (axes[2], "coverage", *limits["coverage"], 0.6, 1.04, "coverage of 95%"),
    ):
        ax.axvspan(least - 9, low, color=PALE, lw=0)
        ax.axvspan(high, most + 9, color=PALE, lw=0)
        for j, n in enumerate(names):
            v = of[n].get(key)
            if v is None or not math.isfinite(v):
                continue
            inside = low - 1e-9 <= v <= high + 1e-9
            ax.plot(
                [float(np.clip(v, least, most))], [j], "o", ms=11, color=GREEN if inside else ORANGE
            )
        ax.set_xlim(least, most)
        ax.set_xlabel(label)
    rows_of(axes[0], names)
    for ax in axes[1:]:
        ax.set_yticks([])
        ax.set_ylim(axes[0].get_ylim())


def fits(ax, deviations: dict, names: list, width: int = 22) -> None:
    """Every fit of simulated data as a point, its deviation from the simulated value in its own
    standard error. The gray band is the 95% interval, and the black mark the mean of each row."""
    ax.axvspan(-LIMIT, LIMIT, color=PALE, lw=0)
    ax.axvline(0.0, color=GRAY, lw=1.0)
    far = 3.6
    for j, n in enumerate(names):
        v = np.array(deviations.get(n) or [], dtype=float)
        if not v.size:
            continue
        far = max(far, min(1.1 * float(np.max(np.abs(v))), 8.0))
        # the points of a row at different heights, without chance
        lift = 0.6 * ((np.arange(v.size) * 0.618034) % 1.0) - 0.3
        inside = np.abs(v) < LIMIT
        for of, color in ((inside, BLUE), (~inside, ORANGE)):
            ax.plot(v[of], (j + lift)[of], "o", ms=7, mew=0, alpha=0.6, color=color)
        if v.size > 1:
            mean, sd = float(v.mean()), float(v.std(ddof=1)) / math.sqrt(v.size)
            ax.plot([mean, mean], [j - 0.36, j + 0.36], "-", color=INK, lw=3)
            ax.plot([mean - sd, mean + sd], [j, j], "-", color=INK, lw=3)
    ax.set_xlim(-far, far)
    rows_of(ax, names, width)
    ax.set_xlabel("deviation from the simulated value (std. errors)")


def coverage(ax, simulations: dict, names: list) -> None:
    """The share of the 95% intervals that contain the simulated value. The accepted range is
    white."""
    low, high = simulations["limits"]["coverage"]
    of = simulations["parameters"]
    got = [of[n].get("coverage") for n in names]
    least = min([0.6, *(v - 0.05 for v in got if v is not None)])
    ax.axvspan(least, low, color=PALE, lw=0)
    if high < 1.0:
        ax.axvspan(high, 1.1, color=PALE, lw=0)
    for j, v in enumerate(got):
        if v is not None:
            inside = low - 1e-9 <= v <= high + 1e-9
            ax.plot([v], [j], "o", ms=11, color=GREEN if inside else ORANGE)
    ax.set_xlim(least, 1.03)
    ax.set_yticks([])
    ax.set_ylim(len(names) - 0.4, -0.6)
    ax.set_xlabel("coverage")


def signatures(axes, rows: list, titles: list) -> None:
    """The change of the curves by one standard error of each parameter, one row a parameter and the
    curves side by side. `rows`: (name, its standard error as words, [(x, change) of each curve]).
    Every row is in units of its largest value."""
    low, high = math.inf, -math.inf
    for _, _, got in rows:
        most = max(float(np.max(np.abs(y))) for _, y in got) or 1.0
        for x, y in got:
            seen = x[np.abs(y) > 0.02 * most]
            if seen.size:
                low, high = min(low, float(seen.min())), max(high, float(seen.max()))
    low, high = low - 0.05 * (high - low), high + 0.05 * (high - low)
    colored = colors(len(titles))
    for i, (ax, (name, words, got)) in enumerate(zip(axes, rows)):
        most = max(float(np.max(np.abs(y))) for _, y in got) or 1.0
        for j, (x, y) in enumerate(got):
            order = np.argsort(x, kind="stable")
            x, y = x[order], y[order]
            of = (x >= low) & (x <= high)
            ax.plot(j + (x[of] - low) / (high - low), y[of] / most, "-", lw=1.8, color=colored[j])
            if j:
                ax.axvline(j, color="0.8", lw=1.0)
        ax.axhline(0.0, color=GRAY, lw=0.7, zorder=0)
        ax.set_xlim(0.0, len(got))
        down = min(float(np.min(y)) for _, y in got) / most
        up = max(float(np.max(y)) for _, y in got) / most
        ax.set_ylim(min(down, -0.1) - 0.2, max(up, 0.1) + 0.2)
        ax.set_yticks([0.0], [folded(name, 18)])
        ax.tick_params(axis="both", length=0)
        ax.set_xticks([])
        ax.text(1.015, 0.5, words, transform=ax.transAxes, va="center", ha="left", fontsize=15.5)
        if i == 0:
            for j, title in enumerate(titles):
                ax.annotate(
                    title,
                    ((j + 0.5) / len(titles), 1.0),
                    xytext=(0, 5),
                    xycoords="axes fraction",
                    textcoords="offset points",
                    ha="center",
                    va="bottom",
                    fontsize=15.5,
                )


def precision(ax, parameters: dict) -> None:
    """The standard error of each parameter as a part of its value."""
    names = list(parameters)
    shares = [
        100.0 * abs(p["bar"] / p["value"]) if p.get("bar") and p.get("value") else None
        for p in parameters.values()
    ]
    known = [s for s in shares if s]
    low, high = min([0.1, *(0.4 * s for s in known)]), max([100.0, *(2.5 * s for s in known)])
    for j, s in enumerate(shares):
        if s:
            ax.plot([low, s], [j, j], "-", color=BLUE if s < 100 else ORANGE, lw=2.5, alpha=0.35)
            ax.plot([s], [j], "o", ms=11, color=BLUE if s < 100 else ORANGE)
        else:
            ax.text(low * 1.2, j, "not determined", va="center", color=GRAY)
    ax.axvline(100.0, color=INK, lw=1.2, ls=(0, (4, 3)))
    ax.set_xscale("log")
    ax.set_xlim(low, high)
    scale_of_decades(ax)
    rows_of(ax, names)
    ax.set_xlabel("standard error (% of the value)")


def by_height(ax, noise: dict, label: bool = True) -> None:
    """The mean square of the residuals against the height of the fitted curve, 1 for a complete model
    with the right noise."""
    bands = noise.get("bands") or []
    at = range(len(bands))
    ax.axhline(1.0, color=INK, lw=1.2, ls=(0, (4, 3)))
    for j, b in zip(at, bands):
        v, sd = b["mean_squared_residual"], b["standard_error"]
        far = abs(v - 1.0) > 3.0 * sd
        ax.errorbar([j], [v], [sd], fmt="o", ms=9, lw=1.8, color=ORANGE if far else BLUE)
    ax.set_xlim(-0.6, len(bands) - 0.4)
    ax.set_xticks(
        [0, len(bands) - 1] if len(bands) > 1 else [0],
        ["lowest", "highest"][: max(len(bands), 1)] if len(bands) > 1 else ["all"],
    )
    ax.set_xlabel("height of the curve")
    if label:
        ax.set_ylabel("mean square of the residuals")


def excesses(ax, rows: list, line: float, width: int = 30) -> None:
    """The excess of a few statistics with the critical value. `rows`: (name, excess, whether it is
    above the critical value), the largest first."""
    most = max([e for _, e, _ in rows] + [line])
    wide = most > 25.0 * line
    least = 0.3 * line if wide else 0.0
    for j, (_, excess, beyond) in enumerate(rows):
        ax.barh(j, max(excess, least) - least, 0.55, left=least, color=BLUE if beyond else "0.7")
    ax.axvline(line, color=INK, lw=1.4, ls=(0, (4, 3)))
    if wide:
        ax.set_xscale("log")
        ax.set_xlim(least, 1.6 * most)
        scale_of_decades(ax)
    else:
        ax.set_xlim(0.0, 1.1 * most)
        ax.locator_params(axis="x", nbins=5)
    rows_of(ax, [n for n, _, _ in rows], width)
    ax.set_xlabel("excess $E$")


def largest(ax, table: dict, n: int = 8, width: int = 30) -> list:
    """The largest of all statistics of the residuals. Returns their names."""
    from .details import named

    rows = [
        (named(a["answer"]).removeprefix("the "), a["excess"], a["beyond_the_twin"])
        for a in sorted(table["where"]["answers"], key=lambda a: -a["excess"])[:n]
    ]
    excesses(ax, rows, float(table["where"]["largest_excess_on_the_twin"]), width)
    return [n for n, _, _ in rows]


def directions(ax, table: dict, width: int = 26) -> list:
    """The directions that the residuals give for a new term, with their excess. Returns their
    names."""
    from .details import direction

    got = (table.get("proposals") or {}).get("for_the_model") or []
    rows = [(direction(m), m["excess_in_the_report"], m["beyond_the_twin"]) for m in got]
    rows.sort(key=lambda r: -r[1])
    if rows:
        excesses(ax, rows, float(table["where"]["largest_excess_on_the_twin"]), width)
    return [n for n, _, _ in rows]


def gained(ax, tried: dict) -> bool:
    """The decrease of chi square by a term in the data, over its distribution in simulated data sets
    that contain the term. Returns whether it lies in the central 95% of them."""
    gain = tried["gain"]
    m, sd, v = gain["mean"], max(gain["scatter"], 1e-12), gain["on_the_records"]
    lo, hi = min(m - 4 * sd, v - sd), max(m + 4 * sd, v + sd)
    t = np.linspace(lo, hi, 400)
    inside = abs(v - m) <= LIMIT * sd
    ax.axvspan(m - LIMIT * sd, m + LIMIT * sd, color=PALE, lw=0)
    ax.plot(t, np.exp(-0.5 * ((t - m) / sd) ** 2), "-", color=GRAY, lw=2)
    ax.axvline(v, color=BLUE if inside else ORANGE, lw=3)
    ax.set_yticks([])
    ax.set_ylim(0.0, 1.12)
    ax.set_xlim(lo, hi)
    ax.locator_params(axis="x", nbins=4)
    ax.set_xlabel(r"decrease of $\chi^2$")
    return inside


def experiment(ax, changes: list, width: int = 34) -> None:
    """The error of the parameters after a change of the experiment, relative to the present one.
    `changes`: (words, ratio, uncertainty of the ratio or None), the best first."""
    ax.axvline(1.0, color=INK, lw=1.2, ls=(0, (4, 3)))
    for j, (_, ratio, sd) in enumerate(changes):
        ax.errorbar(
            [ratio],
            [j],
            xerr=[sd] if sd else None,
            fmt="o",
            ms=10,
            lw=1.8,
            color=GREEN if ratio < 1 else ORANGE,
        )
    most = max([1.0, *(r + (s or 0.0) for _, r, s in changes)])
    ax.set_xlim(0.0, 1.12 * most)
    ax.set_yticks(range(len(changes)), [folded(w, width, 2) for w, _, _ in changes])
    ax.set_ylim(len(changes) - 0.4, -0.6)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("relative error of the parameters")


def criteria(ax, models: list, best: str) -> None:
    """The Bayesian information criterion of each model over that of the best one. `models`: rows with
    `model`, `criterion` and `refused`, the terms that were tried on it in vain."""
    floor = min(m["criterion"] for m in models)
    v = [m["criterion"] - floor for m in models]
    over = [
        (j + 0.5, m["criterion"] - r["criterion_falls"] - floor)
        for j, m in enumerate(models)
        for r in m.get("refused") or []
        if isinstance(r.get("criterion_falls"), (int, float))
    ]
    most = max([*v, *(b for _, b in over), 1.0])
    ax.plot(range(len(v)), v, "-", color=BLUE, lw=2, zorder=1)
    for j, m in enumerate(models):
        ax.plot([j], [v[j]], "o", ms=11, color=GREEN if m["model"] == best else BLUE, zorder=2)
    for x, y in over:
        ax.plot([x], [y], "x", ms=10, mew=2.4, color=ORANGE, zorder=2)
    if most > 300.0:
        ax.set_yscale("symlog", linthresh=10.0, linscale=0.7)
        ax.set_ylim(-3.0, 3.0 * most)
        top = int(math.log10(most))
        at = [10.0**e for e in range(1, top + 1, max(1, top // 4))]
        said = [f"{v:,.0f}" if v < 1e5 else rf"$10^{{{round(math.log10(v))}}}$" for v in at]
        ax.set_yticks([0.0, *at], ["0", *said])
        ax.minorticks_off()
    else:
        ax.set_ylim(-0.08 * most, 1.12 * most)
    ax.set_xlim(-0.5, len(v) - 0.5 + (0.3 if over else 0.0))
    at = range(0, len(v), one_in(len(v), 8))
    ax.set_xticks(at, [models[j]["model"].replace("model ", "") for j in at])
    ax.set_xlabel("model")
    ax.set_ylabel(r"$\Delta$BIC")


def deviations(ax, tables: dict) -> None:
    """The largest excess of each model among the statistics that locate a deviation, with the
    critical value of all of them."""
    from .loop import ACTIONABLE

    ks = sorted(tables)
    got = []
    for k in ks:
        where = tables[k]["where"]
        got.append(
            (
                max([a["excess"] for a in where["answers"] if a["question"] in ACTIONABLE] + [0.0]),
                float(where["largest_excess_on_the_twin"]),
            )
        )
    for j, (e, line) in enumerate(got):
        ax.plot([j - 0.3, j + 0.3], [line, line], "--", color=INK, lw=1.6)
        ax.plot([j], [e], "o", ms=11, color=ORANGE if e > line else GREEN)
    most = max(max(e, q) for e, q in got)
    if most > 30.0:
        ax.set_yscale("log")
        low = min(min(e, q) for e, q in got)
        ax.set_ylim(max(0.4 * low, 0.1), 3.0 * most)
        scale_of_decades(ax, "y")
    else:
        ax.set_ylim(0.0, 1.2 * most)
    ax.set_xlim(-0.5, len(ks) - 0.5)
    at = range(0, len(ks), one_in(len(ks), 8))
    ax.set_xticks(at, [str(ks[j]) for j in at])
    ax.set_xlabel("model")
    ax.set_ylabel("largest excess E")


def falls(ax, values: list, colored: list, ended: list) -> None:
    """The decrease of the Bayesian information criterion by each of a few terms, on a scale of
    powers of ten where the values differ much."""
    most, low = max(max(map(abs, values)), 10.0), min(values)
    small = min([abs(v) for v in values if v] or [most])
    even = most <= 300.0 or small > most / 30.0
    power = int(math.log10(most)) if even and most >= 1e5 else 0
    values = [v / 10.0**power for v in values]
    most, low = most / 10.0**power, low / 10.0**power
    ax.axvline(0.0, color=INK, lw=1.0)
    for j, (v, color, sure) in enumerate(zip(values, colored, ended)):
        ax.barh(j, v, 0.5, color=color)
        if not sure:
            ax.text(0.0, j, "  no convergence", va="center", color=GRAY)
    ax.set_xlabel("decrease of the BIC" + (rf" ($10^{{{power}}}$)" if power else ""))
    if even:
        ax.set_xlim(min(1.2 * low, -0.05 * most), 1.15 * most)
        ax.locator_params(axis="x", nbins=5)
        if most >= 1000:
            ax.xaxis.set_major_formatter(lambda v, _: f"{v:,.0f}".replace("-", "−"))
        return
    ax.set_xscale("symlog", linthresh=10.0, linscale=0.5)
    top = int(math.log10(most))
    at = [10.0**e for e in range(1, top + 1, max(1, math.ceil(top / 3)))]
    ticks = [*([-v for v in at[::-1] if v <= -low]), 0.0, *at]
    ax.set_xticks(ticks, [plain(v) for v in ticks])
    ax.minorticks_off()
    ax.set_xlim(min(2.0 * low, -3.0), 3.0 * most)


def moves(ax, rows: list, width: int = 20) -> None:
    """The parameters before and after a change of the model, in their new standard errors about the
    new values. `rows`: (name, before, after, its standard error)."""
    far = 5.0
    for j, (_, was, now, sd) in enumerate(rows):
        unit = sd or abs(now) or 1.0
        far = max(far, abs(was - now) / unit)
        ax.plot([0.0, (was - now) / unit], [j, j], "-", color="0.75", lw=2.5)
        ax.plot([(was - now) / unit], [j], "o", color="white", mec=GRAY, mew=2, ms=10)
        ax.errorbar([0.0], [j], xerr=[1.0], fmt="o", color=BLUE, ms=10, lw=2)
    signs = [np.sign(was - now) for _, was, now, _ in rows]
    if far > 30.0:
        ax.set_xscale("symlog", linthresh=5.0, linscale=0.6)
        top = math.ceil(math.log10(far))
        at = [10.0**e for e in range(1, top + 1, max(1, math.ceil(top / 2)))]
        ticks = [*([-v for v in at[::-1]] if min(signs) < 0 else []), 0.0]
        ticks += at if max(signs) > 0 else []
        ax.set_xticks(ticks, [plain(v) for v in ticks])
        ax.minorticks_off()
    ax.set_xlim(-2.0 * far if min(signs) < 0 else -3.0, 2.0 * far if max(signs) > 0 else 3.0)
    rows_of(ax, [n for n, *_ in rows], width)
    ax.set_xlabel("before − after (std. errors)")


def signed(v: float) -> str:
    """A change with its sign, in plain numbers up to a million."""
    from .slides import rounded

    if abs(v) >= 1e6:
        return rounded(v, 3).replace("$-", "$−")
    said = f"{abs(v):,.0f}" if abs(v) >= 10 else f"{abs(v):.1f}"
    return ("+" if v > 0 else "−" if v < 0 else "") + said


def side_by_side(axes: list, before: dict, rows: list, width: int = 32) -> bool:
    """A few candidates side by side: the averaged residuals of the model before, with the change
    that each term would cause at its expected size, and after the fit of the term. `axes`: the
    upper and the lower panel of each. Returns whether an expected change was drawn."""
    u, z = np.array(before["abscissa"]), np.array(before["deviations"])
    reach, expected = 1.15 * max(4.0, float(np.max(np.abs(z)))), False
    for i, ((a, b), r) in enumerate(zip(axes, rows)):
        for ax in (a, b):
            ax.axhspan(-LIMIT, LIMIT, color=PALE, lw=0)
            ax.set_xlim(float(u.min()), float(u.max()))
            ax.set_ylim(-reach, reach)
            ax.locator_params(axis="both", nbins=5)
            if i:
                ax.set_yticklabels([])
        a.plot(u, z, "o", color=ORANGE, ms=5, mew=0, alpha=0.8)
        pattern = (r.get("before_its_fit") or {}).get("pattern")
        if pattern:
            expected = True
            a.plot(pattern["abscissa"], pattern["deviations"], "-", color=GREEN, lw=2.6)
        a.set_title(folded(r["name"], width, 2), pad=7)
        a.set_xticklabels([])
        after = r.get("after_its_fit")
        if after and r.get("ended"):
            b.plot(after["abscissa"], after["deviations"], "o", color=BLUE, ms=5, mew=0, alpha=0.8)
            b.set_title(rf"$\Delta$BIC = {signed(-(r.get('falls_in_all') or 0.0))}", pad=6)
        else:
            b.text(0.5, 0.5, "no convergence", transform=b.transAxes, ha="center", color=GRAY)
        if i == 0:
            a.set_ylabel("before"), b.set_ylabel("after")
    return expected


def windows(ax, ladder: list, parameters: dict, most: int = 3) -> list:
    """The parameters fitted to the samples inside a distance from the center, in standard errors of
    the fit to all samples. Returns the names of those that are drawn."""
    rows = [r for r in ladder if r["kind"] == "within"]
    names = [n for n, p in parameters.items() if p.get("bar_of_the_fit")][:most]
    ax.axhspan(-1.0, 1.0, color=PALE, lw=0)
    for j, (n, color) in enumerate(zip(names, colors(len(names)))):
        got = [
            (
                r["half_width"],
                (r["estimate"][n] - parameters[n]["value"]) / parameters[n]["bar_of_the_fit"],
                r["bound"][n] / parameters[n]["bar_of_the_fit"],
            )
            for r in rows
            if r["estimate"].get(n) is not None and r["bound"].get(n)
        ]
        got = [g for g in got if g[2] < 30.0]
        if got:
            x, y, sd = np.array(got).T
            ax.errorbar(
                x * 1.05 ** (j - 0.5 * (len(names) - 1)),
                y,
                sd,
                fmt="o-",
                ms=8,
                lw=1.6,
                color=color,
                label=folded(n, 26, 2),
            )
    ax.set_xscale("log", base=2)
    at = sorted({r["half_width"] for r in rows})
    ax.set_xticks(at, [f"{v:g}" for v in at])
    ax.minorticks_off()
    ax.set_xlabel("samples within (widths)")
    ax.set_ylabel("change (std. errors)")
    ax.legend(loc="best", handlelength=1.4)
    return names


def families(ax, parameters: dict, width: int = 20) -> list:
    """The combined estimate of several statistics, less the fit, in standard deviations of their
    difference. Returns the names of the parameters that have one."""
    names = [
        n
        for n, p in parameters.items()
        if (p.get("combined_estimate") or {}).get("differs_from_the_fit_in_its_scatters")
        is not None
    ]
    ax.axvspan(-3.0, 3.0, color=PALE, lw=0)
    far = 4.0
    for j, n in enumerate(names):
        v = parameters[n]["combined_estimate"]["differs_from_the_fit_in_its_scatters"]
        far = max(far, 1.2 * abs(v))
        ax.errorbar(
            [v], [j], xerr=[1.0], fmt="o", ms=10, lw=1.8, color=GREEN if abs(v) <= 3 else ORANGE
        )
    ax.axvline(0.0, color=INK, lw=1.0)
    ax.set_xlim(-far, far)
    rows_of(ax, names, width)
    ax.set_xlabel("difference (std. deviations)")
    return names


def parts(ax, parameters: dict, most: int = 6, width: int = 22) -> list:
    """The parts of the uncertainty of each parameter in standard errors of the fit: the fit, the
    fixed theoretical values and the models that the data do not distinguish."""
    from .slides import AMBER

    names = [n for n, p in parameters.items() if p.get("bar_of_the_fit")][:most]
    kinds = (
        ("fit", BLUE, lambda p: p["bar_of_the_fit"]),
        ("theory", AMBER, lambda p: (p.get("bar_of_theory") or {}).get("together") or 0.0),
        ("models", GREEN, lambda p: p.get("spread_over_the_models") or 0.0),
    )
    kinds = [q for q in kinds if q[0] == "fit" or any(q[2](parameters[n]) for n in names)]
    h = 0.7 / len(kinds)
    for i, (kind, color, of) in enumerate(kinds):
        ax.barh(
            [j - 0.35 + (i + 0.5) * h for j in range(len(names))],
            [of(parameters[n]) / parameters[n]["bar_of_the_fit"] for n in names],
            0.9 * h,
            color=color,
            label=kind,
        )
    rows_of(ax, names, width)
    ax.set_xlabel("uncertainty (std. errors of the fit)")
    if len(kinds) > 1:  # beside the bars, not on them
        ax.set_xlim(0.0, 1.8 * max(bar.get_width() for bar in ax.patches))
        ax.legend(loc="center right")
    return names


def at_settings(ax, row: dict, label: str) -> None:
    """A shared parameter at each value of a setting, with the line that the model gives it."""
    x, y, sd = np.array([q[:3] for q in row["at"]], dtype=float).T
    (y, sd, back), name = scaled(y, sd, row["parameter"])
    if len(x) > 1 and row.get("per_unit") is not None:
        line = np.linspace(x.min(), x.max(), 60)
        middle = float(np.interp(row["mean"], x, np.array([q[1] for q in row["at"]], dtype=float)))
        fitted = np.array([back(middle + row["per_unit"] * (v - row["mean"])) for v in line])
        ax.plot(line, fitted, "-", color=GRAY, lw=1.6, zorder=1)
    ax.errorbar(x, y, sd, fmt="o", ms=9, lw=1.8, color=BLUE, zorder=2)
    ax.margins(x=0.08, y=0.15)
    ax.locator_params(axis="both", nbins=5)
    ax.set_xlabel(label)
    ax.set_ylabel(folded(name, 26, 2))


def of_curves(ax, rows: list, name: str, setting: str, label: str) -> None:
    """A parameter of each curve against a setting."""
    got = [
        (float(r["settings"][setting]), r[name]["value"], r[name].get("bar_of_the_fit") or 0.0)
        for r in rows
        if isinstance(r.get("settings", {}).get(setting), (int, float)) and name in r
    ]
    x, y, sd = np.array(got).T
    (y, sd, _), name = scaled(y, sd, name)
    ax.errorbar(x, y, sd, fmt="o", ms=9, lw=1.8, color=GREEN)
    ax.margins(x=0.08, y=0.15)
    ax.locator_params(axis="both", nbins=5)
    ax.set_xlabel(label)
    ax.set_ylabel(folded(name, 26, 2))


def unknown(ax, rows: list, width: int = 24) -> list:
    """Each parameter in fits that a missing term affects differently, less the fit, in its standard
    errors. `rows`: (name, [(kind, difference, uncertainty)]). Returns each kind with the name of its
    color, for the caption."""
    kinds = list(dict.fromkeys(k for _, got in rows for k, _, _ in got))
    ax.axvspan(-1.0, 1.0, color=PALE, lw=0)
    step = 0.6 / max(len(kinds), 1)
    far = 3.0
    for (kind, color), i in zip(zip(kinds, colors(len(kinds))), range(len(kinds))):
        x, y, sd = [], [], []
        for j, (_, got) in enumerate(rows):
            for k, d, s in got:
                if k == kind:
                    x.append(d), y.append(j - 0.3 + (i + 0.5) * step), sd.append(s)
        far = max([far, *(1.15 * (abs(a) + b) for a, b in zip(x, sd))])
        ax.errorbar(x, y, xerr=sd, fmt="o", ms=9, lw=1.6, color=color)
    ax.axvline(0.0, color=INK, lw=1.0)
    ax.set_xlim(-far, far)
    rows_of(ax, [n for n, _ in rows], width)
    ax.set_xlabel("change of the parameter (std. errors)")
    return list(zip(kinds, ("blue", "orange") if len(kinds) > 1 else ("blue",)))
