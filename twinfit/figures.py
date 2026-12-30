"""The figures of the detailed pages `model_K.md` and `best.md`, from the numbers that a run stored.

Each function draws one figure of the folder `loop/figures` and returns the lines of the page that
show it with its caption, or no line where there is nothing to draw or matplotlib is not installed.
The panels are those of the visual log, panels.py."""

from __future__ import annotations

import math
from pathlib import Path

from . import panels
from .look import look, own_look, sheet
from .slides import GRAY, dressed, plain
from .steps import part_of

WIDE = 11.0  # inches, the width of a figure on a page
SIZE, SMALL = 15.0, 13.0  # its letters, in points
DPI = 150


class Figure:
    """One figure of a page: its axes in inches from the lower left corner, its file and caption."""

    def __init__(self, height: float):
        from matplotlib import rcParams

        dressed()
        rcParams.update(look(SIZE, SMALL))
        self.height, self.fig = height, sheet(WIDE, height)

    def axes(self, left: float, right: float, bottom: float = 0.75, top: float = 0.45):
        """Axes from `left` to `right` in shares of the width, with a margin in inches below and
        above."""
        h = self.height
        return self.fig.add_axes((left, bottom / h, right - left, (h - bottom - top) / h))

    def lines(self, folder: Path, name: str, title: str, caption: str) -> list:
        home = Path(folder) / "figures"
        home.mkdir(parents=True, exist_ok=True)
        self.fig.savefig(home / f"{name}.png", dpi=DPI)
        return [f"![{title}](figures/{name}.png)", "", f"*{plain(caption)}*", ""]


def drawable(folder) -> bool:
    """Whether a figure can be drawn: a folder is given and matplotlib is installed."""
    if folder is None:
        return False
    try:
        import matplotlib  # noqa: F401
    except ImportError:
        return False
    return True


def letters(axes: list) -> None:
    """The letters of the panels, where there is more than one."""
    if len(axes) > 1:
        for ax, which in zip(axes, "abcdefgh"):
            ax.annotate(
                f"({which})",
                (0.0, 1.0),
                xytext=(0, 6),
                xycoords="axes fraction",
                textcoords="offset points",
            )


def told(said: list) -> str:
    """The captions of the panels as one, with a letter before each where there are several."""
    if len(said) == 1:
        return said[0] + "."
    return " ".join(f"({q}) {s}." for q, s in zip("abcdefgh", said))


def rows_high(n: int, each: float = 0.55, least: float = 3.6) -> float:
    """The height of a figure whose panels have `n` rows."""
    return max(least, 1.3 + each * n)


# ------------------------------------------------------------------------------ model_K.md


@own_look
def of_the_fit(folder, table: dict, values: list) -> list:
    """The fits of simulated data for each parameter with its value, and the scatter of the
    residuals. `values`: (name, value with its standard error as words)."""
    sim, noise = table.get("simulations") or {}, table.get("noise") or {}
    names = [n for n, _ in values if (sim.get("deviations") or {}).get(n)]
    if not drawable(folder) or not (names or noise.get("bands")):
        return []
    f = Figure(rows_high(len(names)))
    axes, said = [], []
    if names:
        words = dict(values)
        a, b = f.axes(0.17, 0.46), f.axes(0.63, 0.76)
        panels.fits(a, sim["deviations"], names, 20)
        panels.coverage(b, sim, names)
        a.set_xlabel("deviation (standard errors)")
        for j, n in enumerate(names):
            a.annotate(
                words[n], (1.02, j), xycoords=("axes fraction", "data"), va="center", fontsize=SMALL
            )
        axes += [a, b]
        said += [
            f"Fits of {sim['sets']} simulated data sets: the deviation of each fit from the simulated value, "
            "with the mean in black and the 95% interval in gray. At the right: the fit of the data with its "
            "standard error",
            "Share of these fits whose 95% interval contains the simulated value. The accepted range is white",
        ]
    if noise.get("bands"):
        c = f.axes(0.84, 0.965) if names else f.axes(0.1, 0.6)
        panels.by_height(c, noise)
        c.set_ylabel("mean square" if names else "mean square of the residuals")
        axes.append(c)
        said.append(
            "Mean square of the residuals in units of the stated variance, from the lowest to the highest part of "
            "the curves. It is 1 for a complete model with the right noise"
        )
    letters(axes)
    name = f"{str(table['model']).replace(' ', '_')}_fit"
    return f.lines(
        folder, name, "Fits of simulated data and the scatter of the residuals", told(said)
    )


@own_look
def of_the_statistics(folder, table: dict, most: int = 12) -> list:
    """The largest statistics of the residuals with the critical value."""
    if not drawable(folder):
        return []
    where = table["where"]
    n = min(most, len(where["answers"]))
    f = Figure(rows_high(n, 0.36, 3.2))
    panels.largest(f.axes(0.42, 0.97, 0.75, 0.15), table, n, 50)
    line = float(where["largest_excess_on_the_twin"])
    name = f"{str(table['model']).replace(' ', '_')}_statistics"
    return f.lines(
        folder,
        name,
        "The largest statistics of the residuals",
        f"The {n} largest of {len(where['answers'])} statistics of the residuals. The dashed line is the critical "
        f"value of {line:.2f}. Statistics above it are blue.",
    )


@own_look
def of_the_next(folder, table: dict, unknown: list, changes: list, shared: bool) -> list:
    """How the parameters depend on the term that is missing, and what a change of the experiment
    brings. `unknown`: what `panels.unknown` draws. `changes`: what `panels.experiment` draws."""
    from .proposals import with_fixed_values

    if not drawable(folder) or not (unknown or changes):
        return []
    f = Figure(rows_high(max(len(unknown), len(changes)), 0.6))
    axes, said = [], []
    if unknown:
        a = f.axes(0.16, 0.45 if changes else 0.7)
        kinds = panels.unknown(a, unknown, 18)
        a.set_xlabel("change (standard errors)")
        axes.append(a)
        said.append(
            "Change of each parameter in fits that a missing term affects differently, "
            + " and ".join(f"{word} ({color})" for word, color in kinds)
            + ". The gray band is one standard error of the fit"
        )
    if changes:
        b = f.axes(0.76 if unknown else 0.45, 0.98)
        panels.experiment(b, changes, 34 if unknown else 60)
        of = "" if shared else " of the size of the term"
        b.set_xlabel("relative error")
        axes.append(b)
        said.append(
            f"Root mean square error{of} in simulated data after a change of the experiment, relative to the "
            "present one"
            + ", as the mean over the parameters" * shared
            + ", with the uncertainty of the fixed values added"
            * with_fixed_values(table.get("proposals"))
        )
    letters(axes)
    name = f"{str(table['model']).replace(' ', '_')}_next"
    return f.lines(folder, name, "The missing term and changes of the experiment", told(said))


# ------------------------------------------------------------- the page of an iteration, page.md


@own_look
def of_the_candidates(folder, table: dict, axis: str) -> list:
    """The first three candidates of an iteration side by side."""
    place = {f: i for i, f in enumerate(table.get("order") or [])}
    rows = sorted(table["candidates"], key=lambda r: place.get(r["file"], 99))[:3]
    if not drawable(folder) or not rows or not table.get("before"):
        return []
    f = Figure(5.0)
    wide = (0.98 - 0.09 - 0.02 * (len(rows) - 1)) / len(rows)
    axes = []
    for i in range(len(rows)):
        left = 0.09 + i * (wide + 0.02)
        upper = f.fig.add_axes((left, 0.555, wide, 0.32))
        axes.append((upper, f.fig.add_axes((left, 0.135, wide, 0.32))))
    expected = panels.side_by_side(axes, table["before"], rows, 34)
    f.fig.text(0.535, 0.015, axis, ha="center", va="bottom")
    more = len(table["candidates"]) - len(rows)
    return f.lines(
        folder,
        f"candidates_{table.get('model', 0)}",
        "The candidates side by side",
        "Averaged residuals in standard errors before (orange) and after the fit of each candidate alone (blue), with "
        "the change of the Bayesian information criterion."
        + (" Green: the change that the term would cause at its expected size." if expected else "")
        + (f" The first three of {more + 3} candidates are shown." if more else ""),
    )


# ----------------------------------------------------------------------------------- best.md


@own_look
def of_the_selection(folder, rows: list, best: str) -> list:
    """The information criterion of each model. `rows`: (words, its criterion less the least one,
    whether it is a rejected term)."""
    if not drawable(folder) or len(rows) < 2:
        return []
    f = Figure(rows_high(len(rows), 0.5, 2.6))
    ax = f.axes(0.42, 0.95, 0.75, 0.15)
    most = max([d for _, d, _ in rows] + [10.0])
    for j, (words, d, rejected) in enumerate(rows):
        final = words == best or words.startswith(f"{best}: ")
        color = panels.ORANGE if rejected else panels.GREEN if final else panels.BLUE
        ax.plot([0.0, d], [j, j], "-", color=color, lw=2.5, alpha=0.4)
        ax.plot([d], [j], "x" if rejected else "o", ms=10, mew=2.4, color=color)
    ax.axvline(0.0, color=GRAY, lw=1.0)
    if most > 300.0:
        ax.set_xscale("symlog", linthresh=10.0, linscale=0.6)
        top = int(math.log10(most))
        at = [0.0, *(10.0**e for e in range(1, top + 1, max(1, top // 4)))]
        ax.set_xticks(at, [panels.plain(v) for v in at])
        ax.minorticks_off()
    low = min(d for _, d, _ in rows)
    ax.set_xlim(
        min(1.3 * low, -0.6 if most > 300 else -0.04 * most), (3.0 if most > 300 else 1.1) * most
    )
    panels.rows_of(ax, [w for w, _, _ in rows], 50)
    ax.set_xlabel(r"$\Delta$BIC")
    said = ["Bayesian information criterion of each model less that of the final one (green)."]
    if not any(" in the place of " in w for w, _, _ in rows):
        said.append("Each model contains the terms of the one before.")
    if any(rejected for _, _, rejected in rows):
        said.append("Crosses are rejected terms.")
    return f.lines(folder, "selection", "Selection of the terms", " ".join(said))


@own_look
def of_the_parameters(folder, parameters: dict, values: dict, sets: int) -> list:
    """The parts of the uncertainty of each parameter, with its value, its bias and its coverage in
    simulated data. `values`: {name: value with its standard error as words}."""
    from .summary import listed

    names = [n for n, c in parameters.items() if c.get("bar_of_the_fit")]
    further = any(
        (parameters[n].get("bar_of_theory") or {}).get("together")
        or parameters[n].get("spread_over_the_models")
        for n in names
    )
    if not drawable(folder) or not further:  # the fit alone is one bar of length one
        return []
    f = Figure(rows_high(len(names)))
    a = f.axes(0.17, 0.46)
    panels.parts(a, parameters, len(names), 20)
    a.set_xlabel("uncertainty (standard errors)")
    a.margins(x=0.12)
    for j, n in enumerate(names):
        a.annotate(
            values[n], (1.02, j), xycoords=("axes fraction", "data"), va="center", fontsize=SMALL
        )
    kinds = ["the fit"]
    if any((parameters[n].get("bar_of_theory") or {}).get("together") for n in names):
        kinds.append("the fixed theoretical values")
    if any(parameters[n].get("spread_over_the_models") for n in names):
        kinds.append("the models that the data do not distinguish")
    axes, said = (
        [a],
        [
            "Parts of the uncertainty of each parameter in units of its standard error: "
            f"{listed(kinds)}. At the right: the value with its standard error"
        ],
    )
    read = [n for n in names if parameters[n].get("coverage_on_the_twin") is not None]
    if read:
        b, c = f.axes(0.65, 0.8), f.axes(0.84, 0.98)
        b.axvline(0.0, color=GRAY, lw=1.0)
        for j, n in enumerate(names):
            p = parameters[n]
            if n in read:
                b.plot([p["bias_on_the_twin_in_bars"]], [j], "o", ms=10, color=panels.BLUE)
                c.plot([p["coverage_on_the_twin"]], [j], "o", ms=10, color=panels.BLUE)
        far = max([0.6, *(1.2 * abs(parameters[n]["bias_on_the_twin_in_bars"]) for n in read)])
        b.set_xlim(-far, far)
        b.set_xlabel("bias (std. errors)")
        spread = math.sqrt(0.95 * 0.05 / max(sets, 1))
        c.axvspan(0.95 - 2 * spread, min(0.95 + 2 * spread, 1.0), color=panels.PALE, lw=0)
        c.axvline(0.95, color=panels.INK, lw=1.2, ls=(0, (4, 3)))
        c.set_xlim(min([0.7, *(parameters[n]["coverage_on_the_twin"] - 0.05 for n in read)]), 1.02)
        c.set_xlabel("coverage")
        for ax in (b, c):
            ax.set_yticks([])
            ax.set_ylim(*a.get_ylim())
        axes += [b, c]
        said += [
            f"Mean deviation from the simulated value in {sets} simulated data sets",
            "Share of these data sets whose 95% confidence interval contains the simulated value, with the range "
            "of two standard errors about 0.95 in gray",
        ]
    letters(axes)
    return f.lines(folder, "parameters", "Parameters and their uncertainties", told(said))


@own_look
def of_the_settings(folder, shared: list, own: list, rows: list, label) -> list:
    """The parameters at each value of a setting: the shared ones that change with it, with the line
    of the model, and those of each curve. `shared`: rows of `per_unit`. `own`: (parameter,
    setting). `rows`: the parameters of each curve. `label`: the words of a setting with its
    unit."""
    every = [("shared", g) for g in shared] + [("own", q) for q in own]
    if not drawable(folder) or not every:
        return []
    every = every[:6]
    cols = min(len(every), 3)
    down = math.ceil(len(every) / cols)
    f = Figure(3.5 * down + 0.2)
    axes, said, h = [], [], f.height
    for i, (kind, what) in enumerate(every):
        r, c = divmod(i, cols)
        wide = 1.0 / cols
        top = h - 0.45 - 3.5 * r
        ax = f.fig.add_axes((c * wide + 0.1, (top - 2.35) / h, wide - 0.115, 2.35 / h))
        if kind == "shared":
            panels.at_settings(ax, what, label(what["setting"]))
        else:
            panels.of_curves(ax, rows, *what, label(what[1]))
        axes.append(ax)
    letters(axes)
    if shared:
        names = [g["parameter"] for g in shared]
        said.append(
            "Blue: shared parameters that the model gives at each setting"
            + " and the mean of the others" * (len(set(names)) < len(names))
            + ", with standard errors."
            + " Gray lines: the slope that the model gives."
            * any(len(g["at"]) > 1 and g.get("per_unit") is not None for g in shared)
        )
    if own:
        said.append("Green: parameters of the single curves.")
    if more := part_of(len(every), len(shared) + len(own), "changes with a setting"):
        said.append(more.strip())
    return f.lines(folder, "settings", "Parameters at the settings", " ".join(said))


@own_look
def of_the_checks(folder, parameters: dict, ladder: list, families: int) -> list:
    """The combined estimate of several statistics and the fits inside windows of the curves."""
    if not drawable(folder):
        return []
    some = any(p.get("combined_estimate") for p in parameters.values())
    within = [r for r in ladder if r["kind"] == "within"]
    if not some and not within:
        return []
    f = Figure(rows_high(len(parameters) if some else 0, 0.6, 3.8))
    axes, said = [], []
    if some:
        a = f.axes(0.17, 0.47 if within else 0.8)
        panels.families(a, parameters, 20)
        a.set_xlabel("difference (std. deviations)")
        axes.append(a)
        said.append(
            f"Combined estimate of {families} families of statistics less the fit. A difference outside the "
            "gray band indicates a missing term"
        )
    if within:
        b = f.axes(0.57 if some else 0.1, 0.98 if some else 0.7)
        drawn = panels.windows(b, within, parameters)
        more = part_of(
            len(drawn),
            sum(bool(p.get("bar_of_the_fit")) for p in parameters.values()),
            "parameters",
        )
        axes.append(b)
        said.append(
            "Parameters from the samples within a distance from the center of each curve, less the fit of all "
            "samples, in standard errors of that fit, with the range of one in gray"
            + more.rstrip(".").replace(" Shown", ". Shown")
        )
    letters(axes)
    return f.lines(folder, "checks", "Checks of the fit", told(said))
