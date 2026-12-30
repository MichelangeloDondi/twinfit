"""The slides of the eight steps of a model, which log.py and turnlog.py put in order, and what they
read from the folder of a run: its curves with their settings, units and names."""

from __future__ import annotations

import csv
import json
import math
import re
import tomllib
from pathlib import Path

import numpy as np

from . import panels
from .slides import (
    BLUE,
    BOTTOM,
    GRAY,
    INK,
    LEFT,
    ORANGE,
    PALE,
    RIGHT,
    TOP,
    Book,
    colors,
    letter,
    panel,
    rounded,
    write,
)
from .uncertainty import sum_varies

STEPS = 8
CURVES = 8  # the curves of one slide of the fit, at most
LEGEND = 6  # more values of a setting than this get a color bar
FAR = 15.0  # curves whose heights differ by more are drawn on a logarithmic scale
COUNT = "no one two three four five six seven eight nine ten eleven twelve".split()


def read_run(folder, description=None) -> dict:
    """What a run left in `folder`/loop: the equations and effects of each model, its stored steps,
    its residuals by curve, its table, best.json, and the settings of each curve from the
    description, `folder`/description.toml or the file `description`. Raises where the folder holds
    no run."""
    folder = Path(folder)
    described = folder / "description.toml"
    if not described.is_file():
        described = Path(description) if description else None
    loop = folder / "loop"
    if not (loop / "notebook").is_dir():
        raise ValueError(
            f"{loop} holds no run of the loop: run `python -m twinfit loop {folder}` first"
        )
    phases: dict = {}
    for path in sorted((loop / "notebook").glob("*_model_*_*.json")):
        m = re.match(r"\d+_model_(\d+)_(.+)\.json$", path.name)
        if m:
            of = phases.setdefault(int(m.group(1)), {})
            of[m.group(2).replace("_", " ")] = json.loads(path.read_text())
    rows = loop / "equations.json"
    residuals, tables, effects = {}, {}, {}
    for k in phases:
        path = loop / f"residuals_{k}.csv"
        if path.is_file():
            residuals[k] = curves_in(path)
        if (loop / f"model_{k}.json").is_file():
            tables[k] = json.loads((loop / f"model_{k}.json").read_text())
        if (loop / f"effects_{k}.npz").is_file():
            with np.load(loop / f"effects_{k}.npz") as held:
                effects[k] = {key: held[key] for key in held.files}
    settings, units, problem = settings_in(described)
    best = loop / "best.json"
    return {
        "folder": folder,
        "loop": loop,
        "phases": phases,
        "equations": json.loads(rows.read_text()) if rows.is_file() else [],
        "residuals": residuals,
        "tables": tables,
        "effects": effects,
        "settings": settings,
        "units": units,
        "best": json.loads(best.read_text()) if best.is_file() else {},
        "problem": problem,
    }


def micro(unit: str) -> str:
    """A unit with the sign of micro, uW as µW."""
    return re.sub(r"\bu(?=[A-Za-z]\b|m\b|Hz\b|s\b)", "µ", str(unit))


def curves_in(path: Path) -> dict:
    """The table of the residuals of a model by curve: abscissa, value, fit, residual and noise."""
    by: dict = {}
    with Path(path).open() as fh:
        for row in csv.DictReader(fh):
            by.setdefault(row["curve"], []).append(
                [float(row[c]) for c in ("abscissa", "value", "fitted", "residual", "noise")]
            )
    return {name: np.array(got) for name, got in by.items()}


def settings_in(description) -> tuple:
    """The settings of each curve, their units and the words of the problem, from a description."""
    if description is None or not Path(description).is_file():
        return {}, {}, {}
    d = tomllib.loads(Path(description).read_text())
    units = {
        k: str(c.get("unit", "")) for k, c in d.get("covariates", {}).items() if isinstance(c, dict)
    }
    settings = {}
    for t in d.get("trace", []):
        own = {
            key: v
            for key, v in t.items()
            if key not in ("file", "columns") and isinstance(v, (int, float, str))
        }
        order = [q for q in units if q in own] + [q for q in own if q not in units]
        settings[t.get("file", "")] = {key: own[key] for key in order}
    return settings, {k: in_units(k, u) for k, u in units.items()}, d.get("problem", {})


def in_units(name: str, unit: str) -> str:
    """The unit of a setting as a paper writes it: cm$^{-3}$ for per cm3, °C for a temperature in
    C."""
    unit = "" if unit in ("none", "1") else micro(unit)
    if unit in ("C", "deg C", "degC") and "temp" in name.lower():
        return "°C"
    m = re.fullmatch(r"(?:per |1/)([A-Za-zµ]+)(\d*)", unit)
    if m:
        return rf"{m.group(1)}$^{{-{m.group(2) or 1}}}$"
    # not every typeface has the small letters of a power
    small = str.maketrans("⁻⁰¹²³⁴⁵⁶⁷⁸⁹", "-0123456789")
    unit = re.sub(r"[⁻⁰¹²³⁴-⁹]+", lambda m: f"$^{{{m.group().translate(small)}}}$", unit)
    return re.sub(r"(?<=[A-Za-z])([23])\b", r"$^\1$", unit)


def amount(v: float) -> tuple:
    """A value of a setting as a figure shows it, and how many letters that takes."""
    if v and not 1e-3 <= abs(v) < 1e5:
        size = int(math.floor(math.log10(abs(v))))
        lead = f"{v / 10.0**size:.2g}"
        return rf"${lead}{{\times}}10^{{{size}}}$", len(lead) + 4
    return f"{v:g}", len(f"{v:g}")


def chain_of(run: dict, k: int) -> list:
    """The rows of equations.json from the first model to model k, through the model that each
    extends."""
    rows = {row["model"]: row for row in run["equations"]}
    at, out = rows.get(f"model {k}"), []
    while at:
        out.insert(0, at)
        at = rows.get(at.get("after")) if at.get("after") else None
    return out


def term_name(name: str) -> str:
    """The name of a term as the pages give it."""
    return str(name).replace(" changes along ", " changes with ").replace("_", " ")


def pm(value: float, bar) -> str:
    """A value with its standard error."""
    from .loop import _pm

    said = " ± ".join(_pm(value, bar)) if bar and math.isfinite(bar) else f"{value:.4g}"
    return "−" + said[1:] if said.startswith("-") else said  # a minus sign and no hyphen


def fit_of(run: dict, k: int) -> dict:
    """What the slides read of the fit of a model. A log of iterations can hold one without a
    report, which another model followed at once."""
    return run["tables"].get(k) or run.get("fits", {}).get(k, {})


class Curves:
    """The curves of one model with their centers, heights and settings."""

    def __init__(self, run: dict, k: int):
        self.run, self.k, self.of = run, k, run["residuals"].get(k, {})
        self.names = list(self.of)
        self.base, self.top, self.at = {}, {}, {}
        # the statistics count the parts of a curve from its center, or from the middle of its
        # abscissa where the model names no center
        table = fit_of(run, k)
        self.centered = table.get("names_a_center", True)
        centers = table.get("centers") or {}
        for n, d in self.of.items():
            x, fit = d[:, 0], d[:, 2]
            self.base[n] = float(np.median(np.sort(fit)[: max(len(fit) // 10, 1)]))
            low = float(np.median(fit))
            j = int(np.argmax(np.abs(fit - low)))
            self.at[n], self.top[n] = float(centers.get(n, x[j])), float(fit[j] - low)
        wide = (table.get("proposals") or {}).get("width_of_the_curves")
        self.width = float(wide) if wide and math.isfinite(wide) and wide > 0 else self.wide()
        self.settings = {n: run["settings"].get(n, {}) for n in self.names}
        # the correlation of the noise that the fit of this model used, none where it is white
        shared = table.get("correlation_of_the_noise") or {}
        self.phi = {n: float(shared.get(n, 0.0)) for n in self.names}
        self.varied = {}
        for key in dict.fromkeys(q for s in self.settings.values() for q in s):
            got = {s[key] for s in self.settings.values() if isinstance(s.get(key), (int, float))}
            if len(got) > 1:
                self.varied[key] = sorted(got)
        # the settings that determine one another, as the temperature and the density of a vapor
        self.tied = {key: [q for q in self.varied if self.together(key, q)] for key in self.varied}
        self.key = self.leading()

    def distance(self) -> str:
        """The label of an abscissa that counts from the centers of the curves."""
        where = "the center" if self.centered else "the middle of the abscissa"
        return (
            f"{'distance ' * self.centered}from {where} (widths)"
            if self.width
            else f"{axis(self.run)}, from {where}"
        )

    def wide(self) -> float | None:
        """The median full width at half height of the fitted curves."""
        got = []
        for n, d in self.of.items():
            low = float(np.median(d[:, 2]))
            high = np.abs(d[:, 2] - low) >= 0.5 * abs(self.top[n])
            got.append(float(np.ptp(d[high, 0])) if self.top[n] else 0.0)
        got = [w for w in got if w > 0]
        return float(np.median(got)) if got else None

    def together(self, key: str, other: str) -> bool:
        pairs = {(s.get(key), s.get(other)) for s in self.settings.values()}
        return len(pairs) == len({a for a, _ in pairs}) == len({b for _, b in pairs})

    def leading(self) -> str | None:
        """The setting along which the residuals of a model changed most, else the one that takes the
        most values."""
        for table in self.run["tables"].values():
            said = table["where"]["first_of_each_question"].get("changes along")
            key = str(said).partition(" along ")[2] if said else None
            if key in self.varied:
                return key
        return max(self.varied, key=lambda q: len(self.varied[q]), default=None)

    def groups(self) -> list:
        """One setting of each group that varies together, the one with the shortest values, and the
        group of the leading setting first."""
        out = []
        for key in [self.key, *(q for q in self.varied if q != self.key)] if self.key else []:
            short = min(
                self.tied[key],
                key=lambda q: max(amount(v)[1] for v in self.varied[q]) + len(self.unit(q)),
            )
            if short not in out:
                out.append(short)
        return out

    def value(self, n: str, key: str | None = None):
        v = self.settings[n].get(key or self.key) if (key or self.key) else None
        return v if isinstance(v, (int, float)) else None

    def unit(self, key: str | None = None) -> str:
        return self.run["units"].get(key or self.key, "") if (key or self.key) else ""

    def label(self, key: str) -> str:
        """The label of an axis along a setting."""
        name = key.replace("_", " ")
        return f"{name} ({self.unit(key)})" if self.unit(key) else name

    def said(self, n: str, key: str | None = None) -> str:
        """A curve by the value of one setting, else by the name of its file."""
        v = self.value(n, key)
        return f"{amount(v)[0]} {self.unit(key)}".strip() if v is not None else Path(n).stem

    def whole(self, n: str, room: int = 24) -> str:
        """A curve by the settings that vary, as many as fit."""
        out, used = [], 0
        for q in self.groups():
            v = self.value(n, q)
            if v is None:
                continue
            unit = self.unit(q)
            words, wide = amount(v)
            part = f"{words} {unit}" if unit else f"{q} {words}"
            wide += 1 + len(re.sub(r"[$^{}]", "", unit) or q)
            if used + wide + 2 * bool(out) <= room:
                out.append(part)
                used += wide + 2 * bool(out)
        return ", ".join(out) or Path(n).stem[:room]

    def color(self, n: str, key: str | None = None) -> str:
        values = self.varied.get(key or self.key, [])
        v = self.value(n, key)
        return colors(len(values))[values.index(v)] if v in values else BLUE

    def sweeps(self) -> list:
        """The curves along each setting at the most frequent values of the others: [(the setting, its
        curves, the values of the others)], the leading setting first."""
        out = []
        for key in self.groups():
            sets: dict = {}
            of = [q for q in self.groups() if q != key]
            for n in self.names:
                sets.setdefault(tuple((q, self.value(n, q)) for q in of), []).append(n)
            rest, got = max(sets.items(), key=lambda g: len({self.value(n, key) for n in g[1]}))
            if len({self.value(n, key) for n in got}) > 1:
                got = sorted(got, key=lambda n: self.value(n, key))
                out.append((key, got, dict(rest)))
        return out or [(None, self.names, {})]


def axis(run: dict, which: str = "abscissa") -> str:
    """The label of an axis from the description."""
    of = run["problem"]
    name = of.get(which, "x" if which == "abscissa" else "signal")
    unit = micro(of.get(f"{which}_unit", ""))
    return f"{name} ({unit})" if unit and unit != "1" else name


def averaged(x, *arrays, n: int = 200) -> tuple:
    """Curves of many samples as means over `n` intervals of the abscissa."""
    if len(x) <= 1.5 * n:
        order = np.argsort(x, kind="stable")
        return tuple(np.asarray(a)[order] for a in (x, *arrays))
    edges = np.linspace(np.min(x), np.max(x), n + 1)
    at = np.clip(np.digitize(x, edges) - 1, 0, n - 1)
    count = np.bincount(at, minlength=n)
    keep = count > 0
    return tuple(np.bincount(at, weights=a, minlength=n)[keep] / count[keep] for a in (x, *arrays))


def cells(parts: list, low: float, high: float, n: int) -> tuple:
    """Normalized residuals as means over intervals in units of their standard error: the middle of
    each interval, and the sum over the root of its variance. `parts`: the positions and the
    residuals of each curve and the correlation of its noise."""
    edges = np.linspace(low, high, n + 1)
    total, varies = np.zeros(n), np.zeros(n)
    for x, z, phi in parts:
        at = np.digitize(x, edges) - 1
        inside = (at >= 0) & (at < n)
        count = np.bincount(at[inside], minlength=n)
        total += np.bincount(at[inside], weights=z[inside], minlength=n)
        varies += [c * sum_varies(int(c), phi) for c in count]
    with np.errstate(invalid="ignore", divide="ignore"):
        got = np.where(varies > 0, total / np.sqrt(varies), np.nan)
    return 0.5 * (edges[1:] + edges[:-1]), got, edges


def formula(fig, said: str, x: float, y: float, width: float, size: float) -> bool:
    """An equation about the height `y`, as large as fits in the width. Returns whether matplotlib
    can typeset it."""
    t = fig.text(x, y, said, fontsize=size, va="center", color=INK)
    try:
        wide = t.get_window_extent(fig.canvas.get_renderer()).width / fig.bbox.width
    except ValueError:
        t.remove()
        return False
    if wide > width:
        t.set_fontsize(max(size * width / wide, 15.0))
    return True


def common_label(fig, x: float, text: str) -> None:
    """One label under a row of panels, at a share of the room of the figure."""
    fig.text(LEFT + x * (RIGHT - LEFT), BOTTOM - 0.066, text, ha="center", va="center")


def beside(ax, row: int, text: str) -> None:
    """A text at the right of one row of a panel."""
    ax.annotate(text, (1.02, row), xycoords=("axes fraction", "data"), va="center", fontsize=16.5)


def key_of(ax, curves: Curves, names: list, key: str | None, where: str = "best") -> None:
    """The values of a setting by their colors: a legend for a few, a color bar for more."""
    if key is None:
        return
    values = sorted({curves.value(n, key) for n in names} - {None})
    whole = curves.varied[key]
    if len(values) <= LEGEND:
        from matplotlib.lines import Line2D

        of = dict(zip(whole, colors(len(whole))))
        ax.legend(
            [Line2D([], [], color=of[v], lw=2.4) for v in values],
            [amount(v)[0] for v in values],
            title=curves.label(key),
            loc=where,
            handlelength=1.2,
            labelspacing=0.25,
            title_fontsize=15.5,
        )
        return
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import LinearSegmentedColormap, Normalize

    scale = LinearSegmentedColormap.from_list("setting", colors(12))
    inside = ax.inset_axes((0.62, 0.9, 0.33, 0.035))
    bar = ax.figure.colorbar(
        ScalarMappable(Normalize(min(values), max(values)), scale),
        cax=inside,
        orientation="horizontal",
    )
    ends = [min(values), max(values)]
    bar.set_ticks(ends, labels=[amount(v)[0] for v in ends])
    bar.set_label(curves.label(key), labelpad=-8)


def counted(n: int) -> str:
    return COUNT[n] if n < len(COUNT) else f"{n:,}"


def part_of(shown: int, of: int, what: str) -> str:
    """The sentence of a figure that has no room for all of its rows."""
    return f" Shown: {counted(shown)} of {counted(of)} {what}." if of > shown else ""


# ------------------------------------------------------------------ the eight slides of a model


def above(y, floor: float):
    """A curve on both sides of its extremum down to the first value under `floor`."""
    y, top = np.array(y, dtype=float), int(np.argmax(y))
    for part in (slice(top, None), slice(top, None, -1)):
        low = np.flatnonzero(y[part] < floor)
        if low.size:
            side = y[part]
            side[low[0] :] = np.nan
            y[part] = side
    return y


def slide_curves(book: Book, run: dict, k: int, step: str) -> None:
    curves = Curves(run, k)
    if not curves.names:
        return
    title = "Measured curves"
    fig = book.slide(title, step)
    sweeps = curves.sweeps()[:2]
    said, wide, scaled = [], 1.0 / len(sweeps), 0
    for i, (key, names, rest) in enumerate(sweeps):
        ax = panel(fig, 0.065 + i * wide, (i + 1) * wide - (0.02 if i + 1 < len(sweeps) else 0.0))
        tops = [abs(curves.top[n]) for n in names]
        logs = min(tops) > 0 and max(tops) > FAR * min(tops)
        for n in names:
            d = curves.of[n]
            x, y = averaged(d[:, 0], d[:, 1])
            if logs:
                y = above(
                    y - curves.base[n], 3.0 * float(np.median(d[:, 4])) * math.sqrt(len(y) / len(d))
                )
            ax.plot(x, y, "-", lw=1.6, color=curves.color(n, key))
        if logs:
            scaled += 1
            ax.set_yscale("log")
            panels.scale_of_decades(ax, "y")
        ax.margins(x=0.0)
        ax.set_xlabel(axis(run))
        if i == 0:
            ax.set_ylabel(axis(run, "value"))
        key_of(ax, curves, names, key)
        if len(sweeps) > 1:
            letter(ax, "ab"[i])
        fixed = " and ".join(
            f"a {q} of {amount(v)[0]} {curves.unit(q)}".rstrip() for q, v in rest.items()
        )
        about = (
            f"at {counted(len({curves.value(n, key) for n in names}))} values of the {key}"
            if key
            else ""
        )
        said.append(
            (f"({'ab'[i]}) " if len(sweeps) > 1 else "")
            + f"{counted(len(names)).capitalize()} curve{'s' * (len(names) != 1)} {about}".rstrip()
            + (f", at {fixed}" if fixed else "")
            + "."
        )
    total = sum(len(d) for d in curves.of.values())
    caption = (
        " ".join(said)
        + (" The background is subtracted." if scaled else "")
        + f" The {counted(len(curves.names))} curves have {total:,} samples in all."
    )
    if len(curves.names) == 1:
        caption = f"The measured curve, with {total:,} samples."
    if any(len(averaged(d[:, 0])[0]) < len(d) for d in curves.of.values()):
        caption += " They are drawn as averages in 200 intervals."
    book.add(fig, title, caption)


def slide_term(book: Book, run: dict, k: int, step: str) -> None:
    """The change of the curves by the newest term."""
    chain, held = chain_of(run, k), run["effects"].get(k)
    curves = Curves(run, k)
    if not chain or held is None:
        return
    rows = [e for e in chain[-1].get("effects", []) if e["name"] == chain[-1]["added"]] or chain[
        -1
    ].get("effects", [])[-1:]
    if not rows:
        return
    e = rows[-1]
    title = f"New term: {term_name(e['name'])}"
    fig = book.slide(title, step)
    records = chain[-1]["records"]
    sweeps = curves.sweeps()[:2]
    wide = 1.0 / len(sweeps)
    noise = float(np.median([float(np.median(curves.of[n][:, 4])) for n in curves.names]))
    most = 0.0
    for i, (key, names, _) in enumerate(sweeps):
        ax = panel(fig, 0.075 + i * wide, (i + 1) * wide - (0.02 if i + 1 < len(sweeps) else 0.0))
        for n in names:
            r = records.index(n) if n in records else None
            if r is None or f"e{e['key']}_{r}" not in held:
                continue
            x, y = averaged(held[f"x{r}"], held[f"e{e['key']}_{r}"], n=400)
            most = max(most, float(np.max(np.abs(y))))
            ax.plot(x, y, "-", lw=1.9, color=curves.color(n, key))
        if noise < 3.0 * most:
            ax.axhspan(-noise, noise, color=PALE, lw=0, zorder=0)
        ax.axhline(0.0, color=GRAY, lw=0.9, zorder=0)
        ax.margins(x=0.0)
        ax.set_xlabel(axis(run))
        if i == 0:
            ax.set_ylabel("change of the " + axis(run, "value"))
        key_of(ax, curves, names, key)
        if len(sweeps) > 1:
            letter(ax, "ab"[i])
    band = (
        "The gray band is one standard deviation of the noise."
        if noise < 3.0 * most
        else f"The noise is {rounded(noise / most)} times the largest change."
    )
    how = (
        f"by the term at its {'fixed' if e['how'] == 'held' else 'fitted'} size"
        if e["how"] != "one bar"
        else "by one standard error of its parameter"
    )
    held_ = " (fixed)" if e["how"] == "held" else ""
    book.add(
        fig,
        title,
        f"Change of the fitted curves {how}, {term_name(e['parameter'])} = "
        f"{pm(e['value'], e['bar'])}{held_}. {band}",
    )


def slide_model(book: Book, run: dict, k: int, step: str) -> None:
    chain = chain_of(run, k)
    known = (run["phases"].get(k, {}).get("identify") or {}).get("parameters") or {}
    if not chain and not known:
        return
    title = "Model" if not k else f"Model {k}"
    fig = book.slide(title, step)
    y = TOP - 0.02
    shown = chain if len(chain) <= 4 else [chain[0], *chain[-3:]]
    typeset = any("$" in (row.get("formula") or "") for row in shown)
    room = 0.5 if typeset else 0.3
    for i, row in enumerate(shown):
        first = row is chain[0]
        name = term_name(row["added"])
        y = write(
            fig,
            LEFT,
            y,
            ("" if first else "+ ") + name,
            room,
            17.0,
            fontweight="bold",
            color=INK if first else BLUE,
        )
        text = row.get("formula") or ""
        if "$" in text:
            tall = 0.115 if any(q in text for q in ("\\frac", "\\sum", "\\int")) else 0.062
            size = 23.0 if len(shown) < 4 else 19.0
            if not formula(fig, text, LEFT + 0.02, y - tall / 2, room - 0.02, size):
                tall = 0.0
            y -= tall
        letters = ", ".join(f"${a}$ {b}" for a, b in (row.get("letters") or {}).items())
        if letters and first:
            y = write(fig, LEFT + 0.02, y - 0.004, letters, room - 0.02, 15.0, color=GRAY)
        y -= 0.03
    signs = signatures_of(run, k, known)
    if signs:
        rows, titles = signs
        tall = min(0.42, 0.95 / len(rows))
        axes = [
            panel(fig, room + 0.12, 0.92, 0.95 - (i + 0.92) * tall, 0.95 - i * tall)
            for i in range(len(rows))
        ]
        panels.signatures(axes, rows, titles)
    elif known:
        ax = panel(fig, 0.72, 1.0, 0.04, 1.0)
        panels.precision(
            ax,
            {
                term_name(n): {"value": p["value"], "bar": p.get("standard_deviation")}
                for n, p in list(known.items())[:9]
            },
        )
    correlated = (run["phases"].get(k, {}).get("identify") or {}).get("correlations") or {}
    pair = max(correlated, key=lambda q: abs(correlated[q]), default=None)
    caption = "The model" + (
        ", with $f$ the model before a term and $a$ the parameter of the term"
        if len(chain) > 1
        else ""
    )
    if len(chain) > 4:
        caption += f". Of the {counted(len(chain))} terms the first and the last three are shown"
    if signs:
        of = f"{len(rows)} of the {len(known)}" if len(known) > len(rows) else "each"
        caption += (
            f", and the change of the curves by one standard error of {of} shared parameter"
            f"{'s' * (len(known) > len(rows))}, in units of its maximum. At the right is this error as a part "
            "of the value"
        )
    elif known:
        of = "each" if len(known) <= 9 else f"nine of the {counted(len(known))}"
        caption += (
            f", and the standard error of {of} shared parameter{'s' * (len(known) > 9)} as a part of "
            "the value"
        )
    if chain and chain[-1].get("own"):
        from .summary import listed

        caption += f". Each curve has its own {listed(chain[-1]['own'])}"
    if pair and abs(correlated[pair]) > 0.5:
        a, b = (term_name(q) for q in pair.split(", ", 1))
        caption += f". The correlation of {a} and {b} is {correlated[pair]:.2f}"
    book.add(fig, title, caption + ".")


def signatures_of(run: dict, k: int, known: dict, most: int = 5, shown: int = 4):
    """What `panels.signatures` draws for a model: the change of a few curves by one standard error of
    each shared parameter. None for a run of an earlier version, which did not store it."""
    held, row = run["effects"].get(k) or {}, (chain_of(run, k) or [{}])[-1]
    curves, records = Curves(run, k), row.get("records") or []
    key, names, _ = curves.sweeps()[0]
    names = [n for n in names if n in records]
    if len(names) > shown:
        names = [names[round(i * (len(names) - 1) / (shown - 1))] for i in range(shown)]
    rows = []
    for j, name in enumerate(row.get("shared") or []):
        got = [
            averaged(held[f"x{r}"], held[f"p{j}_{r}"], n=400)
            for r in (records.index(n) for n in names)
            if f"p{j}_{r}" in held
        ]
        if got and len(got) == len(names) and any(np.any(y) for _, y in got):
            p = known.get(name) or {}
            share = p.get("per_cent_of_its_value")
            if share is None and p.get("value"):
                share = 100.0 * abs(p["standard_deviation"] / p["value"])
            rows.append((term_name(name), f"{rounded(share)}%" if share else "", got))
    # the newest parameters where there are more than the slide has room for
    return (
        (
            [rows[0], *rows[1 - most :]] if len(rows) > most else rows,
            [curves.said(n, key) for n in names],
        )
        if rows
        else None
    )


def slide_simulations(book: Book, run: dict, k: int, step: str) -> None:
    sim = run["tables"].get(k, {}).get("simulations") or {}
    every = [n for n, p in (sim.get("parameters") or {}).items() if p]
    if not every:
        return
    passes = lambda n: sim["parameters"][n].get("passes", True)  # noqa: E731
    # where not all have room, those that fail come first
    names = every if len(every) <= 9 else sorted(every, key=passes)[:9]
    title = "Fits of simulated data"
    fig = book.slide(title, step)
    tall = min(1.0, 0.55 + 0.15 * len(names))
    judged = "All parameters pass." if all(map(passes, every)) else "The parameters in orange fail."
    if len(names) < len(every):
        judged += f" Shown are {len(names)} of {len(every)} parameters."
    if sim.get("deviations"):
        a, b = panel(fig, 0.17, 0.72, 1.0 - tall), panel(fig, 0.78, 1.0, 1.0 - tall)
        panels.fits(a, sim["deviations"], names)
        panels.coverage(b, sim, names)
        letter(a, "a"), letter(b, "b")
        book.add(
            fig,
            title,
            f"{sim['sets']} data sets were simulated from the fit and fitted again. (a) Deviation of each fit, "
            "with the mean of each parameter in black and the 95% interval in gray. (b) Share of the fits inside "
            f"this interval. The accepted range is white. {judged}",
        )
        return
    axes = [panel(fig, a, b, 1.0 - tall) for a, b in ((0.22, 0.45), (0.5, 0.73), (0.78, 1.0))]
    panels.recovery(axes, sim, names)
    for ax, which in zip(axes, "abc"):
        letter(ax, which)
    book.add(
        fig,
        title,
        f"{sim['sets']} data sets were simulated from the fit and fitted again. (a) Bias of each parameter, "
        "(b) standard deviation of the fitted values, (c) share of the 95% intervals that contain the "
        f"simulated value. The accepted ranges are white. {judged}",
    )


def slide_fit(book: Book, run: dict, k: int, step: str) -> None:
    curves, table = Curves(run, k), fit_of(run, k)
    if not curves.names:
        return
    names = curves.names
    if len(names) > CURVES:
        names = [names[round(i * (len(names) - 1) / (CURVES - 1))] for i in range(CURVES)]
    one = len(names) == 1
    title = "Fit of the model" if one else "Joint fit"
    fig = book.slide(title, step)
    cols = len(names) if len(names) <= 4 else math.ceil(len(names) / 2)
    rows = math.ceil(len(names) / cols)
    x0, gap = 0.06, 0.018
    wide, tall = (1.0 - x0 - gap * (cols - 1)) / cols, (1.0 - 0.17 * (rows - 1)) / rows
    reach, strips = 1.0, []
    for i, n in enumerate(names):
        r, c = divmod(i, cols)
        left, top = x0 + c * (wide + gap), 1.0 - r * (tall + 0.17)
        a = panel(fig, left, left + wide, top - 0.62 * tall, top)
        b = panel(fig, left, left + wide, top - tall, top - 0.66 * tall)
        d = curves.of[n]
        base, high = curves.base[n], float(np.max(np.abs(d[:, 2] - curves.base[n]))) or 1.0
        x, y = averaged(d[:, 0], (d[:, 1] - base) / high, n=150)
        a.plot(x, y, ".", ms=5, color=curves.color(n), mew=0)
        x, y = averaged(d[:, 0], (d[:, 2] - base) / high, n=600)
        a.plot(x, y, "-", lw=1.4, color=INK)
        if not one:
            a.set_title(curves.whole(n), fontsize=15.5, pad=5)
        a.set_xticks([])
        low, up = float(d[:, 0].min()), float(d[:, 0].max())
        m, z, edges = cells([(d[:, 0], d[:, 3] / d[:, 4], curves.phi[n])], low, up, 40)
        b.axhspan(-panels.LIMIT, panels.LIMIT, color=PALE, lw=0)
        b.bar(m, np.nan_to_num(z), width=edges[1] - edges[0], color=curves.color(n))
        reach = max(reach, float(np.nanmax(np.abs(z))))
        for ax in (a, b):
            ax.set_xlim(low, up)
        a.set_ylim(min(-0.12, float(np.min(y)) - 0.12), max(1.18, float(np.max(y)) + 0.12))
        b.locator_params(axis="x", nbins=6 if one else 4, prune="both")
        if c:
            a.set_yticklabels([]), b.set_yticklabels([])
        else:
            a.set_ylabel("signal"), b.set_ylabel("residual")
        if r == rows - 1:
            b.set_xlabel(axis(run) if cols < 4 else "")
        else:
            b.set_xticklabels([])
        strips.append((b, c))
    reach = max(4.0, 1.1 * reach)
    mark = panels.round_below(0.85 * reach)
    for b, c in strips:
        b.set_ylim(-reach, reach)
        b.set_yticks([-mark, 0, mark], [] if c else [f"−{mark:,.0f}", "0", f"{mark:,.0f}"])
    if cols >= 4:
        common_label(fig, 0.5 * (1 + x0), axis(run))
    dof = table.get("degrees_of_freedom") or 1
    per = table.get("chi_square", 0.0) / dof
    per = f"{per:.2f}" if per < 100.0 else rounded(per, 3)
    sd = table.get("reduced_chi_square_sd") or math.sqrt(2.0 / dof)
    few = (
        f" Shown: {counted(len(names))} of the {len(curves.names)} curves."
        if len(names) < len(curves.names)
        else ""
    )
    drawn = (
        "Curve (points) and fit (line) in units of the height"
        if one
        else "Curves (points) and joint fit (line) in units of the height of each curve"
    )
    book.add(
        fig,
        title,
        f"{drawn}, over the residuals averaged in 40 intervals, in standard errors. The gray band contains 95% "
        rf"of them for a complete model. The reduced $\chi^2$ is {per}, while 1.00 ± {sd:.2f} is "
        f"expected.{few}",
    )


def slide_residuals(book: Book, run: dict, k: int, step: str) -> None:
    curves, table = Curves(run, k), run["tables"].get(k, {})
    if not curves.names:
        return
    title = "Residuals of the joint fit"
    fig = book.slide(title, step)
    names = curves.names
    every = len(names) <= 9
    shown = range(len(names)) if every else [round(i * (len(names) - 1) / 5) for i in range(6)]
    rows = [curves.whole(names[i], 16) for i in shown]
    long = max(len(re.sub(r"[$^{}]|\\times", "", r)) for r in rows)
    ax = panel(fig, min(0.03 + 0.0085 * long, 0.18), 0.47)
    unit = curves.width
    x = {n: (curves.of[n][:, 0] - curves.at[n]) / (unit or 1.0) for n in names}
    low, high = min(v.min() for v in x.values()), max(v.max() for v in x.values())
    if unit:
        low, high = max(low, -8.0), min(high, 8.0)
    n_cells = 48
    grid = np.array(
        [
            cells(
                [(x[n], curves.of[n][:, 3] / curves.of[n][:, 4], curves.phi[n])], low, high, n_cells
            )[1]
            for n in names
        ]
    )
    most = float(np.nanmax(np.abs(grid)))
    top = max(4.0, most)
    im = ax.imshow(
        grid,
        aspect="auto",
        cmap="RdBu_r",
        vmin=-top,
        vmax=top,
        extent=(low, high, len(names) - 0.5, -0.5),
        interpolation="nearest",
    )
    ax.set_yticks(list(shown), rows)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel(curves.distance())
    bar = fig.colorbar(im, cax=panel(fig, 0.48, 0.492))
    mark = panels.round_below(top)
    bar.set_ticks([-mark, 0, mark], labels=[f"−{mark:,.0f}", "0", f"{mark:,.0f}"])
    bar.ax.tick_params(size=0)
    letter(ax, "a")
    bx = panel(fig, 0.61, 0.79)
    bx.axhline(1.0, color=INK, lw=1.2, ls=(0, (4, 3)))
    key = curves.key
    squares = []
    for i, n in enumerate(names):
        z = curves.of[n][:, 3] / curves.of[n][:, 4]
        # a correlation of the noise widens the scatter of a mean square, as in `chi_square_sd`
        more = (1.0 + curves.phi[n] ** 2) / (1.0 - curves.phi[n] ** 2)
        v, sd = float(np.mean(z**2)), math.sqrt(2.0 / len(z) * more)
        at = curves.value(n) if key else i + 1
        if at is None:
            continue
        squares.append(v)
        bx.errorbar(
            [at], [v], [sd], fmt="o", ms=9, lw=1.8, color=ORANGE if abs(v - 1) > 3 * sd else BLUE
        )
    bx.margins(x=0.12)
    if key and curves.varied[key][0] > 0 and curves.varied[key][-1] > 30 * curves.varied[key][0]:
        bx.set_xscale("log")
        panels.scale_of_decades(bx)
    else:
        bx.locator_params(axis="x", nbins=4)
    bx.set_xlabel(curves.label(key) if key else "curve")
    bx.set_ylabel("mean square")
    letter(bx, "b")
    cx = panel(fig, 0.85, 1.0)
    panels.by_height(cx, table.get("noise") or {}, label=False)
    letter(cx, "c")
    bands = [b["mean_squared_residual"] for b in (table.get("noise") or {}).get("bands") or []]
    every = [*squares, *bands, 1.0]
    up = 1.15 * max(every) + 0.15
    for q in (bx, cx):
        if max(every) > 20.0:
            q.set_yscale("log")
            q.set_ylim(0.5 * min(every), 2.0 * max(every))
            panels.scale_of_decades(q, "y")
        else:
            q.set_ylim(min(0.0, min(every)), up)
    cx.set_yticklabels([])
    book.add(
        fig,
        title,
        "(a) Residuals of each curve, averaged in intervals, in standard errors. (b) Mean square of the "
        "residuals of each curve over the variance of the noise, and (c) for all samples from the "
        "lowest to the highest part of the curves. A complete model gives 1. Orange: more than three "
        "standard errors from 1.",
    )


def placed(parts: list) -> str:
    """Where the residuals deviate, as a title says it."""
    from .summary import listed

    even = [p for p in parts if p != "asymmetry"]
    if not even:
        return "Asymmetry"
    return f"Deviation in the {listed(even + ['asymmetry'] * (len(even) < len(parts)))}"


def slide_statistics(book: Book, run: dict, k: int, step: str) -> None:
    from .summary import _bars, found, noise_first, strongest, without_a_place

    table, curves = run["tables"].get(k), Curves(run, k)
    if not table or not curves.names:
        return
    seen = found(table)
    setting = strongest(seen)
    parts = seen["changes"].get(setting, {}) if setting else {}
    lead = max(parts, key=parts.get, default=None)
    same = max(seen["alike"], key=seen["alike"].get, default=None)
    line = seen["line"]
    others = {**seen["shapes"], **seen["noises"]}
    other = max(others, key=others.get, default=None)
    title, apart = "No significant deviation", without_a_place(table)
    if apart and not apart["slight"]:
        title = (
            "The curves differ from each other"
            if apart["curves_differ"]
            else "Deviation without a clear place"
        )
    if noise_first(seen):
        title = f"Deviation: {noise_first(seen)}"
    elif lead and parts[lead] > line:
        most = [p for p in parts if parts[p] > max(line, 0.5 * parts[lead])]
        title = f"{placed(most)}, changing with {setting}"
    elif same and seen["alike"][same] > line:
        most = [p for p, e in seen["alike"].items() if e > max(line, 0.5 * seen["alike"][same])]
        title = placed(most) + (", in all curves together" if len(curves.names) > 1 else "")
    elif other and others[other] > line:
        title = f"Deviation: {other}"
    fig = book.slide(title, step)
    ax = panel(fig, 0.065, 0.53)
    unit = curves.width
    low, high = (-3.0, 3.0) if unit else (None, None)
    x = {n: (curves.of[n][:, 0] - curves.at[n]) / (unit or 1.0) for n in curves.names}
    if low is None:
        low, high = min(v.min() for v in x.values()), max(v.max() for v in x.values())
    else:
        low, high = (
            max(low, min(v.min() for v in x.values())),
            min(high, max(v.max() for v in x.values())),
        )
        for a, b, name in (
            (-9.0, -2.0, "wing"),
            (-2.0, -0.5, "flank"),
            (-0.5, 0.5, "core"),
            (0.5, 2.0, "flank"),
            (2.0, 9.0, "wing"),
        ):
            a, b = max(a, low), min(b, high)
            if name == "flank" and a < b:
                ax.axvspan(a, b, color="#f3ead8", lw=0, zorder=0)
            if b - a > 0.09 * (high - low):
                ax.text(
                    0.5 * (a + b),
                    0.03,
                    name,
                    transform=ax.get_xaxis_transform(),
                    ha="center",
                    fontsize=15,
                    color="#8a7340" if name == "flank" else GRAY,
                )
    key = setting if setting in curves.varied else curves.key
    values = curves.varied.get(key, [None])
    values = [values[0], values[-1]] if len(values) > 1 else values
    for v in values:
        names = [n for n in curves.names if v is None or curves.value(n, key) == v]
        parts = [(x[n], curves.of[n][:, 3] / curves.of[n][:, 4], curves.phi[n]) for n in names]
        m, got, _ = cells(parts, low, high, 24)
        color = curves.color(names[0], key) if v is not None else INK
        label = f"{amount(v)[0]} {curves.unit(key)}".strip() if v is not None else None
        ax.errorbar(
            m,
            got,
            np.ones(len(m)),
            fmt="o-",
            ms=6,
            lw=1.6,
            elinewidth=1.0,
            color=color,
            label=label,
        )
    ax.axhline(0.0, color=GRAY, lw=0.9, zorder=1)
    ax.margins(x=0.0)
    span = max(abs(v) for v in ax.get_ylim())
    ax.set_ylim(-1.2 * span, 1.5 * span)
    ax.set_xlabel(curves.distance())
    ax.set_ylabel("residual (std. errors)")
    if values != [None]:
        ax.legend(title=key, loc="upper right", ncols=2, handlelength=1.2, title_fontsize=15.5)
    letter(ax, "a")
    bx = panel(fig, 0.75, 1.0)
    _bars(bx, seen, setting)
    old = bx.get_legend()
    if old:
        old.remove()
    if bx.get_xscale() == "log":
        panels.scale_of_decades(bx)
    bx.set_xlabel("excess $E$")
    letter(bx, "b")
    several = len(curves.names) > 1
    at = f" at the lowest and the highest {key}" if values != [None] else " of all curves" * several
    colored = (
        f"changes with {setting} (orange), all curves together (blue)"
        if setting
        else "the parts of the curve" + "s" * several + " (blue)"
    )
    book.add(
        fig,
        title,
        f"(a) Averaged residuals{at}. (b) Excess $E = (S - m)/(q - m)$ of each statistic $S$, with the "
        f"median $m$ and 95th percentile $q$ of simulated data: {colored}, other shapes and the noise "
        f"(gray). Dashed: critical value, {line:.1f}.",
    )


def slide_directions(book: Book, run: dict, k: int, step: str) -> None:
    """The directions of the residuals for a new term, and the changes of the experiment."""
    from .proposals import with_fixed_values

    from .details import changes_of

    table = run["tables"].get(k, {})
    changes = changes_of(table, 5)
    some = bool((table.get("proposals") or {}).get("for_the_model"))
    if not some and not changes:
        return
    title = (
        "Directions for the model and the experiment"
        if some and changes
        else "Directions for the model"
        if some
        else "Changes of the experiment"
    )
    fig = book.slide(title, step)
    said = []
    if some:
        ax = panel(fig, 0.21, 0.47 if changes else 0.8, 0.0, 0.95)
        panels.directions(ax, table)
        line = float(table["where"]["largest_excess_on_the_twin"])
        beyond = any(m["beyond_the_twin"] for m in table["proposals"]["for_the_model"])
        said.append(
            "Largest deviations of the residuals, as directions for a new term, with the critical value of "
            f"{line:.1f} (dashed)" + ("" if beyond else ". None of them exceeds it")
        )
        if changes:
            letter(ax, "a")
    if changes:
        bx = panel(fig, 0.78 if some else 0.42, 1.0, 0.0, 0.95)
        panels.experiment(bx, changes, 31 if some else 44)
        of = (
            "the shared parameters"
            if run["equations"] and chain_of(run, k)[-1]["shared"]
            else "the size of the term"
        )
        said.append(
            f"{'Mean error' if 'shared' in of else 'Error'} of {of} in simulated data after a "
            "change of the experiment, relative to the present one"
            + ", with the uncertainty of the fixed values added"
            * with_fixed_values(table.get("proposals"))
        )
        if some:
            letter(bx, "b")
    if len(said) == 2:
        said = [f"({a}) {s}" for a, s in zip("ab", said)]
    book.add(fig, title, ". ".join(said) + ".")


def slide_decision(book: Book, run: dict, k: int, step: str) -> None:
    """The next term on the data and on simulated data where one was fitted, else the largest
    statistics of the residuals, with the criterion and the largest excess of each model."""
    from .summary import incomplete_part

    best, table = run["best"], run["tables"].get(k)
    if not best or not table:
        return
    models = [*(best.get("before") or []), *(best.get("iterations") or [])]
    models = [dict(m) for m in models if isinstance(m.get("criterion"), (int, float))]
    # a model in which one term takes the place of another is an alternative to the one it changes
    others = [m for m in models if not re.fullmatch(r"model \d+", m["model"])]
    models = [m for m in models if m not in others]
    models.sort(key=lambda m: int(m["model"].split()[1]))
    for m in models:
        m["refused"] = [
            r
            for r in best.get("tried_and_refused") or []
            if r.get("on") in (m["model"], m["model"].replace(" ", "_"))
            and isinstance(r.get("criterion_falls"), (int, float))
        ] + [
            {"criterion_falls": m["criterion"] - q["criterion"]}
            for q in others
            if q["model"].startswith(f"{m['model']} ")
        ]
    name = f"model {k}"
    after = next((e for e in run["equations"] if e.get("after") == name), None)
    tried = run["phases"].get(k, {}).get("candidate on the twin") or {}
    gain = bool(after and tried.get("gain"))
    where = table["where"]
    line = float(where["largest_excess_on_the_twin"])
    asked = {
        "model": "A further term is needed",
        "noise": "The noise has to be corrected first",
        "either": "The model or the noise needs a correction",
    }
    title = (
        f"Test: {term_name(after['added'])}"
        if after
        else f"Model {k} is not selected"
        if best.get("best") != name
        else asked.get(incomplete_part(table), f"Model {k} describes the data")
    )
    fig = book.slide(title, step)
    several = len(models) > 1 or any(m["refused"] for m in models)
    said = []
    if gain:
        a = panel(fig, 0.0, 0.29)
        inside = panels.gained(a, tried)
        said.append(
            f"Decrease of $\\chi^2$ by the new term in the data (line), {'inside' if inside else 'outside'} the "
            f"central 95% of {tried.get('read', tried.get('sets'))} simulated data sets with the term (curve)"
        )
    else:
        a = panel(fig, 0.27, 0.5 if several else 0.85)
        panels.largest(a, table, 7)
        said.append(
            f"The largest statistics of the residuals, with the critical value of {line:.1f} (dashed)"
        )
    if several:
        b = panel(fig, 0.4 if gain else 0.6, 0.67 if gain else 0.78)
        panels.criteria(b, models, best.get("best"))
        crosses = " Crosses: rejected models" if any(m["refused"] for m in models) else ""
        at = {m["model"]: m["criterion"] for m in models}
        fall = (
            at[name] - at[after["model"]] if after and after["model"] in at and name in at else None
        )
        said.append(
            "Bayesian information criterion above the lowest one (selected model in green)"
            + (
                f".{crosses}"
                if crosses
                else f". The term lowers it by {rounded(fall, 3)}"
                if fall and fall > 0
                else ""
            )
        )
        c = panel(fig, 0.78 if gain else 0.86, 1.0)
        panels.deviations(c, run["tables"])
        said.append("Largest excess that locates a deviation, and its critical value (dashed)")
        for ax, which in zip((a, b, c), "abc"):
            letter(ax, which)
        said = [f"({q}) {s}" for q, s in zip("abc", said)]
    book.add(fig, title, ". ".join(said) + ".")


def slide_result(book: Book, run: dict) -> None:
    from .summary import incomplete_part

    best = run["best"]
    pars = best.get("parameters") or {}
    if not pars:
        return
    title = "Result"
    fig = book.slide(title, str(best["best"]))
    units = run["units"]
    label = lambda q: f"{q} ({units[q]})".replace("_", " ") if units.get(q) else q.replace("_", " ")  # noqa: E731
    along = [r for r in best.get("per_unit") or [] if len(r.get("at") or []) > 1]
    trends = best.get("own_trends") or []
    seen = list(dict.fromkeys((t["own"], t["setting"]) for t in trends if t.get("setting")))
    panels_ = [("at", along[0])] if along else []
    panels_ += [("own", q) for q in seen[: 3 - len(panels_)]] if best.get("own_parameters") else []
    said = []
    if panels_:
        wide = 1.0 / len(panels_)
        for i, (kind, what) in enumerate(panels_):
            ax = panel(
                fig, 0.075 + i * wide, (i + 1) * wide - (0.015 if i + 1 < len(panels_) else 0.0)
            )
            if kind == "at":
                panels.at_settings(ax, what, label(what["setting"]))
                several = sum(r["parameter"] == what["parameter"] for r in along) > 1
                said.append(
                    f"{what['parameter']} that the model gives at each {what['setting']}"
                    f"{' and the mean of the other settings' * several}, with its standard error".replace(
                        "_", " "
                    )
                )
            else:
                panels.of_curves(ax, best["own_parameters"], *what, label(what[1]))
                said.append(f"{what[0]} of each curve".replace("_", " "))
            if len(panels_) > 1:
                letter(ax, "abc"[i])
        if len(said) > 1:
            said = [f"({a}) {s[:1].upper() + s[1:]}." for a, s in zip("abc", said)]
        else:
            said = [f"{said[0][:1].upper() + said[0][1:]}."]
    else:
        drawn = panels.parts(panel(fig, 0.25, 0.95), pars)
        some = part_of(
            len(drawn), sum(bool(p.get("bar_of_the_fit")) for p in pars.values()), "parameters"
        )
        said = [f"Parts of the uncertainty of each parameter.{some}"]
    values = [
        f"{term_name(n)} = {pm(p['value'], p.get('bar_of_the_fit'))}" for n, p in pars.items()
    ]
    more = f" and {len(values) - 3} more parameters in best.md" if len(values) > 3 else ""
    number = re.fullmatch(r"model (\d+)", str(best["best"]))
    last = run["tables"].get(int(number[1])) if number else None
    lacks = incomplete_part(last) if last else None
    if lacks:
        why = {
            "model": "the model is incomplete",
            "noise": "the noise has to be corrected",
            "either": "the model or the noise needs a correction",
        }[lacks]
        said.append(f"The values are provisional, since {why}.")
    book.add(fig, title, f"The final model gives {', '.join(values[:3])}{more}. " + " ".join(said))


SLIDES = (
    slide_curves,
    slide_model,
    slide_simulations,
    slide_fit,
    slide_residuals,
    slide_statistics,
    slide_directions,
    slide_decision,
)
