"""Draws the figures of the worked examples, twinfit/EXAMPLES.md: for each project its curves with
the first model, what that model leaves in the residuals and what is left with the missing term,
and one figure with the residuals of the first models side by side. Each project is written and
fitted here with the package. A last figure shows how far every fitted parameter lies from its true
value, from the stored results of twinfit/examples/gallery.json.

    python docs/figures/make_examples.py [FOLDER]          writes NAME.png, all.png and
                                                           recovered.png into docs/figures/examples/,
                                                           or into FOLDER
    python docs/figures/make_examples.py recovered [FOLDER]    writes the last one alone
"""

import json
import os
import shutil
import sys
import tempfile
import tomllib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT))
import style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from twinfit import loop  # noqa: E402
from twinfit.examples import gallery  # noqa: E402

TITLE = {
    "pedestal": "gas cell, a broad pedestal",
    "satellite": "gas cell, weak satellites",
    "saturation": "fluorescence, saturation",
    "filter": "detector with a slow filter",
    "fano": "autoionizing resonance",
    "counts": "photon counting",
    "clock": "atomic clock, light shift",
    "gel": "gel electrophoresis, a tail",
    "transit": "transit of an exoplanet",
    "fringes": "interferometer, bent scan",
    "returns": "stock index returns",
}


def read(problem, result) -> list:
    """Of each curve its setting, its samples, the fitted model, and its residuals over their noise
    in at most 80 bins, each bin in its own standard error."""
    out = []
    for k, rec in enumerate(problem.records):
        fitted, z = (
            problem.predict(k, result.shared, result.own[k]),
            problem.whitened(k, result.shared, result.own[k]),
        )
        bins = np.array_split(np.arange(z.size), min(80, z.size))
        out.append(
            (
                next(iter(rec.design.values())),
                rec.x,
                rec.y,
                fitted,
                np.array([rec.x[b].mean() for b in bins]),
                np.array([z[b].sum() / np.sqrt(len(b)) for b in bins]),
            )
        )
    return out


def fits(name: str) -> tuple:
    """The project with its first model, and after what the page says to do, the words of its axis
    and the unit of its setting, read from its description."""
    with tempfile.TemporaryDirectory() as tmp:
        home = Path(tmp) / name
        gallery.write(name, home)
        told = tomllib.loads((home / "description.toml").read_text())
        what, unit = told["problem"]["abscissa"], next(iter(told["covariates"].values()))["unit"]
        words = (
            f"{what} ({told['problem']['abscissa_unit']})",
            unit.replace("uW", "µW").replace("% a day", "%"),
        )
        first = read(*loop.model_of(home)[:2])
        act = dict(gallery.EXAMPLES[name]["do"])
        if act.get("counts"):  # the root of the fitted counts is read from a run of the first model
            loop.run(home, n=0, sets=30, report=False)
            there = gallery._act(home, act)
        else:
            shutil.copytree(home, Path(tmp) / "do")
            there = gallery._act(Path(tmp) / "do", act)
        return first, read(*loop.model_of(there)[:2]), words


def ripples(ax, rows, color, scale) -> None:
    """The residuals of the curves, one above the other, filled above and below their zero."""
    for k, (_, _, _, _, x, z) in enumerate(rows):
        ax.axhspan(k - 1.96 / scale, k + 1.96 / scale, color=style.PALE, lw=0, zorder=0)
        ax.fill_between(x, k, k + z / scale, color=color, alpha=0.35, lw=0, zorder=2 * k + 1)
        ax.plot(x, k + z / scale, color=color, lw=1.1, zorder=2 * k + 2)
    ax.set(ylim=(-1.05, len(rows) + 0.05), yticks=[])


def one(name: str, folder: str) -> list:
    first, after, (label, unit) = fits(name)
    fig, axes = plt.subplots(
        1, 3, figsize=(style.WIDE, 3.5), gridspec_kw={"wspace": 0.16, "width_ratios": [1.15, 1, 1]}
    )
    cmap = plt.get_cmap("viridis")
    step = max(np.ptp(r[2]) for r in first) * 0.55
    names = []
    for k, (value, x, y, fitted, _, _) in enumerate(first):
        color = cmap(0.05 + 0.65 * k / max(1, len(first) - 1))
        base = k * step - np.median(y)
        axes[0].plot(x, y + base, ".", color=color, ms=2.4, mew=0, alpha=0.5, rasterized=True)
        axes[0].plot(x, fitted + base, color=style.INK, lw=1.3)
        names.append([(y + base)[-max(3, len(y) // 40) :].mean(), f"{value:g} {unit}", color])
    low, high = axes[0].get_ylim()
    names.sort(key=lambda n: n[0])
    # two curves that end at one height: their labels stand apart
    for before, this in zip(names, names[1:]):
        this[0] = max(this[0], before[0] + 0.075 * (high - low))
    for at, words, color in names:
        axes[0].text(
            1.01,
            at,
            words,
            transform=axes[0].get_yaxis_transform(),
            color=color,
            fontsize=13.5,
            va="center",
        )
    axes[0].set(yticks=[], xlabel=label, ylabel="signal, offset by curve")
    for ax, rows, color in ((axes[1], first, style.ORANGE), (axes[2], after, style.GREEN)):
        ripples(ax, rows, color, max(4.5, max(np.abs(r[5]).max() for r in rows) / 0.95))
        ax.set(xlabel=label)
    box = [ax.get_position() for ax in axes]
    top = lambda rows: format(max(np.abs(r[5]).max() for r in rows), ".0f")  # noqa: E731
    # what a panel shows, and its largest residual in standard errors
    for ax, n, words, b in zip(
        axes,
        "abc",
        (
            "data and first model",
            f"first model, up to {top(first)}$\\,\\sigma$",
            f"corrected, up to {top(after)}$\\,\\sigma$",
        ),
        box,
    ):
        ax.set_position(
            [
                b.x0 + (0.02 if n != "a" else 0),
                b.y0,
                b.width - (0.02 if n != "a" else 0.01),
                b.height,
            ]
        )
        style.letter(ax, n)
        ax.text(1.0, 1.03, words, transform=ax.transAxes, ha="right", va="bottom", fontsize=13)
        # three long names of an axis stand side by side
        ax.xaxis.label.set_size(16 if len(label) < 24 else 13)
    style.save(fig, Path(folder) / f"{name}.png", dpi=130)
    return [(r[0], r[4], r[5]) for r in first]


PARAMETER = {
    "pedestal 6": "area of the pedestal",
    "width at no power": "width at zero power",
    "second component at 12": "area of the satellite",
    "half_width": "half width",
    "q": "Fano parameter",
    "clock frequency": "frequency at zero power",
    "tail lower 3": "size of the tail",
    "half_duration": "half duration",
    "limb darkening at 450 nm": "limb darkening",
    "its fall to 800 nm": "its change with wavelength",
    "scan bend": "quadratic term",
    "piezo scale": "scale",
    "tail index": "degrees of freedom",
    "volatility ratio": "width",
}
FIELD = {
    "pedestal": "gas cell, pedestal",
    "satellite": "gas cell, satellites",
    "saturation": "fluorescence",
    "filter": "filtered detector",
    "fano": "resonance",
    "counts": "photon counting",
    "clock": "atomic clock",
    "gel": "electrophoresis",
    "transit": "exoplanet",
    "fringes": "interferometer",
    "returns": "stock returns",
}


def recovered(folder: str) -> None:
    """Every fitted parameter of the examples, by how many of its standard errors it lies from its
    true value: with the first model, where that holds it, and with the missing term."""
    rows = []
    for name, e in json.loads(gallery.KEPT.read_text()).items():
        for p, true in e["truth"].items():
            got = [e[k]["parameters"].get(p) for k in ("first", "do")]
            rows.append(
                (
                    name,
                    PARAMETER.get(p, p),
                    *(
                        None
                        if v is None
                        else (v["value"] - true) / np.hypot(v["bar"], v.get("theory") or 0.0)
                        for v in got
                    ),
                )
            )
    fig, ax = plt.subplots(figsize=(style.WIDE, 7.6))
    y, last, at = 0.0, None, []
    for name, p, first, after in rows:
        y -= 1.0 if name == last else 1.45
        last = name
        at.append((y, f"{FIELD[name]}: {p}"))
        if first is not None:
            ax.plot([first], [y], "o", color=style.ORANGE, ms=9, zorder=3)
            ax.plot([after, first], [y, y], "-", color=style.SOFT, lw=1.4, zorder=1)
        ax.plot([after], [y], "o", color=style.BLUE, ms=9, zorder=4)
    ax.axvspan(-2.0, 2.0, color=style.PALE, zorder=0)
    ax.axvline(0.0, color=style.GRAY, lw=1.0, zorder=0)
    ax.set_xscale("symlog", linthresh=2.0, linscale=1.0)
    ax.set_xlim(-400.0, 400.0)
    ticks = (-100, -10, -2, 0, 2, 10, 100)
    ax.set_xticks(ticks, [f"{'−' if v < 0 else ''}{abs(v)}" for v in ticks])
    ax.minorticks_off()
    ax.set_yticks([v for v, _ in at], [w for _, w in at])
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(y - 0.9, -0.55)
    ax.set_xlabel("deviation from the true value (standard errors)")
    ax.plot([], [], "o", color=style.ORANGE, ms=9, label="first model")
    ax.plot([], [], "o", color=style.BLUE, ms=9, label="corrected model")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncols=2)
    fig.subplots_adjust(left=0.36, right=0.985, top=0.93, bottom=0.105)
    style.save(fig, Path(folder) / "recovered.png")


def together(held: dict, folder: str) -> None:
    fig, axes = plt.subplots(
        3, 4, figsize=(style.WIDE, 7.2), gridspec_kw={"hspace": 0.55, "wspace": 0.1}
    )
    for ax, (name, rows) in zip(axes.flat, held.items()):
        scale = max(np.abs(r[2]).max() for r in rows) / 0.95
        for k, (_, x, z) in enumerate(rows):
            ax.fill_between(x, k, k + z / scale, color=style.ORANGE, alpha=0.35, lw=0)
            ax.plot(x, k + z / scale, color=style.ORANGE, lw=1)
        ax.set(xticks=[], yticks=[], ylim=(-1.0, len(rows)))
        ax.set_title(name, fontsize=15, loc="left", pad=19)
        ax.text(0, 1.045, TITLE[name], transform=ax.transAxes, fontsize=12.5, color="#555555")
    axes.flat[-1].axis("off")
    axes.flat[-1].text(
        0.02,
        0.5,
        "each row is one curve,\nthe lowest setting\nat the bottom, each\npanel on its own scale",
        transform=axes.flat[-1].transAxes,
        fontsize=13,
        color="#555555",
        va="center",
    )
    style.save(fig, Path(folder) / "all.png", dpi=150)


if __name__ == "__main__":
    if sys.argv[1:2] == ["recovered"]:
        recovered(sys.argv[2] if len(sys.argv) > 2 else str(OUT / "examples"))
        sys.exit(print("written recovered.png"))
    folder = sys.argv[1] if len(sys.argv) > 1 else str(OUT / "examples")
    names = list(gallery.EXAMPLES)
    with ProcessPoolExecutor(int(os.environ.get("TWINFIT_WORKERS", "4"))) as pool:
        held = dict(zip(names, pool.map(one, names, [folder] * len(names))))
    together(held, folder)
    recovered(folder)
    print("written the figures of", len(held), "examples into", folder)
