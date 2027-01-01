"""Draws the four figures of this page: co2_residuals.png from residuals.json, the residuals of
three spectra, and gamma0.png, temperatures.png and coefficients.png from results.json, the values
that the fits gave.

    python make_figures.py
"""

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "docs" / "figures"))
import style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

R = json.loads((HERE / "results.json").read_text())
COLOR = dict(zip(R, (style.BLUE, style.ORANGE, style.GREEN, style.PINK)))
ROUTE = "each temperature on its own, then the power laws"


def gamma0():
    rows = (
        ("joint fit, Voigt profile", "Voigt profile,\nall spectra together"),
        ("joint fit of all temperatures", "published profile,\nall spectra together"),
        (ROUTE, "published profile,\none fit per temperature"),
        ("the same, without 296 K", "the same,\nwithout 296 K"),
        ("joint fit of the dated series", "all together,\nfirst series alone"),
    )
    fig, ax = plt.subplots(figsize=(style.WIDE * 0.82, 4.6))
    ax.axvspan(-0.1, 0.1, color="#DCEBF5", lw=0)
    ax.axvline(0, color=style.INK, lw=1)
    for y, (key, words) in enumerate(rows[::-1]):
        for k, (line, r) in enumerate(R.items()):
            if key in r:
                g, ref = r[key]["gamma0"], r["gamma0_of_table_2"]
                ax.errorbar(
                    100 * (g / ref - 1),
                    y + 0.27 - 0.18 * k,
                    xerr=100 * r[key].get("standard_deviation", 0) / ref or None,
                    fmt="o",
                    color=COLOR[line],
                    ms=8,
                    lw=1.8,
                )
        if y:
            ax.axhline(y - 0.5, color=style.PALE, lw=1)
    ax.set(
        xlim=(-1.75, 0.45),
        ylim=(-0.5, 4.5),
        yticks=range(5),
        yticklabels=[w for _, w in rows[::-1]],
        xticks=[-1.5, -1, -0.5, 0],
        xlabel="deviation of $\\gamma_0$ from the published value (%)",
    )
    ax.tick_params(axis="y", length=0)
    dots = [plt.Line2D([], [], ls="", marker="o", ms=8, color=color) for color in COLOR.values()]
    ax.legend(
        dots,
        list(COLOR),
        loc="lower center",
        bbox_to_anchor=(0.5, 1.0),
        ncol=4,
        handletextpad=0.1,
        columnspacing=1.6,
    )
    ax.text(0.11, 4.42, "±0.1%\nrequired", color=style.BLUE, fontsize=13, va="top")
    style.save(fig, HERE / "gamma0.png")


def temperatures():
    fig, ax = plt.subplots(figsize=(style.WIDE * 0.62, 4.1))
    ax.axhline(1, color=style.GRAY, lw=1.2, ls=(0, (4, 3)))
    for line, r in R.items():
        # a gap where the spectra were not read
        held = [
            (int(t), v or float("nan"))
            for t, v in r["chi_square_per_degree_of_each_temperature"].items()
        ]
        ax.plot(*zip(*held), "o-", color=COLOR[line], lw=2, ms=7)
        ax.text(
            334,
            held[-1][1] * {"P(28)": 0.88, "R(30)": 1.1}.get(line, 1.0),
            line,
            color=COLOR[line],
            va="center",
        )
    ax.set_yscale("log")
    ax.set(
        xlim=(240, 350),
        ylim=(0.8, 100),
        xticks=[245, 260, 275, 296, 330],
        yticks=[1, 10, 100],
        yticklabels=["1", "10", "100"],
        xlabel="temperature (K)",
        ylabel="reduced χ² of the fit",
    )
    ax.minorticks_off()
    ax.text(241, 1.08, "noise", color="#666666", fontsize=13)
    style.save(fig, HERE / "temperatures.png")


def coefficients():
    fig, axes = plt.subplots(1, 4, figsize=(style.WIDE, 3.3), gridspec_kw={"wspace": 0.45})
    for ax, key, words, scale in zip(
        axes,
        ("n", "a_w", "beta", "zeta"),
        (
            "temperature\nexponent $n$",
            "speed\ndependence $a_w$",
            "narrowing $\\beta$\n(10⁻³ cm⁻¹/atm)",
            "line mixing $\\zeta$\n(10⁻³ atm⁻¹)",
        ),
        (1, 1, 1e3, 1e3),
    ):
        for line, r in R.items():
            v, sd = r[ROUTE][key]
            ax.errorbar(
                scale * r[f"{key}_of_table_2"],
                scale * v,
                yerr=scale * sd,
                fmt="o",
                color=COLOR[line],
                ms=8,
                lw=1.8,
                zorder=3,
                label=line,
            )
        low, high = min(ax.get_xlim()[0], ax.get_ylim()[0]), max(ax.get_xlim()[1], ax.get_ylim()[1])
        ax.plot([low, high], [low, high], color=style.GRAY, lw=1.2, ls=(0, (4, 3)))
        ax.set(xlim=(low, high), ylim=(low, high), aspect="equal", xlabel="published")
        ax.locator_params(nbins=3)
        ax.set_title(words, loc="center", fontsize=13)
    axes[0].set_ylabel("this analysis")
    fig.legend(
        *axes[0].get_legend_handles_labels(),
        loc="lower center",
        bbox_to_anchor=(0.5, -0.09),
        ncol=4,
        handletextpad=0.1,
        columnspacing=1.6,
    )
    style.save(fig, HERE / "coefficients.png")


def residuals():
    fig, axes = plt.subplots(
        1, 2, figsize=(style.WIDE, 4.6), sharex=True, sharey=True, gridspec_kw={"wspace": 0.05}
    )
    for ax, letter, key in zip(axes, "ab", ("Voigt profile", "published profile")):
        for one, offset, color in zip(
            json.loads((HERE / "residuals.json").read_text())["residuals"],
            (120, 60, 0),
            (style.ORANGE, style.GREEN, style.BLUE),
        ):
            ax.axhline(offset, color=style.SOFT, lw=0.9)
            ax.plot(
                one["wavenumber from the line center (cm-1)"],
                [v + offset for v in one[key]],
                color=color,
                lw=1.5,
            )
            ax.text(
                0.455,
                offset + 9,
                f"{one['pressure (Torr)']} Torr",
                color=color,
                ha="right",
                va="bottom",
            )
        ax.set(
            xlim=(-0.63, 0.47),
            ylim=(-75, 305),
            xticks=[-0.6, -0.3, 0, 0.3],
            xlabel="wavenumber from the line center (cm$^{-1}$)",
        )
        style.letter(ax, letter)
    axes[0].set_ylabel("residual ($10^{-10}$ cm$^{-1}$)")
    # the manual of the package shows it as well
    package = HERE.parents[1] / "twinfit" / "examples" / "figures"
    for folder in (HERE, package) if package.is_dir() else (HERE,):
        fig.savefig(
            folder / "co2_residuals.png",
            metadata={"Software": None},
            bbox_inches="tight",
            pad_inches=0.12,
            dpi=200,
        )
    plt.close(fig)


if __name__ == "__main__":
    residuals()
    gamma0()
    temperatures()
    coefficients()
    print("written co2_residuals.png, gamma0.png, temperatures.png and coefficients.png")
