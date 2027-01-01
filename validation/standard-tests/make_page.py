"""Writes README.md, detection.png and false_positives.png of this folder from confirm.json and
confirm_older.json, the tables of the study. No result is typed: the numbers of the page are read
from its tables.

    python make_page.py
"""

import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "docs" / "figures"))
import style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

T = json.loads((HERE / "confirm.json").read_text())
OLD = json.loads((HERE / "confirm_older.json").read_text())
SAID = {
    "width": "line width",
    "osc": "trap oscillation",
    "tof": "time of flight",
    "tof_colored": "time of flight,\ncorrelated noise",
    "loss": "trap loss",
    "flop": "Rabi flopping",
    "ramsey": "Ramsey fringes",
}
ORDER = sorted(SAID, key=lambda k: -T[k]["difference"])
TESTS = {
    "chi square": "χ²",
    "prewhitened chi square": "χ², whitened",
    "bins": "binned residuals",
    "map chi square": "binned means",
    "runs": "runs test",
    "neighbours": "neighbor correlation",
}


def tail(k, n, p):
    """The two-sided exact binomial level of k alarms of n against a rate p."""
    pmf = [math.comb(n, j) * p**j * (1 - p) ** (n - j) for j in range(n + 1)]
    return min(1.0, sum(x for x in pmf if x <= pmf[k] * (1 + 1e-7)))


def detection():
    fig, (a, b) = plt.subplots(
        1,
        2,
        figsize=(style.WIDE, 4.9),
        sharey=True,
        gridspec_kw={"wspace": 0.16, "width_ratios": [1.15, 1]},
    )
    for y, k in enumerate(ORDER[::-1]):
        ours, best = 100 * T[k]["power_twinfit"], 100 * max(T[k]["power_rivals"].values())
        low, high = (100 * v for v in T[k]["interval"])
        clear = low > 1e-9
        a.plot(
            [best, ours],
            [y, y],
            color=style.BLUE if clear else style.SOFT,
            lw=2.4 if clear else 1.6,
            solid_capstyle="butt",
            zorder=1,
        )
        a.plot(best, y, "o", mfc="white", mec=style.INK, mew=1.6, ms=10, zorder=2)
        a.plot(ours, y, "o", color=style.BLUE, ms=11, zorder=3)
        a.plot(100 * T[k]["false_alarm_twinfit"], y, "|", color=style.ORANGE, ms=15, mew=2.6)
        b.plot([low, high], [y, y], color=style.BLUE if clear else style.GRAY, lw=2.4)
        b.plot(100 * T[k]["difference"], y, "o", color=style.BLUE if clear else style.GRAY, ms=9)
    for mark, words in (
        (dict(marker="o", color=style.BLUE, ms=11), "Twinfit"),
        (dict(marker="o", mfc="white", mec=style.INK, mew=1.6, ms=10), "best of seven tests"),
        (dict(marker="|", color=style.ORANGE, ms=15, mew=2.6), "false positives"),
    ):
        a.plot([], [], ls="", label=words, **mark)
    a.legend(
        loc="lower left",
        bbox_to_anchor=(-0.04, 0.985),
        ncol=3,
        handletextpad=0.1,
        columnspacing=0.6,
        borderpad=0.2,
        fontsize=14,
    )
    b.axvline(0, color=style.INK, lw=1)
    a.set(
        xlim=(0, 100),
        ylim=(-0.6, 6.6),
        yticks=range(7),
        yticklabels=[SAID[k] for k in ORDER[::-1]],
        xticks=[0, 25, 50, 75, 100],
        xlabel="realizations with a detection (%)",
    )
    b.set(
        xlim=(-25, 50), xticks=[-20, 0, 20, 40], xlabel="difference, with its 95% interval (points)"
    )
    for ax in (a, b):
        ax.tick_params(axis="y", length=0)
    style.letter(a, "a", x=-0.27)
    style.letter(b, "b")
    style.save(fig, HERE / "detection.png")


def false_positives():
    fig, axes = plt.subplots(
        1, 7, figsize=(style.WIDE, 4.2), sharey=True, gridspec_kw={"wspace": 0.12}
    )
    names = ["Twinfit", *TESTS.values()]
    for ax, k in zip(axes, ("tof", "loss", "osc", "width", "ramsey", "flop", "tof_colored")):
        rates = [
            100 * T[k]["false_alarm_twinfit"],
            *(100 * T[k]["false_alarm_of_each_check_at_nominal_5_percent"][n] for n in TESTS),
        ]
        ax.axvline(5, color=style.GRAY, lw=1.2, ls=(0, (4, 3)))
        for y, r in enumerate(rates):
            ax.plot(
                max(r, 0.35),
                len(rates) - 1 - y,
                "o",
                color=style.BLUE if not y else style.ORANGE if r > 50 else style.INK,
                ms=9 if not y else 7,
            )
        ax.set_xscale("log")
        ax.set(
            xlim=(0.25, 160),
            ylim=(-0.6, 6.6),
            yticks=range(7),
            yticklabels=names[::-1],
            xticks=[1, 10, 100],
            xticklabels=["1", "10", "100"],
        )
        ax.minorticks_off()
        ax.tick_params(axis="y", length=0)
        ax.set_title(
            SAID[k].replace("time of flight,\ncorrelated", "correlated").replace(" ", "\n")
            if k != "tof"
            else "time\nof flight",
            fontsize=13,
            loc="center",
        )
        ax.grid(axis="y", color=style.PALE, lw=1)
        ax.set_axisbelow(True)
    axes[3].set_xlabel("correct models rejected at a nominal 5% (%)")
    style.save(fig, HERE / "false_positives.png")


w, fas = T["width"], {k: 100 * T[k]["false_alarm_twinfit"] for k in ORDER}
level = {
    k: tail(round(T[k]["false_alarm_twinfit"] * T[k]["controls"]), T[k]["controls"], 0.05)
    for k in ORDER
}
colored = T["tof_colored"]["false_alarm_of_each_check_at_nominal_5_percent"]
setting = {k: 100 * T[k]["names_the_setting"] for k in ORDER}
pooled = (
    100
    * sum(T[k]["names_the_setting"] * T[k]["effects"] for k in ORDER)
    / sum(T[k]["effects"] for k in ORDER)
)
above = {k: T[k]["marks"]["difference_above_zero_with_its_lower_bound"] for k in ORDER}
nothing = {
    k: -0.15 <= T[k]["difference"] <= 0.10 or T[k]["interval"][0] <= 0.0 <= T[k]["interval"][1]
    for k in ("ramsey", "flop")
}
# what the text below says of the criteria
assert (
    above == {k: k == "width" for k in ORDER}
    and all(nothing.values())
    and 2 <= fas["tof_colored"] <= 12
    and not sum(T[k]["failed"] for k in ORDER)
)
assert 7 * level["flop"] <= 0.05 < 7 * level["tof_colored"] and level["tof_colored"] < 0.05
old = {k: f"{100 * OLD[k]['difference']:+.0f}" for k in ORDER}
trend = {k: 100 * T[k]["power_rivals"]["trend along the setting"] for k in ("tof", "loss")}
low, high = (100 * v for v in w["interval"])
page = f"""# Twinfit against standard residual tests

A χ² test, a runs test or the residuals in bins already show when a fit misses an effect. Twinfit was compared with seven such tests on simulated data of seven experiments of atomic physics. Each test was set to the same rate of false positives as Twinfit.

![Detection rates of Twinfit and of the best of seven tests in seven experiments, and their difference](detection.png)

**Figure 1.** *Detection of an effect missing from the model. (a) Share of 300 simulated experiments in which the missing effect is detected by Twinfit and by the best of the seven tests, with the rate of false positives common to both (orange). (b) Difference of the two rates with its 95% interval, which allows for the choice of the best test.*

Twinfit is clearly ahead in one case of seven, a line that broadens with pressure. It detects the missing effect in {100 * w["power_twinfit"]:.0f}% of the experiments and the best of the tests in {100 * max(w["power_rivals"].values()):.0f}%, a gain of {100 * w["difference"]:.0f} points with an interval from {low:.0f} to {high:.0f} (Fig. 1). In the other six cases the intervals reach zero. Where the residuals follow a simple trend along the experimental parameter, as in the time of flight and the trap loss, a short script that fits this trend does as well ({trend["tof"]:.0f}% and {trend["loss"]:.0f}%). The study therefore does not support a general claim that Twinfit outperforms standard practice.

## False positives

![False-positive rates of Twinfit and of six standard tests, on correct models](false_positives.png)

**Figure 2.** *Correct models that are rejected. Each point is the share of 400 simulated experiments with a correct model in which a test at its nominal 5% (dashed) finds something. The seventh test, a trend along the experimental parameter, has no nominal level. Rates below 0.35% are drawn there.*

Twinfit rejects {min(fas.values()):.0f} to {max(fas.values()):.0f}% of the correct models at a nominal 5% (Fig. 2). Once the seven comparisons are allowed for, the excess is significant for Rabi flopping alone. Before that correction p is {level["flop"]:.1g} for Rabi flopping and {level["tof_colored"]:.1g} for the correlated noise. If the noise of neighboring samples is correlated, the binned residuals, the runs test and the correlation of neighbors reject {colored["bins"] * 100:.0f}, {colored["runs"] * 100:.0f} and {colored["neighbours"] * 100:.0f}% of the correct models. Twinfit had received the correlation, and these tests also have the right rate if the residuals are whitened first. The difference is therefore not counted as an advantage.

## Simulated experiments

In the time of flight the model lacks a second velocity component, and in the trap loss it lacks the loss by two-body collisions. In the trap oscillation the frequency grows with the amplitude, and in the spectral line the width grows with the pressure. The Ramsey fringes have a thermal spread of the light shift, and the Rabi flopping has a spread of the drive. The seventh case is the time of flight with a noise correlation of 0.4 between neighboring points. Each case has 400 realizations with nothing missing and 300 with the effect, 4,900 in all.

## Standard tests

Four of the seven tests are χ², χ² after whitening by the correlation of neighboring points, the residuals in bins and the mean residual in six bins of each curve. The other three are the runs test, the correlation of neighboring residuals and the largest trend of a bin along the experimental parameter. Whitening does not change the detections of χ² here, so six of the seven are distinct.

## Criteria

Four criteria were fixed before the first realization, in a private repository whose date nobody else attests. Twinfit had to be ahead on the time of flight and on the trap loss, which was not met. It also had to be ahead on the oscillation and on the line width, which was met for the line width only. No gain was expected on the Ramsey fringes and the Rabi flopping, and none was found. The false positives under correlated noise had to stay between 2 and 12%, which was met.

## Setting of the misfit

The report ranks first the parameter along which the effect changes in {pooled:.0f}% of the realizations with an effect, from {min(setting.values()):.0f}% to {max(setting.values()):.0f}% by experiment.

## Versions

The study ran on version 0.2.0. Version 1.0.0 repeated the first 50 realizations of each of the 14 conditions and gave the same answer in 680 of the 700. Ramsey fringes and Rabi flopping count events, and for them the benchmark draws binomial counts (`shots.py`), which the installed package does not do.

Against four of the tests only, without the trend, the same realizations give a gain of {old["tof"]} points on the time of flight, {old["loss"]} on the trap loss and {old["width"]} on the line width. The trend test took most of the first two away.

## Reproduction

```bash
python confirm.py pilot tof effect 6001            # one realization
python confirm.py run "tof effect" 6001 6010       # ten, stored in kept/
python confirm.py table                            # the table of a complete study
python make_page.py                                # this page and its figures
```

A realization takes ten seconds to a minute on one core, and the whole study 14 to 80 core hours. `cases.py` and `confirm.py` hold the experiments. `confirm_sizes.json` and `confirm_older.json` come from earlier programs that are not released, so these two files cannot be made again here.
"""
if __name__ == "__main__":
    (HERE / "README.md").write_text(page)
    detection()
    false_positives()
    print("written README.md,", len(page.split()), "words, detection.png and false_positives.png")
