"""Writes README.md and checks.png of this folder from confirm.json and confirm_older.json, the tables of the count. No result is typed: the numbers of the page are read from its tables.

    python make_page.py
"""
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
T = json.loads((HERE / "confirm.json").read_text())
OLD = json.loads((HERE / "confirm_older.json").read_text())
ORDER = ["tof", "loss", "osc", "width", "ramsey", "flop", "tof_colored"]
WORDS = {"tof": "time of flight of a cloud, a second component that grows with the time", "loss": "trap loss, a two-body term that grows with the density", "osc": "dipole oscillation, the frequency grows with the amplitude", "width": "an absorption line, the width grows with the pressure",
         "ramsey": "Ramsey fringes, a thermal spread of the light shift (counts)", "flop": "Rabi flopping, a spread of the drive (counts)", "tof_colored": "time of flight with noise correlated 0.4 between neighboring points, the description saying so"}
SHORT = {"tof": "time of flight", "loss": "trap loss", "osc": "oscillation", "width": "line width", "ramsey": "Ramsey", "flop": "Rabi flop", "tof_colored": "time of flight,\ncorrelated noise"}


def line(v):
    a, b = v["interval"]
    return f"{100 * v['difference']:+.0f} [{100 * a:+.0f}, {100 * b:+.0f}]"


def tail(k, n, p):
    """The two-sided exact binomial level of k alarms of n against a rate p."""
    pmf = [math.comb(n, j) * p ** j * (1 - p) ** (n - j) for j in range(n + 1)]
    return min(1.0, sum(x for x in pmf if x <= pmf[k] * (1 + 1e-7)))


def above(v):
    return v["marks"]["difference_above_zero_with_its_lower_bound"]


def nothing(v):
    return -0.15 <= v["difference"] <= 0.10 or (v["interval"][0] <= 0.0 <= v["interval"][1])


met = lambda ok: "met" if ok else "**not met**"          # noqa: E731
fas = {k: 100 * T[k]["false_alarm_twinfit"] for k in ORDER}
level = {k: tail(round(T[k]["false_alarm_twinfit"] * T[k]["controls"]), T[k]["controls"], 0.05) for k in ORDER}
n5 = T["tof_colored"]["false_alarm_of_each_check_at_nominal_5_percent"]
setting = {k: 100 * T[k]["names_the_setting"] for k in ORDER}
rows = "\n".join(f"| {k} | {WORDS[k]} | {fas[k]:.0f} | {100 * T[k]['power_twinfit']:.0f} | {T[k]['best_rival']}: {100 * max(T[k]['power_rivals'].values()):.0f} | {line(T[k])} | {setting[k]:.0f} |" for k in ORDER)
naive = "\n".join(f"| {n} | " + " | ".join(f"{100 * T[k]['false_alarm_of_each_check_at_nominal_5_percent'][n]:.0f}" for k in ORDER) + " |" for n in ("chi square", "bins", "runs", "neighbours", "prewhitened chi square", "map chi square"))
older = ", ".join(f"{100 * OLD[k]['difference']:+.0f} [{100 * OLD[k]['interval'][0]:+.0f}, {100 * OLD[k]['interval'][1]:+.0f}] on {k}" for k in ORDER)
c1 = [above(T[k]) for k in ("tof", "loss")]
c2 = [above(T[k]) for k in ("osc", "width")]
c3 = [nothing(T[k]) for k in ("ramsey", "flop")]
fa = T["tof_colored"]["false_alarm_twinfit"]
pooled = sum(T[k]["names_the_setting"] * T[k]["effects"] for k in ORDER) / sum(T[k]["effects"] for k in ORDER)
page = f"""# The package against checks of the same residuals

*A count on synthetic sets of curves, made with version 0.2.0 of the package. It is no claim on recorded data and no claim that the package beats standard practice: of its three deciding marks one was not met and one was partly met. The programs in this folder give the same result, digit for digit, with the package of this repository, on four draws that were compared.*

**False alarm.** The package's line is the 95th percentile of its own twin, a nominal 5 percent. On the 400 controls of each of seven kinds it alarms on {min(fas.values()):.0f} to {max(fas.values()):.0f} percent of fits whose model misses nothing. Two of the seven stand above 5 by an exact test: Rabi flopping at {fas['flop']:.0f} percent (p = {level['flop']:.1g}) and the correlated noise at {fas['tof_colored']:.0f} percent (p = {level['tof_colored']:.1g}), which the package is told of by its description. Ramsey and flopping are counts, and their twin draws them by a binomial law that `shots.py` adds and the package does not have.

**How often the setting is named.** The package names the setting that the misfit follows on {min(setting.values()):.0f} to {max(setting.values()):.0f} percent of the effects whose fit ended, {100 * pooled:.0f} percent in all, and on the oscillation, where the misfit grows along it, on only {setting['osc']:.0f} percent.

![the shares of the effects that the package and the best check flag](checks.png)

## The marks, fixed before any draw

Committed to a local repository before the first draw, its time attested by no third party. 400 controls (nothing left out) and 300 draws with an effect for each of seven conditions, 4900 in all, at seeds that no earlier count used. Each of seven checks of the same residuals is read at the level at which it alarms on the package's own share of the controls: the chi square, the residuals in bins, the runs test, the correlation of neighboring residuals (`twinfit.standard.serial`, two-sided), the chi square of the residuals whitened by their own lag-one correlation, the chi square of the mean residual in six bins of the abscissa in each curve (the map), and the largest trend of a bin's mean residual along the setting. The best of the seven, chosen on these draws, is the rival, and the 95 percent interval of the difference resamples the controls and the effects and chooses it again. The whitened chi square came out equal to the chi square at the matched level in every condition, since whitening by the residuals' own correlation leaves their sum of squares nearly unchanged, so the seven are six distinct checks, and the best of them is unchanged by it.

| mark | asked | read |
|---|---|---|
| C1 | tof and loss: the package's share less the best rival's above zero with its lower bound above zero, on both | {met(all(c1))} |
| C2 | osc and width, the stated property (a misfit that grows along the setting): the same on both, one of the two being partly met | {'met' if all(c2) else 'partly met' if any(c2) else '**not met**'}: osc {met(c2[0])}, width {met(c2[1])} |
| C3 | ramsey and flop, expected to add nothing: a difference between -15 and +10 points, or an interval that holds zero, on both | {met(all(c3))} |
| C4 | on tof with correlated noise the package's false alarm between 2 and 12 percent | {met(0.02 <= fa <= 0.12)} |

The sentence that the marks would have licensed, that the package flags the missing term more often than the best of seven checks, asks C1, C2 and C4 all met, and is not licensed.

## The table

The differences are in points of the share of the 300 effects, with their 95 percent interval, the exact lower bound on osc being {100 * T['osc']['interval'][0]:.1f}. The sizes of the effects were set before the draws. The last column is the share of the effects whose fit ended for which the package names the setting that the misfit follows.

| condition | what the model leaves out | false alarm of the package, percent | effects that it flags, percent | the best check and its share, percent | difference, points | names the setting, percent |
|---|---|---|---|---|---|---|
{rows}

Draws on which a fit did not end: {sum(T[k]['failed'] for k in ORDER)}.

## The checks at their own 5 percent

On the 400 controls of each condition, in percent. The trend along the setting has no nominal level. The correlation of neighboring residuals alarms on 6 to 14 percent where the noise is white, since a fit leaves some correlation in its residuals, so its nominal level is not its level. The comparison above reads each check at the package's own share of alarms and not at its nominal level.

| check | {" | ".join(ORDER)} |
|---|{"---|" * len(ORDER)}
{naive}

Where the noise is correlated (tof_colored) the bins, the runs and the neighbors' correlation alarm on {n5['bins'] * 100:.0f}, {n5['runs'] * 100:.0f} and {n5['neighbours'] * 100:.0f} percent, while the chi square alarms on {n5['chi square'] * 100:.0f} and the package, told of the correlation, on {100 * fa:.0f}. A script that first whitens the residuals by their own correlation would not alarm there, and no check here is told of it. The package is not credited with that.

## Why C1 fails, read after the draws and with no mark

A first count of the same cases (100 draws a cell, no marks on its shares, not published) compared the package with four of these checks, the chi square, the residuals in bins, the runs test and the correlation of neighbors. On the draws of this page the same four give the package a difference of {older}. The trend along the setting, a script of a few lines, was added in this count: it flags {100 * T['tof']['power_rivals']['trend along the setting']:.0f} and {100 * T['loss']['power_rivals']['trend along the setting']:.0f} percent on time of flight and trap loss, the map {100 * T['tof']['power_rivals']['map chi square']:.0f} and {100 * T['loss']['power_rivals']['map chi square']:.0f}, and the package {100 * T['tof']['power_twinfit']:.0f} and {100 * T['loss']['power_twinfit']:.0f}. So where the misfit is a trend along the setting that a few-line script can test, that script does as well. On the line whose width grows with the pressure the package is ahead of the best check by {line(T['width'])} points.

## To do it again

`python confirm.py pilot tof effect 6001` makes one draw, `python confirm.py run "tof effect" 6001 6010` ten, kept in `kept/`, and `python confirm.py table` the table of a whole count, written to `confirm_again.json` to set beside `confirm.json`, refused where draws are missing. A draw takes from ten seconds to a minute on one core. `cases.py` holds four of the cases, `confirm.py` the other two and what is read, and `confirm_sizes.json` and `confirm_older.json` are kept as they were made, by programs not released here, and `python make_page.py` writes this page from `confirm.json` and `confirm_older.json`.
"""
(HERE / "README.md").write_text(page)
plt.rcParams.update({"font.size": 15, "legend.frameon": True})
fig, ax = plt.subplots(figsize=(11.5, 5.8))
x = range(len(ORDER))
ax.bar([i - 0.2 for i in x], [100 * T[k]["power_twinfit"] for k in ORDER], 0.4, color="#0072B2", label="twinfit")
ax.bar([i + 0.2 for i in x], [100 * max(T[k]["power_rivals"].values()) for k in ORDER], 0.4, color="#E69F00", label="the best of the checks")
ax.plot(list(x), [fas[k] for k in ORDER], "k_", markersize=26, markeredgewidth=3, label="false alarm of twinfit on its controls")
ax.set_xticks(list(x), [SHORT[k] for k in ORDER])
ax.tick_params(axis="x", labelsize=13)
ax.set_ylabel("percent of the draws", fontsize=16)
ax.set_ylim(0, 105)
ax.legend(fontsize=14, frameon=True)
fig.tight_layout()
fig.savefig(HERE / "checks.png", dpi=110)
print("written", len(page.split()), "words")
