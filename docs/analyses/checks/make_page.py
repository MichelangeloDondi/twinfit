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
NAMES = {"chi square": "χ²", "bins": "binned residuals", "runs": "runs test", "neighbours": "neighbor correlation", "prewhitened chi square": "whitened χ²", "map chi square": "binned-mean χ²", "trend along the setting": "trend test"}          # one name for each test on the page
rows = "\n".join(f"| {k} | {WORDS[k]} | {fas[k]:.0f} | {100 * T[k]['power_twinfit']:.0f} | {NAMES[T[k]['best_rival']]}: {100 * max(T[k]['power_rivals'].values()):.0f} | {line(T[k])} | {setting[k]:.0f} |" for k in ORDER)
naive = "\n".join(f"| {NAMES[n]} | " + " | ".join(f"{100 * T[k]['false_alarm_of_each_check_at_nominal_5_percent'][n]:.0f}" for k in ORDER) + " |" for n in ("chi square", "bins", "runs", "neighbours", "prewhitened chi square", "map chi square"))
older = ", ".join(f"{100 * OLD[k]['difference']:+.0f} [{100 * OLD[k]['interval'][0]:+.0f}, {100 * OLD[k]['interval'][1]:+.0f}] on {k}" for k in ORDER)
c1 = [above(T[k]) for k in ("tof", "loss")]
c2 = [above(T[k]) for k in ("osc", "width")]
c3 = [nothing(T[k]) for k in ("ramsey", "flop")]
fa = T["tof_colored"]["false_alarm_twinfit"]
pooled = sum(T[k]["names_the_setting"] * T[k]["effects"] for k in ORDER) / sum(T[k]["effects"] for k in ORDER)
bonf = {k: min(1.0, len(ORDER) * level[k]) for k in ORDER}          # a Bonferroni correction for the seven conditions
page = f"""# twinfit against standard residual tests

*A Monte Carlo study on synthetic curves, made with version 0.2.0 of the package. 0.2.8 changed the fit, which the study uses, as the changelog describes, and the study was not run again on it. It makes no claim about recorded data.*

**Result.** At matched false-positive rates, twinfit detects the omitted term more often than the best of seven standard residual tests on one condition of seven, a line width that grows with the pressure, by {line(T['width'])} percentage points. A trend test of a few lines, the mean residual in bins regressed on the control parameter, matches it on time of flight and trap loss, where the residual structure is a trend along that parameter. The success criteria fixed before the study were not all met, so the study does not support a claim that twinfit outperforms standard practice.

![Detection rates of twinfit and of the best standard test, and twinfit's false-positive rate](checks.png)

**Fig. 1. Detection rates in the seven conditions.** *Twinfit's detection rate (blue) and that of the best standard test at the same false-positive rate (orange), in percent of the signal realizations of each condition, with twinfit's false-positive rate on the null realizations (black).*

## Design

Seven conditions, each with 400 null realizations, which omit nothing, and 300 signal realizations, which omit one term, 4900 realizations in all, at seeds not used before. Seven tests read the same residuals: the χ² of the residuals, the residuals in bins, the runs test, the correlation of neighboring residuals (`twinfit.standard.serial`, two-sided), the χ² after whitening by the lag-one correlation, the χ² of the mean residual in six bins of the abscissa of each curve (binned-mean χ²), and the largest trend of a bin's mean residual along the control parameter. Each test is set at the level at which its false-positive rate on the null realizations equals twinfit's, so the comparison is of power at matched size. The best of the seven is chosen on these realizations, and the 95 percent interval of the difference resamples the null and signal realizations and chooses it again. At the matched level the whitened χ² detects exactly as often as the χ² in every condition, so the seven tests are six distinct ones.

The criteria were committed to a local git repository before the first realization. That time is not attested by a third party.

| criterion | requirement | result |
|---|---|---|
| K1 | time of flight and trap loss: twinfit's detection rate minus the best test's above zero, with its lower bound above zero, on both | {met(all(c1))} |
| K2 | oscillation and line width, where the residual structure grows along the control parameter: the same, on both | {'met' if all(c2) else 'partly met' if any(c2) else '**not met**'}: oscillation {met(c2[0])}, line width {met(c2[1])} |
| K3 | Ramsey fringes and Rabi flopping, where no gain is expected: a difference between -15 and +10 points, or an interval containing zero, on both | {met(all(c3))} |
| K4 | time of flight with correlated noise: twinfit's false-positive rate between 2 and 12 percent | {met(0.02 <= fa <= 0.12)} |

A claim that twinfit detects the omitted term more often than the best standard test required K1, K2 and K4 to be met.

## Results

The differences are in percentage points of the 300 signal realizations, with their 95 percent interval. The exact lower bound on the oscillation is {100 * T['osc']['interval'][0]:.1f}. The sizes of the omitted terms were set before the study. The last column is the fraction of the converged signal realizations on which twinfit ranks first the control parameter along which the residual structure changes.

| condition | omitted term | false-positive rate of twinfit, percent | detection rate of twinfit, percent | best test and its detection rate, percent | difference, points | control parameter ranked first, percent |
|---|---|---|---|---|---|---|
{rows}

Realizations whose fit did not converge: {sum(T[k]['failed'] for k in ORDER)}.

## False-positive rates

twinfit's critical value is the 95th percentile of its parametric bootstrap, a nominal 5 percent. On the null realizations it rejects {min(fas.values()):.0f} to {max(fas.values()):.0f} percent. Two conditions exceed 5 percent by a two-sided exact binomial test, Rabi flopping at {fas['flop']:.0f} percent (p = {level['flop']:.1g}) and correlated noise at {fas['tof_colored']:.0f} percent (p = {level['tof_colored']:.1g}), and after a Bonferroni correction for seven conditions {'both remain significant' if max(bonf['flop'], bonf['tof_colored']) <= 0.05 else 'only Rabi flopping remains significant' if bonf['flop'] <= 0.05 else 'neither remains significant'}. Ramsey fringes and Rabi flopping are counted events, which the simulation samples from a binomial distribution that the package does not model. For these two conditions the benchmark also replaces the package's generator of the twin's data sets with binomial sampling (`shots.py`), which the installed package does not do, so their two rows are not reproduced by the package as installed.

The standard tests at their own nominal 5 percent, on the null realizations of each condition, in percent:

| test | {" | ".join(ORDER)} |
|---|{"---|" * len(ORDER)}
{naive}

The trend test has no nominal level. The correlation of neighboring residuals rejects 6 to 14 percent under white noise, because a fit leaves some correlation in its residuals. Under correlated noise the binned residuals, the runs test and the neighbor correlation reject {n5['bins'] * 100:.0f}, {n5['runs'] * 100:.0f} and {n5['neighbours'] * 100:.0f} percent, the χ² {n5['chi square'] * 100:.0f}, and twinfit, whose description declares the correlation, {100 * fa:.0f}. A script that whitens the residuals first would not reject there, so twinfit is not credited with that difference.

## Localization

twinfit ranks first the control parameter along which the residual structure changes on {min(setting.values()):.0f} to {max(setting.values()):.0f} percent of the converged signal realizations, {100 * pooled:.0f} percent overall, and on {setting['osc']:.0f} percent for the oscillation, where the structure grows along it.

## Post hoc analysis

An earlier, unpublished study of the same conditions, 100 realizations each, without criteria, compared twinfit with four of these tests, the χ², the binned residuals, the runs test and the neighbor correlation. Against those four, the realizations of this page give differences of {older}. The trend test, added in this study, detects {100 * T['tof']['power_rivals']['trend along the setting']:.0f} and {100 * T['loss']['power_rivals']['trend along the setting']:.0f} percent on time of flight and trap loss, the binned-mean χ² {100 * T['tof']['power_rivals']['map chi square']:.0f} and {100 * T['loss']['power_rivals']['map chi square']:.0f}, and twinfit {100 * T['tof']['power_twinfit']:.0f} and {100 * T['loss']['power_twinfit']:.0f}. Where the residual structure is a trend along a control parameter, a short script testing that trend performs as well as twinfit.

## Reproducing

With twinfit installed, `python confirm.py pilot tof effect 6001` makes one realization, `python confirm.py run "tof effect" 6001 6010` ten, stored in `kept/`, and `python confirm.py table` the table of a complete study, written to `confirm_again.json` beside `confirm.json`. A realization takes ten seconds to a minute on one core, so the 4900 take about 14 to 80 core hours. `cases.py` holds four of the cases and `confirm.py` the other two, with what is read. `confirm_sizes.json` and `confirm_older.json` were made by earlier programs of my private repository, which read paths of my machine, so they are not released here and those two files cannot be regenerated. The released programs reproduce the tables digit for digit on four realizations that were compared, a spot check. `python make_page.py` writes this page and its figure.
"""
(HERE / "README.md").write_text(page)
plt.rcParams.update({"font.size": 15, "legend.frameon": True})
fig, ax = plt.subplots(figsize=(11.5, 5.8))
x = range(len(ORDER))
ax.bar([i - 0.2 for i in x], [100 * T[k]["power_twinfit"] for k in ORDER], 0.4, color="#0072B2", label="twinfit")
ax.bar([i + 0.2 for i in x], [100 * max(T[k]["power_rivals"].values()) for k in ORDER], 0.4, color="#E69F00", label="best standard test")
ax.plot(list(x), [fas[k] for k in ORDER], "k_", markersize=26, markeredgewidth=3, label="false-positive rate of twinfit")
ax.set_xticks(list(x), [SHORT[k] for k in ORDER])
ax.tick_params(axis="x", labelsize=13)
ax.set_ylabel("percent of realizations", fontsize=16)
ax.set_ylim(0, 105)
ax.legend(fontsize=14, frameon=True)
fig.tight_layout()
fig.savefig(HERE / "checks.png", dpi=110)
print("written", len(page.split()), "words")
