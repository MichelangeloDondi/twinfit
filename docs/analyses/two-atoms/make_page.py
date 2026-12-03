"""Writes README.md and the figures of this folder from branches.json, branches_sizes.json, fits.csv and the one draw in example/: no result is typed, the numbers of the page are read from those files.

    python make_page.py
"""
import csv
import json
import math
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
T = json.loads((HERE / "branches.json").read_text())
SZ = json.loads((HERE / "branches_sizes.json").read_text())
S = T["statistics"]
shots = T["shots"]
tri, mar = S["triple"], S["marginal"]
fa = {n: S[n]["false_alarm_twinfit"] for n in ("marginal", "triple")}
e1 = all(0.02 <= v <= 0.12 for v in fa.values())
e2a, e2b = tri["power_twinfit"] >= 0.80, tri["names_the_setting"] >= 0.50
e3 = tri["difference"] >= -0.10
met = lambda ok: "met" if ok else "**not met**"          # noqa: E731


def line(v):
    a, b = v["interval"]
    return f"{100 * v['difference']:+.0f} [{100 * a:+.0f}, {100 * b:+.0f}]"


rows = "\n".join(f"| {n} | {shots[n]} | {S[n]['controls']} and {S[n]['effects']} | {100 * fa[n]:.0f} | {100 * S[n]['power_twinfit']:.0f} | {S[n]['best_rival']}: {100 * max(S[n]['power_rivals'].values()):.0f} | {line(S[n])} | {100 * S[n]['names_the_setting']:.0f} |" for n in ("marginal", "triple"))
coef = "\n".join(f"| {k} | {c['draws']} | {100 * c['chi_square_accepted']:.0f} | {100 * c['both']:.1f} | {c['fitted_C6_GHz_um6_median']:.0f} | {c['width_median_MHz']:.2f} |" for k, c in T["coefficient"].items())
said = ""
ex = HERE / "example"
if (ex / "first.json").exists():
    first = json.loads((ex / "first.json").read_text())
    said = "\n".join(f"| {k} | {first[k].get('where') or 'nothing beyond the twin'} | {first[k].get('shape') or '-'} | {first[k].get('changes along') or '-'} |" for k in ("control", "effect") if k in first)
F = list(csv.DictReader(open(HERE / "fits.csv")))
WIDTH, AMP, OFF = (float(x) for x in re.search(r"^WIDTH, AMP, OFF = ([\d.]+), ([\d.]+), ([\d.]+)", (HERE / "branches.py").read_text(), re.M).groups())          # the probe's line, read from the program that drew the curves
C6, C3 = 6310.0e3, 23.6e3          # MHz um^6 and MHz um^3, arXiv:2105.11050, Fig. S6, the constants of branches.py
eff = {n: [r for r in F if r["condition"] == n and r["kind"] == "effect"] for n in ("marginal", "triple")}
beyond = {n: max(abs(float(r["log_C6_MHz_um6"]) - math.log(C6)) / float(r["log_C6_bar"]) for r in eff[n] if r["C6_at_bound"] == "0") for n in eff}
bound = {n: sum(r["C6_at_bound"] == "1" for r in eff[n]) for n in eff}
med = lambda v: (sorted(v)[(len(v) - 1) // 2] + sorted(v)[len(v) // 2]) / 2          # noqa: E731
free = {n: [r for r in eff[n] if r["C6_at_bound"] == "0"] for n in eff}
bar = {n: med([float(r["log_C6_bar"]) for r in free[n]]) for n in eff}
low = {n: med([(float(r["log_C6_MHz_um6"]) - math.log(C6)) / float(r["log_C6_bar"]) for r in free[n]]) for n in eff}
wide = {n: med([(float(r["width_MHz"]) - 1.0) / float(r["width_bar_MHz"]) for r in eff[n]]) for n in eff}
wide_min = {n: min((float(r["width_MHz"]) - 1.0) / float(r["width_bar_MHz"]) for r in eff[n]) for n in eff}


def exchange_share(size, k=4000):
    """The share of pairs of a cloud of rms `size` whose exchange term, at its angle, is larger than the C6 term: midpoints in R of the density R^2 exp(-R^2 / 4 s^2) and in cos theta, uniform."""
    num = den = 0.0
    for a in range(k):
        r = (a + 0.5) * 12.0 * size / k
        w = r * r * math.exp(-r * r / (4.0 * size * size))
        den += w
        num += w * sum(abs(3.0 * ((b + 0.5) / 200) ** 2 - 1.0) / 2.0 * C3 / r ** 3 > C6 / r ** 6 for b in range(200)) / 200
    return num / den


share_x = {sz: exchange_share(sz) for sz in (6, 8, 12, 16)}
co = T["coefficient"]
plt.rcParams.update({"font.size": 15, "legend.frameon": True})
fig, ax = plt.subplots(1, 3, figsize=(17, 6.6))
R = [6.0 + 0.05 * k for k in range(681)]
ax[0].plot(R, [C6 / r ** 6 + C3 / r ** 3 for r in R], "-", color="#0072B2", lw=2.5, label="C₆/R⁶ + C₃/R³")
ax[0].plot(R, [C6 / r ** 6 - C3 / r ** 3 for r in R], "-", color="#D55E00", lw=2.5, label="C₆/R⁶ − C₃/R³")
ax[0].plot(R, [C6 / r ** 6 for r in R], "--", color="black", lw=2, label="C₆/R⁶, the model without exchange")
c6t = math.exp(sorted(float(r["log_C6_MHz_um6"]) for r in eff["triple"])[len(eff["triple"]) // 2])
ax[0].plot(R, [c6t / r ** 6 for r in R], ":", color="#009E73", lw=2.5, label=f"C₆/R⁶, C₆ fitted at {shots['triple']} shots")
ax[0].axhline(0, color="grey", lw=1)
ax[0].set_ylim(-30, 30)
ax[0].set_xlabel("distance R, µm", fontsize=15)
ax[0].set_ylabel("pair shift at θ = 0, MHz", fontsize=15)
ax[0].legend(fontsize=13, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2)          # under the panel: inside it the legend crossed a branch at the upper right and at the lower right (his rule relayed on 3 December, no overlap in a figure)
for j, (key, unit, truth) in enumerate([("log_C6_MHz_um6", "fitted C₆, GHz µm⁶", 6310.0), ("width_MHz", "fitted width, MHz", 1.0)]):
    a = ax[j + 1]
    for i, n in enumerate(("marginal", "triple")):
        for kind, col, dx in (("control", "#999999", -0.12), ("effect", "#0072B2", 0.12)):
            rr = [r for r in F if r["condition"] == n and r["kind"] == kind]
            v = [math.exp(float(r[key])) / 1e3 if key.startswith("log") else float(r[key]) for r in rr]
            xs = [i + dx + 0.06 * ((k * 37) % 11 - 5) / 5 for k in range(len(v))]
            a.plot(xs, v, ".", color=col, markersize=6, alpha=0.6, label=("no exchange" if kind == "control" else "two branches") if i == 0 else None)
            a.plot([i + dx - 0.1, i + dx + 0.1], [sorted(v)[len(v) // 2]] * 2, "-", color="black", lw=3)
    a.axhline(truth, color="#D55E00", lw=2, label="true value")
    if key.startswith("log") and bound["marginal"]:
        a.annotate(f"{bound['marginal']} fits at the lower bound", (0.1, 1.15), xytext=(0.3, 12.0), ha="left", fontsize=13, arrowprops={"arrowstyle": "->"})          # right of the points, off the axis
    a.set_xticks([0, 1])
    a.set_xticklabels([f"{shots['marginal']} shots", f"{shots['triple']} shots"], fontsize=15)
    a.set_ylabel(unit, fontsize=15)
    if key.startswith("log"):
        a.set_yscale("log")
    if key.startswith("log"):
        a.legend(fontsize=13, loc="lower right")          # one legend for the two panels of fitted values, which share their marks: on the widths it covered points wherever it stood
fig.tight_layout()
fig.savefig(HERE / "fits.png", dpi=100)
fig_fits = f"\n![The pair shift and the fitted values](fits.png)\n\n*Left, the two branches of the pair's shift at θ = 0, where g = 1, and the shift C₆/R⁶ of the model without exchange, at the published C₆ and at the median C₆ fitted at {shots['triple']} shots per point. Middle and right, the C₆ and the width that this model returns on each draw, black bars the medians, the true values in orange.*\n"
fig_line = ""
if (ex / "residuals.csv").exists():
    rows_ = list(csv.DictReader(open(ex / "residuals.csv")))
    curves = sorted({r["curve"] for r in rows_}, key=lambda c: float(Path(c).stem))
    plt.rcParams.update({"font.size": 15, "legend.frameon": True})
    fig, ax = plt.subplots(2, len(curves), figsize=(16, 6.6), sharex=True, gridspec_kw={"height_ratios": [2.2, 1]})
    for j, c in enumerate(curves):
        rr = [r for r in rows_ if r["curve"] == c]
        x = [float(r["abscissa"]) for r in rr]
        ax[0, j].plot(x, [float(r["value"]) for r in rr], ".", color="#0072B2", markersize=5, label="counts over shots")
        ax[0, j].plot(x, [float(r["fitted"]) for r in rr], "-", color="#E69F00", lw=2, label="without exchange, fitted")
        ax[0, j].set_title(f"cloud {Path(c).stem} µm, pairs {math.sqrt(6) * float(Path(c).stem):.0f} µm", fontsize=16)
        ax[1, j].plot(x, [float(r["residual"]) / float(r["noise"]) for r in rr], ".", color="#009E73", markersize=5)
        ax[1, j].axhline(0, color="grey", lw=1)
        ax[1, j].set_xlabel("detuning, MHz", fontsize=15)
    ax[0, 0].set_ylabel("excitation", fontsize=15)
    ax[1, 0].set_ylabel("residual / noise", fontsize=15)
    handles, labels = ax[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, fontsize=13, loc="upper center", ncol=2, bbox_to_anchor=(0.5, 1.0))          # above the panels: in the first it covered the top of the peak
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    fig.savefig(HERE / "example.png", dpi=100)
    fig_line = f"\n![One draw and its residuals](example.png)\n\n*One draw at {shots['triple']} shots per point, the model without exchange fitted, and its residuals in units of the noise.*\n"
def median_exchange(size, k=4000, m=200):
    """The median of |C3 g| / R^3, the exchange shift of a pair, over the pairs of a cloud of per-axis rms `size`: R of
    density R^2 exp(-R^2 / 4 s^2) and cos theta uniform, by midpoints."""
    pts = []
    for a in range(k):
        r = (a + 0.5) * 12.0 * size / k
        w = r * r * math.exp(-r * r / (4.0 * size * size))
        for b in range(m):
            pts.append((abs(3.0 * ((b + 0.5) / m) ** 2 - 1.0) / 2.0 * C3 / r ** 3, w))
    pts.sort()
    half, run = sum(w for _, w in pts) / 2.0, 0.0
    for v, w in pts:
        run += w
        if run >= half:
            return v


mx = {sz: median_exchange(sz) for sz in (6, 8, 12, 16)}
pair_rms = {sz: math.sqrt(6.0) * sz for sz in (6, 8, 12, 16)}
best = lambda n: max(S[n]["power_rivals"].values())          # noqa: E731
page = f"""# A synthetic test on the constants of a published Rydberg pair

*An example of what the package reports, made with version 0.2.0 on synthetic curves. It takes two interaction constants from "Fast preparation and detection of a Rydberg qubit using atomic ensembles", Phys. Rev. Lett. 127, 050501 (2021), arXiv:2105.11050, uses none of that experiment's data and does not model that experiment. Its criteria were fixed before any draw (`MARKS.md`).*

## Summary

- A model without the exchange term, fitted to curves drawn with it at {shots['triple']} shots per point, returns over {co['triple effect']['draws']} draws a median C₆ of {float(f"{co['triple effect']['fitted_C6_GHz_um6_median']:.2g}"):.0f} GHz µm⁶ and a median line width of {co['triple effect']['width_median_MHz']:.1f} MHz, against true values of 6310 GHz µm⁶ and 1 MHz. The χ² test at 5 percent rejects {100 * (1 - co['triple effect']['chi_square_accepted']):.0f} percent of these fits at {shots['triple']} shots and {100 * (1 - co['marginal effect']['chi_square_accepted']):.0f} percent at {shots['marginal']}.
- The best of seven usual residual checks detects the missing term at least as often as the package. At {shots['triple']} shots it flags {100 * best('triple'):.0f} percent of the draws and the package {100 * tri['power_twinfit']:.0f}, a difference of {line(tri)} points. The page shows what the package reports on such a case, not an advantage over those checks.
{fig_fits}
## The case

A probe atom and a partner atom are drawn from the same isotropic Gaussian cloud. Its rms per axis is 6, 8, 12 or 16 µm, one value per curve, so the rms distance between the two atoms is {pair_rms[6]:.1f}, {pair_rms[8]:.1f}, {pair_rms[12]:.1f} or {pair_rms[16]:.1f} µm. Each curve is the probe atom's excitation against the detuning from its unshifted line, counted over the shots of each point.

The pair's shift has two branches, C₆/R⁶ + C₃g/R³ and C₆/R⁶ − C₃g/R³, with the constants published for the pair of rubidium states 92S₁/₂, m_j = 1/2 and 91P₃/₂, m_j = 3/2 at θ = 0: C₆/h = 6310 GHz µm⁶ and C₃/h = 23.6 GHz µm³ (arXiv:2105.11050, Fig. S6). θ is the angle of the pair to the quantization axis, and g = |3cos²θ − 1|/2 is the exchange's angular factor, over an isotropic angle. Each pair is taken in an equal superposition of the two branches, so each branch carries half of the line's weight. C₆ is taken the same at every angle, a simplification of a fine-structure pair, and the probe's line is a Lorentzian of {WIDTH:g} MHz full width at half maximum, of height {AMP:g} over a floor of {OFF:g} in excitation, an assumption. The letter writes both terms of the pair's shift. The fitted model leaves the exchange out on purpose, to show what the package reports when a model lacks a term: it has the one shift C₆/R⁶, one shared C₆, one shared width and one shared center, a height and a floor for each curve.

In the four clouds the median exchange shift, |C₃g|/R³, is {mx[6]:.2f}, {mx[8]:.2f}, {mx[12]:.2f} and {mx[16]:.2f} MHz, against the line's 1 MHz: several widths of the line in the smallest cloud, a fraction of one in the largest.

The ensemble of arXiv:2105.11050 is smaller: its per-axis rms is 2.4, 4.6 and 2.9 µm and its rms pair distance 8.4 µm (its supplement). Its detection reads the transmission of a probe through the ensemble under electromagnetically induced transparency, and its supplement puts the detection blockade radii of the two branches at 12.7 and 6.2 µm. The clouds here are larger and the line is that of one atom, so the example is not a model of that experiment.

## What the package reports on one draw

| draw | where the misfit stands | its shape | what it changes along |
|---|---|---|---|
{said}

"Along cloud" means that the misfit on the line's flanks changes from curve to curve with the cloud's size. A dash is a question that the report leaves without an answer.
{fig_line}
## The count

A draw is one synthetic set of the four curves. A control is a draw with no exchange, an effect a draw with it. The twin is the package's synthetic copy of a fitted model, against which it reads the residuals. Each usual check reads the same residuals: the χ² of the residuals in bins, the χ² of their mean in bins of each curve (map χ²), and the trend of a bin's mean residual along the setting, among others (`../checks`). Each is read at the level at which it flags the package's own share of the controls.

| condition | shots per point | controls and effects | package's false alarms, percent | effects flagged by the package, percent | best usual check and its share, percent | difference, points | cloud's size named first, percent of the fits that ended |
|---|---|---|---|---|---|---|---|
{rows}

Draws on which a fit did not end, counted as not flagged by any method: {sum(S[n]['failed'] for n in S)}. With one setting, the trend check names the same setting as the package whenever it flags.

| criterion, fixed before the draws | asked | read |
|---|---|---|
| E1 | false alarms between 2 and 12 percent in both conditions | {met(e1)}: {100 * fa['marginal']:.0f} and {100 * fa['triple']:.0f} percent |
| E2 | at {shots['triple']} shots, at least 80 percent of the effects flagged, and the cloud's size named first in at least half of them | {met(e2a and e2b)}: {100 * tri['power_twinfit']:.0f} and {100 * tri['names_the_setting']:.0f} percent |
| E3 | at {shots['triple']} shots, the package's share less the best check's not below −10 points | {met(e3)}: {line(tri)} |

## The fits of the model without the exchange

| draws | number | χ² accepted at 5 percent, percent | accepted with a C₆ more than three bars from the published one, percent | median fitted C₆, GHz µm⁶ | median fitted width, MHz |
|---|---|---|---|---|---|
{coef}

The fourth column is a reading after the count and not a criterion. At {shots['marginal']} shots the χ² test accepts {100 * T['coefficient']['marginal effect']['chi_square_accepted']:.0f} percent of the fits of the effects. Their C₆ is then a median {abs(low['marginal']):.1f} of its own bars below the published value, within its uncertainty, while their width is a median {wide['marginal']:.1f} bars above 1 MHz: the missing exchange shows in the width and not in C₆.

## To do it again

`MARKS.md` is printed as it was committed before the first draw, with one path changed and a note added on 2 December. The programs that wrote `branches_sizes.json`, `example/first.json` and `example/residuals.csv` are not released here, and those files are kept as they were made. `python write_fits.py` writes `fits.csv` from the kept draws, which are not released. With twinfit 0.2.0 or later installed, `python branches.py pilot triple effect 7001` makes one draw, `python branches.py run "triple effect" 7001 7010` ten, and `python branches.py table` the table of the count, once all {sum(S[n]['controls'] + S[n]['effects'] for n in S)} draws are made. The statistics, the checks and the drawing of the curves are those of `../checks/confirm.py`, and `python make_page.py` writes this page.
"""
(HERE / "README.md").write_text(page)
print("written", len(page.split()), "words")
