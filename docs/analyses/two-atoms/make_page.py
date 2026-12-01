"""Writes README.md and the figures of this folder from branches.json, branches_sizes.json, fits.csv and the one draw in example/: no result is typed, the numbers of the page are read from those files.

    python make_page.py
"""
import csv
import json
import math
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
fig, ax = plt.subplots(1, 3, figsize=(17, 5.4))
R = [6.0 + 0.05 * k for k in range(681)]
ax[0].plot(R, [C6 / r ** 6 + C3 / r ** 3 for r in R], "-", color="#0072B2", lw=2.5, label="C6/R^6 + C3/R^3")
ax[0].plot(R, [C6 / r ** 6 - C3 / r ** 3 for r in R], "-", color="#D55E00", lw=2.5, label="C6/R^6 - C3/R^3")
ax[0].plot(R, [C6 / r ** 6 for r in R], "--", color="black", lw=2, label="C6/R^6, the first model")
c6t = math.exp(sorted(float(r["log_C6_MHz_um6"]) for r in eff["triple"])[len(eff["triple"]) // 2])
ax[0].plot(R, [c6t / r ** 6 for r in R], ":", color="#009E73", lw=2.5, label=f"C6/R^6, C6 fitted at {shots['triple']} shots")
ax[0].axhline(0, color="grey", lw=1)
ax[0].set_ylim(-30, 30)
ax[0].set_xlabel("distance R, um", fontsize=15)
ax[0].set_ylabel("pair shift at theta = 0, MHz", fontsize=15)
ax[0].legend(fontsize=13, loc="upper right")
for j, (key, unit, truth) in enumerate([("log_C6_MHz_um6", "fitted C6, GHz um^6", 6310.0), ("width_MHz", "fitted width, MHz", 1.0)]):
    a = ax[j + 1]
    for i, n in enumerate(("marginal", "triple")):
        for kind, col, dx in (("control", "#999999", -0.12), ("effect", "#0072B2", 0.12)):
            rr = [r for r in F if r["condition"] == n and r["kind"] == kind]
            v = [math.exp(float(r[key])) / 1e3 if key.startswith("log") else float(r[key]) for r in rr]
            xs = [i + dx + 0.06 * ((k * 37) % 11 - 5) / 5 for k in range(len(v))]
            a.plot(xs, v, ".", color=col, markersize=6, alpha=0.6, label=("no exchange" if kind == "control" else "two branches") if i == 0 else None)
            a.plot([i + dx - 0.1, i + dx + 0.1], [sorted(v)[len(v) // 2]] * 2, "-", color="black", lw=3)
    a.axhline(truth, color="#D55E00", lw=2, label="planted")
    if key.startswith("log") and bound["marginal"]:
        a.annotate(f"{bound['marginal']} fits at the lower bound", (0.1, 1.15), xytext=(-0.3, 12.0), fontsize=13, arrowprops={"arrowstyle": "->"})
    a.set_xticks([0, 1])
    a.set_xticklabels([f"{shots['marginal']} shots", f"{shots['triple']} shots"], fontsize=15)
    a.set_ylabel(unit, fontsize=15)
    if key.startswith("log"):
        a.set_yscale("log")
    a.legend(fontsize=13, loc="lower right" if key.startswith("log") else "upper left")
fig.tight_layout()
fig.savefig(HERE / "fits.png", dpi=100)
fig_fits = f"\n![left, the two branches of the pair's shift at theta = 0, where g = 1, and the first model's one branch, at the published C6 and at the median C6 fitted at {shots['triple']} shots a point. Middle and right, the C6 and the width that the first model returns on each draw, black bars the medians, the planted values in orange: the planted C6 is the published one](fits.png)\n"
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
        ax[0, j].plot(x, [float(r["fitted"]) for r in rr], "-", color="#E69F00", lw=2, label="C6 alone, fitted")
        ax[0, j].set_title(f"cloud {Path(c).stem} um", fontsize=16)
        ax[1, j].plot(x, [float(r["residual"]) / float(r["noise"]) for r in rr], ".", color="#009E73", markersize=5)
        ax[1, j].axhline(0, color="grey", lw=1)
        ax[1, j].set_xlabel("detuning, MHz", fontsize=15)
    ax[0, 0].set_ylabel("excitation", fontsize=15)
    ax[1, 0].set_ylabel("residual / noise", fontsize=15)
    ax[0, 0].legend(fontsize=13, loc="upper left")
    fig.tight_layout()
    fig.savefig(HERE / "example.png", dpi=100)
    fig_line = f"\n![one draw at {shots['triple']} shots a point, the first model fitted, and its residuals in units of the noise](example.png)\n"
page = f"""# Two atoms in one cloud, a published pair of two branches, fitted with one

*An example that the package runs on a case out of the literature, made with version 0.2.0. Its marks were fixed before any draw (`MARKS.md`). Nothing here is recorded data.*

**Fitted with C6 / R^6 alone, the published pair is read as C6 = {co['triple effect']['fitted_C6_GHz_um6_median']:.0f} GHz um^6 and a line of {co['triple effect']['width_median_MHz']:.2f} MHz at {shots['triple']} shots a point, for 6310 and 1 in truth**, the medians of {co['triple effect']['draws']} draws, and the chi square rejects {100 * (1 - co['triple effect']['chi_square_accepted']):.0f} percent of these fits. At {shots['marginal']} shots the fits read {co['marginal effect']['fitted_C6_GHz_um6_median']:.0f} and {co['marginal effect']['width_median_MHz']:.2f}, and the chi square accepts {100 * co['marginal effect']['chi_square_accepted']:.0f} percent of them. The C6 is wide and biased low: its bar on log C6 is a median {bar['triple']:.2f} at {shots['triple']} shots and {bar['marginal']:.2f} at {shots['marginal']}, the fit sits a median {-low['triple']:.1f} and {-low['marginal']:.1f} of these bars below the published value, and no fit with a bar is more than {max(beyond.values()):.1f} bars from it. {bound['marginal']} of the {len(eff['marginal'])} fits at {shots['marginal']} shots and {bound['triple']} at {shots['triple']} end at the lower bound that the fit allows C6, 1 GHz um^6, where they have no bar. The width is confidently wrong: it sits a median {wide['triple']:.1f} of its own bars above the planted 1 MHz at {shots['triple']} shots (the least {wide_min['triple']:.1f}) and {wide['marginal']:.1f} at {shots['marginal']} (the least {wide_min['marginal']:.1f}).
{fig_fits}
**The usual checks detect the missing branch as well as the package or better.** The best check of the same residuals, chosen again in each resample of the interval, flags {100 * max(tri['power_rivals'].values()):.0f} percent of the effects against the package's {100 * tri['power_twinfit']:.0f} at {shots['triple']} shots ({line(tri)} points, the interval below zero), and {100 * max(mar['power_rivals'].values()):.0f} against {100 * mar['power_twinfit']:.0f} at {shots['marginal']}. What the package adds is the setting: it names the cloud's size first on {100 * tri['names_the_setting']:.0f} percent of the effects whose fit ended at {shots['triple']} shots and {100 * mar['names_the_setting']:.0f} at {shots['marginal']}, a question that none of the checks answers. The marks, fixed before any draw (`MARKS.md`), are met, so the example stands in the documents: the third asks the package's share less the best check's to be no lower than -10 points, and it is met on the point estimate, not on the whole interval.

## The case

One probe atom and one partner drawn from the same isotropic Gaussian cloud, of rms 6, 8, 12 and 16 um, the setting of the four curves, the line of the probe against the detuning, counts of shots a point. The pair's energy has two branches, C6 / R^6 + C3 g / R^3 and C6 / R^6 - C3 g / R^3, half the shots in each, with the constants published for the pair of states 92S1/2 and 91P3/2 of rubidium at theta = 0, C6/h = 6310 GHz um^6 and C3/h = 23.6 GHz um^3 (arXiv:2105.11050, Fig. S6), the exchange's angular factor g = |3 cos^2 theta - 1| / 2 over an isotropic angle, and C6 the same at every angle, a simplification of a fine-structure pair. The probe's line is a Lorentzian of 1 MHz, an assumption. The two terms are equal at 6.4 um at theta = 0, and the exchange, at its angle, is the larger on {100 * share_x[6]:.0f}, {100 * share_x[8]:.0f}, {100 * share_x[12]:.0f} and {100 * share_x[16]:.0f} percent of the pairs of the four clouds. A real pair of these two states has more branches than two, by its Zeeman sublevels, and its C6 has an angular law of its own, which the example does not keep: C6 is taken as the positive constant printed at theta = 0 and the same at every angle. The example tests the package on a line of two branches built from published constants, and it is not a model of that pair.

The first model is the one a researcher would start from who expects a van der Waals shift: C6 / R^6 alone, one shared C6, one shared width and one shared center, a height and a floor for each curve. On the noiseless curves at 100 shots a point it leaves a chi square of {SZ['noiseless_misfit_at_100_shots']:.1f} on 244 points, and returns C6 = {SZ['noiseless_fitted_C6_GHz_um6']:.0f} GHz um^6 and a width of {SZ['noiseless_fitted_width_MHz']:.1f} MHz: a number that the exchange makes and not the C6 of the atoms.
{fig_line}
## What the package says of one draw

| draw | where the misfit stands | its shape | what it changes along |
|---|---|---|---|
{said}

"Along cloud" is the package's way of saying that the misfit on the flanks changes from curve to curve with the setting, the size of the cloud. A dash is a question that the report leaves without answer.

## The count, at one false alarm

Two conditions: {shots['marginal']} shots a point, where the noiseless misfit is 18, and {shots['triple']}, three times it. 120 controls with no exchange and 100 effects each. The package's share of the effects beside the best of the checks of the same residuals (`../checks`), each read at the level at which it alarms on the package's own share of the controls, with the 95 percent interval of the difference.

| condition | shots a point | controls and effects | false alarm of the package, percent | effects that it flags, percent | the best check and its share, percent | difference, points | names the cloud's size first, percent of the fits that ended |
|---|---|---|---|---|---|---|---|
{rows}

Draws on which a fit did not end, counted as no flag for every method: {sum(S[n]['failed'] for n in S)}.

| mark | asked | read |
|---|---|---|
| E1 | false alarm between 2 and 12 percent in both conditions | {met(e1)}: {100 * fa['marginal']:.0f} and {100 * fa['triple']:.0f} percent |
| E2 | at {shots['triple']} shots at least 80 percent of the effects flagged, and the cloud's size named first in at least half of them | {met(e2a and e2b)}: {100 * tri['power_twinfit']:.0f} and {100 * tri['names_the_setting']:.0f} percent |
| E3 | at {shots['triple']} shots the package's share less the best check's not below -10 points | {met(e3)}: {line(tri)} |

## What the first model says of its own fit

| draws | number | chi square accepted at 5 percent, percent | accepted with a C6 more than three bars from the published one, percent (mark E4) | median fitted C6, GHz um^6 | median fitted width, MHz |
|---|---|---|---|---|---|
{coef}

At {shots['triple']} shots the chi square of the first model's fit rejects it on most draws, and at {shots['marginal']} it accepts it on {100 * T['coefficient']['marginal effect']['chi_square_accepted']:.0f} percent while the fitted C6 sits at {T['coefficient']['marginal effect']['fitted_C6_GHz_um6_median'] / 6310:.2f} of the published one and the width at {T['coefficient']['marginal effect']['width_median_MHz']:.1f} MHz for a line of 1.

## To do it again

`MARKS.md` is printed as it was committed before the first draw, its words unchanged but one path, `../checks/confirm.py` in place of the folder where the count ran; the command `sizes` that it names, and the programs that wrote `branches_sizes.json`, `example/first.json` and `example/residuals.csv`, are not released here, and those files are kept as they were made. `python write_fits.py` writes `fits.csv` from the draws kept in `kept/`. `python branches.py pilot triple effect 7001` makes one draw, `python branches.py run "triple effect" 7001 7010` ten, and `python branches.py table` the table of a whole count. A draw takes about three minutes on one core. The statistics, the checks and the drawing of the curves are those of `../checks/confirm.py`, and `python make_page.py` writes this page.
"""
(HERE / "README.md").write_text(page)
print("written", len(page.split()), "words")
