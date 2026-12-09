"""Writes README.md and the figures of this folder from branches.json, branches_sizes.json, fits.csv and the one draw
in example/ (the count on the pair's full structure), pair_structure.json (that structure), and field_scan_tables.jsonl,
field_scan_single.jsonl, field_scan_draws.jsonl, field_scan_noiseless.json and field_scan_valley.json (the scan of the
field): no result is typed, the numbers of the page are read from those files.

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
import numpy as np
from scipy.stats import beta, chi2

HERE = Path(__file__).resolve().parent
plt.rcParams.update({"font.size": 15, "legend.frameon": True})

# the pair on its full structure, pair_structure.py
d = json.loads((HERE / "pair_structure.json").read_text())
letter, man, fld = d["constants"]["letter"], d["manifold"], d["fields"]["rows"]
C3_full = d["constants"]["C3_GHz_um3"]
conv = [r for r in d["convergence"]["rows"] if r["n"] == [86, 97] and r["l"] == [0, 3]]
C6_full = conv[-1]["C6_GHz_um6_at_20_30"][1]
MUB = 1.39962449          # MHz per gauss, the Bohr magneton over h: a Zeeman step of m_j is MUB g_J B, g_J 2 for S1/2 and 4/3 for P3/2
c6_of = lambda x: (x["plus_GHz"] + x["minus_GHz"]) / 2 * x["R_um"] ** 6          # noqa: E731
c3_of = lambda x: (x["plus_GHz"] - x["minus_GHz"]) / 2 * x["R_um"] ** 3          # noqa: E731
far = max(x["R_um"] for x in man["rows"])
weights = {th: min(min(y["plus_weight"], y["minus_weight"]) for y in man["rows"] if y["theta_degree"] == th and y["R_um"] <= 12.0) for th in sorted({x["theta_degree"] for x in man["rows"]})}
angle_rows = "\n".join(f"| {th:.1f}° | {c6_of(x):.0f} | {abs(c3_of(x)):.2f} | {letter['C3_GHz_um3'] * abs(3 * math.cos(math.radians(th)) ** 2 - 1) / 2:.2f} | {weights[th]:.2f} |"
                       for th in sorted(weights) for x in man["rows"] if x["theta_degree"] == th and x["R_um"] == far)
window_rows = "\n".join(f"| {r['window_GHz']:g} | {r['pair_states']} | {r['C6_GHz_um6_at_20_30'][1]:.0f} | {r['C3_GHz_um3_at_20_30'][1]:.3f} |" for r in conv)
field_rows = "\n".join(f"| {r['field_gauss']:g} | {r['C6_GHz_um6'][-1]:.0f} |" for r in fld)
at90 = {r["field_gauss"]: r["C6_GHz_um6"][-1] for r in fld}

# the count on that structure, branches.py
T = json.loads((HERE / "branches.json").read_text())
SZ = json.loads((HERE / "branches_sizes.json").read_text())
STUDY = T["shots"] == SZ["shots"]          # the table is that of the Monte Carlo study on the full structure, whose shots branches_sizes.json fixes: the table of 0.2.2, on two branches, has others, and is not printed here
VERSION = re.search(r'^__version__ = "([^"]+)"', (HERE.parents[3] / "twinfit" / "version.py").read_text(), re.MULTILINE).group(1)
S = T["statistics"]
shots = T["shots"]
tri = S["triple"]
fa = {n: S[n]["false_alarm_twinfit"] for n in ("marginal", "triple")}
e1 = all(0.02 <= v <= 0.12 for v in fa.values())
e2a, e2b = tri["power_twinfit"] >= 0.80, tri["names_the_setting"] >= 0.50
e3 = tri["difference"] >= -0.10
met = lambda ok: "met" if ok else "**not met**"          # noqa: E731
best = lambda n: max(S[n]["power_rivals"].values())          # noqa: E731
co = T["coefficient"]


def line(v):
    a, b = v["interval"]
    return f"{100 * v['difference']:+.0f} [{100 * a:+.0f}, {100 * b:+.0f}]"


def versus(v):
    """What the difference of twinfit and the best standard test says, read on its interval and not its point."""
    a, b = v["interval"]
    if a > 0:
        return "twinfit detects the missing term more often than the best of seven standard residual tests"
    if b < 0:
        return "The best of seven standard residual tests detects the missing term more often than twinfit"
    return "twinfit and the best of seven standard residual tests detect the missing term at rates whose difference has a 95 percent interval containing zero"


LABEL = {"marginal": "noncentrality 18", "triple": "noncentrality 54"}
rows = "\n".join(f"| {LABEL[n]} | {shots[n]} | {S[n]['controls']} and {S[n]['effects']} | {100 * fa[n]:.0f} | {100 * S[n]['power_twinfit']:.0f} | {S[n]['best_rival']}: {100 * best(n):.0f} | {line(S[n])} | {100 * S[n]['names_the_setting']:.0f} |" for n in ("marginal", "triple"))
coef = "\n".join(f"| {'the PRL pair' if k.endswith('effect') else '92S₁/₂ twice, no exchange'}, {shots[k.split()[0]]} shots | {c['draws']} | {100 * c['chi_square_accepted']:.0f} | {f'{100 * c["both"]:.1f}' if k.endswith('effect') else '-'} | {c['fitted_C6_GHz_um6_median']:.0f} | {c['width_median_MHz']:.2f} |" for k, c in co.items())          # the controls are another pair, 92S twice, whose C6 is not the PRL's: their column of a C6 far from the PRL's is not read
said, told = "", ""
ex = HERE / "example"
if STUDY and (ex / "first.json").exists():          # the one realization of the study on the full structure: the folder's example of 0.2.2, on two branches, is not printed
    first = json.loads((ex / "first.json").read_text())
    QS = ("where", "shape", "changes along", "seen by")
    said = "\n".join(f"| {'null' if k == 'control' else 'signal'} | " + " | ".join(first[k].get(q) or ("-" if any(first[k].get(x) for x in QS) else "nothing beyond the twin") for q in QS) + " |" for k in ("control", "effect") if k in first)          # a question the report leaves open is a dash, and "nothing beyond the twin" only where it answers none
    fa_tri = 100 * S["triple"]["false_alarm_twinfit"]
    alarm = any(first.get("control", {}).get(q) for q in QS)
    told = []
    if alarm:
        told.append(f"On this null realization the report finds a deviation, one of the false positives that the study measures, {fa_tri:.0f} percent at this condition.")
    if any(first.get("effect", {}).get(q) for q in QS) and not first["effect"].get("where"):
        told.append("On the signal realization it reports a structure without saying where on the line it lies.")
    if any((first.get(k, {}).get("changes along") or "") == "cloud" for k in first):
        told.append('"Along cloud" means that the residual structure changes from curve to curve with the cloud radius.')
    told.append("A dash is a question that the report leaves without an answer.")
    told = " ".join(told)
F = list(csv.DictReader(open(HERE / "fits.csv")))
WIDTH, AMP, OFF = (float(x) for x in re.search(r"^WIDTH, AMP, OFF = ([\d.]+), ([\d.]+), ([\d.]+)", (HERE / "branches.py").read_text(), re.M).groups())          # the probe's line, read from the program that drew the curves
C6, C3 = letter["C6_GHz_um6"] * 1e3, letter["C3_GHz_um3"] * 1e3          # MHz um^6 and MHz um^3, the letter's
eff = {n: [r for r in F if r["condition"] == n and r["kind"] == "effect"] for n in ("marginal", "triple")}
bound = {n: sum(r["C6_at_bound"] == "1" for r in eff[n]) for n in eff}
med = lambda v: (sorted(v)[(len(v) - 1) // 2] + sorted(v)[len(v) // 2]) / 2          # noqa: E731
wide = {n: med([(float(r["width_MHz"]) - 1.0) / float(r["width_bar_MHz"]) for r in eff[n]]) for n in eff}

# the pair's energies on its full structure, for the figure: field_scan.py tables at 9 G
TAB = {}
for x in (json.loads(l) for l in (HERE / "field_scan_tables.jsonl").read_text().splitlines() if l.strip()):
    if x["pair"] == "exchange" and float(x["field"]) == 9.0:
        TAB[x["cos_theta"]] = (np.array(x["E_MHz"]), np.array(x["A_re"]) + 1j * np.array(x["A_im"]), np.array(x["C_re"]) + 1j * np.array(x["C_im"]), x["excited"])
near0, near90 = max(TAB), min(TAB)          # the nodes of cos theta nearest the axis and the plane
R = np.linspace(6.0, 30.0, 241)


def levels(c):
    e, A, Cc, k0 = TAB[c]
    out = []
    for r in R:
        w, v = np.linalg.eigh(np.diag(e) + A / r ** 3 + Cc / r ** 6)
        out.append((w, np.abs(v[k0, :]) ** 2))
    return out


fig, ax = plt.subplots(1, 3 if STUDY else 1, figsize=(17, 6.8) if STUDY else (10, 7.2))
ax = np.atleast_1d(ax)
for c, col, name in ((near0, "#0072B2", f"θ = {math.degrees(math.acos(near0)):.0f}°"), (near90, "#D55E00", f"θ = {math.degrees(math.acos(near90)):.0f}°")):
    lv = levels(c)
    xs = [r for r, (w, p) in zip(R, lv) for k in range(len(w)) if p[k] > 0.05]
    ys = [w[k] for r, (w, p) in zip(R, lv) for k in range(len(w)) if p[k] > 0.05]
    ws = [p[k] for r, (w, p) in zip(R, lv) for k in range(len(w)) if p[k] > 0.05]
    ax[0].scatter(xs, ys, s=[4 + 30 * v for v in ws], color=col, alpha=0.6, label=f"{name}, full structure")
ax[0].plot(R, C6 / R ** 6 + C3 / R ** 3, "--", color="black", lw=1.5, label="the PRL's two branches, θ = 0")
ax[0].plot(R, C6 / R ** 6 - C3 / R ** 3, "--", color="black", lw=1.5)
if STUDY:
    c6t = math.exp(sorted(float(r["log_C6_MHz_um6"]) for r in eff["triple"])[len(eff["triple"]) // 2])
    ax[0].plot(R, c6t / R ** 6, ":", color="#009E73", lw=3, label=f"C₆/R⁶, C₆ fitted at {shots['triple']} shots")
ax[0].axhline(0, color="grey", lw=1)
ax[0].set_ylim(-30, 30)
ax[0].set_xlim(6, 30)
ax[0].set_xlabel("distance R, µm", fontsize=15)
ax[0].set_ylabel("pair energy at 9 G, MHz", fontsize=15)
fig.legend(*ax[0].get_legend_handles_labels(), fontsize=13, loc="lower center", bbox_to_anchor=(0.19 if STUDY else 0.5, 0.0), ncol=2, markerscale=2)          # under the first panel, off the levels
for j, (key, unit) in enumerate([("log_C6_MHz_um6", "fitted C₆, GHz µm⁶"), ("width_MHz", "fitted width, MHz")] if STUDY else []):
    a = ax[j + 1]
    for i, n in enumerate(("marginal", "triple")):
        for kind, col, dx in (("control", "#999999", -0.12), ("effect", "#0072B2", 0.12)):
            rr = [r for r in F if r["condition"] == n and r["kind"] == kind]
            v = [math.exp(float(r[key])) / 1e3 if key.startswith("log") else float(r[key]) for r in rr]
            xs = [i + dx + 0.06 * ((k * 37) % 11 - 5) / 5 for k in range(len(v))]
            a.plot(xs, v, ".", color=col, markersize=6, alpha=0.6, label=("92S₁/₂ twice, no exchange" if kind == "control" else "the PRL pair") if i == 0 else None)
            a.plot([i + dx - 0.1, i + dx + 0.1], [sorted(v)[len(v) // 2]] * 2, "-", color="black", lw=3)
    if key.startswith("log"):
        a.axhline(letter["C6_GHz_um6"], color="#D55E00", lw=2, label="C₆ of the PRL")
        a.axhline(SZ["noiseless_fitted_C6_of_the_control_GHz_um6"], color="#999999", lw=2, ls="--", label="92S twice, noiseless fit")
        a.set_yscale("log")
        fig.legend(*a.get_legend_handles_labels(), fontsize=13, loc="lower center", bbox_to_anchor=(0.69, 0.0), ncol=2)          # under the two panels of fitted values, one legend for both, apart from the first panel's
    else:
        a.axhline(WIDTH, color="#D55E00", lw=2)
    a.set_xticks([0, 1])
    a.set_xticklabels([f"{shots['marginal']} shots", f"{shots['triple']} shots"], fontsize=15)
    a.set_ylabel(unit, fontsize=15)
fig.tight_layout(rect=(0, 0.17 if STUDY else 0.12, 1, 1))
fig.savefig(HERE / "fits.png", dpi=100)
fig_fits = ("\n![The pair's energies and the fitted values](fits.png)\n\n**Fig. 2. The pair on its full structure, and a fit without the exchange.** *Left, the energies of the PRL pair at 9 G on its full structure, near the quantization axis and near the plane normal to it, each dot sized by its weight on the excited pair state, against the PRL's two branches at θ = 0"
            + (f" and the shift C₆/R⁶ at the median C₆ fitted at {shots['triple']} shots per detuning. Middle and right, the C₆ and the width that the model without exchange returns on each realization, black bars the medians, the probe's width of {WIDTH:g} MHz in orange.*\n" if STUDY else ".*\n"))
fig_line = ""
if STUDY and (ex / "residuals.csv").exists():
    rows_ = list(csv.DictReader(open(ex / "residuals.csv")))
    curves = sorted({r["curve"] for r in rows_}, key=lambda c: float(Path(c).stem))
    fig, ax = plt.subplots(2, len(curves), figsize=(16, 6.6), sharex=True, gridspec_kw={"height_ratios": [2.2, 1]})
    for j, c in enumerate(curves):
        rr = [r for r in rows_ if r["curve"] == c]
        x = [float(r["abscissa"]) for r in rr]
        ax[0, j].plot(x, [float(r["value"]) for r in rr], ".", color="#0072B2", markersize=5, label="excitation, mean over shots")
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
    fig_line = f"\n![One realization and its residuals](example.png)\n\n**Fig. 3. One realization of the fit without the exchange.** *One realization of the PRL pair at {shots['triple']} shots per detuning, of seed 9990, a seed outside those of the study, the model without exchange fitted, and its residuals in units of the noise.*\n"

# the scan of the field, field_scan.py
LEVEL = 0.95          # the share of the van der Waals pair's draws that the twin's threshold keeps on the 1/R⁶ law
FIXED = float(chi2.ppf(LEVEL, 1))          # the textbook threshold of one added parameter, 3.84
MARK = 0.8          # the right law picked in at least 80 percent of draws, F2 of the marks
load = lambda f: [json.loads(l) for l in (HERE / f).read_text().splitlines() if l.strip()]          # noqa: E731
cells = {}
for r in load("field_scan_single.jsonl"):
    cells.setdefault(("9 G alone, 117 shots", r["pair"]), []).append(r["chi2_R6"] - r["chi2_R3"])
for r in load("field_scan_draws.jsonl"):
    for label, short, factor in (("three fields", "3, 9 and 27 G", 1), ("9 G, three times the shots", "9 G alone", 3)):
        cells.setdefault((f"{short}, {r['shots'] * factor} shots", r["pair"]), []).append(r[label]["chi2_R6"] - r[label]["chi2_R3"])
order = ["9 G alone, 117 shots", "3, 9 and 27 G, 117 shots", "9 G alone, 351 shots", "3, 9 and 27 G, 351 shots", "9 G alone, 1053 shots"]
below = min(min(v) for v in cells.values())          # the 1/R³ model holds the 1/R⁶ one: no Δχ² is below zero


def interval(k, n):
    low = beta.ppf(0.025, k, n - k + 1) if k > 0 else 0.0
    high = beta.ppf(0.975, k + 1, n - k) if k < n else 1.0
    return f"{k} of {n}, {low:.2f} to {high:.2f}", low, high


scan_rows, picked = [], {}
for cond in order:
    dx, dv = np.array(cells[(cond, "exchange")]), np.array(cells[(cond, "vdw")])
    t = float(np.quantile(dv, LEVEL, method="higher"))
    text, low, high = interval(int((dx > t).sum()), len(dx))
    picked[cond] = (int((dx > t).sum()), len(dx), low)
    scan_rows.append(f"| {cond} | {len(dx)} and {len(dv)} | {t:.1f} | {text} | {interval(int((dx > FIXED).sum()), len(dx))[0]} | {interval(int((dv > FIXED).sum()), len(dv))[0]} |")
scan_rows = "\n".join(scan_rows)
at_zero = {c: (int((np.array(cells[(c, "vdw")]) < 0.05).sum()), len(cells[(c, "vdw")])) for c in order}          # the van der Waals realizations whose 1/R³ fit is no better than the 1/R⁶ fit, to the 0.1 at which the table prints the threshold
zero_t = [c for c in order if float(np.quantile(np.array(cells[(c, "vdw")]), LEVEL, method="higher")) < 0.05]          # the conditions whose calibrated threshold is 0
rest_full = all(k == n for c, (k, n, _) in picked.items() if c != "9 G alone, 117 shots")
k9, n9, _ = picked["9 G alone, 117 shots"]
k9f = int((np.array(cells[("9 G alone, 117 shots", "exchange")]) > FIXED).sum())          # the same condition at the χ² value of one added parameter
nv9 = len(cells[("9 G alone, 117 shots", "vdw")])
noiseless = json.loads((HERE / "field_scan_noiseless.json").read_text())
gap = lambda pair, f: noiseless[f"{pair} | both | {f}"]["chi2_R6"] - noiseless[f"{pair} | both | {f}"]["chi2_R3"]          # noqa: E731
scan_gain = gap("exchange", "3+9+27 G") / (3 * gap("exchange", "9 G"))          # three fields against one field at three times the shots, the same number of shots
vd = json.loads((HERE / "field_scan_valley.json").read_text())
valley_rows = "\n".join(f"| {f} | {v['slope_ln_C3']:.2f} | {v['slope_ln_C6_9G']:.2f} | {v['k_within_chi2_1'][0]:g} to {v['k_within_chi2_1'][1]:g} |" for f, v in vd.items())
span = max(v["k_within_chi2_1"][1] / v["k_within_chi2_1"][0] for v in vd.values())
n_kept = len(list((HERE / "kept").glob("*.json")))
notes = sum(1 for l in (HERE / "FIELD_SCAN_MARKS.md").read_text().splitlines() if l.startswith("## ") and "note" in l.lower())

sel_x, sel_v = np.array(cells[("9 G alone, 117 shots", "exchange")]), np.array(cells[("9 G alone, 117 shots", "vdw")])
sel_t = float(np.quantile(sel_v, LEVEL, method="higher"))
rng_ = np.random.default_rng(1)
fig, ax_ = plt.subplots(figsize=(11, 4.2))
ax_.scatter(sel_v, rng_.uniform(-0.18, 0.18, len(sel_v)), s=46, color="#E69F00", edgecolor="white", linewidth=0.6, zorder=3)
ax_.scatter(sel_x, 1 + rng_.uniform(-0.18, 0.18, len(sel_x)), s=46, color="#0072B2", edgecolor="white", linewidth=0.6, zorder=3)
ax_.axvline(sel_t, color="black", ls="--", lw=1.6, label=f"threshold calibrated on the van der Waals pair, {sel_t:.2f}")
ax_.axvline(FIXED, color="grey", ls=":", lw=2, label=f"χ² threshold of one added parameter, {FIXED:.2f}")
ax_.set_yticks([0, 1])
ax_.set_yticklabels(["van der Waals pair,\nno exchange", "PRL pair,\nexchange in 1/R³"], fontsize=15)
ax_.set_ylim(-0.5, 1.5)
ax_.set_xlim(-1, max(sel_x.max(), sel_v.max()) * 1.05)
ax_.set_xlabel("Δχ², the χ² of the 1/R⁶ fit less that of the 1/R³ fit", fontsize=15)
ax_.tick_params(axis="x", labelsize=14)
fig.legend(*ax_.get_legend_handles_labels(), fontsize=13, loc="lower center", ncol=2, frameon=True)          # under the axis, apart from the points
fig.tight_layout(rect=(0, 0.1, 1, 1))
fig.savefig(HERE / "selection.png", dpi=100)
plt.close(fig)
fig_select = (f"\n![The model selection between 1/R³ and 1/R⁶ at 9 G](selection.png)\n\n**Fig. 1. The model selection at 9 G and 117 shots per detuning.** *Δχ² on each of the {len(sel_x)} realizations of the PRL pair and the {len(sel_v)} of the van der Waals pair, which has no exchange. The 1/R³ law is selected to the right of the threshold calibrated on the van der Waals pair (dashed), on {int((sel_x > sel_t).sum())} of {len(sel_x)} realizations of the PRL pair. The dotted line is the χ² threshold of one added parameter.*\n")
pl = json.loads((HERE / "pair_structure.json").read_text())["letter"]          # where the PRL's C₆ may come from, `python pair_structure.py letter`
cut = [r for r in pl["windows"] if abs(r["C6_GHz_um6_at_20_30"][1] - pl["windows"][0]["C6_GHz_um6_at_20_30"][1]) < 10]
cut_lo, cut_hi, cut_c6 = cut[0]["window_GHz"], cut[-1]["window_GHz"], cut[0]["C6_GHz_um6_at_20_30"][1]
short_lo, short_hi, short_c6 = min(pl["short_distance_fit"]["R_um"]), max(pl["short_distance_fit"]["R_um"]), pl["short_distance_fit"]["A_C6_GHz_um6"]

criteria = "`FIELD_SCAN_MARKS.md`" + (" and `FULL_STRUCTURE_MARKS.md`" if STUDY else "")
fixed = (("The success criteria of the Monte Carlo study of the line without exchange, `FULL_STRUCTURE_MARKS.md`, were fixed before its first realization and are graded below. " if STUDY else "")
         + "The plan of the model selection, `FIELD_SCAN_MARKS.md`, asked for 100 realizations per cloud and a verdict among three, and its dated notes changed what is read before the results: the model selection below is a smaller study, 20 or 40 realizations per condition over the four clouds together, and is not graded against that plan.")
study_bullets = (
    f"- **A fit without the exchange term widens the line and returns a C₆ far from the PRL's.** A model with one C₆ and no 1/R³ term, fitted to realizations of the PRL pair at {shots['triple']} shots per detuning, returns over {co['triple effect']['draws']} realizations a median C₆ of {co['triple effect']['fitted_C6_GHz_um6_median']:.0f} GHz µm⁶, {co['triple effect']['fitted_C6_GHz_um6_median'] / letter['C6_GHz_um6']:.1f} times the PRL's, and a median width of {co['triple effect']['width_median_MHz']:.2f} MHz, for a probe width of {WIDTH:g} MHz. The χ² test at 5 percent rejects {100 * (1 - co['triple effect']['chi_square_accepted']):.0f} percent of these fits at {shots['triple']} shots and {100 * (1 - co['marginal effect']['chi_square_accepted']):.0f} percent at {shots['marginal']}.\n"
    f"- **{versus(tri)}.** At {shots['triple']} shots twinfit detects the missing term in {100 * tri['power_twinfit']:.0f} percent of the realizations and the best test in {100 * best('triple'):.0f} percent, a difference of {line(tri)} percentage points. At {shots['marginal']} shots the rates are {100 * S['marginal']['power_twinfit']:.0f} and {100 * best('marginal'):.0f} percent, a difference of {line(S['marginal'])}.\n"
) if STUDY else ""
study_sections = f"""
## Fitting the line without the exchange term

### The simulated system

A probe atom and a partner atom are drawn from one isotropic Gaussian cloud, of rms radius 6, 8, 12 or 16 µm per axis, one radius per curve, so that the rms distance between the two atoms is {math.sqrt(6) * 6:.1f}, {math.sqrt(6) * 8:.1f}, {math.sqrt(6) * 12:.1f} or {math.sqrt(6) * 16:.1f} µm. Each curve is the probe's excitation probability against the detuning from its unshifted line, averaged over the shots at each detuning: the sum over the eigenstates of the pair's Zeeman manifold of their overlap with the excited pair state times a Lorentzian at their energy, averaged over distance and angle, at 9 G along the quantization axis. The Lorentzian has a full width at half maximum of {WIDTH:g} MHz, a height of {AMP:g} and an offset of {OFF:g}, assumptions of this example.

The signal realizations use the PRL pair. The null realizations use a pair with no resonant exchange, 92S₁/₂, m_j = 1/2 twice, on its own 4 Zeeman pair states. The fitted model leaves the exchange out on purpose: one shift C₆/R⁶ with one C₆, one width and one center shared by the curves, and a height and an offset for each curve. On the noiseless null curves it leaves a χ² of {SZ['noiseless_misfit_of_the_control']:.2f} at 100 shots per detuning, so it describes the pair with no exchange. On the noiseless signal curves it leaves {SZ['noiseless_misfit_at_100_shots']:.1f}, and since that χ² grows in proportion to the number of shots, the two conditions of the study, at the noncentralities 18 and 54 that the criteria fix, take {shots['marginal']} and {shots['triple']} shots per detuning.

The ensemble of arXiv:2105.11050 is smaller, of rms radii 2.4, 4.6 and 2.9 µm along its three axes and rms pair distance 8.4 µm (its supplement), and its detection reads the transmission of a probe through the ensemble under electromagnetically induced transparency. The clouds here are larger and the line is that of one atom: this is not a model of that experiment.

### One realization

| realization | where the residuals deviate | their shape | the parameter they change along | the statistics that see it |
|---|---|---|---|---|
{said}

{told}
{fig_line}
### The Monte Carlo study

twinfit compares the residuals with those of its digital twin, a parametric bootstrap: synthetic data drawn from the fitted model with the noise of the data, fitted and analyzed in the same way. Each standard test reads the same residuals: the χ² of the residuals in bins, the χ² of their mean in bins of each curve (map χ²), and the trend of a bin's mean residual along the cloud radius, among others (`../checks`). Each test is set at the level at which its false-positive rate equals twinfit's on the null realizations.

| condition | shots per detuning | null and signal realizations | twinfit's false-positive rate, percent | twinfit's detection rate, percent | best standard test and its detection rate, percent | difference, percentage points | cloud radius ranked first, percent of converged fits |
|---|---|---|---|---|---|---|---|
{rows}

Realizations whose fit did not converge, counted as not detected by any method: {sum(S[n]['failed'] for n in S)}.

| criterion, fixed before the study | required | result |
|---|---|---|
| E1 | false-positive rate between 2 and 12 percent in both conditions | {met(e1)}: {100 * fa['marginal']:.0f} and {100 * fa['triple']:.0f} percent |
| E2 | at {shots['triple']} shots, a detection rate of at least 80 percent, and the cloud radius ranked first in at least half of the converged signal realizations | {met(e2a and e2b)}: {100 * tri['power_twinfit']:.0f} and {100 * tri['names_the_setting']:.0f} percent |
| E3 | at {shots['triple']} shots, twinfit's detection rate less the best test's not below −10 points | {met(e3)}: {line(tri)} |

### The fitted parameters

| realizations | number | χ² accepted at 5 percent, percent | accepted with C₆ more than three standard errors from the PRL's, percent | median fitted C₆, GHz µm⁶ | median fitted width, MHz |
|---|---|---|---|---|---|
{coef}

On the PRL pair the model returns a C₆ that is neither the PRL's nor that of the full structure at θ = 0: the 1/R⁶ term that the Zeeman manifold adds away from the axis and the missing exchange are absorbed together into one C₆ averaged over angle. The width is a median {wide['triple']:.1f} standard errors above {WIDTH:g} MHz at {shots['triple']} shots{f", and {bound['marginal']} fits at {shots['marginal']} shots end with C₆ at a bound" if bound['marginal'] else ""}. The null realizations are another pair, whose C₆ is not the PRL's, so their fourth column is not read. The fourth column is a result after the study and not a criterion.
""" if STUDY else ""

page = f"""# Telling a 1/R³ interaction from a 1/R⁶ one with a probe atom

*A synthetic study made with twinfit {VERSION}. It takes the pair of Rydberg states of W. Xu, A. V. Venkatramani, S. H. Cantú, T. Šumarac, V. Klüsener, M. D. Lukin and V. Vuletić, "Fast preparation and detection of a Rydberg qubit using atomic ensembles", Phys. Rev. Lett. 127, 050501 (2021), arXiv:2105.11050 (the PRL below), computes its fine and Zeeman structure with `pairinteraction` 2.7.0, and simulates the excitation line of a probe atom beside one partner atom in a cloud. It uses none of that experiment's data and does not model that experiment. {fixed}*

The question is a small instance of Hamiltonian learning with a local probe: can the line of one probe atom tell an interaction in 1/R³ from one in 1/R⁶ when the geometry of the cloud is unknown, and can it set the strength? The answer below is yes for the power law and no for the strength, a degeneracy that a tweezer array, where the distances are set, would remove.

## Summary

- **The probe's line identifies the power law of the interaction without the cloud's size.** The pair's structure, the Gaussian shape of the cloud, the field and the line width are known. At 9 G and 117 shots per detuning, a model selection between C₆/R⁶ ± C₃g/R³ and C₆/R⁶ alone selects the 1/R³ law of the PRL pair in {k9} of {n9} realizations at a threshold calibrated on {nv9} realizations of a van der Waals pair, {k9f} of {n9} at the χ² value {FIXED:.2f}, and {'in every realization' if rest_full else 'in most realizations'} with three fields or three times the shots, conditions whose thresholds, calibrated on 20 null realizations, are not reliable. On the noiseless curves, three fields add {100 * (scan_gain - 1):.0f} percent to the Δχ² of one field at the same total number of shots.
- **The strength is not identified without the geometry.** A common scaling of every distance by k, of C₃ by k³ and of C₆ by k⁶ leaves the line unchanged within Δχ² = 1 over the whole grid tested, k from {min(v['k_within_chi2_1'][0] for v in vd.values()):g} to {max(v['k_within_chi2_1'][1] for v in vd.values()):g}, so the line alone does not bound C₃ within that range, a factor of {span ** 3:.0f}, nor C₆, a factor of {span ** 6:.0f}.
- **On its full structure the pair reproduces the PRL's C₃**, {C3_full:.2f} against {letter['C3_GHz_um3']:g} GHz µm³. Its C₆ at θ = 0, converged with the pair basis, is {C6_full:.0f} GHz µm⁶, {100 * (1 - C6_full / letter['C6_GHz_um6']):.0f} percent below the PRL's {letter['C6_GHz_um6']:.0f}. A pair basis cut anywhere from {cut_lo:g} to {cut_hi:g} GHz around the pair's energy gives {cut_c6:.0f}, {100 * (1 - cut_c6 / letter['C6_GHz_um6']):.1f} percent below the PRL's value, and the pair states beyond {cut_hi:g} GHz bring it to the converged value, so a basis cut within a few GHz can account for most of the difference. The PRL's own basis and quantum defects are not reproduced here. Away from the axis the dipole-dipole coupling to the other Zeeman pair states adds a 1/R⁶ term that decreases as the field grows: at θ = 90°, {round(at90[3.0], -2):.0f}, {round(at90[9.0], -2):.0f} and {round(at90[27.0], -2):.0f} GHz µm⁶ at 3, 9 and 27 G.
{study_bullets}{fig_select}{fig_fits}
## Model selection between 1/R³ and 1/R⁶ without the geometry

The fits of this section are least squares of `field_scan.py` with scipy and do not use twinfit: the section is a design study of what the probe's line can tell, and twinfit enters in the next section. `field_scan.py` simulates the line of the PRL pair, which has a resonant exchange in 1/R³, and of the van der Waals pair 92S₁/₂ twice, which has none, at 3, 9 and 27 G, on their full structure, for the four clouds. Each realization is fitted with both models, a line at C₆/R⁶ ± C₃g/R³ and at C₆/R⁶ alone, with the rms radii of the three larger clouds free and the first held at 6 µm, since scaling every distance by k, C₃ by k³ and C₆ by k⁶ leaves the line unchanged. The statistic is Δχ², the 1/R⁶ fit's χ² less the 1/R³ fit's, never below zero since the 1/R³ model nests the other (the smallest is {below:.2g}). The 1/R³ law is selected where Δχ² exceeds the 95th percentile of the van der Waals pair's Δχ² in the same condition, the simulation-calibrated threshold. The threshold of a χ² test with one added parameter, {FIXED:.2f}, is given beside it.

| condition | realizations, PRL pair and van der Waals pair | calibrated threshold | PRL pair, 1/R³ selected at the calibrated threshold | the same at {FIXED:.2f} | van der Waals pair, 1/R³ selected at {FIXED:.2f} |
|---|---|---|---|---|---|
{scan_rows}

The intervals are exact (Clopper-Pearson) at 95 percent. {'Where the calibrated threshold reads 0.0, the 1/R³ fit is no better than the 1/R⁶ fit, Δχ² below 0.05, on ' + ' and '.join(f'{at_zero[c][0]} of {at_zero[c][1]} van der Waals realizations at {c}' for c in zero_t) + '. ' if zero_t else ''}With 20 null realizations a calibrated threshold is itself uncertain, and the column at {FIXED:.2f} is the conservative reading. On the noiseless curves at 351 shots, three fields give the PRL pair a Δχ² of {gap('exchange', '3+9+27 G'):.1f} and 9 G alone {gap('exchange', '9 G'):.1f}, so {3 * gap('exchange', '9 G'):.1f} at the same total number of shots as the three fields: scanning the field adds little that more shots at one field do not.

With the first cloud's rms radius held at 6k µm, k from 0.5 to 2, the 1/R³ fit on the noiseless curves of the PRL pair at 117 shots per detuning gives:

| fields | slope of ln C₃ on ln k | slope of ln C₆ at 9 G on ln k | k within Δχ² = 1 of the minimum |
|---|---|---|---|
{valley_rows}

The slopes are those of a common scaling of the distances, 3 and 6, and no k of the grid is excluded. The line determines the power law, and the strength only with the geometry known.

{notes} dated notes in `FIELD_SCAN_MARKS.md` record the faults of the fits found on the realizations after the criteria were fixed, each repaired before the results above were computed again.

## The pair on its full structure

The PRL pair is 92S₁/₂, m_j = 1/2 with 91P₃/₂, m_j = 3/2 of rubidium, at 9 G. The PRL fits its pair energy at θ = 0 as C₆/R⁶ ± C₃/R³ (its Fig. S6), θ the angle of the interatomic axis to the field. `pair_structure.py` computes the pair with `pairinteraction` 2.7.0 and keeps its numbers in `pair_structure.json`.

At θ = 0 and 30 µm, C₃ is {C3_full:.2f} GHz µm³ in every pair basis from {conv[0]['window_GHz']:g} to {conv[-1]['window_GHz']:g} GHz. C₆ needs every pair state within about 12 GHz: it is {conv[0]['C6_GHz_um6_at_20_30'][1]:.0f} GHz µm⁶ at {conv[0]['window_GHz']:g} GHz, moves non-monotonically up to 8 GHz, and is {C6_full:.0f} within {100 * (max(r['C6_GHz_um6_at_20_30'][1] for r in conv if r['window_GHz'] >= 12) / min(r['C6_GHz_um6_at_20_30'][1] for r in conv if r['window_GHz'] >= 12) - 1):.1f} percent from 12 to {conv[-1]['window_GHz']:g} GHz ({conv[-1]['pair_states']} pair states). It is {100 * (1 - C6_full / letter['C6_GHz_um6']):.0f} percent below the PRL's value, which moves the van der Waals length scale by {100 * ((letter['C6_GHz_um6'] / C6_full) ** (1 / 6) - 1):.1f} percent. The PRL fits its pair energy with the two-term model, and this page diagonalizes the pair's Hamiltonian in full at 20 and 30 µm. A pair basis cut anywhere from {cut_lo:g} to {cut_hi:g} GHz gives {cut_c6:.0f}, within {100 * (1 - cut_c6 / letter['C6_GHz_um6']):.1f} percent of the PRL's value, and the states beyond {cut_hi:g} GHz bring C₆ down to its converged value, `python pair_structure.py letter`. The two-term model fitted at {short_lo:g} to {short_hi:g} µm, where the two branches mix with other pair states, gives {short_c6:.0f}, so the range of a fit does not account for the difference. A basis cut within a few GHz can account for most of it, and the PRL's own basis and quantum defects are not reproduced here.

Away from the axis the 1/R⁶ term depends on the angle. At {man['field_gauss']:g} G and {far:g} µm, in the pair basis of 12 GHz, where C₆ at θ = 0 is {c6_of(min(man['rows'], key=lambda y: (y['theta_degree'], -y['R_um']))):.0f} against {C6_full:.0f} converged, the effective constants of the two states that carry the excited pair, and the smallest overlap of those two states with it at 12 µm or less:

| θ | C₆, GHz µm⁶ | C₃, GHz µm³ | C₃ times g = abs(3cos²θ − 1)/2 | smallest overlap at 12 µm or less |
|---|---|---|---|---|
{angle_rows}

The angular factor g of the exchange holds at every angle. C₆ does not: the anisotropic dipole-dipole coupling mixes the pair with the other Zeeman pair states, split by {MUB * 4 / 3 * man['field_gauss']:.0f} to {MUB * 2 * man['field_gauss']:.0f} MHz between neighboring m_j at {man['field_gauss']:g} G, and at second order adds a 1/R⁶ term that decreases as the field grows, the values of the summary at θ = 90° and 30 µm.

Below about 12 µm and away from the axis the two states mix with the rest of the manifold, and no two-branch model describes the pair there. The simulations on this page draw every curve from the Zeeman pair states, 16 for the PRL pair and 4 for the pair with no exchange, `field_scan.py tables`, with no two-branch model and no single C₆.
{study_sections}
## Reproducing these results

`FIELD_SCAN_MARKS.md`{" and `FULL_STRUCTURE_MARKS.md` are" if STUDY else " is"} printed as committed before the first realization, with dated notes. `MARKS.md` is the plan of the study of 0.2.2, on two branches with one C₆, {"whose results are in this repository's history." if STUDY else "and `branches.json`, `fits.csv` and `example/` hold its results, drawn by the `branches.py` of 0.2.2 in this repository's history."}{"" if STUDY else " The `branches.py` here, its sizes `branches_sizes.json` and its plan `FULL_STRUCTURE_MARKS.md`, printed as committed before the first realization, are those of the study made again on the full structure, whose results come in the next version."} `python pair_structure.py` needs `pairinteraction` 2.7.0 and writes `pair_structure.json`. `python field_scan.py tables` writes the pair's structure that every simulation here reads, and its other commands the model selection.{f" With twinfit {VERSION} or later installed, `python branches.py pilot triple effect 7501` makes one realization of the Monte Carlo study, `python branches.py run \"triple effect\" 7501 7510` ten, and `python branches.py table` its table, once all {sum(S[n]['controls'] + S[n]['effects'] for n in S)} realizations are made. The program that wrote `branches_sizes.json`, `example/first.json` and `example/residuals.csv` ran in the author's analysis repository, beside the queue that ran the study, and is not released here, so those files are kept as they were made. The {n_kept} realizations of the study are in `kept/`, from which `python write_fits.py` writes `fits.csv`. The statistics, the tests and the noise model are those of `../checks/confirm.py`." if STUDY else ""} `python make_page.py` writes this page.
"""
(HERE / "README.md").write_text(page)
row = ("| Synthetic curves of a published Rydberg pair on its full fine and Zeeman structure, `docs/analyses/two-atoms` | whether a probe atom's line tells a 1/R³ interaction from a 1/R⁶ one without the cloud's geometry, and whether it sets the strength C₃"
       + (", and what twinfit reports when a fit leaves the exchange out" if STUDY else "")
       + f" | The power law is identified, in {k9} of {n9} realizations at 9 G and 117 shots per detuning and in {'all' if rest_full else 'most'} with three fields or more shots, whose thresholds rest on 20 null realizations. C₃ is not bounded without the geometry"
       + (f". {versus(tri)}, {line(tri)} percentage points at {shots['triple']} shots and {line(S['marginal'])} at {shots['marginal']}" if STUDY else "")
       + " | [`two-atoms`](analyses/two-atoms/README.md) |")          # the row of the analyses' table, written here so that its numbers are read and not typed, its last cell the page
index = HERE.parents[1] / "ANALYSES.md"
lines = index.read_text().split("\n")
at = [i for i, l in enumerate(lines) if l.startswith("|") and "(analyses/two-atoms/README.md)" in l]
assert len(at) == 1, at
lines[at[0]] = row
index.write_text("\n".join(lines))
print("written", len(page.split()), "words")
