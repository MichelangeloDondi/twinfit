"""The two figures of the README: what a fit absorbs of an effect that its model lacks and what it leaves, and the reading of the rest against a twin. Both are computed on one synthetic line, a Lorentzian with a weak satellite, fitted with the Lorentzian alone. numpy, scipy and matplotlib only, no function of the package.

    python docs/figures/make_figures.py      writes absorbed.png, twin.png and figures.json beside this file
"""
import json
import os
from pathlib import Path

os.environ.setdefault("MPLBACKEND", "Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import least_squares

OUT = Path(__file__).resolve().parent
BLUE, ORANGE, GRAY, INK, SOFT = "#0072B2", "#D55E00", "#8A8A8A", "#222222", "#C9C9C9"
plt.rcParams.update({"font.size": 15, "font.family": "sans-serif", "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#777777", "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "text.color": INK})
x = np.linspace(-5, 5, 401)
SIGMA, NAMES = 0.02, ("height", "center", "width", "background")
BASE = (1.0, 0.0, 1.0, 0.0)          # height, center, full width, background of the model: the width is the unit of x
SAT = (0.035, 0.9, 1.0)          # height, center and full width of the satellite that the model lacks


def lor(p, x=x):
    h, c, w, b = p
    return h / (1 + 4 * ((x - c) / w) ** 2) + b


def fit(y):
    return least_squares(lambda p: lor(p) - y, BASE, x_scale=(1, 1, 1, 0.1))


missing = SAT[0] / (1 + 4 * ((x - SAT[1]) / SAT[2]) ** 2)
clean = fit(lor(BASE) + missing)
absorbed = lor(clean.x) - lor(BASE)
left = missing - absorbed
J = fit(lor(BASE)).jac
cov = SIGMA ** 2 * np.linalg.inv(J.T @ J)
bias = (clean.x - np.array(BASE)) / np.sqrt(np.diag(cov))
rng = np.random.default_rng(680)
data = lor(BASE) + missing + rng.normal(0, SIGMA, x.size)
first = fit(data)
chi = float(np.sum(first.fun ** 2) / SIGMA ** 2 / (x.size - 4))
BINS = 16
edges = np.array_split(np.arange(x.size), BINS)
stat = lambda r: np.array([r[i].mean() for i in edges]) / (SIGMA / np.sqrt([len(i) for i in edges]))          # noqa: E731  the mean residual of a bin, in its standard error for white noise
res = stat(data - lor(first.x))
twin = np.empty((200, BINS))
for k in range(200):
    y = lor(first.x) + rng.normal(0, SIGMA, x.size)
    twin[k] = stat(y - lor(fit(y).x))
band = np.percentile(twin, (2.5, 97.5), axis=0)
crit = float(np.percentile(np.abs(twin).max(axis=1), 95))          # one line for the 16 bins, the familywise one
mid = np.array([x[i].mean() for i in edges])
json.dump({"chi": chi, "bias_in_standard_errors": dict(zip(NAMES, bias.tolist())), "share_of_the_effect_absorbed": float(np.sum(absorbed ** 2) / np.sum(missing ** 2)), "largest_statistic": float(np.abs(res).max()), "critical": crit, "seed": 680, "sigma": SIGMA}, open(OUT / "figures.json", "w"), indent=1)

fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.2), gridspec_kw={"width_ratios": [1.7, 1]}, constrained_layout=True)
a.axhline(0, color=SOFT, lw=1)
a.fill_between(x, -SIGMA, SIGMA, color="#EFEFEF", zorder=0)
a.text(4.95, -SIGMA, "noise of one sample", va="bottom", ha="right", color="#666666", fontsize=13)
a.plot(x, missing, color=GRAY, lw=2.4, ls="--", label="missing effect")
a.plot(x, absorbed, color=BLUE, lw=2.6, label="absorbed by the fit")
a.plot(x, left, color=ORANGE, lw=2.6, label="left in the residuals")
a.set(xlabel="frequency, in widths of the line", ylabel="signal, height of the line = 1", xlim=(-5, 5))
a.legend(frameon=False, fontsize=13, loc="upper left", bbox_to_anchor=(0.0, 1.0))
a.set_title("The fit absorbs part of a missing effect", fontsize=16, loc="left")
y = np.arange(len(NAMES))[::-1]
b.barh(y, bias, color=BLUE, height=0.55)
b.axvline(0, color="#777777", lw=1)
b.axvspan(-1, 1, color="#EFEFEF", zorder=0)
b.set(yticks=y, yticklabels=NAMES, xlabel="bias, in standard errors")
b.set_title("and biases the parameters", fontsize=16, loc="left")
fig.savefig(OUT / "absorbed.png", dpi=150)
plt.close(fig)

fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.2), constrained_layout=True)
a.plot(x, data, ".", color=GRAY, ms=3.5, alpha=0.7, label="data")
a.plot(x, lor(first.x), color=INK, lw=2, label="fit")
a.set(xlabel="frequency, in widths of the line", ylabel="signal, height of the line = 1", xlim=(-5, 5))
a.legend(frameon=False, fontsize=13)
a.set_title(f"Reduced chi square {chi:.2f}", fontsize=16, loc="left")
b.fill_between(mid, band[0], band[1], color=BLUE, alpha=0.22, lw=0, label="twin, 95 percent of 200 sets")
b.axhline(crit, color=BLUE, lw=1.4, ls="--", label="line for all bins")
b.axhline(-crit, color=BLUE, lw=1.4, ls="--")
b.axhline(0, color=SOFT, lw=1)
b.plot(mid, res, "o-", color=ORANGE, lw=2, ms=7, label="data")
b.set(xlabel="frequency, in widths of the line", ylabel="residual / its error", xlim=(-5, 5), ylim=(-4.5, 7.5))
b.legend(frameon=False, fontsize=12.5, loc="upper left", ncol=1)
b.set_title("The residuals against the twin", fontsize=16, loc="left")
fig.savefig(OUT / "twin.png", dpi=150)
print(json.load(open(OUT / "figures.json")))
