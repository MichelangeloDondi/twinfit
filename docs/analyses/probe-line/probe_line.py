"""Which settings make the parameters of a line identifiable: a probe atom beside an ensemble that holds one excitation.

The excitation sits on one atom of a Gaussian cloud whose center stands at a distance d from the probe, or on one point-like partner at a known distance whose position jitters from shot to shot. The probe's line is a Lorentzian moved by C / r^6, so that the line of many shots is the mixture of Lorentzians over the distribution of shifts. The question is which plan of curves, at one number of shots, holds the interaction coefficient C, the size of the cloud and the jitter of the distance, and what it leaves undetermined. The bars are first order, from the Fisher information of binomial counts at the true line, and are checked by fits to drawn counts.

Nothing here is a recorded datum. The program uses numpy, scipy and matplotlib and not the package.

    python probe_line.py first           writes first.json, the first-order bars of the plans
    python probe_line.py fits [N]        writes fits.json, N fits to drawn counts a plan, 200 by default (about 15 minutes on one core)
    python probe_line.py figure          writes probe_line.png from the two
    python probe_line.py free            the bars with the center, the width and the distances free, free.json
    python probe_line.py check           the quadrature of the cloud's line against atoms drawn at random, a second route, and prints the largest difference
"""
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
DELTA = np.linspace(-6.0, 6.0, 61)          # the detunings, in widths of the line
C0, S0, J0 = 4.0 ** 6, 1.0, 0.25          # the coefficient, the cloud's size, the jitter, in units where the cloud's rms radius is one and the width of the line is one: the shift at a distance of 4 is one width
AMP, OFF, M = 0.45, 0.03, 400          # the height and the offset of a line, the shots at each detuning of one unit of exposure
TRUTH = np.array([math.log(C0), S0, J0])
C6_PUBLISHED = 1940.0          # GHz um^6, C6/h of two rubidium atoms in 91P3/2, m_j = 3/2, from exact diagonalization fitted at theta = 0, arXiv:2105.11050, Fig. S5 of the supplement (C6 = 2 pi x 1.94 THz um^6), an anisotropic interaction taken as isotropic here
WIDTH_MHZ = 1.0          # the width of the line of the conversion to micrometers, an assumption
PLANS = {"five distances of one cloud": [("cloud", d, 1.0) for d in (2.5, 3.5, 4.5, 5.5, 6.5)], "one cloud and one point-like partner": [("cloud", 2.75, 2.5), ("point", 3.5, 2.5)]}          # the same number of shots in all, five units of 400 a detuning


def micrometers() -> float:
    """The length of the unit, in micrometers, for the published coefficient and the line of WIDTH_MHZ: the distance at which the shift is one width is 4 units."""
    return (C6_PUBLISHED * 1e3 / WIDTH_MHZ) ** (1.0 / 6.0) / 4.0


def shape_cloud(logC, sigma, jitter, d, nodes=(1600, 64)):
    """The mean line of the mixture over the Gaussian cloud: the axial coordinate has variance sigma^2 + jitter^2, the transverse two sigma^2 each. The density of the distance is integrated on a grid, atoms closer than 0.4 sigma left out."""
    nr, nx = nodes
    sa = math.sqrt(sigma ** 2 + jitter ** 2)
    r = 0.4 + (np.arange(nr) + 0.5) * (d + 9.0 * sa - 0.4) / nr
    g, gw = np.polynomial.legendre.leggauss(nx)
    x = r[:, None] * g[None, :]
    w = r[:, None] * gw[None, :]
    p = (w * np.exp(-0.5 * ((x - d) / sa) ** 2 - 0.5 * (r[:, None] ** 2 - x ** 2) / sigma ** 2) * (r[:, None] / sigma ** 2) / (math.sqrt(2 * np.pi) * sa)).sum(axis=1)
    p /= p.sum()
    shift = np.exp(logC) / r ** 6
    return (p[None, :] / (1.0 + 4.0 * (DELTA[:, None] - shift[None, :]) ** 2)).sum(axis=1)


def shape_point(logC, jitter, d):
    """The mean line beside one point-like partner whose distance jitters by `jitter` about d."""
    z = np.linspace(-6.0, 6.0, 1201)
    r, w = d + jitter * z, np.exp(-0.5 * z ** 2)
    w = w / w.sum()
    shift = np.exp(logC) / np.maximum(r, 0.3) ** 6
    return (w[None, :] / (1.0 + 4.0 * (DELTA[:, None] - shift[None, :]) ** 2)).sum(axis=1)


def line(kind, p, d):
    return OFF + AMP * (shape_cloud(p[0], p[1], p[2], d) if kind == "cloud" else shape_point(p[0], p[2], d))


def information(kind, d, shots):
    """The Fisher matrix of (log C, sigma, jitter) of one curve with its height and offset free."""
    cols = []
    for i, step in enumerate((1e-3, 1e-3, 1e-3)):
        a, b = TRUTH.copy(), TRUTH.copy()
        a[i] += step
        b[i] -= step
        cols.append((line(kind, a, d) - line(kind, b, d)) / (2 * step))
    y = line(kind, TRUTH, d)
    q = np.clip(y, 1e-4, 1 - 1e-4)
    w = shots / (q * (1 - q))
    A, B = np.array(cols).T, np.array([(y - OFF) / AMP, np.ones_like(y)]).T
    Fss, Fso, Foo = A.T @ (w[:, None] * A), A.T @ (w[:, None] * B), B.T @ (w[:, None] * B)
    F = Fss - Fso @ np.linalg.solve(Foo, Fso.T)
    return 0.5 * (F + F.T)


def lineshape(kind, p, d, center=0.0, width=1.0, distance=1.0):
    """The line of the mixture with the center and the width of the probe's own line, the distance of the curve scaled by `distance`."""
    if kind == "cloud":
        nr, nx = 1600, 64
        sa = math.sqrt(p[1] ** 2 + p[2] ** 2)
        r = 0.4 + (np.arange(nr) + 0.5) * (d * distance + 9.0 * sa - 0.4) / nr
        g, gw = np.polynomial.legendre.leggauss(nx)
        x = r[:, None] * g[None, :]
        w = r[:, None] * gw[None, :]
        q = (w * np.exp(-0.5 * ((x - d * distance) / sa) ** 2 - 0.5 * (r[:, None] ** 2 - x ** 2) / p[1] ** 2) * (r[:, None] / p[1] ** 2)).sum(axis=1)
        q /= q.sum()
    else:
        z = np.linspace(-6.0, 6.0, 1201)
        r = d * distance + p[2] * z
        q = np.exp(-0.5 * z ** 2)
        q /= q.sum()
        r = np.maximum(r, 0.3)
    shift = np.exp(p[0]) / r ** 6
    return (q[None, :] / (1.0 + 4.0 * ((DELTA[:, None] - center - shift[None, :]) / width) ** 2)).sum(axis=1)


def free_bars() -> dict:
    """The bar of C of the plan of one cloud and one point-like partner at one number of shots, with what its fit holds: the center and the width of the probe's line, shared by the curves, and the distance of each curve known to a share."""
    out = {}
    T = np.array([*TRUTH, 0.0, 1.0])
    for label, free, share in (("the center and the width held", [0, 1, 2], None), ("the center free", [0, 1, 2, 3], None), ("the center and the width free", [0, 1, 2, 3, 4], None), ("the same, each distance to 1%", [0, 1, 2, 3, 4], 0.01), ("the same, each distance to 5%", [0, 1, 2, 3, 4], 0.05)):
        tot = np.zeros((7, 7))
        for j, (kind, d, units) in enumerate(PLANS["one cloud and one point-like partner"]):
            f = lambda v: OFF + AMP * lineshape(kind, v[:3], d, v[3], v[4])          # noqa: E731
            cols = []
            for i in range(5):
                a, b = T.copy(), T.copy()
                a[i] += 1e-3
                b[i] -= 1e-3
                cols.append((f(a) - f(b)) / 2e-3)
            dd = AMP * (lineshape(kind, TRUTH, d, 0.0, 1.0, 1.001) - lineshape(kind, TRUTH, d, 0.0, 1.0, 0.999)) / 2e-3
            cols += [dd if m == j else np.zeros_like(dd) for m in range(2)]
            y = f(T)
            q = np.clip(y, 1e-4, 1 - 1e-4)
            w = M * units / (q * (1 - q))
            A, B = np.array(cols).T, np.array([(y - OFF) / AMP, np.ones_like(y)]).T
            tot += A.T @ (w[:, None] * A) - (A.T @ (w[:, None] * B)) @ np.linalg.solve(B.T @ (w[:, None] * B), B.T @ (w[:, None] * A))
        keep = list(free)
        if share is not None:
            for m in range(2):
                tot[5 + m, 5 + m] += 1.0 / share ** 2
            keep += [5, 6]
        c = np.linalg.inv(tot[np.ix_(keep, keep)])
        out[label] = {"C": float(np.sqrt(c[0, 0])), "size": float(np.sqrt(c[1, 1]) / S0), "jitter": float(np.sqrt(c[2, 2]) / J0)}
    return out


def drawn_line(p, d, n: int = 400000, seed: int = 1) -> np.ndarray:
    """The line of the mixture by atoms drawn at random, a second route to the quadrature of `shape_cloud`, with the same cut at 0.4 sigma."""
    rng = np.random.default_rng(seed)
    x = d + math.sqrt(p[1] ** 2 + p[2] ** 2) * rng.normal(size=n)
    rho2 = p[1] ** 2 * rng.chisquare(2, size=n)
    r = np.sqrt(x ** 2 + rho2)
    r = r[r > 0.4 * p[1]]
    shift = np.exp(p[0]) / r ** 6
    return np.array([np.mean(1.0 / (1.0 + 4.0 * (v - shift) ** 2)) for v in DELTA])


def check() -> dict:
    return {f"{d:g}": float(np.max(np.abs(drawn_line(TRUTH, d) - shape_cloud(*TRUTH, d)))) for d in (2.5, 3.5, 5.0, 6.5)}


def first() -> dict:
    out = {"shots_a_detuning_of_a_unit": M, "detunings": int(DELTA.size), "unit_in_micrometers": micrometers(), "coefficient_in_GHz_um6": C6_PUBLISHED, "exchange_larger_beyond_um": float((6310.0 / 23.6) ** (1.0 / 3.0)), "plans": {}}
    for name, curves in PLANS.items():
        F = sum(information(kind, d, M * units) for kind, d, units in curves)
        cov = np.linalg.inv(F)
        bars = np.sqrt(np.diag(cov)) / np.array([1.0, S0, J0])
        corr = cov / np.sqrt(np.outer(np.diag(cov), np.diag(cov)))
        out["plans"][name] = {"curves": [[k, d, u] for k, d, u in curves], "bars": bars.tolist(), "correlation_of_C_and_size": float(corr[0, 1]), "correlation_of_size_and_jitter": float(corr[1, 2])}
    out["point_alone"] = {"bars": (np.sqrt(np.diag(np.linalg.inv(information("point", 3.5, M * 5.0)[np.ix_([0, 2], [0, 2])]))) / np.array([1.0, J0])).tolist()}
    return out


def one_fit(plan: str, seed: int) -> dict:
    rng = np.random.default_rng(int(hashlib.sha256(f"probe {plan} {seed}".encode()).hexdigest()[:12], 16))
    data = []
    for kind, d, units in PLANS[plan]:
        m = int(round(M * units))
        p = np.clip(line(kind, TRUTH, d), 1e-4, 1 - 1e-4)
        data.append((kind, d, m, rng.binomial(m, p) / m))

    def residuals(v):
        out = []
        for i, (kind, d, m, y) in enumerate(data):
            mean = v[4 + 2 * i] + v[3 + 2 * i] * (shape_cloud(v[0], v[1], v[2], d) if kind == "cloud" else shape_point(v[0], v[2], d))
            q = np.clip(mean, 1e-3, 1 - 1e-3)
            out.append((y - mean) / np.sqrt(q * (1 - q) / m))
        return np.concatenate(out)
    n = len(data)
    start = np.concatenate([[TRUTH[0] + 0.02, S0 * 1.03, J0 * 1.1], np.tile([AMP, OFF], n)])
    lo, hi = np.concatenate([[TRUTH[0] - 3, 0.2, 0.01], np.tile([0.05, -0.2], n)]), np.concatenate([[TRUTH[0] + 3, 4.0, 2.0], np.tile([1.5, 0.3], n)])
    sol = least_squares(residuals, start, bounds=(lo, hi), x_scale=np.concatenate([[0.1, 0.1, 0.1], np.tile([0.05, 0.02], n)]), max_nfev=400)
    cov = np.linalg.pinv(sol.jac.T @ sol.jac)
    bars = np.sqrt(np.maximum(np.diag(cov)[:3], 0.0))
    return {"error": (sol.x[:3] - TRUTH).tolist(), "bar": bars.tolist(), "on_a_bound": bool(np.any(np.minimum(sol.x[:3] - lo[:3], hi[:3] - sol.x[:3]) < 1e-6)), "ended": bool(sol.success)}


def fits(n: int = 200) -> dict:
    out = {"draws": n}
    for plan in PLANS:
        rows = [one_fit(plan, s) for s in range(4001, 4001 + n)]
        scale = np.array([1.0, S0, J0])
        err, bar = np.array([r["error"] for r in rows]) / scale, np.array([r["bar"] for r in rows]) / scale
        with np.errstate(invalid="ignore", divide="ignore"):
            inside = np.abs(err) <= 1.96 * bar
        out[plan] = {"scatter": err.std(axis=0, ddof=1).tolist(), "median_bar": np.median(bar, axis=0).tolist(), "share_inside_1.96_bars": inside.mean(axis=0).tolist(), "fits_on_a_bound": int(sum(r["on_a_bound"] for r in rows)), "fits_not_ended": int(sum(not r["ended"] for r in rows))}
    return out


def figure():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    a, f = json.loads((HERE / "first.json").read_text()), json.loads((HERE / "fits.json").read_text())
    plt.rcParams.update({"font.size": 14})
    fig, ax = plt.subplots(1, 3, figsize=(17, 6.6), gridspec_kw={"width_ratios": [1.1, 1.1, 1.3]})
    u = a["unit_in_micrometers"]
    for axis, (name, curves) in zip(ax[:2], PLANS.items()):
        colors = plt.get_cmap("viridis")(np.linspace(0, 0.85, len(curves)))
        for c, (kind, d, units) in zip(colors, curves):
            axis.plot(DELTA, line(kind, TRUTH, d), color=c, lw=2.4, ls="-" if kind == "cloud" else "--", label=f"{'cloud' if kind == 'cloud' else 'point'} at {d * u:.1f} µm")
        axis.set_title(name, fontsize=14)
        axis.set_xlabel("detuning (widths of the line)")
        axis.legend(fontsize=11, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2)          # under the panel: at the upper right it crossed the tallest curve of each (his rule relayed on 3 December, no overlap in a figure)
    ax[0].set_ylabel("share excited")
    names = ["C", "size of the cloud", "jitter"]
    x = np.arange(3)
    for k, (name, color) in enumerate(zip(PLANS, ("#D55E00", "#0072B2"))):
        p = f[name]
        ax[2].bar(x + (k - 0.5) * 0.36, 100 * np.array(p["scatter"]), 0.34, color=color, label=f"{name}: scatter of {f['draws']} fits")
        if k == 1:          # the first-order bars of the poor plan are outside their range and are not shown as numbers
            ax[2].plot(x + (k - 0.5) * 0.36, 100 * np.array(a["plans"][name]["bars"]), "kD", ms=8, mfc="white", label="first-order bar")
        for i in range(3):
            top = 100 * (p["scatter"][i] if k == 0 else max(p["scatter"][i], a["plans"][name]["bars"][i]))
            ax[2].text(x[i] + (k - 0.5) * 0.36, top * 1.35, f"holds\n{100 * p['share_inside_1.96_bars'][i]:.0f}%", ha="center", fontsize=10.5)
    ax[2].set_yscale("log")
    ax[2].set_ylim(0.5, 20000)
    ax[2].set_xticks(x, names)
    ax[2].set_ylabel("uncertainty (percent of the truth)")
    ax[2].legend(fontsize=10.5, loc="upper left", framealpha=1.0)
    fig.tight_layout()
    fig.savefig(HERE / "probe_line.png", dpi=130)


if __name__ == "__main__":
    word = sys.argv[1] if len(sys.argv) > 1 else ""
    if word == "first":
        (HERE / "first.json").write_text(json.dumps(first(), indent=1) + "\n")
        print(json.dumps(first(), indent=1)[:1500])
    elif word == "fits":
        (HERE / "fits.json").write_text(json.dumps(fits(int(sys.argv[2]) if len(sys.argv) > 2 else 200), indent=1) + "\n")
        print((HERE / "fits.json").read_text())
    elif word == "figure":
        figure()
    elif word == "free":
        (HERE / "free.json").write_text(json.dumps(free_bars(), indent=1) + "\n")
        print((HERE / "free.json").read_text())
    elif word == "check":
        print(json.dumps(check(), indent=1))
    else:
        print(__doc__)
        sys.exit(1)
