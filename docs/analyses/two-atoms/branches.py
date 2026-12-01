"""A published pair of Rydberg states whose pair energy has two branches, fitted with a model that holds one: the example that the package runs on a case out of the literature, with the marks of MARKS.md fixed before any draw.

One probe atom and one partner in the same isotropic Gaussian cloud, the line of the probe against the detuning at four sizes of the cloud. The pair's shift is C6 / R^6 +- C3 g(theta) / R^3, with the two constants published for the pair of states 92S1/2 and 91P3/2 of rubidium at theta = 0 (C6/h = 6310 GHz um^6, C3/h = 23.6 GHz um^3, arXiv:2105.11050, Fig. S6), the exchange's angular factor g = |3 cos^2 theta - 1| / 2 and the C6 taken the same at every angle, an assumption. The first model holds the C6 branch alone. The statistics and the draws are those of `../checks/confirm.py`, which this program reads.

    python branches.py pilot NAME KIND SEED          one draw, for instance: triple effect 7001
    python branches.py run CONDITION A B             draws A to B of a condition, for instance: "triple effect" 7001 7010, kept in kept/
    python branches.py table                         the table of a whole count, branches_again.json
"""
import hashlib
import json
import math
import os
import shutil
import sys
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
HERE = Path(__file__).resolve().parent
CHECKS = HERE.parent / "checks"
sys.path.insert(0, str(CHECKS))
sys.dont_write_bytecode = True
import numpy as np  # noqa: E402
from scipy.special import erf  # noqa: E402
from functools import lru_cache  # noqa: E402
import cases as C  # noqa: E402
import confirm as K  # noqa: E402

KEPT, WORK, SIZES, FIRST_JSON = HERE / "kept", HERE / "work", HERE / "branches_sizes.json", HERE / "first.json"
SETS = 30
N = {"control": 120, "effect": 100}
FIRST = 7001          # seeds that no earlier count used
NONCENTRALITY = {"marginal": 18.0, "triple": 54.0}          # the noiseless misfit of the first model at the shots of a condition
C6_MHZ, C3_MHZ = 6310.0e3, 23.6e3          # MHz um^6 and MHz um^3
WIDTH, AMP, OFF = 1.0, 0.45, 0.03          # the full width of the probe's line in MHz, its height and its floor: assumptions
CLOUDS = (6, 8, 12, 16)          # um, the rms of the cloud in each direction
NR = 1500          # the bins of the distance of the generator. The first model uses its own 80 of equal probability
X = np.linspace(-15.0, 15.0, 61)          # MHz


def cdf(r, s):
    """The share of pairs of one Gaussian cloud of rms `s` in each direction that are closer than `r`: the density is R^2 exp(-R^2 / (4 s^2))."""
    t = r / (2.0 * s)
    return erf(t) - 2.0 / np.sqrt(np.pi) * t * np.exp(-t ** 2)


def lines(x, s, c6, c3, w, nr=NR, rmin=2.0):
    """The mean of the Lorentzian of full width `w` over the distances, each bin of the distance integrated over the shift that it spans, for the branches C6 / R^6 +- C3 / R^3 in equal parts (one branch where C3 is zero)."""
    edges = np.linspace(rmin, 12.0 * s, nr + 1)
    p = np.diff(cdf(edges, s))
    p = p / p.sum()
    out = np.zeros_like(x, float)
    for sign in ((1.0, -1.0) if c3 else (0.0,)):
        v = c6 / edges ** 6 + sign * c3 / edges ** 3
        a, d = v[:-1], np.where(np.diff(v) == 0.0, 1e-30, np.diff(v))
        sg = np.sign(d)
        u, u2 = 2.0 * (x[:, None] - a[None, :]) / w, 2.0 * (x[:, None] - (a + d)[None, :]) / w
        g = 0.5 * w / d[None, :] * np.arctan2((u - u2) * sg[None, :], 1.0 + u * u2) * sg[None, :]          # the mean of the Lorentzian over the shift that the bin spans, in a form with no switch
        out += (p[None, :] * g).sum(axis=1) * (0.5 if c3 else 1.0)
    return out


ANGLES, ANGLE_W = np.polynomial.legendre.leggauss(16)
COSINES, WEIGHTS = 0.5 * (ANGLES + 1.0), 0.5 * ANGLE_W          # the cosine of the angle of the pair with the axis of quantization, uniform from 0 to 1: an isotropic cloud
FACTORS = np.abs(3.0 * COSINES ** 2 - 1.0) / 2.0          # the exchange over its value at theta = 0, as 1 at theta = 0, zero at the magic angle and 1/2 at theta = 90 degrees. The C6 is taken the same at every angle


@lru_cache(maxsize=None)
def noiseless_curve(s, size):
    """The noiseless curve of a cloud: the exchange at `size` of its published strength, averaged over the direction of the pair. Kept once made."""
    out = np.zeros(X.size)
    for f, wt in zip(FACTORS, WEIGHTS):
        out += wt * lines(X, float(s), C6_MHZ, size * C3_MHZ * f, WIDTH)
    return OFF + AMP * out


def mean_branch(x, s, size):
    """`size` is the strength of the exchange branch over its published value: 1 is the published pair, 0 has none. The curve is the one at the abscissa X of the plan, which every draw shares."""
    if np.asarray(x).size != X.size or not np.allclose(x, X):
        raise ValueError("the curves are made at the abscissa of the plan")
    return noiseless_curve(float(s), float(size)).copy()


MODEL_BRANCH = '''"""The first model: the line of a probe beside one partner in the same Gaussian cloud, the shift C6 / R^6 with one shared coefficient, one shared width and one shared center, and a height and a floor for each curve."""
import numpy as np
from scipy.special import erf

SHARED = ("log_C6", "width", "center")
OWN = ("height", "floor")
START_SHARED = [np.log(6310.0e3), 1.0, 0.0]
BOUNDS_SHARED = ([np.log(1.0e3), 0.1, -10.0], [np.log(1.0e9), 8.0, 10.0])
NAME = "a shift of C6 over R^6"


def cdf(r, s):
    t = r / (2.0 * s)
    return erf(t) - 2.0 / np.sqrt(np.pi) * t * np.exp(-t ** 2)


KEPT = {}


def grid_of(s, n=80):
    """For the rms `s` of the cloud: the edges of `n` bins of equal probability of the distance, to the power of minus six, and the bins' probabilities, by inverting the distribution on a fine grid. Kept once made."""
    if s not in KEPT:
        r = np.linspace(2.0, 12.0 * s, 20001)
        c = cdf(r, s)
        edges = np.interp(np.linspace(c[0], c[-1], n + 1), c, r)
        p = np.diff(cdf(edges, s))
        KEPT[s] = (edges ** -6.0, p / p.sum())
    return KEPT[s]


def model(x, shared, own, design):
    w = shared[1]
    inverse, p = grid_of(design["cloud"])
    v = np.exp(min(max(shared[0], 5.0), 21.0)) * inverse          # a search that leaves the bounds is asked of a finite shift
    span = 2.0 * np.diff(v) / w          # the width of the bin in half widths, negative: the shift falls with the distance
    u = 2.0 * (np.asarray(x, float)[:, None] - shared[2] - v[None, :-1]) / w
    g = np.arctan2(span[None, :], 1.0 + u * (u - span[None, :])) / span[None, :]
    return own[1] + own[0] * (g @ p)


def start_own(record):
    base = float(np.median(np.sort(record.y)[:15]))
    return [float(record.y.max() - base), base]
'''


def add_case(name, shots):
    C.CASES[name] = {"words": "the line of a probe beside one excited partner in the same cloud against the detuning, at four sizes of the cloud", "x": X, "abscissa": ("detuning", "MHz"), "value": ("excitation", "a fraction"), "covariate": ("cloud", "um", CLOUDS), "mean": mean_branch, "noise": ("counts", shots), "place": None, "along": "cloud"}
    C.MODEL[name] = MODEL_BRANCH


KINDS = {"marginal": ("branch", 0.0), "triple": ("branch3", 0.0)}


def shots_of(name):
    return int(json.loads(SIZES.read_text())["shots"][name])


K.KEPT, K.KINDS, K.FIRST, K.N, K.SIZES, K.SETS = KEPT, KINDS, FIRST, N, SIZES, SETS          # the statistics and the draws of confirm.py, with this plan's numbers
K.CONDITIONS = {f"{n} {k}": N[k] for n in KINDS for k in N}
K.size_of = lambda name: 1.0
K.HERE = HERE


def ready():
    for name in KINDS:
        add_case(KINDS[name][0], shots_of(name))


def one(name, kind, seed):
    """confirm.py's reading of one draw, and the fitted C6 with its bar beside: the first model fits the curves and returns a wrong number, and how often it does so is the reading of this example that the chi square alone cannot give."""
    import twinfit
    from twinfit import loop
    import shots as S
    home = WORK / f"{name}_{kind}_{seed}"
    if home.exists():
        shutil.rmtree(home)
    case = KINDS[name][0]
    level = C.CASES[case]["noise"][1]
    try:
        K.write(home, name, kind == "effect", seed)
        with S.reading(int(level)):
            loop.run(home, n=0, sets=SETS, report=True, workers=1)
        table = json.loads((home / "loop" / "model_0.json").read_text())
        made = loop.model_of(home)
        lin = twinfit.Linear(made[0], made[1])
        f = made[1]
        return {"rivals": K.rivals(lin, f), "chi2": float(f.chi2), "dof": int(f.dof), "shared": [float(v) for v in f.shared], "bars": [float(v) for v in np.sqrt(np.diag(f.cov))], "at_bound": list(f.at_bound),
                "first": {q: table["where"]["first_of_each_question"].get(q) for q in ("where", "shape", "what", "changes along", "noise")},
                "beyond": [[a["question"], a["answer"]] for a in table["where"]["answers"] if a["beyond_the_twin"]]}
    except (Exception, SystemExit) as why:          # noqa: BLE001
        return {"failed": f"{type(why).__name__}: {why}"[:500]}
    finally:
        if home.exists():
            shutil.rmtree(home)


def path(condition, seed):
    return K.path(condition, seed)


def extra(rr, truth_log):
    """The share of draws whose fitted log C6 is beyond three of its bars from the planted one, the share with the chi square accepted at 5 percent, and the share with both: an accepted chi square and a wrong coefficient."""
    from scipy.stats import chi2
    ok = [r for r in rr if "failed" not in r]
    wrong = np.array([abs(r["shared"][0] - truth_log) > 3.0 * r["bars"][0] for r in ok])
    accepted = np.array([chi2.sf(r["chi2"], r["dof"]) > 0.05 for r in ok])
    return {"draws": len(ok), "wrong_C6": float(wrong.mean()), "chi_square_accepted": float(accepted.mean()), "both": float((wrong & accepted).mean()), "fitted_C6_GHz_um6_median": float(np.exp(np.median([r["shared"][0] for r in ok])) / 1e3), "width_median_MHz": float(np.median([r["shared"][1] for r in ok]))}


def table() -> dict:
    out = {"shots": json.loads(SIZES.read_text())["shots"], "statistics": K.table()}
    truth = math.log(C6_MHZ)
    for name in KINDS:
        for kind in N:
            rr = K.rows(f"{name} {kind}")
            if rr:
                out.setdefault("coefficient", {})[f"{name} {kind}"] = extra(rr, truth)
    return out


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    word = sys.argv[1]
    if word == "run":
        ready()
        c, a, b = sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
        budget = float(sys.argv[sys.argv.index("--for") + 1]) if "--for" in sys.argv else float("inf")
        KEPT.mkdir(parents=True, exist_ok=True)
        WORK.mkdir(exist_ok=True)
        began, made, seconds = time.time(), [], []
        name, kind = c.split()
        for s in range(a, b + 1):
            if path(c, s).exists():
                continue
            t0 = time.time()
            path(c, s).write_text(json.dumps(one(name, kind, s)) + "\n")
            made.append(s)
            seconds.append(round(time.time() - t0, 1))
            if time.time() - began > budget:
                break
        import resource
        print(json.dumps({"done": made, "seconds": seconds, "rss": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}))
    elif word in ("progress", "table"):
        ready()
        if word == "table":
            missing = {c: n - len(K.rows(c)) for c, n in K.CONDITIONS.items() if len(K.rows(c)) < n}
            if missing:
                raise SystemExit(f"REFUSED: the draws kept in kept/ lack {sum(missing.values())} of {sum(K.CONDITIONS.values())}: make them with `run`, or read branches.json, the table of the whole count")
            (HERE / "branches_again.json").write_text(json.dumps(table(), indent=1) + "\n")
        print(json.dumps({c: len(K.rows(c)) for c in K.CONDITIONS}))
    elif word == "pilot":
        ready()
        WORK.mkdir(exist_ok=True)
        name, kind, seed = sys.argv[2], sys.argv[3], int(sys.argv[4])
        t0 = time.time()
        r = one(name, kind, seed)
        print(name, kind, seed, round(time.time() - t0, 1), "s", r.get("failed") or {"chi2/dof": round(r["chi2"] / r["dof"], 2), "C6": round(math.exp(r["shared"][0]) / 1e3), "bar": round(r["bars"][0], 3), "width": round(r["shared"][1], 2), "first": r["first"]["where"], "along": r["first"]["changes along"], "n_beyond": len(r["beyond"]), "rivals": {k: round(v, 3) for k, v in r["rivals"].items()}}, flush=True)
