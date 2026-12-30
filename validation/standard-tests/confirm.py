"""The package against seven checks of the same residuals, with the marks of README.md fixed before
any draw.

Seven conditions: four of `cases.py` (time of flight, trap loss, Ramsey, Rabi flopping), two of its
own (an oscillation whose frequency grows with the amplitude, a line whose width grows with the
pressure) and time of flight with noise correlated 0.4 between neighbors, each as a set of four
curves along a setting, a first model of a few lines, and an effect that the model leaves out, at
one size or absent. Each check's power is read at the level at which the check alarms on the
package's own share of the controls.

    python confirm.py pilot CASE KIND SEED          one draw, for instance: tof effect 6001, with
                                                    the package of this repository
    python confirm.py run CONDITION A B             draws A to B of a condition, for instance: "tof
                                                    effect" 6001 6010, kept in kept/
    python confirm.py table                         the table of the kept draws, confirm_again.json,
                                                    to set beside confirm.json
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
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True
import numpy as np  # noqa: E402
import cases as C  # noqa: E402

KEPT = HERE / "kept"
SETS = 30
N = {"control": 400, "effect": 300}
FIRST = 6001  # seeds that no earlier count used
# the cells of tof and loss at their half size leave 18.4 and 18.5 on the noiseless truth: the new
# cases are set to it, and no size was looked at
NONCENTRALITY = 18.0
RHO = 0.4  # the lag-one correlation of the noise of the colored case
SIZES = HERE / "confirm_sizes.json"


def mean_osc(t, s, size):
    """The dipole oscillation of a trapped cloud at four amplitudes: the frequency grows with the
    square of the amplitude, which the model leaves out."""
    f = 0.5 * (1.0 + 0.0012 * size * s**2)
    return 0.5 + 0.30 * np.cos(2 * np.pi * f * t) * np.exp(-t / 12.0)


def mean_width(x, s, size):
    """An absorption line at four pressures, whose width grows with the pressure, which the model
    leaves out."""
    w = 1.2 * (1.0 + 0.018 * size * s)
    return 0.05 + 0.50 / (1.0 + (2.0 * (x - 0.1) / w) ** 2)


MODEL_OSC = '''"""The first model: a damped oscillation of one shared frequency and one shared damping time, its amplitude, phase and level for each curve."""
import numpy as np

SHARED = ("frequency", "tau")
OWN = ("amplitude", "phase", "level")
START_SHARED = [0.50, 12.0]
BOUNDS_SHARED = ([0.40, 2.0], [0.62, 200.0])
CENTRE = "phase"
NAME = "a damped oscillation of one frequency"


def model(x, shared, own, design):
    return own[2] + own[0] * np.cos(2 * np.pi * shared[0] * x + own[1]) * np.exp(-x / shared[1])


def start_own(record):
    return [0.30, 0.0, 0.5]


def centre(shared, own, design):
    return 0.0
'''
MODEL_WIDTH = '''"""The first model: a Lorentzian line of one shared width, its center, height and floor for each curve."""
import numpy as np

SHARED = ("width",)
OWN = ("center", "height", "floor")
START_SHARED = [1.2]
BOUNDS_SHARED = ([0.1], [6.0])
CENTRE = "center"
NAME = "one line of a shared width"


def model(x, shared, own, design):
    return own[2] + own[1] / (1.0 + (2.0 * (x - own[0]) / shared[0]) ** 2)


def start_own(record):
    base = float(np.median(np.sort(record.y)[:15]))
    return [float(record.x[int(np.argmax(record.y))]), float(record.y.max() - base), base]


def centre(shared, own, design):
    return own[0]
'''
X_OSC, X_WIDTH = np.linspace(0.0, 10.0, 81), np.linspace(-4.0, 4.0, 81)
EXTRA = {
    "osc": {
        "words": "the dipole oscillation of a trapped cloud against the time, at four amplitudes",
        "x": X_OSC,
        "abscissa": ("time", "ms"),
        "value": ("position", "mm"),
        "covariate": ("amplitude", "a fraction", (1, 2, 4, 8)),
        "mean": mean_osc,
        "noise": ("value", 0.02),
        "place": None,
        "along": "amplitude",
    },
    "width": {
        "words": "an absorption line against the detuning, at four pressures",
        "x": X_WIDTH,
        "abscissa": ("detuning", "MHz"),
        "value": ("absorption", "a fraction"),
        "covariate": ("pressure", "mbar", (1, 2, 4, 8)),
        "mean": mean_width,
        "noise": ("value", 0.012),
        "place": None,
        "along": "pressure",
    },
}
C.CASES.update(EXTRA)
C.MODEL.update({"osc": MODEL_OSC, "width": MODEL_WIDTH})
# the conditions: the case that the curves are drawn from, and the correlation of the noise
KINDS = {
    "tof": ("tof", 0.0),
    "loss": ("loss", 0.0),
    "osc": ("osc", 0.0),
    "width": ("width", 0.0),
    "ramsey": ("ramsey", 0.0),
    "flop": ("flop", 0.0),
    "tof_colored": ("tof", RHO),
}


def size_of(name: str) -> float:
    return json.loads(SIZES.read_text())[KINDS[name][0]]


def ar1(rng, n: int, rho: float) -> np.ndarray:
    e = rng.normal(0.0, 1.0, n) * math.sqrt(1.0 - rho**2)
    out = np.empty(n)
    out[0] = rng.normal()
    for k in range(1, n):
        out[k] = rho * out[k - 1] + e[k]
    return out


def write(home: Path, name: str, effect: bool, seed: int) -> None:
    case, rho = KINDS[name]
    c = C.CASES[case]
    size = size_of(name) if effect else 0.0
    home.mkdir(parents=True)
    (home / "traces").mkdir()
    (home / "terms").mkdir()
    rng = np.random.default_rng([20261201, sorted(KINDS).index(name), int(effect), int(seed)])
    cov, unit, values = c["covariate"]
    txt = [
        "[problem]",
        f'name = "{case}"',
        f'what = "{c["words"]}"',
        f'abscissa = "{c["abscissa"][0]}"',
        f'abscissa_unit = "{c["abscissa"][1]}"',
        f'value = "{c["value"][0]}"',
        f'value_unit = "{c["value"][1]}"',
        "",
        f"[covariates.{cov}]",
        f'unit = "{unit}"',
        "",
    ]
    law, level = c["noise"]
    for v in values:
        m = np.asarray(c["mean"](c["x"], v, size), float)
        if law == "counts":
            y = rng.binomial(level, np.clip(m, 1e-5, 1 - 1e-5)) / level
        else:
            y = m + level * (ar1(rng, m.size, rho) if rho else rng.normal(0.0, 1.0, m.size))
        (home / "traces" / f"{v:g}.csv").write_text(
            f"{c['abscissa'][0]},{c['value'][0].replace(' ', '_')}\n"
            + "".join(f"{a:g},{b:.6f}\n" for a, b in zip(c["x"], y))
        )
        txt += [
            "[[trace]]",
            f'file = "traces/{v:g}.csv"',
            f'columns = ["{c["abscissa"][0]}", "{c["value"][0].replace(" ", "_")}"]',
            f"{cov} = {v:g}",
            "",
        ]
    txt += [
        "[noise]",
        'from = "model"' if law == "counts" else 'from = "value"',
        *([] if law == "counts" else [f"value = {level}"]),
        *(["correlated = true"] if rho else []),
        "",
        "[addenda]",
        'model = "model.py"',
        "",
    ]
    (home / "description.toml").write_text("\n".join(txt))
    body = C.MODEL[case]
    if law == "counts":
        body += (
            f"\n\ndef variance(mean, record, own):\n    p = np.clip(mean, 0.5 / {level}, "
            f"1.0 - 0.5 / {level})\n    return p * (1.0 - p) / {level}\n"
        )
    (home / "model.py").write_text(body)


def rivals(lin, result) -> dict:
    """The checks an analyst would make of the same residuals by hand, each as one number that grows
    with the misfit. The last three are plain scripts: the chi square of the residuals whitened by
    the lag-one correlation that they show, the chi square of the mean residual of each of six bins
    of the abscissa in each curve, and the largest trend of a bin's mean residual along the
    setting."""
    from twinfit import standard
    from scipy.stats import chi2

    recs = (
        [
            (np.asarray(r.x, float), np.asarray(res, float), r.design)
            for r, res in zip(lin.problem.records, lin.residual_curves())
        ]
        if hasattr(lin, "residual_curves")
        else None
    )
    out = {
        "runs": -standard.runs(lin)["level"],
        "bins": -standard.binned(lin)["level"],
        "neighbours": -standard.serial(lin)["level"],
        "chi square": -float(chi2.sf(result.chi2, result.dof)),
    }
    resid = [r for _, r in standard._in_order(lin)]
    r_all = np.concatenate(resid)
    rho = float(
        np.sum([np.sum(r[:-1] * r[1:]) for r in resid])
        / max(1e-12, np.sum([np.sum(r**2) for r in resid]))
    )
    rho = min(0.95, max(-0.95, rho))
    white = np.concatenate(
        [
            np.concatenate([[r[0]], (r[1:] - rho * r[:-1]) / math.sqrt(max(1e-6, 1 - rho**2))])
            for r in resid
        ]
    )
    out["prewhitened chi square"] = -float(
        chi2.sf(float(np.sum(white**2)), max(1, white.size - (r_all.size - result.dof)))
    )
    grid = []
    for r in resid:
        grid.append([float(b.mean() * math.sqrt(b.size)) for b in np.array_split(r, 6)])
    grid = np.array(grid)
    out["map chi square"] = -float(chi2.sf(float(np.sum(grid**2)), grid.size))
    s = np.arange(grid.shape[0], dtype=float)
    s = (s - s.mean()) / np.sqrt(np.sum((s - s.mean()) ** 2))
    out["trend along the setting"] = float(np.max(np.abs(s @ grid)))
    return out


def one(name: str, kind: str, seed: int) -> dict:
    import twinfit
    from contextlib import nullcontext
    from twinfit import loop
    import shots as S

    home = HERE / "work" / f"{name}_{kind}_{seed}"
    if home.exists():
        shutil.rmtree(home)
    case, rho = KINDS[name]
    law, level = C.CASES[case]["noise"]
    try:
        write(home, name, kind == "effect", seed)
        with S.reading(int(level)) if law == "counts" else nullcontext():
            loop.run(home, n=0, sets=SETS, report=True, workers=1)
        table = json.loads((home / "loop" / "model_0.json").read_text())
        made = loop.model_of(home)
        lin = twinfit.Linear(made[0], made[1])
        return {
            "rivals": rivals(lin, made[1]),
            "chi2": float(made[1].chi2),
            "dof": int(made[1].dof),
            "first": {
                q: table["where"]["first_of_each_question"].get(q)
                for q in ("where", "shape", "what", "changes along", "noise")
            },
            "beyond": [
                [a["question"], a["answer"]]
                for a in table["where"]["answers"]
                if a["beyond_the_twin"]
            ],
        }
    except (Exception, SystemExit) as why:  # noqa: BLE001
        return {"failed": f"{type(why).__name__}: {why}"[:500]}
    finally:
        if home.exists():
            shutil.rmtree(home)


CONDITIONS = {f"{n} {k}": N[k] for n in KINDS for k in N}


def path(condition: str, seed: int) -> Path:
    return KEPT / f"{condition.replace(' ', '_')}_{seed}.json"


def rows(condition: str) -> list:
    return [
        json.loads(path(condition, s).read_text())
        for s in range(FIRST, FIRST + CONDITIONS[condition])
        if path(condition, s).exists()
    ]


NAMES = (
    "chi square",
    "bins",
    "runs",
    "neighbours",
    "prewhitened chi square",
    "map chi square",
    "trend along the setting",
)


def arrays(rr: list) -> tuple:
    tw = np.array([float("failed" not in r and bool(r["beyond"])) for r in rr])
    st = np.array([[(-math.inf if "failed" in r else r["rivals"][n]) for n in NAMES] for r in rr])
    return tw, st


def power_at(ct, cs, et, es) -> tuple:
    fa = float(ct.mean())
    p = []
    for k in range(len(NAMES)):
        level = (
            float(np.quantile(cs[:, k], 1 - fa))
            if 0 < fa < 1
            else (math.inf if fa == 0 else -math.inf)
        )
        p.append(float((es[:, k] > level).mean()))
    return fa, float(et.mean()), p


def table() -> dict:
    out, rng = {}, np.random.default_rng(671)
    for name in KINDS:
        ctl, eff = rows(f"{name} control"), rows(f"{name} effect")
        if not ctl or not eff:
            continue
        ct, cs = arrays(ctl)
        et, es = arrays(eff)
        fa, tw, p = power_at(ct, cs, et, es)
        best = int(np.argmax(p))
        diff = tw - p[best]
        boots = []
        # the control's and the effect's draws resampled, the best rival chosen again in each: the
        # choice of the best is part of the uncertainty
        for _ in range(2000):
            i, j = rng.integers(0, len(ctl), len(ctl)), rng.integers(0, len(eff), len(eff))
            f2, t2, p2 = power_at(ct[i], cs[i], et[j], es[j])
            boots.append(t2 - max(p2))
        nominal = {
            n: float((cs[:, NAMES.index(n)] > -0.05).mean())
            for n in (
                "chi square",
                "bins",
                "runs",
                "neighbours",
                "prewhitened chi square",
                "map chi square",
            )
        }
        out[name] = {
            "controls": len(ctl),
            "effects": len(eff),
            "failed": sum("failed" in r for r in ctl + eff),
            "false_alarm_twinfit": fa,
            "power_twinfit": tw,
            "power_rivals": dict(zip(NAMES, p)),
            "best_rival": NAMES[best],
            "difference": diff,
            "interval": [float(v) for v in np.quantile(boots, [0.025, 0.975])],
            "false_alarm_of_each_check_at_nominal_5_percent": nominal,
            "names_the_setting": float(
                np.mean(
                    [
                        bool(r.get("first", {}).get("changes along"))
                        and f"along {C.CASES[KINDS[name][0]]['along']}"
                        in r["first"]["changes along"]
                        for r in eff
                        if "failed" not in r
                    ]
                )
            ),
            "marks": {},
        }
        lo = out[name]["interval"][0]
        out[name]["marks"] = {
            "difference_above_zero_with_its_lower_bound": bool(diff > 0 and lo > 0),
            "difference_at_least_10_points_with_its_lower_bound_above_zero": bool(
                diff >= 0.10 and lo > 0
            ),
            "package_false_alarm_between_2_and_12_percent": bool(0.02 <= fa <= 0.12),
        }
    return out


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    word = sys.argv[1]
    if word == "run":
        c, a, b = sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
        budget = (
            float(sys.argv[sys.argv.index("--for") + 1]) if "--for" in sys.argv else float("inf")
        )
        KEPT.mkdir(parents=True, exist_ok=True)
        (HERE / "work").mkdir(exist_ok=True)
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

        print(
            json.dumps(
                {
                    "done": made,
                    "seconds": seconds,
                    "rss": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                }
            )
        )
    elif word in ("progress", "table"):
        if word == "table":
            missing = {c: n - len(rows(c)) for c, n in CONDITIONS.items() if len(rows(c)) < n}
            if missing:
                raise SystemExit(
                    f"REFUSED: the draws kept in kept/ lack {sum(missing.values())} of "
                    f"{sum(CONDITIONS.values())}, so there is no table to make: make them with "
                    "`run`, or read confirm.json, the table of the whole count"
                )
            (HERE / "confirm_again.json").write_text(json.dumps(table(), indent=1) + "\n")
        print(json.dumps({c: len(rows(c)) for c in CONDITIONS}))
    elif word == "pilot":
        (HERE / "work").mkdir(exist_ok=True)
        name, kind, seed = sys.argv[2], sys.argv[3], int(sys.argv[4])
        t0 = time.time()
        r = one(name, kind, seed)
        print(
            name,
            kind,
            seed,
            round(time.time() - t0, 1),
            "s",
            r.get("failed")
            or {
                "chi2/dof": round(r["chi2"] / r["dof"], 2),
                "first": r["first"]["where"],
                "along": r["first"]["changes along"],
                "n_beyond": len(r["beyond"]),
                "rivals": {k: round(v, 3) for k, v in r["rivals"].items()},
            },
            flush=True,
        )
