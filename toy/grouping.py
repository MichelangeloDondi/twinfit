"""The count of the opt-in grouping reading of 0.2.0: a covariate that the description marks `group = true` is read even
where it takes two values, as a series of recordings, a date or a species. Each draw builds twelve curves, a Lorentzian
line of half width 0.5 shared by the curves, each of its own height near 1, on 200 samples from -3 to 3, with white
noise of 0.005 whose law is given to the package, and a power, the curve's index, and a series, 0 or 1 in turn, marked
`group = true`. The curves of series 1 carry a Gaussian bump at the line centre of standard deviation 0.1, of the height
that the condition names. The model is the Lorentzian alone, and `twinfit.where.where` reads the residuals against a
twin of 30 sets.

| condition | the bump's height | seeds |
|---|---|---|
| G | 1/30, 6.7 times the noise at its peak | 801 to 830 |
| Z | none: the model is right | 901 to 930 |
| H3, H2, H1 | 3, 2 and 1 times the noise | 1001 to 1030, 1101 to 1130, 1201 to 1230 |

A draw is named where the report's first answer to the question along which setting the misfit changes names the
series and stands beyond its twin. Its pass marks, G at least 24 of 30 and Z at most 5 of 30, and the harder twins read
with no mark, were each committed before their draws. The kept rows are `toy/grouping.json`.

    python toy/grouping.py draw CONDITION SEED     one draw, as JSON
    python toy/grouping.py --check SEED ...        each named draw made again and compared with its kept row
    python toy/grouping.py count                   every draw made again, about 80 minutes of one core, toy/grouping.json written
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TABLE = ROOT / "toy" / "grouping.json"
NOISE = 0.005
CONDITIONS = {"G": (1.0 / 30.0, range(801, 831)), "Z": (0.0, range(901, 931)),
              "H3": (3 * NOISE, range(1001, 1031)), "H2": (2 * NOISE, range(1101, 1131)), "H1": (1 * NOISE, range(1201, 1231))}


def draw(condition: str, seed: int) -> dict:
    """One draw of a condition, read with the series marked as a grouping."""
    sys.path.insert(0, str(ROOT))
    import numpy as np
    from twinfit import groups, where
    from twinfit.fit import fit
    from twinfit.problem import Problem, Record
    bump = CONDITIONS[condition][0]
    rng = np.random.default_rng(seed)
    x = np.linspace(-3.0, 3.0, 200)
    recs = []
    for k in range(12):
        series = k % 2
        height = 1.0 + 0.05 * rng.standard_normal()
        y = height / (1.0 + (x / 0.5) ** 2) + (bump * np.exp(-x ** 2 / (2 * 0.1 ** 2)) if (series and bump) else 0.0) + rng.normal(0.0, NOISE, x.size)
        recs.append(Record(x, y, np.full(x.size, NOISE), {"power": float(k), "series": float(series), "__groups__": ("series",)}, name=f"r{k}"))
    problem = Problem(recs, lambda x, shared, own, design: own[0] / (1.0 + (x / shared[0]) ** 2), ["width"], ["height"], [0.5], [[1.0]] * 12)
    with groups.reading(("series",)):          # the grouping reading, opt in, as a description that marks the series `group = true` asks it
        report = where.where(problem, fit(problem), sets=30, seed=seed)
    answers = report["answers"]
    first = report["first_of_each_question"].get("changes along")
    return {"condition": condition, "seed": seed, "first_along": first,
            "named": bool(first and first.endswith(" along series") and any(a["beyond_the_twin"] for a in answers if a["question"] == "changes along" and a["answer"] == first)),
            "series_beyond": any(a["beyond_the_twin"] and a["question"] == "changes along" and a["answer"].endswith(" along series") for a in answers)}


def one(condition: str, seed: int) -> dict:
    got = subprocess.run([sys.executable, "-I", __file__, "draw", condition, str(seed)], capture_output=True, text=True, cwd=str(ROOT))
    if got.returncode != 0:
        raise SystemExit(f"draw {condition} {seed} failed: {got.stderr[-600:]}")
    return json.loads(got.stdout.strip().splitlines()[-1])


def tally(rows: list) -> dict:
    out = {}
    for c in CONDITIONS:
        mine = [r for r in rows if r["condition"] == c]
        out[c] = {"draws": len(mine), "named": sum(r["named"] for r in mine), "series_beyond": sum(r["series_beyond"] for r in mine)}
    return out


if __name__ == "__main__":
    word = sys.argv[1] if len(sys.argv) > 1 else ""
    if word == "draw":
        print(json.dumps(draw(sys.argv[2], int(sys.argv[3]))))
    elif word == "--check":
        kept = {(r["condition"], r["seed"]): r for r in json.loads(TABLE.read_text())["rows"]}
        wrong = []
        for seed in map(int, sys.argv[2:]):
            condition = next(c for c, (_, seeds) in CONDITIONS.items() if seed in seeds)
            again = one(condition, seed)
            if again != kept[(condition, seed)]:
                wrong.append((condition, seed, again, kept[(condition, seed)]))
        print("each draw made again is its kept row" if not wrong else f"{len(wrong)} draws differ from their kept rows: {wrong}")
        sys.exit(1 if wrong else 0)
    elif word == "count":
        rows = [one(c, s) for c, (_, seeds) in CONDITIONS.items() for s in seeds]
        TABLE.write_text(json.dumps({"rows": rows, "tally": tally(rows)}, indent=1) + "\n")
        print(json.dumps(tally(rows)))
    else:
        raise SystemExit(__doc__)
