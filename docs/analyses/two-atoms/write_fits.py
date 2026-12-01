"""Writes fits.csv, the fit of the first model on each draw kept in kept/: the fitted log C6 and the width with their bars, the chi square and its degrees of freedom, and whether the fit of C6 ended at its bound, where it has no bar. The page's figure reads it. No number is typed.

    python write_fits.py
"""
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
rows = []
for p in sorted((HERE / "kept").glob("*.json")):
    r = json.loads(p.read_text())
    if "failed" in r:
        continue
    name, kind, seed = p.stem.split("_")
    rows.append({"condition": name, "kind": kind, "seed": int(seed), "log_C6_MHz_um6": r["shared"][0], "log_C6_bar": r["bars"][0], "width_MHz": r["shared"][1], "width_bar_MHz": r["bars"][1], "chi2": r["chi2"], "dof": r["dof"], "C6_at_bound": int(0 in r["at_bound"])})
with open(HERE / "fits.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print(len(rows), "fits written")
