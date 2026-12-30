"""The counts of docs/CAUSES.md again, from the answer of Twinfit for each simulated spectrum in
answers.json.

    python validation/causes/count.py            prints the counts, and says whether they are those
                                                 of the figure
    python validation/causes/count.py --write    writes them for the figure,
                                                 docs/figures/causes_tests.json

In answers.json E1 to E12 are the effects of the atoms and of the light, and F1 to F8 the faults of
the apparatus, which no spectrum holds. In a recording under one condition three of the effects add
to one linewidth, which is W there. A row gives what the spectrum holds, how many standard
deviations each effect leaves in it when it is left out (6 or more), and the answer of Twinfit."""

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIGURE = HERE.parents[1] / "docs" / "figures" / "causes_tests.json"


def counted(rows: list) -> dict:
    """With every cause on the list, the effects that the spectra show and how they are named. With
    one left off, what the program says of the fit."""
    on, off, faint, warned = {}, {}, {}, {}
    joint = {"fits": 0, "absent effect named": 0}
    for r in rows:
        noise, there = f"{r['noise']:g}", set(r["in the spectrum"])
        here = there | set(r["in the spectrum at 1%"])
        absent = any(k not in here for k in r["named alone"]) or any(
            not here & set(group) for group in r["one of"]
        )
        if r["left off the list"] is None:
            if r["recordings"] != "one spectrum":
                joint["fits"] += 1
                joint["absent effect named"] += absent
                continue
            c = on.setdefault(
                noise,
                {
                    "spectra": 0,
                    "effects that the spectrum shows": 0,
                    "named alone": 0,
                    "one of a group": 0,
                    "absent effect named": 0,
                },
            )
            shown = [k for k in r["standard deviations that it leaves"]]
            alone = [k for k in shown if k in r["named alone"]]
            c["spectra"] += 1
            c["effects that the spectrum shows"] += len(shown)
            c["named alone"] += len(alone)
            c["one of a group"] += sum(
                any(k in group for group in r["one of"]) for k in shown if k not in alone
            )
            c["absent effect named"] += absent
            continue
        c = off.setdefault(r["recordings"], {}).setdefault(
            noise,
            {
                "fits": 0,
                "says that an effect is missing": 0,
                "names a wrong effect": 0,
                "neither": 0,
            },
        )
        right = there - {r["left off the list"]}
        wrong = any(k not in right for k in r["named alone"]) or any(
            not right & set(group) for group in r["one of"]
        )
        if wrong and not r["says that an effect is missing"]:
            # a name counts as wrong also where the effect is there at 1% of its size
            faint[r["recordings"]] = faint.get(r["recordings"], 0) + (not absent)
        if "a warning on the sums of neighboring residuals" in r:
            w = warned.setdefault(r["recordings"], {}).setdefault(
                noise, {"wrong names": 0, "with a warning": 0, "warnings without a wrong name": 0}
            )
            warns, wrong_name = (
                r["a warning on the sums of neighboring residuals"],
                wrong and not r["says that an effect is missing"],
            )
            w["wrong names"] += wrong_name
            w["with a warning"] += wrong_name and warns
            w["warnings without a wrong name"] += warns and not wrong_name
        c["fits"] += 1
        c[
            "says that an effect is missing"
            if r["says that an effect is missing"]
            else "names a wrong effect"
            if wrong
            else "neither"
        ] += 1
    return {
        "on the list": on,
        "joint fits, on the list": joint,
        "off the list": off,
        "wrong names of an effect at 1%": faint,
        "the sums of neighboring residuals": warned,
    }


if __name__ == "__main__":
    held, got = (
        json.loads(FIGURE.read_text()),
        counted(json.loads((HERE / "answers.json").read_text())),
    )
    if "--write" in sys.argv:
        FIGURE.write_text(json.dumps({"what": held["what"], **got}, indent=1) + "\n")
    total = {
        k: sum(c[k] for c in got["on the list"].values())
        for k in next(iter(got["on the list"].values()))
    }
    print("every cause on the list:", ", ".join(f"{v} {k}" for k, v in total.items()))
    print(
        "the same, joint fits:",
        ", ".join(f"{v} {k}" for k, v in got["joint fits, on the list"].items()),
    )
    for name, n in got["wrong names of an effect at 1%"].items():
        print(
            f"one cause left off, {name}: {n} of the wrong names are of an effect at 1% of its size"
        )
    for name, by_noise in got["off the list"].items():
        for noise, c in by_noise.items():
            print(
                f"one cause left off, {name}, {100 * float(noise):g}% of the noise:",
                ", ".join(f"{v} {k}" for k, v in c.items()),
            )
    for name, by_noise in got["the sums of neighboring residuals"].items():
        for noise, c in by_noise.items():
            print(
                f"one cause left off, {name}, {100 * float(noise):g}% of the noise:",
                ", ".join(f"{v} {k}" for k, v in c.items()),
            )
    same = all(got[k] == held.get(k) for k in got)
    print(
        "the counts are those of the figure" if same else "THE COUNTS ARE NOT THOSE OF THE FIGURE"
    )
    sys.exit(0 if same or "--write" in sys.argv else 1)
