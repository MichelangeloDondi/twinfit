"""The search of `python -m twinfit turn` against the exact answer, on random problems with four to
eight proposed causes. docs/CAUSES.md quotes the counts.

    python validation/causes/search.py                    the counts, from the stored rows
    python validation/causes/search.py run KIND FROM TO   simulates the problems with these numbers and
                                                          stores the rows that are missing in
                                                          search.jsonl, 0.1 to 0.5 s each
    python validation/causes/search.py again KIND NUMBER  one problem again, beside its stored row

A problem is a curve of 300 samples with independent normal noise. Each cause adds a random smooth
shape, and is present with a probability of 0.45, at 6 to 40 standard deviations. The effect of a
cause is

    linear       proportional to its size, which can be zero
    square       in half of the causes proportional to the square of the size
    above zero   proportional to a size whose bounds leave out zero, so that a cause can be left out
                 only as a whole
    canceling    linear, with three present causes that nearly cancel each other, and two absent ones
                 that together have nearly the shape of what the three leave

The exact answer is the smallest criterion B = chi square + m (ln N + 2) of all sets of m causes,
each fitted inside the bounds by a linear least-squares problem. For a square it is linear in the
square of the size."""

import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import lsq_linear

from twinfit.fit import fit
from twinfit.mechanisms import Mechanism
from twinfit.problem import Problem, Record
from twinfit.together import smallest_set

ROWS = Path(__file__).resolve().parent / "search.jsonl"
KINDS = ("linear", "square", "above zero", "canceling")
NOISE, SAMPLES = 0.1, 300
X = np.linspace(-1.0, 1.0, SAMPLES)


def cause(name: str, column: np.ndarray, square: bool, lower, upper, start: float) -> Mechanism:
    """A cause that adds its column times its size, or times the square of it."""

    def wrap(model, problem, n):
        def new(x, shared, own, design):
            size = shared[n] ** 2 if square else shared[n]
            return model(x, shared[:n], own, design) + size * column

        return new

    return Mechanism(name, "a shape", f"size of {name}", start, wrap, lower=lower, upper=upper)


def drawn(kind: str, number: int) -> dict:
    """The causes of a problem and its curve."""
    rng = np.random.default_rng([1_000, KINDS.index(kind), number])
    count = int(rng.integers(5 if kind == "canceling" else 4, 9))
    columns = np.zeros((SAMPLES, count))
    for k in range(count):
        for _ in range(3):
            width, center = rng.uniform(0.08, 0.6), rng.uniform(-1.0, 1.0)
            columns[:, k] += rng.normal() * np.exp(-0.5 * ((X - center) / width) ** 2)
    columns -= columns.mean(axis=0)
    columns /= np.linalg.norm(columns, axis=0)
    square = rng.random(count) < 0.5 if kind == "square" else np.zeros(count, dtype=bool)
    present = rng.random(count) < 0.45
    amount = NOISE * np.exp(rng.uniform(math.log(6.0), math.log(40.0), count))
    if kind == "canceling":
        shape = np.linalg.qr(columns)[0]
        columns[:, :2] = shape[:, :2]
        columns[:, 2] = 0.3 * shape[:, 2] - 0.7 * (shape[:, 0] + shape[:, 1])
        columns[:, 3] = 0.8 * shape[:, 2] + 0.5 * shape[:, 3]
        columns[:, 4] = 0.8 * shape[:, 2] - 0.5 * shape[:, 3] + rng.uniform(0.3, 0.8) * shape[:, 4]
        columns /= np.linalg.norm(columns, axis=0)
        present = np.arange(count) < 3
        amount[:2] = NOISE * rng.uniform(25.0, 40.0)
        amount[2] = amount[0] * math.sqrt(0.3**2 + 2.0 * 0.7**2) / 0.7
        order = rng.permutation(count)
        columns, present, amount = columns[:, order], present[order], amount[order]
    size = np.where(square, np.sqrt(amount), amount)
    lower = size * rng.uniform(0.2, 0.9, count) if kind == "above zero" else np.zeros(count)
    upper = size * rng.uniform(1.2, 6.0, count)
    curve = 2.0 + columns @ (amount * present) + NOISE * rng.normal(size=SAMPLES)
    return {
        "columns": columns,
        "square": square,
        "present": present,
        "lower": lower,
        "upper": upper,
        "start": np.sqrt(np.maximum(lower, 0.3 * size) * upper),
        "curve": curve,
    }


def exact(problem: dict) -> dict:
    """{a set of causes: its criterion}, every set fitted inside the bounds."""
    y = (problem["curve"] - problem["curve"].mean()) / NOISE
    A, square = problem["columns"] / NOISE, problem["square"]
    lower, upper = (np.where(square, problem[q] ** 2, problem[q]) for q in ("lower", "upper"))
    out = {}
    for m in range(A.shape[1] + 1):
        for of in itertools.combinations(range(A.shape[1]), m):
            chi2 = (
                2.0 * lsq_linear(A[:, of], y, (lower[list(of)], upper[list(of)])).cost
                if of
                else float(y @ y)
            )
            out[of] = chi2 + m * (math.log(SAMPLES) + 2.0)
    return out


def solved(kind: str, number: int) -> dict:
    """What the search answers and how it compares with the exact answer."""
    of = drawn(kind, number)
    count = of["columns"].shape[1]
    first = Problem(
        [Record(X, of["curve"], NOISE)],
        lambda x, shared, own, design: own[0] + 0 * x,
        (),
        ("level",),
        [],
        lambda record: [float(np.mean(record.y))],
    )
    causes = [
        (
            k,
            cause(
                f"cause {k}",
                of["columns"][:, k],
                bool(of["square"][k]),
                float(of["lower"][k]),
                float(of["upper"][k]),
                float(of["start"][k]),
            ),
        )
        for k in range(count)
    ]
    out = smallest_set(first, [], first, fit(first), causes)
    found = tuple(k for k, r in out["rows"].items() if r["state"] == "needed")
    named = [k for k, r in out["rows"].items() if r["called_needed"]]
    all_sets = exact(of)
    here = out["chi_square"] + len(found) * (math.log(SAMPLES) + 2.0)
    return {
        "kind": kind,
        "number": number,
        "causes": count,
        "present": [int(k) for k in np.flatnonzero(of["present"])],
        "found": [int(k) for k in found],
        "best": [int(k) for k in min(all_sets, key=all_sets.get)],
        "above the best": round(max(here - min(all_sets.values()), 0.0), 2),
        "limit": round(float(out["close"]), 2),
        "called needed": [int(k) for k in named],
    }


def rows() -> dict:
    """{(kind, number): the stored row}."""
    lines = ROWS.read_text().splitlines() if ROWS.is_file() else []
    return {(r["kind"], r["number"]): r for r in map(json.loads, lines)}


def counts(of: list) -> dict:
    """The counts over some rows. A set counts as the best where its criterion is within 0.05 of it."""
    present = sum(len(r["present"]) for r in of)
    absent = sum(r["causes"] - len(r["present"]) for r in of)
    return {
        "problems": len(of),
        "the best set found": sum(r["above the best"] <= 0.05 for r in of),
        "further above it than the limit": sum(r["above the best"] > r["limit"] for r in of),
        "present causes": present,
        "present causes called needed": sum(
            len(set(r["called needed"]) & set(r["present"])) for r in of
        ),
        "absent causes": absent,
        "problems with an absent cause called needed": sum(
            bool(set(r["called needed"]) - set(r["present"])) for r in of
        ),
    }


if __name__ == "__main__":
    asked = sys.argv[1:]
    if asked[:1] == ["run"] and len(asked) == 4:
        have = rows()
        for number in range(int(asked[2]), int(asked[3])):
            if (asked[1], number) not in have:
                row = json.dumps(solved(asked[1], number))
                with ROWS.open("a") as out:
                    out.write(row + "\n")
    elif asked[:1] == ["again"] and len(asked) == 3:
        made, kept = solved(asked[1], int(asked[2])), rows()[(asked[1], int(asked[2]))]
        print(json.dumps(made))
        print("the stored row" if made == kept else f"NOT the stored row: {json.dumps(kept)}")
        sys.exit(0 if made == kept else 1)
    elif not asked:
        stored = list(rows().values())
        for name in (*KINDS, "all"):
            of = [r for r in stored if name in (r["kind"], "all")]
            print(f"{name}: " + ", ".join(f"{n} {k}" for k, n in counts(of).items()))
    else:
        print(__doc__)
        sys.exit(1)
