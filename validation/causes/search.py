"""The search of `python -m twinfit turn` against the exact answer, on random problems with four to
eight proposed causes. docs/CAUSES.md quotes the counts.

    python validation/causes/search.py                    the counts, from the stored rows
    python validation/causes/search.py run KIND FROM TO   simulates the problems with these numbers and
                                                          stores the rows that are missing in
                                                          search.jsonl, 0.1 to 0.5 s each
    python validation/causes/search.py again KIND NUMBER  one problem again, beside its stored row
    python validation/causes/search.py thirteen FROM TO   the same problems with thirteen causes, for
                                                          each kind, in search_13.jsonl, 1 s each

A list of up to twelve causes has every set ranked. With thirteen the search is stepwise, and the
exact answer still takes a second.

A problem is a curve of 300 samples with independent normal noise. Each cause adds a random smooth
shape, and is present with a probability of 0.45, at 6 to 40 standard deviations of this noise. The
effect of a cause is

    linear       proportional to its size, which can be zero
    square       in half of the causes proportional to the square of the size
    above zero   proportional to a size whose bounds leave out zero, so that a cause can be left out
                 only as a whole
    canceling    linear, with three present causes that nearly cancel each other, and two absent ones
                 that together have nearly the shape of what the three leave
    correlated   linear, with a noise whose neighboring samples correlate at 0.5, which the curve
                 declares. The limit c is then three times as high

The exact answer is the smallest criterion B = chi square + m (ln N + 2) of all sets of m causes,
each fitted inside the bounds by a linear least-squares problem. For a square it is linear in the
square of the size. A cause is rightly called needed if no set without it comes as close to the best
one as the limit c, where up to two causes more than in the best set are not charged."""

import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import lsq_linear
from scipy.signal import lfilter

from twinfit.fit import fit
from twinfit.mechanisms import Mechanism
from twinfit.problem import Problem, Record
from twinfit.together import smallest_set

ROWS = Path(__file__).resolve().parent / "search.jsonl"
LONG, LONG_ROWS = 13, ROWS.with_name("search_13.jsonl")  # a list whose sets are not all ranked
KINDS = ("linear", "square", "above zero", "canceling", "correlated")
NOISE, SAMPLES = 0.1, 300
RHO = 0.5  # of neighboring samples in the problems of the last kind
PAYS = math.log(SAMPLES) + 2.0  # what the criterion charges for a cause
X = np.linspace(-1.0, 1.0, SAMPLES)


def cause(name: str, column: np.ndarray, square: bool, lower, upper, start: float) -> Mechanism:
    """A cause that adds its column times its size, or times the square of it."""

    def wrap(model, problem, n):
        def new(x, shared, own, design):
            size = shared[n] ** 2 if square else shared[n]
            return model(x, shared[:n], own, design) + size * column

        return new

    return Mechanism(name, "a shape", f"size of {name}", start, wrap, lower=lower, upper=upper)


def drawn(kind: str, number: int, causes: int | None = None) -> dict:
    """The causes of a problem and its curve. `causes`: their number, where it is not drawn."""
    seed = [1_000, KINDS.index(kind), number]
    rng = np.random.default_rng(seed if causes is None else [causes, *seed])
    count = int(rng.integers(5 if kind == "canceling" else 4, 9))
    count = causes or count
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
    noise = rng.normal(size=SAMPLES)
    if kind == "correlated":
        noise[0] /= math.sqrt(1.0 - RHO**2)
        noise = lfilter([math.sqrt(1.0 - RHO**2)], [1.0, -RHO], noise)
    curve = 2.0 + columns @ (amount * present) + NOISE * noise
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
            out[of] = chi2 + m * PAYS
    return out


def every_set(problem: dict) -> dict:
    """The same as `exact` for many causes, on the problem reduced to one sample for each cause. A set
    whose best sizes lie inside the bounds needs no search."""
    y = (problem["curve"] - problem["curve"].mean()) / NOISE
    A, square = problem["columns"] / NOISE, problem["square"]
    lower, upper = (np.where(square, problem[q] ** 2, problem[q]) for q in ("lower", "upper"))
    Q, T = np.linalg.qr(A)
    v = Q.T @ y
    beyond = float(y @ y - v @ v)  # what no cause can describe
    out = {(): float(y @ y)}
    for m in range(1, A.shape[1] + 1):
        for of in itertools.combinations(range(A.shape[1]), m):
            j = list(of)
            free = np.linalg.lstsq(T[:, j], v, rcond=None)[0]
            if np.all((free >= lower[j]) & (free <= upper[j])):
                left = T[:, j] @ free - v
                chi2 = float(left @ left)
            else:
                chi2 = 2.0 * lsq_linear(T[:, j], v, (lower[j], upper[j]), method="bvls").cost
            out[of] = beyond + chi2 + m * PAYS
    return out


def replaceable(all_sets: dict, found: tuple, named: list, limit: float) -> list:
    """The causes that are called needed although a set without them comes as close to the set that
    was found as the limit. `all_sets` is what `exact` gives."""
    near = {
        of: all_sets[of] - PAYS * min(max(len(of) - len(found), 0), 2) - all_sets[found]
        for of in all_sets
    }
    return [k for k in named if min(v for of, v in near.items() if k not in of) < limit - 0.05]


def solved(kind: str, number: int, causes: int | None = None) -> dict:
    """What the search answers and how it compares with the exact answer."""
    of = drawn(kind, number, causes)
    count = of["columns"].shape[1]
    first = Problem(
        [Record(X, of["curve"], NOISE, correlation=RHO if kind == "correlated" else 0.0)],
        lambda x, shared, own, design: own[0] + 0 * x,
        (),
        ("level",),
        [],
        lambda record: [float(np.mean(record.y))],
    )
    offered = [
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
    out = smallest_set(first, [], first, fit(first), offered)
    found = tuple(k for k, r in out["rows"].items() if r["state"] == "needed")
    named = [k for k, r in out["rows"].items() if r["called_needed"]]
    all_sets = exact(of) if causes is None else every_set(of)
    here = out["chi_square"] + len(found) * PAYS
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
        "replaceable": replaceable(all_sets, found, named, float(out["close"])),
    }


def rows(file: Path = ROWS) -> dict:
    """{(kind, number): the stored row}."""
    lines = file.read_text().splitlines() if file.is_file() else []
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
        "causes called needed that another set replaces": sum(len(r["replaceable"]) for r in of),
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
    elif asked[:1] == ["thirteen"] and len(asked) == 3:
        have = rows(LONG_ROWS)
        for number in range(int(asked[1]), int(asked[2])):
            for name in KINDS:
                if (name, number) not in have:
                    row = json.dumps(solved(name, number, LONG))
                    with LONG_ROWS.open("a") as out:
                        out.write(row + "\n")
    elif not asked:
        for file, words in ((ROWS, "four to eight causes"), (LONG_ROWS, "thirteen causes")):
            stored = list(rows(file).values())
            for name in (*KINDS, "all"):
                of = [r for r in stored if name in (r["kind"], "all")]
                told = ", ".join(f"{n} {k}" for k, n in counts(of).items())
                print(f"{words}, {name}: {told}")
    else:
        print(__doc__)
        sys.exit(1)
