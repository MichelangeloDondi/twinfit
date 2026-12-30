"""How often Twinfit names an absent cause where neighboring samples share their noise and the fit
takes them for independent. docs/CAUSES.md quotes these numbers.

    python validation/causes/correlated.py                  2000 draws of each case, half an hour
    python validation/causes/correlated.py 100 0.9:1:1      100 draws of one case, some seconds

Eight causes are offered to the search of Twinfit and four of them are present, at seven to eleven
standard deviations. A case is written NOISE:KEEP:CURVES. The noise has the size that the fit is
told. NOISE is its correlation between neighboring samples, which the fit is not told and which
falls by the same factor from each sample to the next, or the word `slow`: a white noise with a slow
part of 15% of the variance, whose own correlation falls by 3% a sample. Its neighbors correlate at
0.15. KEEP keeps one sample in KEEP, as `python -m twinfit thin` does, and 256 samples are left in
every curve. CURVES repeats the measurement with the same total information, with a new noise in
each curve. Half of the draws have causes that do not overlap, and in the other half two of them
correlate at 0.77. These causes change the whole curve. With the word `line` they are changes of one
spectral line in the middle of a scan of 2000 samples, and they overlap. With the word `lines` this
line is scanned five times, and the slow part of the noise is the same in every scan. With the noise
`drift` the frequency drifts slowly during the scan of the line, beside the white noise. Where the
line is steepest the drift changes the signal by twice the white noise, which is the size that the
fit is told. A fourth word
tells Twinfit of the correlation. With `declared`, as in 0.55:1:1:declared, the curves state it, and with
`read` it is estimated from the residuals, as `correlated = true` in a project does."""

import math
import sys

import numpy as np
from scipy.signal import lfilter

from twinfit.fit import fit
from twinfit.mechanisms import Mechanism
from twinfit.problem import Problem, Record
from twinfit.together import smallest_set
from twinfit.twin import correlated as with_its_correlation

SAMPLES, NOISE = 256, 0.1
SIZES = np.array([0.9, 0.0, 0.7, 0.0, 1.1, 0.0, 0.8, 0.0])
# of the slow noise: the correlation of its neighbors, and that of its slow part
SLOW = (0.15, 0.97)
DRIFT = 2.0  # of a drift on the steepest part of the line, over the white noise
CASES = (
    *("0:1:1", "0.15:1:1", "0.55:1:1", "0.8:1:1", "0.9:1:1", "0.8:10:1"),
    *("slow:1:1", "slow:1:5", "0:1:line", "slow:1:line", "0:1:lines", "slow:1:lines"),
    "drift:1:line",
)


def causes(samples: int, common: float) -> np.ndarray:
    """Columns of length one, with a part in common."""
    x = (np.arange(samples) + 0.5) / samples
    count = SIZES.size
    apart = np.cos(np.pi * x[:, None] * np.arange(1, count + 1)) * math.sqrt(2.0 / samples)
    columns = apart + common * apart.mean(axis=1, keepdims=True) * math.sqrt(count)
    return columns / np.linalg.norm(columns, axis=0)


def of_a_line() -> np.ndarray:
    """Columns of length one: a wider line, a shift, a pedestal, a slope, an asymmetry, a narrow
    core, wide wings and a weak line beside it."""
    x = np.linspace(-40.0, 40.0, 2000)

    def line(width):
        return 1.0 / (1.0 + (x / width) ** 2)

    columns = [
        line(3.0) - line(2.5),
        x * line(2.5) ** 2,
        np.exp(-0.5 * (x / 12.0) ** 2),
        x,
        x**3 * line(2.5) ** 2,
        line(1.0),
        line(9.0) - 0.5 * line(2.5),
        np.exp(-0.5 * ((x - 5.0) / 2.0) ** 2),
    ]
    columns = np.column_stack(columns) - np.mean(columns, axis=1)
    return columns / np.linalg.norm(columns, axis=0)


def noise(samples: int, rho: float, seed: int) -> np.ndarray:
    """A noise of size one whose neighbors correlate at rho."""
    white = np.random.default_rng(seed).normal(size=samples)
    white[0] /= math.sqrt(1.0 - rho**2)
    return lfilter([math.sqrt(1.0 - rho**2)], [1.0, -rho], white)


def shared(samples: int, kind: str, seed: int, of: int | None = None) -> np.ndarray:
    """The noise of a case, of size one. `of`: the seed of its slow part, where another curve has
    the same."""
    if kind == "drift":
        slope = np.abs(of_a_line()[:, 1])  # of a shift of the line
        white = np.random.default_rng(seed + 1_000_000).normal(size=samples)
        return white + DRIFT * slope / slope.max() * noise(samples, SLOW[1], seed)
    if kind != "slow":
        return noise(samples, float(kind), seed)
    part = SLOW[0] / SLOW[1]
    white = np.random.default_rng(seed + 1_000_000).normal(size=samples)
    slow = noise(samples, SLOW[1], seed if of is None else of)
    return math.sqrt(part) * slow + math.sqrt(1.0 - part) * white


def term(name: str, column: np.ndarray) -> Mechanism:
    """A cause that adds its column times its size."""

    def wrap(model, problem, n):
        return lambda x, shared, own, design: model(x, shared[:n], own, design) + shared[n] * column

    return Mechanism(name, "a shape", f"size of {name}", 0.1, wrap, lower=0.0, upper=8.0)


def named(kind: str, keep: int, curves: str, seed: int, told: str = "") -> tuple:
    """Whether an absent cause is named alone at the limit for independent samples, how many of the
    four present ones are, whether the page speaks of the noise, and the first two again at the
    higher limit. `told`: `declared` or `read`, how the program knows the correlation of the noise,
    if it does. The page of `turn` then calls a cause needed at the higher limit alone, and none
    where a strong correlation was read."""
    if curves in ("line", "lines"):
        columns, count = of_a_line(), 5 if curves == "lines" else 1
    else:
        columns = causes(SAMPLES * keep, 1.5 * (seed % 2)) * math.sqrt(keep)
        count = int(curves)
    records = [
        Record(
            np.arange(len(columns[::keep]), dtype=float),
            (
                2.0
                + columns @ SIZES / math.sqrt(count)
                + NOISE
                * shared(
                    len(columns), kind, seed + 100_000 * j, seed if curves == "lines" else None
                )
            )[::keep],
            NOISE,
            correlation=float(kind) if told == "declared" else 0.0,
        )
        for j in range(count)
    ]
    first = Problem(
        records, lambda x, shared, own, design: own[0] + 0 * x, (), ("level",), [], lambda r: [2.0]
    )
    offered = [(k, term(f"cause {k}", c)) for k, c in enumerate(columns[::keep].T)]
    result = fit(first)
    if told == "read":
        first = with_its_correlation(first, result)
    out = smallest_set(first, [], first, result, offered, correlation_read=told == "read")
    # `close` already holds the factor of a correlation that the program knows
    limit = out["close"] / out["for_the_noise"]
    alone = {
        k: r["margin"] / limit
        for k, r in out["rows"].items()
        if r["state"] == "needed" and r["tested"] and (r["margin"] or 0.0) >= limit
    }
    higher = out["for_the_noise"] * out["noise_ratio"]
    sure = {k for k, times in alone.items() if times >= higher and out["limit_is_known"]}
    absent, present = (
        lambda keys: any(SIZES[k] == 0.0 for k in keys),
        lambda keys: sum(SIZES[k] > 0.0 for k in keys),
    )
    return absent(alone), present(alone), bool(out["of_the_noise"]), absent(sure), present(sure)


if __name__ == "__main__":
    draws = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    for case in sys.argv[2:] or CASES:
        kind, keep, curves, told = (case + ":").split(":")[:4]
        found = [named(kind, int(keep), curves, seed, told) for seed in range(draws)]
        wrong, right, warned, still, kept = (sum(row[k] for row in found) for k in range(5))
        said = sum(row[0] and row[2] for row in found)
        print(
            f"noise {kind}{', ' + told if told else ''}, one sample in {keep}, curves {curves}, "
            f"draws {draws}: an absent cause "
            f"named in {wrong}, {said} of them with a warning, and still in {still} at the higher "
            f"limit. The present ones named alone {right} of {4 * draws}, at the higher limit "
            f"{kept}. A warning in {warned}",
            flush=True,
        )
