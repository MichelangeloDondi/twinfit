"""The two tests that a cause has to pass to be named alone, for causes that are linear in their
sizes. docs/CAUSES.md quotes these numbers.

    python validation/causes/limit.py            prints them in a few seconds

A list of causes is fitted to 256 samples with a normal noise of standard deviation one. The first
test compares the best set of causes with the sets without the cause, the second the whole list with
the whole list without the cause. Both use the limit c of twinfit.together.close. If a cause is
absent, the second difference follows a chi square distribution with one degree of freedom, however
much the causes overlap."""

import math
from itertools import combinations

import numpy as np
from scipy.stats import chi2, norm

SAMPLES, LEVEL, MORE = 256, 0.01, 2


def limit(causes: int) -> float:
    return max(6.0, float(norm.isf(LEVEL / causes)) ** 2)


def waves(count: int) -> np.ndarray:
    """Columns of length one that do not overlap."""
    x = (np.arange(SAMPLES) + 0.5) / SAMPLES
    return np.cos(np.pi * x[:, None] * np.arange(1, count + 1)) * math.sqrt(2.0 / SAMPLES)


def overlapping(count: int, much: float = 4.0) -> np.ndarray:
    """The same columns with a part in common."""
    apart = waves(count)
    return apart + much * apart.mean(axis=1, keepdims=True) * math.sqrt(count)


def second_test(columns: np.ndarray, sizes, draws: int, seed: int = 1) -> tuple:
    """The share of the draws in which it names some absent cause, and its standard error."""
    sizes = np.asarray(sizes, dtype=float)
    noise = np.random.default_rng(seed).normal(size=(draws, SAMPLES))
    inverse = np.linalg.inv(columns.T @ columns)
    fitted = (noise + columns @ sizes) @ columns @ inverse
    rises = fitted**2 / np.diag(inverse)  # of chi square without each cause
    named = float((rises[:, sizes == 0.0] > limit(sizes.size)).any(axis=1).mean())
    return named, math.sqrt(named * (1.0 - named) / draws)


def look_alike(draws: int, seed: int = 1) -> tuple:
    """Five present causes and an absent one that equals their sum: the shares of the draws in which
    the first test names the absent one, and in which both do."""
    present = waves(5)
    columns = np.column_stack([present, present.sum(axis=1) / math.sqrt(5.0)])
    y = np.random.default_rng(seed).normal(size=(draws, SAMPLES)) + 10.0 * present.sum(axis=1)
    sets = [q for k in range(1, 6) for q in combinations(range(6), k)]
    left = np.empty((draws, len(sets)))
    for j, q in enumerate(sets):
        basis = np.linalg.svd(columns[:, q], full_matrices=False)[0]
        left[:, j] = np.sum(y**2, axis=1) - np.sum((y @ basis) ** 2, axis=1)
    count, charge = np.array([len(q) for q in sets]), math.log(SAMPLES) + 2.0
    best = np.argmin(left + charge * count, axis=1)
    more = count[None, :] - count[best][:, None]
    worse = left - left[np.arange(draws), best][:, None] + charge * (more - np.clip(more, 0, MORE))
    without = np.array([5 not in q for q in sets])
    first = ~without[best] & (worse[:, without].min(axis=1) > limit(6))
    # the list without the absent cause describes the curves exactly as well as the whole list
    rise = left[:, sets.index((0, 1, 2, 3, 4))] - left.min(axis=1)
    return float(first.mean()), float((first & (rise > limit(6))).mean())


if __name__ == "__main__":
    c = limit(20)
    print(f"c = {c:.4f} for twenty causes. A chi square of one degree of freedom passes it with")
    print(
        f"a probability of {chi2.sf(c, 1):.4f}, one of twenty with at most {20 * chi2.sf(c, 1):.3f}"
    )
    for words, columns in (("do not overlap", waves(20)), ("overlap", overlapping(20))):
        share, error = second_test(columns, [1.5] * 4 + [0.0] * 16, 100000)
        inner = columns.T @ columns
        alike = inner / np.sqrt(np.outer(np.diag(inner), np.diag(inner)))
        print(
            f"twenty causes that {words} (largest correlation "
            f"{np.triu(abs(alike), 1).max():.2f}), four present: an absent one is named "
            f"in {100 * share:.2f} ± {100 * error:.2f}%"
        )
    first, both = look_alike(20000)
    print(
        "five present and an absent one that equals their sum: the first test names "
        f"the absent one in {100 * first:.1f}% of the draws, both tests in "
        f"{100 * both:.1f}%"
    )
