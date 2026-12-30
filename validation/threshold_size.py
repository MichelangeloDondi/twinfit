"""The share of correct models that the critical value of twinfit's report calls beyond the twin,
from the number of simulated sets alone, as docs/LIMITS.md gives it, for the loop and for `python -m
twinfit turn`. Each trial draws the statistics of the records and of `sets` simulated sets from one
law, 16 independent standard normal statistics each, so the model is right by construction. The rule
is that of twinfit/where.py: the excess of a statistic is its distance from the median of the sets
over the distance from that median to their 95th percentile, the critical value is the 95th
percentile over the sets of the largest excess of each set against the others, and a trial is a
false positive where the largest excess of the records stands above it. The page of a turn reads
this percentile by its rank among the sets and one more, the records. The rule is checked against
`where._excess` on the first trial. It takes about a minute.

    python validation/threshold_size.py
"""

import numpy as np

from twinfit.where import _excess

STATISTICS, TRIALS = 16, 20000


def excess(value, twin):
    """`where._excess` on many at once: twin has the sets on its axis -2."""
    typical, high = np.quantile(twin, [0.5, 0.95], axis=-2)
    return (value - typical) / (high - typical)


rng = np.random.default_rng(748)  # the seed of the numbers on docs/LIMITS.md
for sets in (30, 100):
    beyond = {"the loop": 0, "a turn": 0}
    for start in range(0, TRIALS, 200):
        z = rng.normal(size=(200, sets + 1, STATISTICS))
        records, twin = z[:, 0, :], z[:, 1:, :]
        # trials x sets x (sets - 1) x statistics
        others = np.stack([np.delete(twin, i, axis=1) for i in range(sets)], axis=1)
        largest = excess(twin, others).max(axis=-1)  # trials x sets
        if start == 0:
            check = [
                max(_excess(twin[0, i, k], np.delete(twin[0, :, k], i)) for k in range(STATISTICS))
                for i in range(sets)
            ]
            assert np.allclose(check, largest[0], rtol=1e-12, atol=1e-12)
        for name, method in (("the loop", "linear"), ("a turn", "weibull")):
            beyond[name] += int(
                np.sum(
                    excess(records, twin).max(axis=-1)
                    > np.quantile(largest, 0.95, axis=1, method=method)
                )
            )
    for name, n in beyond.items():
        rate = n / TRIALS
        print(
            f"{sets} sets, {name}: {n} of {TRIALS} correct models beyond the critical "
            f"value, {100 * rate:.2f}% +- "
            f"{100 * np.sqrt(rate * (1 - rate) / TRIALS):.2f}% at a nominal 5%"
        )
