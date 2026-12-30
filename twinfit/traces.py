"""The number of traces for a target bar.

    python -m twinfit traces DIR NAME=BAR...   the times each record of DIR is to be taken for each
                                               shared parameter NAME of the model that its term
                                               files give to reach BAR, read on the twin

The information of independent records adds, so under the working model the bar of the fit falls as
one over the square root of the times each record is taken, at the same conditions and each time
with its own noise. The times are the fit's own bar over the target, squared and rounded up:
arithmetic, with no twin. The twin then draws sets of that design from the working model at its fit
and fits each again, and the bias and the scatter about the value that drew them say whether the law
holds where the fit is not linear, as on few samples or a parameter near a bound. It holds under the
working model only: a term that the records miss biases a parameter by as much whatever the times,
so no count of traces reaches a target below that bias, and the report of the loop says where one is
missing."""

from __future__ import annotations

import math

import numpy as np

from .proposals import _designed, _on_design
from .seeds import seed_of
from .uncertainty import bars_on


def traces_for(
    problem,
    result,
    targets: dict,
    sets: int = 50,
    seed: int | None = None,
    max_iter: int = 80,
    most: int = 64,
) -> dict:
    """For each shared parameter named in `targets`, {name: bar}: the times each record is to be
    taken, the traces that makes, the bar that the law gives there, and on `sets` sets of the twin
    of that design its bias, scatter and error, the root of the sum of their squares, with whether
    that error holds the target within one standard error of a scatter read on that many sets. Past
    `most` times a set holds too many records to fit, and the law is said alone."""
    # traces_for: drawn from the records, as every Monte Carlo of the package
    seed = seed_of(problem, 47) if seed is None else seed
    names = list(problem.shared)
    out = {}
    for name, want in targets.items():
        if name not in names:
            raise ValueError(
                f"{name} is no shared parameter of this model: its shared parameters are "
                f"{', '.join(names)}"
            )
        if not want > 0:
            raise ValueError(
                f"the target for the standard error of {name} is {want}, and it has to be above zero"
            )
        j = names.index(name)
        bar = float(np.sqrt(result.cov[j, j]))
        if any(rec.correlation for rec in problem.records):
            # the standard deviation that this fit has under the correlation that the curves declare
            bar = float(bars_on(problem, result)[j])
        if not (math.isfinite(bar) and bar > 0):
            out[name] = {
                "target": want,
                "bar_of_the_fit": bar,
                "times": None,
                "why_not": "the data give it no standard error",
            }
            continue
        # the information adds: the bar of the fit over the square root of the times
        times = max(1, math.ceil((bar / want) ** 2 - 1e-9))
        row = {
            "target": want,
            "bar_of_the_fit": bar,
            "times": times,
            "traces": times * len(problem.records),
            "by_the_law": bar / math.sqrt(times),
        }
        if times > most:
            row["why_not"] = (
                f"a set of the twin would hold {times * len(problem.records)} records, past "
                f"{most} times each"
            )
        else:
            got = _on_design(
                problem,
                result,
                _designed(problem, result, {"kind": "repeats", "factor": times}),
                None,
                sets,
                seed,
                max_iter,
            )
            if got is None:
                row["why_not"] = "fewer than half the fits of the simulated data converged"
            else:
                read = got["with_the_working_model"][name]
                # the relative standard error of a scatter read on that many sets: two of them let
                # an error of 1.2 times the target pass on 50 sets
                band = 1.0 / math.sqrt(2.0 * (got["sets"] - 1))
                # the standard error of the error read, and apart the tolerance of the check at the
                # target
                row.update(
                    {
                        "sets": got["sets"],
                        "on_the_twin": read,
                        "standard_error": read["error"] * band,
                        "tolerance": want * band,
                        "holds": bool(read["error"] <= want * (1.0 + band)),
                    }
                )
        out[name] = row
    return out


def page(out: dict, records: int, used: list) -> str:
    """The lines that the command prints: for each parameter the number of repetitions, and the result
    of simulated measurements of this design."""
    from .loop import _pm
    from .summary import listed

    lines = [
        f"Model: {f'the first model with {listed(used)}' if used else 'the first model'}, fitted to "
        f"{records} curve{'s' * (records != 1)}."
    ]
    for name, r in out.items():
        if r["times"] is None:
            lines.append(f"{name}: {r['why_not']}.")
            continue
        said = f"{name}: the standard error is {r['bar_of_the_fit']:.2g} for these data"
        if r["times"] == 1:
            said += f", which meets the target of {r['target']:.3g}."
        else:
            said += (
                f". With {r['times']} recordings of each curve, {r['traces']} in total, "
                f"{r['by_the_law']:.2g} is expected."
            )
        if "on_the_twin" in r:
            t = r["on_the_twin"]
            error = " ± ".join(_pm(t["error"], r["standard_error"]))
            # an error read on so many sets has an uncertainty of its own: at one of them above the
            # target a linear fit was called not linear in one case of eight
            above = (t["error"] - r["target"]) / r["tolerance"]
            said += (
                f" In {r['sets']} simulated measurements of this design the bias is {t['bias']:+.2g} "
                f"and the root mean square error {error}, "
                + (
                    f"which meets the target of {r['target']:.3g}."
                    if above <= 0.0
                    else f"which is consistent with the target of {r['target']:.3g}."
                    if above <= 3.0
                    else f"above the target of {r['target']:.3g}. The fit is not linear enough for the "
                    "estimate, so more recordings are needed."
                )
            )
        else:
            said += f" The design was not simulated: {r['why_not']}."
        lines.append(said)
    lines.append(
        "These numbers assume a complete model. The bias by a missing term and the uncertainty of fixed "
        "values do not decrease with the number of recordings."
    )
    return "\n".join(lines) + "\n"
