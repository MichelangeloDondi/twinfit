"""The seed of every Monte Carlo of the package, drawn from the records it reads, and the noise that
a simulation draws, `drawn`. A fixed default seed gave every set of records the same vectors of
noise, so a share read over many sets was the share of that one set of vectors: on the toy's right
models the report alarmed on 0.188 of 250 draws at 30 sets with the seed 23 and on 0.068 with a
seed for each set of records. Each function that draws keeps its old seed as the salt beside the
digest, so two functions read on the same records draw apart, and the same records give the same
draws each time."""

from __future__ import annotations

import hashlib

import numpy as np


def seed_of(problem, salt: int) -> int:
    """The seed drawn from the records of `problem`: the digest of each record's abscissa, values
    and standard deviations, with `salt` beside it."""
    h = hashlib.sha256(int(salt).to_bytes(8, "big"))
    for rec in problem.records:
        for a in (rec.x, rec.y, rec.sd):
            h.update(np.ascontiguousarray(a, dtype=float).tobytes())
    return int.from_bytes(h.digest()[:8], "big")


def drawn(rng, x, correlation: float = 0.0) -> np.ndarray:
    """A noise of unit deviation on the samples at `x`: white where `correlation` is 0 or None, else
    a stationary AR(1) process of that coefficient along the abscissa, its innovations the draws of
    that white noise. A coefficient outside 0 to under 1 is refused."""
    z = rng.standard_normal(np.asarray(x).size)
    phi = float(correlation or 0.0)
    # a negative coefficient was drawn as white noise with no word, and a record refuses it now
    # (`Record`)
    if not 0.0 <= phi < 1.0:
        raise ValueError(
            f"an AR(1) noise of coefficient {correlation!r} is not drawn: from 0 to under 1"
        )
    if phi == 0.0:
        return z
    from scipy.signal import lfilter

    order = np.argsort(x)
    s = float(np.sqrt(1.0 - phi * phi))
    head = z[order].copy()
    head[0] /= s  # a start of unit deviation: the process is stationary from its first sample
    e = np.empty_like(z)
    e[order] = lfilter([s], [1.0, -phi], head)
    return e
