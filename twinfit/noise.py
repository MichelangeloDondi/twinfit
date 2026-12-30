"""The weights of a fit when the researcher holds a law of the noise and not the noise of each
sample.

A record of the package carries the standard deviation of each of its values. A researcher often
holds less: a law, measured on the instrument, that gives the variance of a sample from the height
of the signal there. The height is known only once the curve is fitted, so the weights and the fit
are found in turn:

    flat(x, y)                         a first standard deviation for a record, one number, read
                                       from its neighbouring samples
    problem, result, moved = settle(problem, variance)
                                       fit, set every standard deviation from the law at the fitted
                                       mean, fit again, and once more
    check(problem, result)             the residuals against the weights, by height of the fitted
                                       mean: is the law right
    allowance(problem, result, variants)   how far one bar of each part of the law moves the mean of
                                           the chi square
    fitted_law(problem, result, level) the two numbers of a law
        variance = a + b * level  that the residuals ask for

`variance(mean, record, own)` is the researcher's law: it receives the fitted mean of a record, the
record and the record's own fitted parameters, and returns the variance of each sample. It is theirs
because only they know what in the mean is signal and what is an offset.

Why the weights are set between fits and not inside one. A sum of squares whose weights move with
the parameters is not a likelihood: a fit can lower it by raising the fitted level, and the
estimates are then biased. With the weights held during each fit, every fit is an ordinary weighted
least squares, and its chi square has the law that the criteria and the thresholds of this package
assume, to the extent that the fit before it is close. Three passes are the default: the first has
weights that are not those of the law, the second moves from them, and the third says by how little
it moved that the weights have settled. The weights still come from a fit of these records: on a
sample the error of that is of second order, and `check` is how a wrong law, or a first fit that was
far, shows."""

from __future__ import annotations

from dataclasses import replace
from typing import Callable

import numpy as np

from .fit import fit

FEWEST_IN_A_BIN = 5  # the samples of a bin in which the variance of the noise is read


def flat(x, y) -> float:
    """One standard deviation for a record, from the differences of neighbouring samples: for noise
    that is independent from sample to sample, on a curve that changes little over one step. A first
    weight, to be replaced by the law."""
    d = np.diff(np.asarray(y, dtype=float))
    return float(1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(2.0))


def from_neighbours(values, span: int = 9) -> list:
    """The standard deviation of each sample of each record from the samples themselves, before any
    fit: the law in the height of `from_residuals`, read from the second differences of the samples,
    which a curve smooth over three samples barely reaches, the height of each sample from the
    samples averaged over `span` of them. On 160 traces of the twin of the eight traces of
    RUBIDIUM.md, whose noise grows with the signal, it reads the noise 4.4 per cent off at the
    median and 5.2 at the peak, where one value a record, `flat`, read it 32 and 70 per cent off,
    and left the bar of a width 2.4 times too narrow on the draws of the loop."""
    ys, curves = [np.asarray(y, dtype=float) for y in values], []
    for y in ys:
        n = max(1, min(span, y.size))
        n -= 1 - n % 2  # an odd window, centred on each sample
        pad = np.pad(y, n // 2, mode="edge")
        curves.append(np.convolve(pad, np.ones(n) / n, mode="valid"))
    try:
        return from_residuals(ys, curves)
    except ValueError:
        # samples whose second differences are all zero, as a straight line with no noise: one value
        # a record, as before
        return [np.full(y.shape, flat(None, y)) for y in ys]


def from_residuals(residuals, curves, bins: int = 12) -> list:
    """The standard deviation of each sample of each record from what a fit leaves, as a law of the
    variance in the height h of the curve above its foot, a_k + b h + c h^2: a floor of each record
    k, and the terms of a noise of counting and of a noise in proportion to the signal shared by
    every record, fitted on every record together. A trace recorded at another gain has a floor of
    its own: on 400 traces of the twin of the eight traces of RUBIDIUM.md, one law for every record
    read the noise at their foot 43 per cent off at the median, a floor for each 4.1, and a whole
    law for each 3.9. The variance at each height is read from the second differences of the
    residuals, (r[i-1] - 2 r[i] + r[i+1]) / sqrt(6), whose square has the variance of the noise
    where it is independent from sample to sample and changes little over three samples: a misfit of
    the model that is smooth over three samples does not reach them, so a missing term is not read
    as noise. `[noise] from = "residuals"` in a description asks it, after the first fit. The law
    keeps the terms whose variance stays above zero over the heights of every record: three, two or
    one. A noise correlated over neighbouring samples is read too small, and `python -m twinfit
    thin` is then the way."""
    levels, rows = [], []
    for k, (r, c) in enumerate(zip(residuals, curves)):
        r, c = np.asarray(r, dtype=float), np.asarray(c, dtype=float)
        # the height above the foot of the curve: above its median in absolute value, the foot of a
        # curve that fills its window read as tall, and its noise as glitches
        h = c - c.min()
        levels.append(h)
        if r.size < 3:
            continue
        hh, square = h[1:-1], ((r[:-2] - 2.0 * r[1:-1] + r[2:]) ** 2) / 6.0
        # the bins of each record over its own heights, fewer for a short record, so that each can
        # hold the five samples that it needs: beside long records one of 40 samples had no bin, and
        # took their noise for its own
        few = min(bins, max(hh.size // FEWEST_IN_A_BIN, 1))
        edges = np.unique(np.quantile(hh, np.linspace(0.0, 1.0, few + 1)))
        which = np.clip(np.searchsorted(edges, hh, side="right") - 1, 0, max(len(edges) - 2, 0))
        for b in range(max(len(edges) - 1, 1)):
            inside = which == b
            if inside.sum() >= FEWEST_IN_A_BIN and square[inside].mean() > 0.0:
                rows.append((k, hh[inside].mean(), square[inside].mean(), inside.sum()))
    if all(h.size < 3 for h in levels):
        raise ValueError(
            "the noise cannot be read from the residuals: no record holds three samples"
        )
    if not rows:
        raise ValueError(
            "the noise cannot be read from the residuals: "
            + (
                "no record holds the seven samples that it takes"
                if all(h.size < FEWEST_IN_A_BIN + 2 for h in levels)
                else "they are zero"
            )
        )
    k, m, v, n = (np.array(x, dtype=float) for x in zip(*rows))
    # the records that hold a bin, each with a floor of its own
    own = sorted(set(k.astype(int).tolist()))
    at = {j: i for i, j in enumerate(own)}
    floors = np.zeros((m.size, len(own)))
    floors[np.arange(m.size), [at[j] for j in k.astype(int)]] = 1.0
    for terms in (3, 2, 1):
        if m.size < len(own) + terms - 1:
            continue
        law, seen = np.column_stack([floors] + [m**p for p in range(1, terms)]), v
        # the weight of a bin is one over the standard deviation of a mean of n squares, sqrt(2 / n)
        # times their variance, that of the law and not the one read: a bin that happens to read low
        # would weigh more, and the chi square of a right model stood 4 per cent too high on 2000
        # samples and 22 on 400
        for _ in range(8):
            weight = np.sqrt(n / 2.0) / seen
            coef = np.linalg.lstsq(law * weight[:, None], v * weight, rcond=None)[0]
            seen = np.maximum(law @ coef, 0.05 * v)
        a, shared = coef[: len(own)], coef[len(own) :]
        heights = {j: np.linspace(0.0, float(levels[j].max()), 64) for j in own}
        if all(
            np.all(a[at[j]] + sum(s * g ** (p + 1) for p, s in enumerate(shared)) > 0.0)
            for j, g in heights.items()
        ):
            break
    # a record of fewer than seven samples holds no bin and takes the median floor
    floor, middle = 0.01 * float(v.min()), float(np.median(a))
    return [
        np.sqrt(
            np.maximum(
                np.full(level.shape, a[at[j]] if j in at else middle)
                + sum(s * level ** (p + 1) for p, s in enumerate(shared)),
                floor,
            )
        )
        for j, level in enumerate(levels)
    ]


def with_law(problem, result, variance: Callable):
    """The same problem with the standard deviation of every sample taken from the law at the fitted
    mean. Each record keeps the rest, also a correlation of its noise that it declares."""
    recs = []
    for k, rec in enumerate(problem.records):
        var = np.asarray(
            variance(problem.predict(k, result.shared, result.own[k]), rec, result.own[k]),
            dtype=float,
        )
        if var.shape != rec.x.shape or not np.all(np.isfinite(var)) or not np.all(var > 0):
            raise ValueError(
                f"record {rec.name!r}: the law must give one positive variance for each sample"
            )
        recs.append(replace(rec, sd=np.sqrt(var)))
    return problem.with_records(recs)


def settle(problem, variance: Callable, passes: int = 3, max_iter: int = 80):
    """Fit, set the weights from the law at the fit, fit again, `passes` times in all. Returns the
    last problem and its fit, and how far the shared estimates moved in the last pass, in bars:
    under a tenth, the weights have settled. With two passes that number is the move from the first
    weights to those of the law, which is not small."""
    if passes < 2:
        raise ValueError(
            "at least two passes: the first fit has weights that are not those of the law"
        )
    result = fit(problem, max_iter=max_iter)
    moved = None
    for _ in range(passes - 1):
        problem = with_law(problem, result, variance)
        again = fit(problem, result.shared, result.own, max_iter=max_iter)
        # a shared parameter held at a bound has no bar, and does not move
        free = np.isfinite(again.sd)
        moved = (
            float(np.max(np.abs(again.shared - result.shared)[free] / again.sd[free]))
            if free.any()
            else 0.0
        )
        result = again
    return problem, result, moved


def squares_vary(problem, inside: list | None = None) -> float:
    """By how much a declared correlation widens the variance of a sum of squared residuals.
    `inside`: which samples of each curve are summed, all of them without it."""
    phis = [float(rec.correlation or 0.0) for rec in problem.records]
    if not any(phis):
        return 1.0
    of = [
        rec.x.size if inside is None else int(np.sum(q))
        for rec, q in zip(problem.records, inside or phis)
    ]
    return sum(n * (1.0 + v**2) / (1.0 - v**2) for n, v in zip(of, phis)) / max(sum(of), 1)


def check(problem, result, level: Callable | None = None, bands: int = 6) -> list:
    """The mean of the squared whitened residuals in bands of the height of the fitted mean. Under a
    right model with a right law each is 1, within the standard error given. A trend with the height
    says that the law is wrong in the part that grows with the signal, and one value for all bands
    says that its floor is. `level(mean, record, own)` gives the height that the bands are cut on:
    by default the fitted mean less its lowest value in the record. A declared correlation of the
    noise is in the standard error, as if the samples of a band were neighbors."""

    h, r2 = [], []
    for k, rec in enumerate(problem.records):
        mean = problem.predict(k, result.shared, result.own[k])
        h.append(
            np.asarray(level(mean, rec, result.own[k]), dtype=float) if level else mean - mean.min()
        )
        r2.append(problem.whitened(k, result.shared, result.own[k]) ** 2)
    cuts = np.cumsum([rec.x.size for rec in problem.records])[:-1]
    h, r2 = np.concatenate(h), np.concatenate(r2)
    edges = np.quantile(h, np.linspace(0.0, 1.0, bands + 1))
    rows = []
    for lo, hi in zip(edges, edges[1:]):
        inside = (h >= lo) & ((h < hi) if hi < edges[-1] else (h <= hi))
        if inside.sum() > 1:
            rows.append(
                {
                    "height_from": float(lo),
                    "to": float(hi),
                    "samples": int(inside.sum()),
                    "mean_squared_residual": float(r2[inside].mean()),
                    "standard_error": float(
                        np.sqrt(2.0 / inside.sum() * squares_vary(problem, np.split(inside, cuts)))
                    ),
                }
            )
    return rows


def fitted_law(problem, result, level: Callable) -> dict:
    """The a and b of  variance = a + b * level  that the squared residuals ask for, by weighted
    least squares, with their bars. `level(mean, record, own)` is the height of the signal at each
    sample. A law fitted on residuals is low by the share of the variance that the fit took: about
    the number of parameters over the number of samples."""
    h, e2, w = [], [], []
    for k, rec in enumerate(problem.records):
        mean = problem.predict(k, result.shared, result.own[k])
        h.append(np.clip(np.asarray(level(mean, rec, result.own[k]), dtype=float), 0.0, None))
        e2.append((rec.y - mean) ** 2)
        # the variance of a squared normal error is twice its variance squared
        w.append(1.0 / (2.0 * rec.sd**4))
    h, e2, w = np.concatenate(h), np.concatenate(e2), np.concatenate(w)
    X = np.column_stack([np.ones_like(h), h])
    cov = np.linalg.inv(X.T @ (X * w[:, None]))
    a, b = cov @ (X.T @ (w * e2))
    return {
        "a": float(a),
        "b": float(b),
        "bar_of_a": float(np.sqrt(cov[0, 0])),
        "bar_of_b": float(np.sqrt(cov[1, 1])),
        "samples": int(h.size),
    }


def allowance(problem, result, variants: dict) -> dict:
    """How far the mean of the chi square moves when the law of the noise moves by one bar of one of
    its parts.

    The weights of a fit are those of the researcher's law. If the noise follows another law, the
    mean of the chi square is no longer its degrees of freedom: each sample adds the variance that
    it has over the variance that it was given. `variants` maps the name of a part of the law to the
    law with that part raised by one bar, each a function like the `variance` of `settle`. What
    comes back, for each part, is the move of that mean in standard deviations of the chi square,
    and their sum in quadrature for parts whose bars are independent.

    What also comes back is where the chi square of the fit sits in standard deviations of its own
    scatter and those bars together, sqrt(1 + sum^2). No verdict is given: a chi square near its
    mean on that scale is what a right model gives, and it is also what a model with a missing term
    gives when the bars of the law are wide, since a law known to a few per cent can move the mean
    of the chi square of many samples by more than a missing term does. The share of the degrees of
    freedom of a sample is taken as the same for all."""
    n = sum(rec.x.size for rec in problem.records)
    sd = float(np.sqrt(2.0 * result.dof))
    parts = {}
    for name, law in variants.items():
        move = 0.0
        for k, rec in enumerate(problem.records):
            var = np.asarray(
                law(problem.predict(k, result.shared, result.own[k]), rec, result.own[k]),
                dtype=float,
            )
            if var.shape != rec.x.shape or not np.all(np.isfinite(var)) or not np.all(var > 0):
                raise ValueError(
                    f"record {rec.name!r}: the law {name!r} must give one positive variance for "
                    "each sample"
                )
            move += float(np.sum(var / rec.sd**2 - 1.0))
        move *= result.dof / n
        parts[name] = {
            "move_of_the_mean": move,
            "in_standard_deviations_of_the_chi_square": move / sd,
        }
    together = float(
        np.sqrt(sum(v["in_standard_deviations_of_the_chi_square"] ** 2 for v in parts.values()))
    )
    here = float((result.chi2 - result.dof) / sd)
    return {
        "parts": parts,
        "together_in_standard_deviations": together,
        "the_chi_square_sits_at": here,
        "in_standard_deviations_of_its_scatter_and_the_bars_together": float(
            here / np.sqrt(1.0 + together**2)
        ),
    }
