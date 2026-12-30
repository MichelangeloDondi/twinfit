"""The standard errors of the shared parameters at first order, on any design and under the noise that
the curves declare: what a change of the experiment is worth, and how many repetitions reach a
target."""

from __future__ import annotations

import math
import re

import numpy as np

from .fit import basis, correlated_sums, reduced
from .noise import squares_vary  # noqa: F401


def bars_on(problem, result, known: dict | None = None) -> np.ndarray:
    """The standard deviation of each shared parameter at first order, on the records of `problem`
    at the values of `result`, with what is known of some of them. The fit weighs the samples as
    independent. Where a record declares the correlation of its noise, the standard deviation is the
    one that this fit has under that noise."""
    H = np.zeros((len(problem.shared),) * 2)
    varies = H.copy()  # the covariance of the sums that the fit solves for
    for rec, (_, A, _, Q, _) in zip(
        problem.records, reduced(problem, result.shared, result.own), strict=True
    ):
        A = A - Q @ (Q.T @ A)
        H += A.T @ A
        varies += A.T @ correlated_sums(A, rec.correlation or 0.0)
    for name, (_, sd) in (known or {}).items():
        if name in problem.shared:
            j = problem.shared.index(name)
            H[j, j] += 1.0 / sd**2
            varies[j, j] += 1.0 / sd**2
    d = np.sqrt(np.diag(H))
    inverse = np.linalg.inv(H / np.outer(d, d))
    if any(rec.correlation for rec in problem.records):
        inverse = inverse @ (varies / np.outer(d, d)) @ inverse
    return np.sqrt(np.diag(inverse)) / d


def chi_square_sd(problem, dof: int) -> float:
    """The standard deviation of the reduced chi square of a complete model. A declared correlation
    phi of the noise multiplies the variance by (1 + phi^2) / (1 - phi^2)."""
    return float(np.sqrt(2.0 / max(dof, 1) * squares_vary(problem)))


def squares_vary_read(problem, result, under: float = 0.05, most: int = 200) -> float:
    """By how much the correlation of neighboring residuals widens the variance of the sum of their
    squares: 1 + 2 sum rho_j^2 over the lags j before the first whose autocorrelation is below
    `under`. It holds for a noise that is correlated itself. The residuals of an incomplete model
    follow the missing term over many samples and correlate too, and their chi square is compared
    with that of an independent noise."""
    size = widened = 0.0
    for k in range(len(problem.records)):
        r = np.asarray(problem.whitened(k, result.shared, result.own[k]), dtype=float)
        r = r - r.mean()
        total, more = float(r @ r), 0.0
        if r.size < 3 or not total > 0.0:
            continue
        for j in range(1, min(most, r.size - 1) + 1):
            rho = float(r[:-j] @ r[j:]) / total
            if abs(rho) < under:
                break
            more += rho**2
        size, widened = size + r.size, widened + r.size * (1.0 + 2.0 * more)
    return widened / size if size else 1.0


def judged(problem, result, like=None) -> float:
    """The chi square by which a fitted model is compared with others. Where a curve declares a
    correlation phi of its noise it is r^T R^-1 r, with R the correlation matrix of an AR(1) noise,
    at the smallest value that the linear model around the fit reaches. A sum of squares of samples
    taken as independent falls for an absent term by up to (1 + phi) / (1 - phi) times as much as it
    should. `like`: the problem whose curves give the correlations, for models that are compared
    while the correlation of each was read from its own residuals."""
    phis = [float(rec.correlation or 0.0) for rec in (like or problem).records]
    if not any(phis):
        return float(result.chi2)

    def independent(v: np.ndarray, phi: float) -> np.ndarray:
        out = v.copy()
        out[1:] = (v[1:] - phi * v[:-1]) / math.sqrt(1.0 - phi**2)
        return out

    left, columns = [], []
    shared, own = np.asarray(result.shared, dtype=float), np.asarray(result.own, dtype=float)
    free = [j for j in range(len(shared)) if j not in result.at_bound]
    for rec, phi, (r, A, B, _, _) in zip(
        problem.records, phis, reduced(problem, shared, own), strict=True
    ):
        at = np.argsort(rec.x, kind="stable")
        r, A, Q = (
            independent(r[at], phi),
            independent(A[at][:, free], phi),
            basis(independent(B[at], phi)),
        )
        left.append(r - Q @ (Q.T @ r))
        columns.append(A - Q @ (Q.T @ A))
    r, Q = np.concatenate(left), basis(np.vstack(columns))
    return float(r @ r - np.sum((Q.T @ r) ** 2))


def with_error(value: float, error: float | None) -> str:
    """A value with its standard error as a page gives them: the error at two significant digits and
    the value at the same decimals, both over a power of ten where they are very small or large."""
    if not error or not math.isfinite(error) or not math.isfinite(value):
        return f"{value:.4g}"
    size = math.floor(math.log10(max(abs(value), error)))
    if -4 <= size < 6:
        places = max(0, 1 - math.floor(math.log10(error)))
        return f"{value:.{places}f} ± {error:.{places}f}"
    value, error = value / 10.0**size, error / 10.0**size
    places = max(0, 1 - math.floor(math.log10(error)))
    return f"({value:.{places}f} ± {error:.{places}f}) × 10{_raised(size)}"


def _raised(power) -> str:
    """The power of a number as a page writes it."""
    return str(int(power)).translate(str.maketrans("0123456789-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻"))


def no_exponent(page: str) -> str:
    """A page whose numbers with an exponent, such as 4e+03 and 1.2e-05, are in the notation of a
    text, 4,000 and 1.2 × 10⁻⁵. What stands in code stays as it is."""

    def text(m) -> str:
        if m["code"]:
            return m["code"]
        if 0 <= int(m["power"]) < 6:
            return f"{float(m['lead'] + 'e' + m['power']):,.0f}"
        return f"{m['lead']} × 10{_raised(m['power'])}"

    return re.sub(
        r"(?P<code>```.*?```|`[^`\n]*`)|(?<![\w.])(?P<lead>-?\d(?:\.\d+)?)e(?P<power>[+-]\d{2,3})\b",
        text,
        page,
        flags=re.S,
    )


def sum_varies(n: int, phi: float) -> float:
    """The variance of a sum of `n` neighboring samples of a noise with the correlation `phi`, over
    that of independent ones."""
    if not phi or n < 2:
        return 1.0
    return (1.0 + phi) / (1.0 - phi) - 2.0 * phi * (1.0 - phi**n) / (n * (1.0 - phi) ** 2)
