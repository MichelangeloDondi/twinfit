"""Does a scan of the field tell 1/R⁶ from 1/R³ without the geometry? The count of FIELD_SCAN_MARKS.md, fixed before
any draw. It needs pairinteraction 2.7.0 and its rubidium tables for its first step only, whose results it keeps.

    python field_scan.py tables      the effective Hamiltonian of each pair's Zeeman states, as E0 + A/R³ + C/R⁶, at each
                                     field and angle, kept case by case in field_scan_tables.jsonl
    python field_scan.py check       that form against the effective Hamiltonian computed at 10 and 15 µm
    python field_scan.py noiseless   each law fitted to each pair's noiseless curves, at three fields and at 9 G alone (F1)
    python field_scan.py polish single|draws   the readings left above a point of their own law fitted again (the fifth note)
    python field_scan.py again single|draws    every reading made again with C3 scanned on a grid (the sixth note)
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TABLES = HERE / "field_scan_tables.jsonl"
FIELDS = (3.0, 9.0, 27.0)          # G, along the quantization axis
NODES, NODE_W = np.polynomial.legendre.leggauss(16)
COSINES, COS_W = 0.5 * (NODES + 1.0), 0.5 * NODE_W          # cos θ uniform from 0 to 1: an isotropic cloud
R1, R2 = 20.0, 30.0          # µm, where the form E0 + A/R³ + C/R⁶ is solved
WINDOW = 12.0          # GHz, the pair basis at which C6 held still at θ = 0 (pair_structure.json, convergence)


def pairs():
    """The two pairs of the marks, each its model space of Zeeman states and the state excited."""
    import pairinteraction as pi
    S = {m: pi.KetAtom("Rb", n=92, l=0, j=0.5, m=m) for m in (-0.5, 0.5)}
    P = {m: pi.KetAtom("Rb", n=91, l=1, j=1.5, m=m) for m in (-1.5, -0.5, 0.5, 1.5)}
    exchange = [(S[a], P[b]) for a in S for b in P] + [(P[b], S[a]) for a in S for b in P]
    vdw = [(S[a], S[b]) for a in S for b in S]
    return {"exchange": (exchange, exchange.index((S[0.5], P[1.5]))), "vdw": (vdw, vdw.index((S[0.5], S[0.5])))}


def effective(tuples, field, cos_theta, r):
    """The effective Hamiltonian in MHz at distance r, at second order on the pair basis of WINDOW, and the pair energies."""
    import pairinteraction as pi
    eff = pi.EffectiveSystemPair(tuples).set_magnetic_field([0, 0, field], unit="gauss")
    eff.create_basis_pair(WINDOW, "GHz", allow_large_basis=True)
    eff = eff.set_distance(r, angle_degree=float(np.degrees(np.arccos(cos_theta))), unit="micrometer")
    h = np.asarray(eff.get_effective_hamiltonian(unit="MHz"), dtype=complex)
    e = np.real(np.asarray(eff.get_pair_energies("MHz"), dtype=float))
    return (h + h.conj().T) / 2, e


def tables(most: int = 12):
    """A and C of each pair at each field and node of cos θ: H(R) = diag(E) + A/R³ + C/R⁶, solved from R1 and R2. At most
    `most` new cases a process: the code's database grows with the cases of one process, and a run of all of them failed
    at 7.4 GiB after 47 (09:55 of 3 December). The cases kept are skipped, so the units are run until none is left."""
    done = {(x["pair"], x["field"], round(x["cos_theta"], 12)) for x in (json.loads(l) for l in TABLES.read_text().splitlines() if l.strip())} if TABLES.exists() else set()
    t0 = time.time()
    for name, (tuples, excited) in pairs().items():
        for field in FIELDS:
            for c in COSINES:
                if (name, field, round(float(c), 12)) in done:
                    continue
                if most <= 0:
                    print("left for the next unit")
                    return
                most -= 1
                t = time.time()
                h1, e = effective(tuples, field, float(c), R1)
                h2, _ = effective(tuples, field, float(c), R2)
                v1, v2 = h1 - np.diag(e), h2 - np.diag(e)
                det = R1 ** -3 * R2 ** -6 - R2 ** -3 * R1 ** -6
                A = (v1 * R2 ** -6 - v2 * R1 ** -6) / det
                C = (v2 * R1 ** -3 - v1 * R2 ** -3) / det
                row = {"pair": name, "field": field, "cos_theta": float(c), "excited": excited, "E_MHz": (e - e[excited]).tolist(),
                       "A_re": A.real.tolist(), "A_im": A.imag.tolist(), "C_re": C.real.tolist(), "C_im": C.imag.tolist(), "seconds": round(time.time() - t, 1)}
                with TABLES.open("a") as fh:
                    fh.write(json.dumps(row) + "\n")
    print("tables in", round(time.time() - t0, 1), "s")


def load():
    rows = [json.loads(l) for l in TABLES.read_text().splitlines() if l.strip()]
    out = {}
    for x in rows:
        A = np.array(x["A_re"]) + 1j * np.array(x["A_im"])
        C = np.array(x["C_re"]) + 1j * np.array(x["C_im"])
        out[(x["pair"], x["field"], round(x["cos_theta"], 12))] = (np.array(x["E_MHz"]), A, C, x["excited"])
    return out


def check():
    """The form against the effective Hamiltonian at 10 and 15 µm, at one field and three angles of each pair: the
    largest difference of an element over the largest element, which the marks bound by 1 percent."""
    tab, out = load(), []
    for name, (tuples, excited) in pairs().items():
        for c in (COSINES[0], COSINES[7], COSINES[-1]):
            e, A, C, _ = tab[(name, 9.0, round(float(c), 12))]
            for r in (10.0, 15.0):
                h, en = effective(tuples, 9.0, float(c), r)
                form = np.diag(en) + A / r ** 3 + C / r ** 6
                out.append({"pair": name, "cos_theta": float(c), "R_um": r, "relative": float(np.abs(h - form).max() / np.abs(h - np.diag(en)).max())})
    (HERE / "field_scan_check.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


CLOUDS = (6.0, 8.0, 12.0, 16.0)          # µm, the rms of the cloud in each direction, the page's
X = np.linspace(-15.0, 15.0, 61)          # MHz, the page's detunings
WIDTH, AMP, OFF = 1.0, 0.45, 0.03          # the page's line: full width in MHz, height and floor
NR = 240          # bins of the distance of the pair, of equal probability under the cloud


def distances(s, nr=NR):
    """The midpoints of `nr` bins of equal probability of the distance of a pair in a Gaussian cloud of rms `s`, from 2 µm
    to 12 s: the density R² exp(-R²/4s²), the page's."""
    from scipy.special import erf
    edges = np.linspace(2.0, 12.0 * s, 4000)
    t = edges / (2.0 * s)
    cdf = erf(t) - 2.0 / np.sqrt(np.pi) * t * np.exp(-t ** 2)
    cdf = (cdf - cdf[0]) / (cdf[-1] - cdf[0])
    return np.interp((np.arange(nr) + 0.5) / nr, cdf, edges)


def truth(tab, name, field, s):
    """The noiseless line of the pair `name` beside a cloud of rms `s` at `field`: over the distances and the nodes of
    cos θ, the sum over every eigenstate of the Zeeman states of its weight on the excited state times a Lorentzian of
    WIDTH at its shift. No two-branch model is assumed."""
    line = np.zeros_like(X)
    for c, wc in zip(COSINES, COS_W):
        e, A, C, k0 = tab[(name, field, round(float(c), 12))]
        for r in distances(s):
            w, v = np.linalg.eigh(np.diag(e) + A / r ** 3 + C / r ** 6)
            weight = np.abs(v[k0, :]) ** 2
            line += wc / NR * (weight[None, :] * (WIDTH / 2) ** 2 / ((X[:, None] - w[None, :]) ** 2 + (WIDTH / 2) ** 2)).sum(axis=1)
    return OFF + AMP * line


def curves(tab, name):
    """The twelve noiseless curves of a pair, its four clouds at its three fields."""
    return {(s, b): truth(tab, name, b, s) for s in CLOUDS for b in FIELDS}


def law(x, s, c6, c3, width, amp, off):
    """A law's model, the page's: the mean over distances and isotropic angles of a Lorentzian at C6/R⁶ ± C3g/R³,
    g = |3cos²θ - 1|/2, in two branches of equal weight, or at C6/R⁶ alone when c3 is zero. All angles and distances in
    one array: the same sums as a loop over the angles, about ten times faster, since a fit calls it thousands of times
    (the draws of 3 December took 11 minutes each with the loop)."""
    r = distances(s, 120)[None, :]
    g = (np.abs(3 * COSINES ** 2 - 1) / 2)[:, None]
    signs = (1.0, -1.0) if c3 else (0.0,)
    line = np.zeros_like(x)
    for sign in signs:
        v = c6 / r ** 6 + sign * c3 * g / r ** 3
        part = ((width / 2) ** 2 / ((x[:, None, None] - v[None, :, :]) ** 2 + (width / 2) ** 2)).mean(axis=2)
        line += (part * COS_W[None, :]).sum(axis=1) / len(signs)
    return off + amp * line


def fit_fixed(data, sigma, exchange_law, fields=FIELDS, start=None, first=None, evaluate=False, hold_c3=None):
    """As `fit`, with the first cloud's rms held at its value: the scale of the geometry is then fixed, which a difference
    of the two laws' χ² does not depend on (the note of 3 December to the marks), and the fit no longer slides to a
    bound. Its other clouds' rms stay free. With `hold_c3` the 1/R³ law's C3 is held at that value and not fitted, the
    parameters then laid out as the 1/R⁶ law's (the sixth note). Each fit's status is counted in FITS."""
    from scipy.optimize import least_squares
    keys = [(s, b) for s in CLOUDS for b in fields]
    nf = len(fields)
    free3 = exchange_law and hold_c3 is None
    p0 = list(start) if start is not None else list(CLOUDS[1:]) + [6000e3] * nf + ([20e3] if free3 else []) + [WIDTH, AMP, OFF]
    lo = [1.0] * 3 + [-1e12] * nf + ([0.0] if free3 else []) + [0.1, 0.0, -0.5]
    hi = [200.0] * 3 + [1e12] * nf + ([1e8] if free3 else []) + [20.0, 2.0, 0.5]

    def resid(p):
        rms = [CLOUDS[0] if first is None else first] + list(p[:3])
        c6s = p[3:3 + nf]
        c3 = p[3 + nf] if free3 else (0.0 if hold_c3 is None else hold_c3)
        width, amp, off = p[-3:]
        return np.concatenate([(data[(s, b)] - law(X, rms[CLOUDS.index(s)], c6s[fields.index(b)], c3, width, amp, off)) / sigma[(s, b)] for (s, b) in keys])
    if evaluate:          # the χ² at `start` itself, no fit
        return float((resid(np.asarray(p0, dtype=float)) ** 2).sum()), list(p0)
    r = least_squares(resid, p0, bounds=(lo, hi), x_scale="jac", diff_step=1e-3)          # a step of the Jacobian past the kinks
    FITS["n"] += 1          # of the 120 bins of distance: with the default step the fits crawled to their cap (the sixth note)
    FITS["capped"] += int(r.status == 0)          # the evaluation cap reached: not a least (the sixth note)
    return float((r.fun ** 2).sum()), r.x.tolist()


FITS = {"n": 0, "capped": 0}          # the fits of the reading in hand, and those that reached the evaluation cap
GRID3 = (0.0, 250.0, 500.0, 1e3, 1.5e3, 2e3, 3e3, 4e3, 6e3, 8e3, 11e3, 16e3, 23e3, 32e3, 45e3, 64e3, 96e3)          # MHz µm³, the nodes of C3


def profile(data, sigma, fields, p6):
    """The 1/R³ law's least by a scan of C3: at each node of GRID3 the other parameters fitted with C3 held, each node
    from the last and the first from the 1/R⁶ fit `p6`, so that at C3 = 0 it is the 1/R⁶ fit itself; the least node
    refined by the parabola through it and its two neighbours. Returns the χ² and the parameters in the 1/R³ layout."""
    nf = len(fields)
    nodes, prev = [], list(p6)
    for c3 in GRID3:
        c, s = fit_fixed(data, sigma, True, fields, start=prev, hold_c3=c3)
        nodes.append((c3, c, s))
        prev = s
    i = min(range(len(nodes)), key=lambda j: nodes[j][1])
    best = nodes[i]
    if 0 < i < len(nodes) - 1:
        (x0, y0, _), (x1, y1, _), (x2, y2, _) = nodes[i - 1], nodes[i], nodes[i + 1]
        den = (x0 - x1) * (x0 - x2) * (x1 - x2)
        a = (x2 * (y1 - y0) + x1 * (y0 - y2) + x0 * (y2 - y1)) / den
        b = (x2 ** 2 * (y0 - y1) + x1 ** 2 * (y2 - y0) + x0 ** 2 * (y1 - y2)) / den
        if a > 0 and x0 < -b / (2 * a) < x2:
            xm = -b / (2 * a)
            c, s = fit_fixed(data, sigma, True, fields, start=best[2], hold_c3=xm)
            if c < best[1]:
                best = (xm, c, s)
    c3, chi, s = best
    return chi, s[:3 + nf] + [c3] + s[3 + nf:]


ROUNDS = 6          # the rounds of starts of each law from the other's best point, at most
TOL = 1e-6          # the χ² a start must gain to count as better
C3_STARTS = (8e3, 20e3, 50e3)          # MHz µm³, the starts of C3 away from zero, from the 1/R⁶ law's solution: the note of 13:51 to the marks


def both(data, sigma, fields, starts=None, most=ROUNDS):
    """The two laws fitted to the same curves, each from its own start and from the other law's solution, the better
    kept. The 1/R⁶ law is the 1/R³ law at C3 = 0, so the 1/R³ fit can never end with the larger χ², yet from one start it
    did: in 2 of the first 8 single-field draws of 3 December its χ² stood 18.6 and 62.3 above the 1/R⁶ fit's, a local
    minimum (the note of 3 December at 11:55 to the marks). Returns the two χ², the fitted C3 and the χ² excess of the
    1/R³ fit over the 1/R⁶ one that is left, zero or below when the nesting holds.

    The 1/R⁶ fit was then started from the first 1/R³ solution only, and in three van der Waals draws of the 117-shot
    half it stood 7.7 to 17.3 above a 1/R³ fit whose C3 was near zero, which is a point of its own law (the note of
    3 December at 20:52 to the marks). Each law is now started from the other's best point, round after round, until
    neither gains. The last item returned keeps `stuck_gap`, the 1/R⁶ law's χ² at the final 1/R³ point with C3
    dropped less its fit's, zero or above unless the fit is stuck, the rounds, and both fits' parameters.

    In readings of the van der Waals pair the rounds then reached their cap on a gain of the 1/R³ fit, and the 1/R⁶ fit
    was not started from it again (the note of 4 December at 22:01 to the marks). The loop now closes: the 1/R⁶ fit
    is started once more from the last 1/R³ point, and a 1/R⁶ fit below the 1/R³ one is the 1/R³ fit at C3 = 0, which
    the nesting makes exact, so `stuck_gap` is zero or above and the excess zero or below in every row. `starts`, the
    kept points of a reading, and `most`, its rounds, are for `polish`."""
    nf = len(fields)
    FITS.update(n=0, capped=0)
    chi6, p6 = fit_fixed(data, sigma, False, fields, start=None if starts is None else starts[1])
    chi3, p3 = profile(data, sigma, fields, p6)          # C3 scanned, not fitted: the sixth note
    for s3 in ([p3] + ([list(starts[0])] if starts is not None else [])):          # free fits from the scan's best and the kept point
        c3, q3 = fit_fixed(data, sigma, True, fields, start=s3)
        if c3 < chi3:
            chi3, p3 = c3, q3
    rounds = 1
    for rounds in range(1, most + 1):          # the 1/R⁶ fit from the 1/R³ least, and the scan again from a better 1/R⁶ fit
        c6, s6 = fit_fixed(data, sigma, False, fields, start=p3[:3 + nf] + p3[4 + nf:])
        if c6 >= chi6 - TOL:
            break
        chi6, p6 = c6, s6
        c3, s3 = profile(data, sigma, fields, p6)
        if c3 < chi3 - TOL:
            chi3, p3 = c3, s3
    if chi6 < chi3:          # a 1/R⁶ point below the 1/R³ least is the 1/R³ law at C3 = 0
        chi3, p3 = chi6, p6[:3 + nf] + [0.0] + p6[3 + nf:]
    at3, _ = fit_fixed(data, sigma, False, fields, start=p3[:3 + nf] + p3[4 + nf:], evaluate=True)
    extra = {"stuck_gap": at3 - chi6, "rounds": rounds, "p3": p3, "p6": p6, "fits": FITS["n"], "capped_fits": FITS["capped"], "scanned": True}
    return chi3, chi6, p3[3 + nf] / 1e3, chi3 - chi6, extra


def valley(name="exchange", ks=(0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.25, 1.4, 1.6, 2.0), shots=117):
    """The valley of the scale on the noiseless curves of the 1/R³ law's pair, its errors those of `shots` a point: the
    1/R³ model fitted with the first cloud's rms held at 6k for each k, from the solution at the k before it, at 9 G alone
    and at the three fields. Its direction is read as the slopes of ln C₃, ln C₆ and ln rms against ln k, which the stretch
    of every distance makes 3, 6 and 1 where nothing breaks it, and its width as the k where χ² rises by 1 above its least,
    the expected χ² of a draw at `shots`. Kept in field_scan_valley.json."""
    tab = load()
    out = {}
    for fields in ((9.0,), FIELDS):
        nf = len(fields)
        data = {(s, b): truth(tab, name, b, s) for s in CLOUDS for b in fields}
        sigma = {key: np.sqrt(np.clip(v, 1.0 / shots, 1 - 1.0 / shots) * (1 - np.clip(v, 1.0 / shots, 1 - 1.0 / shots)) / shots) for key, v in data.items()}
        rows, start = [], None
        for k in sorted(ks, key=lambda x: abs(np.log(x))):          # from k = 1 outward, each fit started from its neighbour's
            if start is None or abs(np.log(k)) < 1e-12:
                s0 = [c * k for c in CLOUDS[1:]] + [6000e3 * k ** 6] * nf + [20e3 * k ** 3] + [WIDTH, AMP, OFF]
            else:
                near = min(rows, key=lambda r: abs(np.log(r["k"] / k)))
                f = k / near["k"]
                s0 = [x * f for x in near["p"][:3]] + [x * f ** 6 for x in near["p"][3:3 + nf]] + [near["p"][3 + nf] * f ** 3] + near["p"][-3:]
            chi, p = fit_fixed(data, sigma, True, fields, start=s0, first=CLOUDS[0] * k)
            rows.append({"k": k, "chi2": chi, "C3_GHz_um3": p[3 + nf] / 1e3, "C6_GHz_um6": [x / 1e3 for x in p[3:3 + nf]], "rms_um": [CLOUDS[0] * k] + p[:3], "p": p})
            start = p
        rows.sort(key=lambda r: r["k"])
        least = min(r["chi2"] for r in rows)
        lk = np.log([r["k"] for r in rows])
        slope = lambda y: float(np.polyfit(lk, np.log(np.abs(y)), 1)[0])          # noqa: E731
        inside = [r["k"] for r in rows if r["chi2"] - least <= 1.0]
        out["9 G" if nf == 1 else "3+9+27 G"] = {
            "rows": [{x: r[x] for x in r if x != "p"} for r in rows],
            "slope_ln_C3": slope([r["C3_GHz_um3"] for r in rows]),
            "slope_ln_C6_9G": slope([r["C6_GHz_um6"][fields.index(9.0)] for r in rows]),
            "slope_ln_rms_last": slope([r["rms_um"][-1] for r in rows]),
            "k_within_chi2_1": [min(inside), max(inside)],
            "grid": [min(ks), max(ks)],
        }
    (HERE / "field_scan_valley.json").write_text(json.dumps(out, indent=1) + "\n")
    return out


def draws(n=40, seed=8101, only=None):
    """The noisy rung, on the readings of the note of 3 December: for each pair, at 117 and 351 shots a point, `n` draws
    of binomial counts of the twelve curves, and for each draw the two laws' χ² difference at the three fields, and at
    9 G alone with three times the shots, the same data in all, and on the van der Waals pair the fitted C3. Each draw
    is kept as it ends in field_scan_draws.jsonl."""
    tab = load()
    kept = HERE / "field_scan_draws.jsonl"
    done = {(x["pair"], x["shots"], x["draw"]) for x in (json.loads(l) for l in kept.read_text().splitlines() if l.strip())} if kept.exists() else set()
    for name in ((only,) if only else ("exchange", "vdw")):
        truth_curves = curves(tab, name)
        for shots in (117, 351):
            for k in range(n):
                if (name, shots, k) in done:
                    continue
                rng = np.random.default_rng([seed, shots, k, 0 if name == "exchange" else 1])
                row = {"pair": name, "shots": shots, "draw": k}
                for label, fields, factor in (("three fields", FIELDS, 1), ("9 G, three times the shots", (9.0,), 3)):
                    data, sigma = {}, {}
                    for key in [(s, b) for s in CLOUDS for b in fields]:
                        pr = np.clip(truth_curves[key], 1e-6, 1 - 1e-6)
                        m = shots * factor
                        data[key] = rng.binomial(m, pr) / m
                        sigma[key] = np.sqrt(np.clip(data[key], 1.0 / m, 1 - 1.0 / m) * (1 - np.clip(data[key], 1.0 / m, 1 - 1.0 / m)) / m)
                    chi3, chi6, c3, excess, extra = both(data, sigma, fields)
                    row[label] = {"chi2_R3": chi3, "chi2_R6": chi6, "C3_GHz_um3": c3, "nesting_excess": excess, **extra}
                with kept.open("a") as fh:
                    fh.write(json.dumps(row) + "\n")


def single(n=40, seed=8201, shots=117, only=None):
    """One field alone at the page's 117 shots a point, the realistic least of one measurement, asked by the coordinating
    session on 3 December: for each pair `n` draws at 9 G, the two laws' χ² and the fitted C3, kept in
    field_scan_single.jsonl."""
    tab = load()
    kept = HERE / "field_scan_single.jsonl"
    done = {(x["pair"], x["draw"]) for x in (json.loads(l) for l in kept.read_text().splitlines() if l.strip())} if kept.exists() else set()
    for name in ((only,) if only else ("exchange", "vdw")):
        truth_curves = curves(tab, name)
        for k in range(n):
            if (name, k) in done:
                continue
            rng = np.random.default_rng([seed, shots, k, 0 if name == "exchange" else 1])
            data, sigma = {}, {}
            for key in [(s, 9.0) for s in CLOUDS]:
                pr = np.clip(truth_curves[key], 1e-6, 1 - 1e-6)
                data[key] = rng.binomial(shots, pr) / shots
                sigma[key] = np.sqrt(np.clip(data[key], 1.0 / shots, 1 - 1.0 / shots) * (1 - np.clip(data[key], 1.0 / shots, 1 - 1.0 / shots)) / shots)
            chi3, chi6, c3, excess, extra = both(data, sigma, (9.0,))
            with kept.open("a") as fh:
                fh.write(json.dumps({"pair": name, "shots": shots, "draw": k, "chi2_R3": chi3, "chi2_R6": chi6, "C3_GHz_um3": c3, "nesting_excess": excess, **extra}) + "\n")


def fit(data, sigma, exchange_law, fields=FIELDS):
    """The law's model fitted to the curves of the fields given, each cloud's rms free and shared by its fields, C6 free
    at each field, C3 shared (the 1/R³ law) or zero (the 1/R⁶ law), the width, height and floor shared. Returns its χ²
    and its parameters."""
    from scipy.optimize import least_squares
    keys = [(s, b) for s in CLOUDS for b in fields]
    nf = len(fields)
    p0 = list(CLOUDS) + [6000e3] * nf + ([20e3] if exchange_law else []) + [WIDTH, AMP, OFF]
    lo = [1.0] * 4 + [-1e9] * nf + ([0.0] if exchange_law else []) + [0.1, 0.0, -0.5]
    hi = [60.0] * 4 + [1e9] * nf + ([1e6] if exchange_law else []) + [20.0, 2.0, 0.5]

    def resid(p):
        rms, c6s = p[:4], p[4:4 + nf]
        c3 = p[4 + nf] if exchange_law else 0.0
        width, amp, off = p[-3:]
        out = []
        for (s, b) in keys:
            model = law(X, rms[CLOUDS.index(s)], c6s[fields.index(b)], c3, width, amp, off)
            out.append((data[(s, b)] - model) / sigma[(s, b)])
        return np.concatenate(out)
    r = least_squares(resid, p0, bounds=(lo, hi), x_scale="jac")
    return float((r.fun ** 2).sum()), r.x.tolist(), len(keys) * len(X) - len(p0)


def noiseless(shots=351):
    """The noiseless rung: each law's misfit on each pair's curves, read as the χ² that `shots` a point would give, at the
    three fields and at 9 G alone, the marks' F1."""
    tab, out = load(), {}
    for name in ("exchange", "vdw"):
        data = curves(tab, name)
        sigma = {k: np.sqrt(np.clip(v, 1e-4, 1 - 1e-4) * (1 - np.clip(v, 1e-4, 1 - 1e-4)) / shots) for k, v in data.items()}
        for law_name, exch in (("1/R3", True), ("1/R6", False)):
            for fields in (FIELDS, (9.0,)):
                chi2, params, dof = fit(data, sigma, exch, fields)
                out[f"{name} | {law_name} | {'+'.join(f'{b:g}' for b in fields)} G"] = {"chi2": chi2, "dof": dof, "params": params}
        for fields in (FIELDS, (9.0,)):          # the two laws on the fixed scale, each from the other's best point, as the draws
            chi3, chi6, c3, excess, extra = both(data, sigma, fields)
            out[f"{name} | both | {'+'.join(f'{b:g}' for b in fields)} G"] = {"chi2_R3": chi3, "chi2_R6": chi6, "C3_GHz_um3": c3, "nesting_excess": excess, **extra}
    (HERE / "field_scan_noiseless.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k: (round(v["chi2"], 1), v["dof"]) if "chi2" in v else (round(v["chi2_R6"] - v["chi2_R3"], 2), v["rounds"]) for k, v in out.items()}, indent=1))


def drawn(rng, truth_curves, keys, m):
    """The binomial counts of `keys` at `m` shots a point, in the order and with the clipping of `draws` and `single`,
    so that a reading is drawn again from its seed."""
    data, sigma = {}, {}
    for key in keys:
        pr = np.clip(truth_curves[key], 1e-6, 1 - 1e-6)
        data[key] = rng.binomial(m, pr) / m
        sigma[key] = np.sqrt(np.clip(data[key], 1.0 / m, 1 - 1.0 / m) * (1 - np.clip(data[key], 1.0 / m, 1 - 1.0 / m)) / m)
    return data, sigma


def polish(which):
    """The readings of field_scan_{which}.jsonl whose 1/R⁶ fit stands above a point of its own law, or whose 1/R³ fit
    stands above the 1/R⁶ one, fitted again from their kept points through `both` as it now closes, two rounds at most,
    their data drawn again from the seed. Refused unless the kept χ² of each law is found again at its kept point, which
    proves the data drawn again. The file is written again, the rows before kept as field_scan_{which}.capped.jsonl."""
    tab = load()
    kept = HERE / f"field_scan_{which}.jsonl"
    rows = [json.loads(l) for l in kept.read_text().splitlines() if l.strip()]
    truths = {name: curves(tab, name) for name in ("exchange", "vdw")}
    bad = lambda x: x["stuck_gap"] < -TOL or x["nesting_excess"] > 1e-9          # noqa: E731
    out, n = [], 0
    for r in rows:
        name, shots, k = r["pair"], r["shots"], r["draw"]
        if which == "single":
            parts = [(None, (9.0,), shots)]
            rng = np.random.default_rng([8201, shots, k, 0 if name == "exchange" else 1])
        else:
            parts = [("three fields", FIELDS, shots), ("9 G, three times the shots", (9.0,), 3 * shots)]
            rng = np.random.default_rng([8101, shots, k, 0 if name == "exchange" else 1])
        new = dict(r)
        for label, fields, m in parts:
            data, sigma = drawn(rng, truths[name], [(s, b) for s in CLOUDS for b in fields], m)
            x = r if label is None else r[label]
            if not bad(x):
                continue
            again3, _ = fit_fixed(data, sigma, True, fields, start=x["p3"], evaluate=True)
            again6, _ = fit_fixed(data, sigma, False, fields, start=x["p6"], evaluate=True)
            assert abs(again3 - x["chi2_R3"]) < 1e-6 * max(1.0, x["chi2_R3"]) and abs(again6 - x["chi2_R6"]) < 1e-6 * max(1.0, x["chi2_R6"]), \
                ("not the kept data", name, shots, k, label, again3, x["chi2_R3"], again6, x["chi2_R6"])
            chi3, chi6, c3, excess, extra = both(data, sigma, fields, starts=(x["p3"], x["p6"]), most=2)
            fixed = {"chi2_R3": chi3, "chi2_R6": chi6, "C3_GHz_um3": c3, "nesting_excess": excess, **extra, "polished": True}
            if label is None:
                new.update(fixed)
            else:
                new[label] = {**x, **fixed}
            n += 1
            print(name, shots, k, label, "gap", round(x["stuck_gap"], 4), "to", round(extra["stuck_gap"], 4), flush=True)
        out.append(new)
    capped = HERE / f"field_scan_{which}.capped.jsonl"
    assert not capped.exists(), "already polished"
    kept.rename(capped)
    kept.write_text("".join(json.dumps(x) + "\n" for x in out))
    print("polished", n, "readings of", which)


def again(which):
    """Every reading of field_scan_{which}.jsonl made again through `both` with C3 scanned, its data drawn again from
    the seed and refused unless the kept 1/R⁶ χ² is found again at its kept point, the 1/R⁶ fit started from that point.
    The file is written again, the rows before kept as field_scan_{which}.unscanned.jsonl (the sixth note)."""
    tab = load()
    kept = HERE / f"field_scan_{which}.jsonl"
    rows = [json.loads(l) for l in kept.read_text().splitlines() if l.strip()]
    truths = {name: curves(tab, name) for name in ("exchange", "vdw")}
    out = []
    for r in rows:
        name, shots, k = r["pair"], r["shots"], r["draw"]
        if which == "single":
            parts = [(None, (9.0,), shots)]
            rng = np.random.default_rng([8201, shots, k, 0 if name == "exchange" else 1])
        else:
            parts = [("three fields", FIELDS, shots), ("9 G, three times the shots", (9.0,), 3 * shots)]
            rng = np.random.default_rng([8101, shots, k, 0 if name == "exchange" else 1])
        new = dict(r)
        for label, fields, m in parts:
            data, sigma = drawn(rng, truths[name], [(s, b) for s in CLOUDS for b in fields], m)
            x = r if label is None else r[label]
            again6, _ = fit_fixed(data, sigma, False, fields, start=x["p6"], evaluate=True)
            assert abs(again6 - x["chi2_R6"]) < 1e-6 * max(1.0, x["chi2_R6"]), ("not the kept data", name, shots, k, label, again6, x["chi2_R6"])
            chi3, chi6, c3, excess, extra = both(data, sigma, fields, starts=(x["p3"], x["p6"]))
            fixed = {"chi2_R3": chi3, "chi2_R6": chi6, "C3_GHz_um3": c3, "nesting_excess": excess, **extra}
            if label is None:
                new = {k2: v for k2, v in new.items() if k2 != "polished"}
                new.update(fixed)
            else:
                new[label] = fixed
            print(name, shots, k, label, "dchi2", round(x["chi2_R6"] - x["chi2_R3"], 3), "to", round(chi6 - chi3, 3), "C3", round(c3, 2), "capped", extra["capped_fits"], "of", extra["fits"], flush=True)
        out.append(new)
    unscanned = HERE / f"field_scan_{which}.unscanned.jsonl"
    assert not unscanned.exists(), "already made again"
    kept.rename(unscanned)
    kept.write_text("".join(json.dumps(x) + "\n" for x in out))
    print("made again", len(out), "rows of", which)


if __name__ == "__main__":
    {"tables": lambda: tables(int(sys.argv[2]) if len(sys.argv) > 2 else 12), "check": check, "noiseless": noiseless, "polish": lambda: polish(sys.argv[2]), "again": lambda: again(sys.argv[2]), "draws": lambda: draws(int(sys.argv[3]) if len(sys.argv) > 3 else 40, only=sys.argv[2] if len(sys.argv) > 2 else None), "single": lambda: single(only=sys.argv[2] if len(sys.argv) > 2 else None), "valley": valley}[sys.argv[1]]()
