"""The pair of the example on its full fine and Zeeman structure: the Rydberg states 92S1/2, m_j = 1/2 and 91P3/2,
m_j = 3/2 of rubidium, whose C6 and C3 the page takes from the letter (arXiv:2105.11050, Fig. S6), computed again with
the established code pairinteraction 2.7.0 (LGPL), from its database of rubidium states. Its first step reproduces the
letter's constants, the second follows them over the angle of the pair to the quantization axis, and the third
diagonalises the pair's Hamiltonian at each distance, so that the two branches of the page are read off the full
structure and not assumed.

The program needs pairinteraction and its rubidium tables (`pairinteraction database download Rb`), which twinfit does
not: it is run once, and its results are kept in pair_structure.json, which the page reads.

    python pair_structure.py constants       C3 and C6 at θ = 0, C6 read at several distances
    python pair_structure.py angles          C3 and C6 over the angle of the pair
    python pair_structure.py potentials      the pair's Hamiltonian diagonalised from 6 to 40 µm at θ = 0
    python pair_structure.py convergence     C6 and C3 off that diagonalisation as its energy window and its basis grow, about an hour
    python pair_structure.py angles          C3 and C6 over the angle from two pair states alone, which diverges away from θ = 0
    python pair_structure.py manifold        the 16 Zeeman pair states at the letter's 9 G over four angles and seven distances, about 10 minutes
    python pair_structure.py fields          the effective C6 at 90° against the field, 3, 9 and 27 G
    python pair_structure.py letter          where the letter's 6310 may come from: the windows from 3 to 7 GHz, and the
                                             letter's two-term model fitted at short distances, a few minutes
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import pairinteraction as pi

HERE = Path(__file__).resolve().parent
OUT = HERE / "pair_structure.json"
S = dict(n=92, l=0, j=0.5, m=0.5)          # 92S1/2, m_j = 1/2
P = dict(n=91, l=1, j=1.5, m=1.5)          # 91P3/2, m_j = 3/2
LETTER = {"C6_GHz_um6": 6310.0, "C3_GHz_um3": 23.6, "source": "arXiv:2105.11050, Fig. S6"}
GHZ6, GHZ3 = "planck_constant * GHz * micrometer^6", "planck_constant * GHz * micrometer^3"


def kets():
    return pi.KetAtom("Rb", **S), pi.KetAtom("Rb", **P)


def effective(distance_um: float, angle_degree: float = 0.0, field_gauss: float = 0.0) -> np.ndarray:
    """The effective Hamiltonian in GHz of the two pair states |S P> and |P S>, less the energy of the pair, to second
    order: its diagonal is the van der Waals shift, C6/R⁶, and its off-diagonal the exchange, C3/R³."""
    s, p = kets()
    eff = pi.EffectiveSystemPair([(s, p), (p, s)])
    if field_gauss:
        eff = eff.set_magnetic_field([0, 0, field_gauss], unit="gauss")
    eff = eff.set_distance(distance_um, angle_degree=angle_degree, unit="micrometer")
    h = np.asarray(eff.get_effective_hamiltonian(unit="GHz"), dtype=complex)
    return h - np.eye(2) * np.real(eff.get_pair_energies("GHz")[0])


def constants() -> dict:
    s, p = kets()
    t = time.time()
    c3 = float(np.real(pi.C3(s, p).get(unit=GHZ3)))
    rows = []
    for r in (8.0, 12.0, 16.0, 24.0):
        h = effective(r)
        rows.append({"R_um": r, "C6_GHz_um6": float(np.real(h[0, 0])) * r ** 6, "C3_from_offdiagonal_GHz_um3": float(abs(h[0, 1])) * r ** 3})
    return {"letter": LETTER, "C3_GHz_um3": c3, "by_distance": rows, "seconds": round(time.time() - t, 1)}


def potentials(window_ghz: float = 2.0, distances=None, field_gauss: float = 0.0, angle_degree: float = 0.0, n=(86, 97), l=(0, 3)) -> dict:
    """The pair's Hamiltonian diagonalised in full at each distance, in the basis of the pair states of total m 2 within
    `window_ghz` of the energy of |92S 91P>, of single-atom states of n and l in the ranges given, with the dipole-dipole
    interaction: at each distance the eigenstate with the largest weight on (|S P> + |P S>)/√2 and the one on
    (|S P> - |P S>)/√2 give the two branches, less the energy of the pair at infinity."""
    t = time.time()
    s, p = kets()
    basis = pi.BasisAtom("Rb", n=n, l=l)
    atom = pi.SystemAtom(basis)
    if field_gauss:
        atom = atom.set_magnetic_field([0, 0, field_gauss], unit="gauss")
    atom = atom.diagonalize()
    e0 = atom.get_corresponding_energy(s, unit="GHz") + atom.get_corresponding_energy(p, unit="GHz")
    pairs = pi.BasisPair([atom, atom], m=(2.0, 2.0) if angle_degree == 0 else None, energy=(e0 - window_ghz, e0 + window_ghz), energy_unit="GHz")
    distances = list(distances or np.geomspace(6.0, 40.0, 24))
    systems = [pi.SystemPair(pairs).set_distance(r, angle_degree=angle_degree, unit="micrometer").set_interaction_order(3) for r in distances]
    pi.diagonalize(systems)
    rows = []
    for r, system in zip(distances, systems):
        energies = np.asarray(system.get_eigenenergies(unit="GHz")) - e0
        eig = system.get_eigenbasis()
        a = np.asarray(eig.get_amplitudes((s, p))).ravel()
        b = np.asarray(eig.get_amplitudes((p, s))).ravel()
        plus, minus = np.abs(a + b) ** 2 / 2, np.abs(a - b) ** 2 / 2
        i, j = int(np.argmax(plus)), int(np.argmax(minus))
        rows.append({"R_um": float(r), "plus_GHz": float(energies[i]), "plus_weight": float(plus[i]), "minus_GHz": float(energies[j]), "minus_weight": float(minus[j])})
    return {"window_GHz": window_ghz, "n": list(n), "l": list(l), "field_gauss": field_gauss, "angle_degree": angle_degree, "pair_states": pairs.number_of_states, "rows": rows, "seconds": round(time.time() - t, 1)}


def convergence() -> dict:
    """C6 and C3 read off the two branches of the full diagonalisation at 20 and 30 µm, as the energy window of the pair
    basis grows and as the single-atom basis widens in n and in l: the branches give (plus + minus)/2 = C6/R⁶ and
    (plus - minus)/2 = C3/R³, whose products with R⁶ and R³ hold still once the basis holds what couples to the pair."""
    t = time.time()
    rows = []
    for kw in ({"window_ghz": w} for w in (0.5, 2.0, 5.0, 8.0, 12.0, 16.0, 24.0)):
        rows.append(read_off(potentials(distances=[20.0, 30.0], **kw), kw))
    for kw in ({"window_ghz": 16.0, "n": (80, 103)}, {"window_ghz": 16.0, "l": (0, 4)}):
        rows.append(read_off(potentials(distances=[20.0, 30.0], **kw), kw))
    return {"rows": rows, "seconds": round(time.time() - t, 1)}


def angles(window_ghz: float = 16.0, distance_um: float = 20.0) -> dict:
    """C6 and C3 over the angle θ of the pair to the quantization axis, from the effective Hamiltonian of |S P> and
    |P S> at second order on a pair basis of `window_ghz`, the window at which the full diagonalisation holds still at
    θ = 0: its diagonal times R⁶ is C6(θ), its off-diagonal times R³ is C3(θ), whose angular factor the page takes as
    |3cos²θ - 1|/2 and whose C6 it takes the same at every angle."""
    t = time.time()
    s, p = kets()
    rows = []
    for theta in (0.0, 15.0, 30.0, 45.0, 54.7356, 60.0, 75.0, 90.0):
        eff = pi.EffectiveSystemPair([(s, p), (p, s)])
        eff.create_basis_pair(window_ghz, "GHz", allow_large_basis=True)
        eff = eff.set_distance(distance_um, angle_degree=theta, unit="micrometer")
        h = np.asarray(eff.get_effective_hamiltonian(unit="GHz"), dtype=complex)
        e0 = np.real(eff.get_pair_energies("GHz")[0])
        rows.append({"theta_degree": theta, "C6_GHz_um6": float(np.real(h[0, 0]) - e0) * distance_um ** 6, "C6_other_GHz_um6": float(np.real(h[1, 1]) - e0) * distance_um ** 6,
                     "C3_GHz_um3": float(abs(h[0, 1])) * distance_um ** 3, "g_of_the_page": abs(3 * np.cos(np.radians(theta)) ** 2 - 1) / 2})
    return {"window_GHz": window_ghz, "R_um": distance_um, "rows": rows, "seconds": round(time.time() - t, 1)}


FIELD_GAUSS = 9.0          # the letter's field, along the probe beam, which defines the quantization axis: "We apply a magnetic field of 9 G"


def manifold(window_ghz: float = 16.0, field_gauss: float = FIELD_GAUSS, thetas=(0.0, 30.0, 54.7356, 90.0), distances=(8.0, 10.0, 12.0, 15.0, 20.0, 25.0, 30.0)) -> dict:
    """The full Zeeman structure of the pair: the 16 states |92S m, 91P3/2 m'> and |91P3/2 m', 92S m> in one effective
    Hamiltonian at second order on a pair basis of `window_ghz`, in the letter's field, diagonalised at each distance and
    angle. Without the other Zeeman states the second order diverges away from θ = 0, where they are degenerate with the
    pair. The two branches are the eigenstates of largest weight on (|S 1/2, P 3/2> ± |P 3/2, S 1/2>)/√2, less that pair's
    energy at infinity, and at θ = 0 the letter's model A/R⁶ ± B/R³ is fitted to them over the distances computed."""
    t = time.time()
    S_m, P_m = (-0.5, 0.5), (-1.5, -0.5, 0.5, 1.5)
    kets_s = {m: pi.KetAtom("Rb", n=92, l=0, j=0.5, m=m) for m in S_m}
    kets_p = {m: pi.KetAtom("Rb", n=91, l=1, j=1.5, m=m) for m in P_m}
    tuples = [(kets_s[a], kets_p[b]) for a in S_m for b in P_m] + [(kets_p[b], kets_s[a]) for a in S_m for b in P_m]
    target = (tuples.index((kets_s[0.5], kets_p[1.5])), tuples.index((kets_p[1.5], kets_s[0.5])))
    part = HERE / f"pair_structure_manifold_{window_ghz:g}GHz_{field_gauss:g}G.jsonl"          # each case kept as it ends: a run stopped for the memory of the machine, at 06:38 of 3 December, lost 45 minutes with none kept
    done = {(x["theta_degree"], x["R_um"]): x for x in (json.loads(line) for line in part.read_text().splitlines() if line.strip())} if part.exists() else {}
    rows = []
    for theta in thetas:
        for r in distances:
            if (theta, r) in done:
                rows.append(done[(theta, r)])
                continue
            eff = pi.EffectiveSystemPair(tuples).set_magnetic_field([0, 0, field_gauss], unit="gauss")
            eff.create_basis_pair(window_ghz, "GHz", allow_large_basis=True)
            eff = eff.set_distance(r, angle_degree=theta, unit="micrometer")
            h = np.asarray(eff.get_effective_hamiltonian(unit="GHz"), dtype=complex)
            e0 = float(np.real(eff.get_pair_energies("GHz")[target[0]]))
            w, v = np.linalg.eigh((h + h.conj().T) / 2)
            plus = np.abs((v[target[0], :] + v[target[1], :]) / np.sqrt(2)) ** 2
            minus = np.abs((v[target[0], :] - v[target[1], :]) / np.sqrt(2)) ** 2
            i, j = int(np.argmax(plus)), int(np.argmax(minus))
            rows.append({"theta_degree": theta, "R_um": r, "plus_GHz": float(w[i] - e0), "plus_weight": float(plus[i]), "minus_GHz": float(w[j] - e0), "minus_weight": float(minus[j])})
            with part.open("a") as fh:
                fh.write(json.dumps(rows[-1]) + "\n")
    fit = {}
    zero = [x for x in rows if x["theta_degree"] == 0.0]
    if zero:
        R = np.array([x["R_um"] for x in zero])
        mean = np.array([(x["plus_GHz"] + x["minus_GHz"]) / 2 for x in zero])
        half = np.array([(x["plus_GHz"] - x["minus_GHz"]) / 2 for x in zero])
        fit = {"A_C6_GHz_um6": float(np.linalg.lstsq((R ** -6.0)[:, None], mean, rcond=None)[0][0]), "B_C3_GHz_um3": float(np.linalg.lstsq((R ** -3.0)[:, None], half, rcond=None)[0][0]), "R_um": R.tolist()}
    return {"window_GHz": window_ghz, "field_gauss": field_gauss, "states": len(tuples), "rows": rows, "fit_at_theta_0": fit, "seconds": round(time.time() - t, 1)}


def fields(window_ghz: float = 12.0, theta: float = 90.0, values=(3.0, 9.0, 27.0), distances=(25.0, 30.0)) -> dict:
    """The effective C6 of the pair away from θ = 0 against the field: if the exchange, through the other Zeeman pair
    states that the field splits, adds a term in 1/R⁶ of about (C3/R³)²/Δ_Z, that term falls as the field grows, which
    a C6 of the pair alone would not do."""
    t = time.time()
    rows = []
    for b in values:
        r = manifold(window_ghz=window_ghz, field_gauss=b, thetas=(theta,), distances=distances)
        rows.append({"field_gauss": b, "theta_degree": theta, "C6_GHz_um6": [(x["plus_GHz"] + x["minus_GHz"]) / 2 * x["R_um"] ** 6 for x in r["rows"]], "R_um": list(distances)})
    return {"window_GHz": window_ghz, "rows": rows, "seconds": round(time.time() - t, 1)}


def letter(windows=(3.0, 4.0, 4.5, 5.0, 5.5, 6.0, 7.0), window_ghz: float = 12.0, short=(4.0, 5.0, 6.0, 7.0, 8.0, 10.0)) -> dict:
    """Two computations that bound the difference between the letter's C6, 6310 GHz µm⁶, and the converged 5795. First,
    C6 read off at 20 and 30 µm as the energy window of the pair basis steps from 3 to 7 GHz, between the windows of the
    convergence where C6 moves from 4126 at 2 GHz to 6210 at 5 GHz and 5700 at 8 GHz. Second, the letter's model
    A/R⁶ ± B/R³ fitted at the converged window to the two branches at 4 to 10 µm, where terms of higher order than R⁻⁶
    would enter a two-term fit."""
    t = time.time()
    rows = [read_off(potentials(window_ghz=w, distances=[20.0, 30.0]), {"window_ghz": w}) for w in windows]
    near = potentials(window_ghz=window_ghz, distances=list(short))
    R = np.array([x["R_um"] for x in near["rows"]])
    mean = np.array([(x["plus_GHz"] + x["minus_GHz"]) / 2 for x in near["rows"]])
    half = np.array([(x["plus_GHz"] - x["minus_GHz"]) / 2 for x in near["rows"]])
    fit = {"window_GHz": window_ghz, "R_um": R.tolist(), "A_C6_GHz_um6": float(np.linalg.lstsq((R ** -6.0)[:, None], mean, rcond=None)[0][0]),
           "B_C3_GHz_um3": float(np.linalg.lstsq((R ** -3.0)[:, None], half, rcond=None)[0][0]),
           "C6_at_each_R_GHz_um6": (mean * R ** 6).tolist(), "weights": [min(x["plus_weight"], x["minus_weight"]) for x in near["rows"]]}
    return {"letter": LETTER, "windows": rows, "short_distance_fit": fit, "seconds": round(time.time() - t, 1)}


def read_off(result: dict, kw: dict) -> dict:
    c6 = [(x["plus_GHz"] + x["minus_GHz"]) / 2 * x["R_um"] ** 6 for x in result["rows"]]
    c3 = [(x["plus_GHz"] - x["minus_GHz"]) / 2 * x["R_um"] ** 3 for x in result["rows"]]
    return {"window_GHz": kw.get("window_ghz"), "n": list(kw.get("n", (86, 97))), "l": list(kw.get("l", (0, 3))), "pair_states": result["pair_states"],
            "C6_GHz_um6_at_20_30": c6, "C3_GHz_um3_at_20_30": c3, "seconds": result["seconds"]}


def main(argv):
    word = argv[1] if len(argv) > 1 else "constants"
    kept = json.loads(OUT.read_text()) if OUT.exists() else {}
    if word == "constants":
        kept["constants"] = constants()
    elif word == "fields":
        kept["fields"] = fields()
    elif word == "manifold":
        kept["manifold"] = manifold(float(argv[2]) if len(argv) > 2 else 12.0)
    elif word == "angles":
        kept["angles"] = angles(float(argv[2]) if len(argv) > 2 else 16.0)
    elif word == "convergence":
        kept["convergence"] = convergence()
    elif word == "letter":
        kept["letter"] = letter()
    elif word == "potentials":
        window = float(argv[2]) if len(argv) > 2 else 2.0
        kept["potentials"] = potentials(window)
    else:
        raise SystemExit(f"unknown step {word}: constants, angles or potentials")
    OUT.write_text(json.dumps(kept, indent=1) + "\n")
    print(json.dumps(kept[word], indent=1))


if __name__ == "__main__":
    main(sys.argv)
