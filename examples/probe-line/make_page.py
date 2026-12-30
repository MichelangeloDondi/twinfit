"""Writes README.md of this folder from first.json, fits.json and free.json: no result of it is
typed, its numbers are read from those files. `probe_line.py figure` draws its two figures.

    python make_page.py
"""

import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
a, f, fr = (json.loads((HERE / n).read_text()) for n in ("first.json", "fits.json", "free.json"))
minus = lambda v: f"{v:.3f}".replace("-", "−")  # noqa: E731
five, two = "five distances of one cloud", "one cloud and one point-like partner"
pct = lambda v: (
    f"{100 * v:.{max(0, 1 - math.floor(math.log10(100 * v)))}f}%"
    if 100 * v < 99
    else f"{float(f'{100 * v:.2g}'):.0f}%"
)  # noqa: E731
one, other, shots = a["plans"][five], a["plans"][two], a["shots_a_detuning_of_a_unit"]
assert f[two]["fits_on_a_bound"] == 0 and f["draws"] == 200
PAGE = f"""# Which measurements determine an interaction

An atom is probed on a narrow line. Beside it sits a cloud of atoms that shares one excitation, and the excited atom shifts the probe's line by a van der Waals interaction C₆/r⁶. The distance r differs from shot to shot, so many shots give a smeared line. From that line one wants the interaction, the size of the cloud and the jitter of its distance. This page asks which measurements determine all three.

![The lines of the two plans of measurement, and the uncertainty that each leaves on three parameters](lines.png)

**Figure 1.** *Two plans with the same number of shots. The probe atom (black) and its partner at a distance d, in units of the size of the cloud. (a) The cloud at five distances. (b) The cloud at one distance, and a single atom in its place. (c) The scatter of {f["draws"]} simulated fits of the first plan (orange) and of the second (blue).*

Several distances of the cloud do not separate them. Its size and the jitter of its distance smear the line in nearly the same way at every distance, with a correlation of {minus(one["correlation_of_size_and_jitter"])}, and more shots do not change that. Replacing the cloud by a single atom for half of the shots does it: the atom has no size, so its line gives the interaction and the jitter, and the line of the cloud then gives the size.

![The uncertainties of the second plan as less is known in advance](nuisance.png)

**Figure 2.** *What the second plan needs to know in advance. First-order uncertainties of the three parameters, with the center and the width of the unshifted line known, then fitted, and then with each mean distance known to 1% or 5% only.*

The interaction is the most exposed to the distances: a common error of 1% in r is an error of 6% in C₆.

## The calculation

Each plan has {a["detunings"]} detunings over ±6 linewidths and {5 * shots} shots at each. The five distances of the first plan are {", ".join(f"{c[1]:g}" for c in one["curves"][:-1])} and {one["curves"][-1][1]:g}, the second has the cloud at {other["curves"][0][1]:g} and the atom at {other["curves"][1][1]:g}. The jitter is {a["truth"]["jitter"]:g}, and at a distance of 4 the shift is one linewidth. The height and the background of each curve are fitted too.

The first-order uncertainties come from the Fisher information of the binomial counts, the shots in which the atom is excited. For the second plan they are {pct(other["bars"][0])}, {pct(other["bars"][1])} and {pct(other["bars"][2])}, and the fits agree with them and cover the true values on {100 * min(f[two]["share_inside_1.96_bars"]):.1f} to {100 * max(f[two]["share_inside_1.96_bars"]):.1f}% at a nominal 95%. The atom alone, with all the shots, at a known distance and with the center and the width of the line known, would give C₆ to {pct(a["point_alone"]["bars"][0])} and the jitter to {pct(a["point_alone"]["bars"][1])}. For the first plan first order does not hold, and {f[five]["fits_on_a_bound"]} of its {f["draws"]} fits stop at a bound of the search, so the orange points of Fig. 1 are lower limits.

This is a calculation with one set of true values. The atoms are frozen, the excitation does not decay during the probe, the line does not drift, the readout makes no error, the interaction is isotropic, and the mean distance of the single atom is known. Atoms of the cloud closer than 0.4 to the probe are left out. The two plans differ also in their distances and in the shots of each curve, so I do not claim that the size of the partner alone makes the difference. Exchange interactions, C₃/r³, and an angular dependence are not included.

Twinfit itself is not used here. It tests whether a fitted line misses a term, and this page asks the question before it: which measurements can show the term at all.

```bash
python probe_line.py fits       # the {f["draws"]} fits of each plan
python probe_line.py figure     # the figures
python make_page.py             # this page
```
"""
if __name__ == "__main__":
    (HERE / "README.md").write_text(PAGE)
    print("written README.md,", len(PAGE.split()), "words")
