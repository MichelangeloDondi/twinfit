"""The tutorial of the package, written from runs.

    python -m twinfit.tutorial --write    runs every command of the tutorial in an empty folder and
                                          writes TUTORIAL.md and its figures in examples/figures/
    python -m twinfit.tutorial --check    runs them again and says whether TUTORIAL.md is still the
                                          page that they give

Every number of a result is read from a file that a command wrote, and a sentence that states a
result is compared with these files before the page is written. The runs take three to five
minutes. With no flag it prints this text."""

from __future__ import annotations

import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAGE = HERE / "TUTORIAL.md"
FIGURES = HERE / "examples" / "figures"
RAW = "https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/twinfit/examples/figures/"
BLOB = "https://github.com/MichelangeloDondi/twinfit/blob/main/"
WIDER = """from twinfit import mechanisms

term = mechanisms.along("width", "temperature")
why = "the proton exchanges with the water of the solvent, and its exchange rate, which adds to the width, grows with the temperature"
"""
RIPPLE = """from twinfit import mechanisms

term = mechanisms.periodic(3.0, "cosine")
why = "a test of the selection, since no statistic gives a periodic structure of 3 Hz"
"""
SLOPE = '''from twinfit.mechanisms import Mechanism


def wrap(model, problem, n):
    """The model with a slope of the baseline that is proportional to the temperature."""

    def new(x, shared, own, design):
        slope = shared[n] * (design["temperature"] - 305.0)
        return model(x, shared[:n], own, design) + slope * (x - x.mean())

    return new


term = Mechanism("a slope of the baseline", "baseline", "slope per kelvin", 1e-5, wrap)
why = "a drift of the electronics with the temperature would tilt the baseline"
'''


def typed(command: str, home: Path) -> str:
    """What a command prints, run in `home` as the researcher types it."""
    words = shlex.split(command)
    if words[0] == "python":
        words[0] = sys.executable
    env = dict(
        os.environ, PYTHONPATH=os.pathsep.join([str(HERE.parent), os.environ.get("PYTHONPATH", "")])
    )
    got = subprocess.run(words, cwd=home, env=env, capture_output=True, text=True, check=False)
    if got.returncode:
        raise SystemExit(
            f"REFUSED: `{command}` ended with {got.returncode}:\n{got.stdout}{got.stderr}"
        )
    return got.stdout.strip()


def shows(true: bool, said: str) -> None:
    if not true:
        raise SystemExit(f"REFUSED: the runs do not show that {said}")


def paragraphs(home: Path) -> list:
    """The paragraphs of the text of a report, without its title, its figure and its last line."""
    page = (home / "loop" / "report.md").read_text(encoding="utf-8")
    kept = [p.strip() for p in page.split("\n\n")]
    return [p for p in kept if p and not p.startswith(("#", "![", "**Figure", "The details are"))]


def quoted(text: str) -> str:
    return "\n".join(f"> {line}".rstrip() for line in text.splitlines())


def criterion(home: Path, name: str) -> float:
    """By how much the information criterion rises with a term that was rejected."""
    best = json.loads((home / "loop" / "best.json").read_text())
    rows = [r for s in best["iterations"] for r in s.get("refused") or [] if r["term"] == name]
    shows(bool(rows), f"{name} is rejected")
    return -float(re.search(r"by (-?[\d.]+) with it", rows[0]["why"]).group(1))


def spectra(project: Path, out: Path) -> None:
    """The figure of the simulated spectra, and of the parts of a curve on the first of them."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from .fit import fit
    from .loop import initial
    from .look import look
    from .summary import COLORS

    _, problem, _ = initial(project)
    result = fit(problem)
    with plt.rc_context(look(15.0, 13.0)):
        fig, (a, b) = plt.subplots(1, 2, figsize=(11.0, 4.3), gridspec_kw={"wspace": 0.22})
        last = len(problem.records) - 1
        for k, rec in enumerate(problem.records):
            color, kelvin = COLORS[round(k * (len(COLORS) - 1) / last)], rec.design["temperature"]
            a.plot(rec.x, rec.y + 0.35 * k, color=color, lw=1.4)
            at = 0.96 * rec.x[-1], rec.y[-1] + 0.35 * k + 0.06
            a.text(*at, f"{kelvin:g} K", ha="right", color=color)
        a.set(xlabel="frequency (Hz)", ylabel="intensity (a.u.)", xlim=(rec.x[0], rec.x[-1]))
        first, own, width = problem.records[0], result.own[0], float(result.shared[0])
        far = (first.x - problem.centre_of(0, result.shared, own)) / width
        top = float(first.y.max())
        for low, high, shade, word, up in (
            (0.0, 0.5, "#D9E8F3", "core", 1.32),
            (0.5, 2.0, "#F6E3D3", "flank", 1.18),
            (2.0, 8.0, "#EFEFEF", "wing", 1.18),
        ):
            for side in (-1, 1):
                b.axvspan(side * low, side * high, color=shade, lw=0, zorder=0)
                if low:
                    b.text(side * min((low + high) / 2, 3.0), up * top, word, ha="center")
        b.text(0, 1.32 * top, "core", ha="center")
        b.plot(far, first.y, ".", color=COLORS[0], ms=4)
        b.set(xlabel="distance from the center, in widths", ylabel="intensity (a.u.)", xlim=(-4, 4))
        b.set_ylim(-0.12 * top, 1.5 * top)
        for ax, letter in ((a, "(a)"), (b, "(b)")):
            ax.text(0.0, 1.03, letter, transform=ax.transAxes)
        fig.savefig(out, dpi=200, bbox_inches="tight", metadata={"Software": None})
        plt.close(fig)


def page(home: Path, figures: Path) -> str:
    """The text of the tutorial, from runs in the empty folder `home`."""
    from .version import __version__

    nmr, cells = home / "my_nmr", home / "cells"
    typed("python -m twinfit example nmr my_nmr", home)
    spectra(nmr, figures / "tutorial_0.png")
    typed("python -m twinfit loop my_nmr", home)
    shutil.copy(nmr / "loop" / "report.png", figures / "tutorial_1.png")
    first = paragraphs(nmr)
    shows("change with temperature" in first[1], "the residuals change with the temperature")
    shows(all(p in first[1] for p in ("core", "flanks")), "they change in the core and the flanks")
    description = (nmr / "description.toml").read_text(encoding="utf-8")
    model = (nmr / "model.py").read_text(encoding="utf-8")

    (nmr / "terms" / "01.py").write_text(WIDER, encoding="utf-8")
    typed("python -m twinfit loop my_nmr", home)
    shutil.copy(nmr / "loop" / "report.png", figures / "tutorial_2.png")
    second = paragraphs(nmr)
    shows("no evidence for a further term" in second[1], "nothing is left after the first term")
    slides = re.search(r"log\.pdf, (\d+) slides", typed("python -m twinfit log my_nmr", home))

    (nmr / "terms" / "02.py").write_text(RIPPLE, encoding="utf-8")
    typed("python -m twinfit loop my_nmr", home)
    ripple = -criterion(nmr, "a cosine of period 3")
    (nmr / "terms" / "02.py").write_text(SLOPE, encoding="utf-8")
    typed("python -m twinfit loop my_nmr", home)
    slope = -criterion(nmr, "a slope of the baseline")
    shows(ripple > 0.0 and slope > 0.0, "the criterion rises with both terms")

    typed("python -m twinfit example satellite cells", home)
    coarse = typed('python -m twinfit scan cells "second(x)" 6 8 10 12 14 16 18', home)
    shows(
        "smallest at x = 12. " in coarse
        and "between 10 and 14 with smaller steps, down to about 0.02" in coarse,
        "the wide steps of the scan have their smallest criterion at 12",
    )
    scan = typed('python -m twinfit scan cells "second(x)" 11.96 11.98 12 12.02 12.04', home)
    top = re.search(r"at x = (\d+\.\d+), the .* from (\d+\.\d+) to (\d+\.\d+), which", scan)
    shows(top is not None, "the fine steps of the scan determine the position")
    place, low, high = (float(v) for v in top.groups())
    shows(abs(place - 12.0) < 2.0 * (high - low), "the scan finds the simulated distance")
    shows(cells.is_dir(), "the example is written")

    problem = description[: description.index("[[trace]]")].strip()
    trace = "[[trace]]" + description.split("[[trace]]")[1].rstrip()
    noise = description[description.index("[noise]") : description.index("[addenda.lever")].strip()
    lever = "[addenda.lever" + description.split("[addenda.lever")[1].rstrip()
    log = slides.group(1) if slides else ""
    return f"""# Tutorial

This tutorial leads from a set of simulated spectra to a model whose terms are tested. The commands take about five minutes on a laptop. The numbers and figures below are their output with version {__version__}.

## 1. Terms used

![Four simulated spectra at four temperatures, and the parts of a curve]({RAW}tutorial_0.png)

**Figure 1.** *The simulated spectra of this tutorial. (a) Four spectra of one resonance at four temperatures, displaced vertically. (b) The parts of a curve, on the spectrum at 290 K. The width is that of the joint fit of section 4.*

Each spectrum of Fig. 1 is a curve. A **shared parameter** has one value for all the curves, and an **own parameter** has one value for each curve. A **setting** is a condition of the experiment that changes from curve to curve, here the temperature.

The **simulated data sets** are drawn from the fitted model with the stated noise and are fitted in the same way as the data. This is a parametric bootstrap (Efron and Tibshirani, *An Introduction to the Bootstrap*, 1993). Twinfit calls them the twin of the fit.

The **excess** of a statistic S of the residuals is E = (S − m)/(q − m), where m and q are its median and its 95th percentile over the simulated data sets. A report contains many statistics. Its **critical value** is the 95th percentile, over the simulated data sets, of the largest excess of the whole report, which accounts for their number (Westfall and Young, *Resampling-Based Multiple Testing*, 1993).

The **core** of a curve ends at half a width from its center, the **flanks** at two widths and the **wings** at eight (Fig. 1b). The **asymmetry** is the difference between the two sides.

A **term** adds one effect and one parameter to the model. The **Bayesian information criterion** is χ² plus the number of parameters times the logarithm of the number of samples.

## 2. Installation

```bash
python -m pip install "twinfit[log]"
```

Twinfit needs Python 3.12 or later on Linux or macOS, with numpy and scipy. The option `log` installs matplotlib for the figures. On Windows it runs in the Windows Subsystem for Linux.

## 3. A project folder

```bash
python -m twinfit example nmr my_nmr
```

This command writes a project with four simulated spectra of one nuclear magnetic resonance, taken at 290, 300, 310 and 320 K. A project has four parts. The folder `traces/` contains one text file for each curve. The file `description.toml` states what was measured, each curve with its settings, and the noise:

```toml
{problem}

{trace}

# three more curves

{noise}
```

The file `model.py` contains the first model, here a Lorentzian line with one width for all spectra and with a height, a center and a baseline for each:

```python
{model.rstrip()}
```

The folder `terms/` is empty. It will contain the terms that you add.

## 4. The first fit

```bash
python -m twinfit loop my_nmr
```

The four spectra are fitted jointly, and 30 data sets are simulated from the fit and fitted again. The result is in `my_nmr/loop/report.md`, a page with this figure:

![The residuals of the first model at four temperatures, and the excess of their statistics]({RAW}tutorial_1.png)

**Figure 2.** *Report of the first model. (a) Residuals averaged over 25 intervals, with their standard errors. (b) Excess of each statistic of the residuals. The dashed line is the critical value.*

The report says, with its figure numbered as on this page:

{quoted(first[0])}

{quoted(first[1].replace("(Fig. 1b)", "(Fig. 2b)"))}

The report gives the part of the line and the setting along which the residuals change. It names no physical cause.

## 5. A physical term

A change of the core and the flanks together is a change of the width. A proton that exchanges with the water of the solvent has the additional width k/π, and the exchange rate k grows with the temperature. Write this as the file `my_nmr/terms/01.py`:

```python
{WIDER.rstrip()}
```

`along` multiplies the shared parameter `width` by 1 + a z, where z is the deviation of the temperature from its mean over the curves, in units of its standard deviation, and a is the new parameter. `why` states the physical reason and appears in every report. `python -m twinfit terms` lists the terms of the package, among them a second component, a pedestal, a tail, a periodic structure and three kinds of broadening.

An effect that is the same in all curves can also appear as a change with a setting, if a shared parameter of the model takes over its mean. A constant term is then worth a test too.

## 6. The second fit

Run the same command again:

```bash
python -m twinfit loop my_nmr
```

![The residuals of the second model at four temperatures, and the excess of their statistics]({RAW}tutorial_2.png)

**Figure 3.** *Report of the second model, as in Fig. 2. No statistic exceeds the critical value.*

{quoted(second[0])}

{quoted(second[1].replace("(Fig. 1b)", "(Fig. 3b)"))}

{quoted(second[2])}

A term is retained if its fit converges inside its bounds, the Bayesian information criterion decreases by more than 2, and fits of data simulated from the new model return its parameters. The visual log `my_nmr/loop/log.pdf` shows each step of the procedure in figures with captions, on {log or "a series of"} slides.

## 7. A term that the data do not require

A term that no statistic suggests is rejected. With a periodic structure as `my_nmr/terms/02.py`,

```python
{RIPPLE.rstrip()}
```

the criterion increases by {ripple:.1f}, and the model stays as it was. A rejected file can remain in the folder.

Some effects are known from theory but are too small for the data to determine. Give such a term its theoretical value and uncertainty, and fix it:

```python
term = mechanisms.pedestal(4.0, theory=(0.01, 0.005))
hold = True
```

It then adds no free parameter, and its uncertainty is propagated to the other parameters.

## 8. The next measurement

The report also estimates how much a change of the experiment would reduce the uncertainties. The description of the project lists the changes that are possible, for example

```toml
{lever}
```

The kinds are `noise`, `repeats`, `samples`, `span`, `covariate` for new values of a setting, `characterization` for a better known constant, and `setup`. Each change is applied to the simulated data sets, which are then fitted, and the report gives those that reduce the error most.

## 9. Your own data

```bash
python -m twinfit init my_project
```

This writes a `description.toml` and a `model.py` with comments. Fill them in this order.

1. Write one text file for each curve, with the abscissa and the value in two columns.
2. Describe the curves, their settings and their units in `description.toml`.
3. Write the model in `model.py`. The function `model(x, shared, own, design)` returns the curve, where `design` contains its settings. `SHARED` and `OWN` name the parameters, `START_SHARED` and `start_own(record)` give their starting values, and `BOUNDS_SHARED` limits them.
4. State the noise.

The noise can be one standard deviation (`from = "value"`), a column of the data files (`"column"`), a law of your own (`"model"`), or an estimate from the differences of neighboring samples (`"neighbors"`, the default) or from the residuals of the first fit (`"residuals"`). If a detector filters the signal, the noise of neighboring samples is correlated. State the size of the noise in this case and add `correlated = true`, or the correlation of two neighboring samples as a number. For photon counts use `python -m twinfit counts DIR`.

If the physics gives the functional form of an effect, write it into `model.py` with its constants as shared parameters. The [worked examples](EXAMPLES.md) contain five such models.

## 10. A term with an unknown position

A second component needs the distance at which it stands. `scan` fits it at several distances:

```bash
python -m twinfit example satellite cells
python -m twinfit scan cells "second(x)" 6 8 10 12 14 16 18
```

Of these distances the criterion is smallest at 12. The output then asks for smaller steps, down to about 0.02:

```bash
python -m twinfit scan cells "second(x)" 11.96 11.98 12 12.02 12.04
```

The minimum is at {place:.3f} ± {(high - low) / 2.0:.3f} in the unit of the abscissa, where the simulated distance is 12. The result is written as a term, `term = mechanisms.second({place:g})`.

## 11. A term of your own

A term that is not in the list is written as a `Mechanism`. The function `wrap` receives the model before the term and the number n of its shared parameters, and returns the model with the new parameter `shared[n]`:

```python
{SLOPE.rstrip()}
```

As `my_nmr/terms/02.py` this term increases the criterion by {slope:.1f} and is rejected. The arguments of `Mechanism` are the name of the term, its family, the name of the new parameter, its starting value and `wrap`. Bounds and a formula for the log can be added.

## 12. Several possible causes

If several effects could cause the same deviation, write a term file for each of them, as in section 5, into the folder `candidates/01/` and run

```bash
python -m twinfit turn DIR --alone
```

Twinfit fits the candidates one by one and in combination. It reports the smallest set that describes the data, the causes that no other can replace, and the groups that the data cannot separate. The [example of two causes]({BLOB}examples/two-causes/README.md) shows this on simulated spectra. An AI agent can propose the candidates, and `python -m twinfit guide` prints its instructions.

## 13. More examples

The [worked examples](EXAMPLES.md) show eleven simulated experiments from different fields. [Published CO₂ spectra and galaxy rotation curves]({BLOB}examples/README.md) are analyzed in the repository, and `python -m twinfit guide rubidium` shows spectra that I recorded.

## 14. Limits

The report gives the location, the shape and the setting of a deviation, and the physical cause remains your proposal. A retained term improves the description of the data, which does not prove that its physical reason is right.

The simulations use the stated noise. If it is wrong, the uncertainties are wrong too, so read the sentence of the report on the variance of the residuals first.

With 30 simulated data sets a correct model shows an excess above the critical value in 4 to 9% of the cases. Repeat a run with a statistic close to the critical value with `--sets 100`. A term much smaller than the noise cannot be detected, and a term that the other parameters absorb completely leaves no residual at all.

[Scope and limits]({BLOB}docs/LIMITS.md) gives the conditions under which these numbers were measured.
"""


def main(argv: list) -> int:
    if argv[1:] not in (["--write"], ["--check"]):
        print(__doc__)
        return 1
    with tempfile.TemporaryDirectory() as folder:
        home, figures = Path(folder) / "runs", Path(folder) / "figures"
        home.mkdir(), figures.mkdir()
        text = page(home, figures)
        if argv[1] == "--write":
            PAGE.write_text(text, encoding="utf-8")
            for figure in sorted(figures.glob("*.png")):
                shutil.copy(figure, FIGURES / figure.name)
            print(f"written: {PAGE} and its figures")
            return 0
    if PAGE.is_file() and PAGE.read_text(encoding="utf-8") == text:
        print("the tutorial: every output of TUTORIAL.md is what its command prints now")
        return 0
    print(
        "REFUSED: TUTORIAL.md is not the page that its commands give: python -m twinfit.tutorial --write"
    )
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
