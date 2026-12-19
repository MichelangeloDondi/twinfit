# twinfit

[![tests](https://github.com/MichelangeloDondi/twinfit/actions/workflows/ci.yml/badge.svg)](https://github.com/MichelangeloDondi/twinfit/actions/workflows/ci.yml) [![release](https://img.shields.io/github/v/release/MichelangeloDondi/twinfit)](https://github.com/MichelangeloDondi/twinfit/releases) [![python](https://img.shields.io/badge/python-3.12%20%7C%203.13%20%7C%203.14%20%7C%203.15-3776AB?logo=python&logoColor=white)](https://pypi.org/project/twinfit/) [![license: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](https://github.com/MichelangeloDondi/twinfit/blob/main/LICENSE)

twinfit finds where a fitted physical model falls short, from the residuals of a joint fit, and tests the physical terms proposed to fix it. You fit one model to several measured curves, for example spectra taken at different powers or temperatures. twinfit compares the residuals with those of a digital twin: synthetic data simulated from the fitted model with the noise estimated from the data, then fitted and analyzed in the same way. Where the real residuals stand out, it reports where on the curves the lack of fit lies (line core, flanks, wings or asymmetry), what shape it has, and which control parameter it follows, an experimental condition that changes from curve to curve (the report prints `setting`). It does not name the missing physics. You write the candidate term, and twinfit retains it where its fit converges inside its bounds, the Bayesian information criterion falls by more than 2 and the twin admits the new model. A misspecified term that mimics the missing one can also meet these conditions. Its rates are measured on synthetic curves, not on recorded data: [docs/VALIDATION.md](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/VALIDATION.md).

```
pip install twinfit
```

Linux and macOS, Python 3.12 or later.

![Public cavity ring-down spectra of CO2: what the Voigt profile and the authors' profile leave](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/twinfit/examples/figures/co2_residuals.png)

*Public cavity ring-down spectra of CO2 (Mondelain et al. 2023, Zenodo record 7687926), the R(24) line at 245 K and three pressures. Left, the residuals of the Voigt profile, right, those of the authors' speed-dependent profile, both fitted here to all temperatures at once without the authors' drift correction. On this line, one of four, twinfit locates the Voigt residual structure first at the line center, with the wings changing along the pressure. Over all temperatures the authors' profile lowers the reduced χ² of this line from 78.6 to 7.4 and still leaves structure beyond the bootstrap, for which this refit is the first suspect.*

The analyses of public and synthetic data, with the criteria met and not met: [docs/ANALYSES.md](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/ANALYSES.md).

The package grew out of the analysis of a two-photon line of rubidium, `python -m twinfit guide rubidium`.

The five-minute example, a synthetic atomic clock, in Python:

```python
import json
from twinfit import loop
from twinfit.examples import gallery

gallery.write("clock", "clock")                # the curves, their description and the first model, in the folder clock
loop.run("clock", n=0, sets=30)                # the fit, its twin of 30 synthetic sets and the report, one to two minutes
first = json.load(open("clock/loop/model_0.json"))["where"]["first_of_each_question"]
print(first["where"], "|", first["changes along"])
# the asymmetry | the core along power
```

The curves are synthetic, with a probe light shift injected into them and seeded noise. The first field says where the residual structure lies, the second what changes along which control parameter. Over 40 noise seeds the second field names the power in all 40, with the asymmetry changing along it 25 times and the core 15, so this seed gives the less common finding. You name the cause, here the light shift, and write it as a term. Five minutes: the clock below. An hour: `twinfit/TUTORIAL.md`. Other fields: `twinfit/EXAMPLES.md`.

## Uses in atomic physics

twinfit checks a line-shape or calibration model before its parameters are quoted. A term that the model omits, such as a light shift or a pressure broadening, leaves structure in the residuals unless a parameter of the model absorbs it, and twinfit reports where that structure lies and along which control parameter it changes. Its rates were measured on four terms of a synthetic line, a pressure broadening among them, and the light shift is shown on the clock example alone. It misses some: on a synthetic line whose width grows steeply along a control parameter, it locates that width first less often than its threshold requires. When a few measured curves must decide which terms a model needs, twinfit weighs each candidate term by the information criterion of the fit with and without it.

Section 1 of `twinfit/TUTORIAL.md` defines the terms used on this page.

## Purpose

A model can pass the usual test of fit and still lack an effect, a broadening, a background, a drift. The missing effect biases the fitted parameters while the reduced chi square stays near one.

twinfit starts from the data. It computes statistics of the residuals and compares each with the same statistic on synthetic curves simulated from the fitted model, its twin. Where the residuals stand out, it reports what it can read of them. It names the region of the curve, the structure (a trend, a periodic pattern, a noise that departs from its model), the amplitude, and the control parameter along which the excess varies. It also reports how far each shared parameter would move if the excess were a real term. It names no physical term in advance. At each iteration it reports what its statistics find, and you, or an agent in your place, propose the three most promising improvements of the model, each a physically motivated term or a refined approximation. A structure that none of its statistics resolves still appears as an excess.

In the terms of statistics, the twin is a parametric bootstrap from the fitted model (Efron and Tibshirani 1993). The report as a whole is a specification test by weighted moments of the residuals, calibrated by that bootstrap. A statistic stands out where it passes a familywise critical value: the 95th percentile, over the bootstrap data sets, of the largest standardized statistic in each data set. The whole report is the family (Westfall and Young 1993). A term is retained where, among its conditions, the Bayesian information criterion (Schwarz 1978) falls by more than 2, positive evidence on the scale of Kass and Raftery (1995). Section 1 of `twinfit/TUTORIAL.md` defines these terms, gives the word that the reports print for each, and lists the references.

The rates below were measured in Monte Carlo studies on the code of 0.1.3. 0.2.8 changed the fit, which they use, as the changelog describes, and they were not run again on it. They come from synthetic curves simulated from a model of my own line, whose recorded case `python -m twinfit guide rubidium` shows, and from eleven synthetic projects of other fields. No rate is measured on recorded data. The full table is `docs/VALIDATION.md` of the repository, and the changes of each version are in its `CHANGELOG.md`.

## For a model you already use

A precision measurement often rests on a model that has served for years: a line shape, the shift of a clock, a calibration curve. twinfit reads that model on your own curves, from your own `model.py`, and gives three things that its chi square does not:

- Where the residuals hold a structure that the twin of the fit does not: its region, its kind and the control parameter along which it grows. Beside it stand the shapes that would quiet it, each measured on the twin, for you or your agent to name the physical term behind it.
- How much each shared parameter changes when the fit is repeated with other loss functions, compared with the change expected for a correct model. Beside the fit's value stands the combined estimate of the families of statistics. A gap of more than about 3 of its scatter can indicate that the model lacks a term (Hausman 1978), though its power is not yet counted.
- Which parameters are not identifiable separately from the curves, and which combinations of them are.

So the value that you quote comes with a check of the model behind it, and a term that the check asks for is tried against its twin before it is retained. The five minutes below are a simplified case of this kind: a clock line whose center moves with the power of its probe. There an ordinary fit of each center, then a line through the centers against the power, gives the same numbers. What the package adds is where the lack of fit lies and along which control parameter, found with no prior idea where to look, and a check of what remains against the twin.

## Continuing this work

The source, and the test bench on which the rates were estimated, with the checks of its tables: https://github.com/MichelangeloDondi/twinfit. `twinfit/CONTINUING.md`, beside the file that the last line of `python -m twinfit guide readme` names, is for a researcher who takes the work over. To cite twinfit: `CITATION.cff` of the repository, which GitHub shows as "Cite this repository", with the version that `python -m twinfit --version` prints, or the DOI of every version, https://doi.org/10.5281/zenodo.24731495. It is under the MIT license, `twinfit/LICENSE`.

## Method

1. One model is fitted to all the curves at once, with parameters shared by the curves and parameters of each curve.
2. The residuals are read through families of statistics: generalized moments under several kernels, sums over windows along the abscissa and along the value, and the same on transformations of the value. The structure is read by a slow trend, by Fourier scans, by the Hilbert transform of the fitted curve and by wavelets. The cost of each residual is read by chi functions over all the residuals, in windows of position and in bands of its value. Each is compared with its value on the twin, synthetic curves simulated from the fit with the noise model of the curves, fitted and analyzed in the same way.
3. The report gives what the fitted parameters cannot reproduce, and says where the model fails and along which control parameter.
4. You, or an agent in your place, write the effect as a term. twinfit retains it if its fit converges inside its bounds, the Bayesian information criterion falls by more than 2, and the twin admits the new model. A term of solid physical ground is better added whatever any information criterion says. In its file, `keep = True` retains it regardless of the information criterion, and `hold = True` with its theory fixes it at that value. Each iteration closes with three proposals for the model and three for the experiment.

![A fit that looks right, read against its twin](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/twinfit/examples/figures/against_the_twin.png)

*The best of three early blind runs of an agent on eight synthetic curves of the line of `RUBIDIUM.md`. (a, b) Iteration 2, model 1, chi square 1.014 a degree of freedom. (c, d) The residuals summed in pairs of windows at six scales along the density. On a simulated data set of the twin the sums are noise about zero. (e, f) Model 1 lies beyond all 100 simulated data sets of its twin, model 3 within them. The figure prints `records` for the curves and `sets` for the simulated data sets.*

## Output

The best model and, for each parameter, its uncertainty in five parts given separately. Three are its uncertainty: the standard error of the estimate, which the report prints as a standard deviation `of the fit`, the uncertainty carried from theory, and the half range over the models that the curves cannot distinguish, which is not a standard deviation. Two check the first: its coverage on the twin and its bias there. No standard deviation is given where the curves determine only a combination. For parameters correlated beyond 0.9, best.md adds what the curves do determine: each such combination, with the standard deviation to quote. It also gives the values in windows about the center and off the peak, each set against the fit.

![Iteration by iteration](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/twinfit/examples/figures/turn_by_turn.png)

*The same run, iteration by iteration, which the figure labels `turn`. With model 1 the amplitude of its term reads 31 standard deviations too large at a chi square of 1.014. A width that varies along the density takes it to 6.9 standard deviations, a width of each curve to 0.7, inside the band of 1.96 standard deviations that the figure shades and labels `within 1.96 of its own bars`. The run found three of the four terms and missed the smallest. It is the best of three early runs, and one run scored against its truth found two of the four.*

## Rates measured on synthetic projects

Each rate is given with its standard error. Three fall below their thresholds. The full table, written from the study tables by `docs/validation.py`, is `docs/VALIDATION.md`.

| quantity | rate | realizations | threshold |
|---|---|---|---|
| location of an omitted term ranked first or tied, pooled over four terms at full size | 0.760 ± 0.011 | 1600 | at least 0.60, met |
| the same for a width growing steeply along a control parameter | 0.448 ± 0.025 | 400 | at least 0.60, **not met** |
| control parameter along which the term varies ranked first | 0.551 ± 0.018 | 800 | at least 0.60, **not met** |
| first finding on a benchmark of injected shapes, pooled over location, shape, noise and control parameter | 0.480 ± 0.079 | 40 | at least 0.50, **not met** |
| false positives against the bootstrap of the case, five true models | 0.0815 ± 0.0061 | 2000 | at most 0.12, met |
| coverage of the standard errors of the four omitted terms, under two noise models estimated from my recorded traces, eight values | 0.689 to 0.744 | 390 to 400 each | 0.62 to 0.75, met, band set after earlier tables were read |
| an unneeded term rejected (a pedestal four times wider than the line) | 1.000, at least 0.993 at 95 percent | 400 | at least 0.85, met |
| the fifth term of the model reached | 0.9725 ± 0.0082 | 400 | at least 0.80, met |
| eleven projects of other fields, pooled over every question | 0.730 ± 0.021 | 440 | at least 0.50, met |

False positives on a correct model: 0.080 ± 0.017 of 250 simulated cases, each tested against its own twin at the default of 30 simulated data sets, within a threshold of 0.12 that was set while an earlier estimate of 0.188 stood. This is the false-positive rate of the test when its critical value is estimated from 30 bootstrap realizations.

The validation criterion on the location is scored against the location that the package finds on noiseless traces of the same term, and a tie of two locations is credited, so one location of four agrees by chance on a quarter of the realizations and on a half where two tie (`docs/DECISIONS.md`). An omitted term at half its full size is located first on 0.0838 ± 0.0069 of 1600 realizations. On one project of other fields, the daily returns of a stock index, the reference finding called for heavy tails in the noise, and the report located the structure first in the wings, where those tails are, on 32 of 40 realizations and gave the reference finding on none. No study has tested whether the reference or the report is at fault.

In a separate study at matched false-positive rates, twinfit detected an omitted term more often than the best of seven standard residual tests on one condition of seven, and on the six others the difference was not distinguishable from zero (`docs/analyses/checks` of the repository).

## What it cannot do

- It names no physical term. It says where the residuals hold a structure, of which kind and along which control parameter, and the term behind it is yours, or your agent's, to write.
- An effect that a parameter of the model can absorb leaves nothing in the residuals, and a model that its twin admits is not thereby complete.
- Its rates were measured on synthetic curves, whose truth is known, and three of them fall below their thresholds, as the table above shows.
- Its use by an AI agent is not validated: the runs shown above are the best of three early blind runs, and the one run scored against its truth found two of the four terms.
- To say along which control parameter a lack of fit changes, it needs several curves taken at different values of that parameter.
- While the model of the mean is misspecified, its findings on the noise take the lack of fit for noise: read them once the mean is correct.
- The twin simulates the noise model that the description gives it, so a misspecified noise model makes a misspecified twin. `python -m twinfit matrix DIR` says which statistic is sensitive to which noise model.
- The refinement procedure reads its stored steps from the project folder with pickle, which can run code: never run it on a folder from an untrusted source.
- By default the noise of each sample is read from its neighboring samples before any fit, so the line's own curvature counts as noise where the line is sharp. Give the noise in the description where you know it.

## By hand or with an agent

`twinfit/TUTORIAL.md` takes you from a first project to the best model, `twinfit/agent/TUTORIAL.md` does the same for an agent, and `twinfit/agent/AGENT.md` lets an agent work with you. At each iteration it proposes the three most likely improvements of the model. Each is a term of physical origin, with the location, the kind and the control parameter of the finding that it accounts for, and its reasons. It then asks you what to do, proceeds with one of them or with something else of yours, or chooses itself and says why. `DIR/agent.toml` decides which: `chooses = "researcher"` or `chooses = "agent"`. Without an agent, the package is yours to drive. `python -m twinfit loop DIR` on your model and terms gives every reading against its twin, `python -m twinfit matrix DIR` what each family reads, and `scan` and `traces` the rest. Its statistical tools can thus be checked on your own problem. `twinfit/EXAMPLES.md` holds eleven projects of other fields.

## Requirements and installation

Python 3.12 or later, numpy 2.5 or later, scipy 1.16 or later, and matplotlib for the visual log. numpy 2.5 is the oldest version tested, and it requires Python 3.12. The test bench of the repository reads its tables on the Python that made them, 3.14. On another version, its checks, except that of the worked examples, whose digest hashes bytes, report the tables as made from other files, and a study that is run again stores its own rows. On Windows the refinement procedure cannot start, because it locks its files with `fcntl`. pip replaces older versions of numpy and scipy, so use a virtual environment of its own.

```
python -m venv .venv
. .venv/bin/activate
pip install twinfit
```

`pip install "twinfit[log]"` adds matplotlib. From a copy of the source, `pip install /path/to/the/source`.

On a computer with no Python and no administrator password, `uv` installs everything in your own folders:

```
mkdir -p uv && curl -fsSL https://github.com/astral-sh/uv/releases/latest/download/uv-aarch64-apple-darwin.tar.gz | tar -xz -C uv --strip-components=1
```

On an x86_64 Linux machine the archive is `uv-x86_64-unknown-linux-gnu.tar.gz`, on an arm64 Linux one `uv-aarch64-unknown-linux-gnu.tar.gz`, in the same line.

```
uv/uv python install 3.14
uv/uv venv --python 3.14 venv
uv/uv pip install --python venv/bin/python "twinfit[log]"
```

On another machine, use the uv download for that machine. `UV_PYTHON_INSTALL_DIR`, `UV_CACHE_DIR` and `MPLCONFIGDIR` move the caches of uv and matplotlib out of your home folder when it cannot be written. uv also tries to link its Python under `~/.local/bin` and warns when it cannot. The install works regardless. Then `source venv/bin/activate`, and start at the second line of the five minutes.

## Five minutes: an atomic clock at five probe powers

![The five-minute example: the lack of fit of one Lorentzian line against its twin](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/twinfit/examples/figures/clock_where.png)

*The five-minute example below, as twinfit plots it. Five spectra of a clock transition, at probe powers from 2 to 10 µW, are fitted with one Lorentzian line whose center is the same at every power. Each row is one spectrum's residuals in units of the noise, orange past 1.96. The report finds the asymmetry and the flanks beyond the band that the twin's 30 simulated data sets span. The lack of fit is antisymmetric about the center, and its sign flips from low to high power, so the center moves with the probe power. A probe light shift is the usual cause, and a reference drifting while the powers are taken in order would look the same.*

This example is simplified. A clock line probed by a Rabi pulse is not a Lorentzian, its height or width changes with the probe power, and its noise is the projection noise of the atoms. The example has only a center that moves with the power, on white noise. The lack of fit of the first model is plain, a reduced chi-square far above one, and the example shows where the package locates it.

Reading the first example: a core that changes alone could be a width that grows with power. An odd residual whose sign flips with power is a center that moves. You name the cause, here the probe light shift. The finding printed above is that of the example's seeded noise. Over 40 noise seeds the second field names the power on all 40, "the asymmetry along power" 25 times and "the core along power" 15 times, so the line printed above is the less common finding. The report also prints "a noise that grows with the signal". Here that finding is false: the example simulates white noise, and what grows is the lack of fit of the mean. Read the findings on the noise after the mean is corrected. On the command line the same is `python -m twinfit example clock clock`, then `python -m twinfit loop clock`. An AI agent can also drive the refinement procedure, choosing each term itself: `twinfit/agent/AGENT.md`. No agent has yet worked this example, and the agent-driven use is not validated (`docs/ROADMAP.md` of the repository, version 0.4.0). The folder must not exist yet: `gallery.write` raises an error for one that holds a project.

```
pip install twinfit
python -m twinfit example clock clock
python -m twinfit loop clock
```

The second line writes a project into `clock`: five resonances of a clock transition against the detuning of the probe, at 2 to 10 µW. Its first model is one Lorentzian line of one width and one center. The powers were read by a photodiode calibrated within 2 percent, which `clock/description.toml` holds as an ansatz under `power scale`. The truth of the project is in the worked examples, `python -m twinfit guide examples`.

The refinement procedure fits the five curves at once, compares their residuals with those of 30 data sets simulated from the fit, and writes `clock/loop/model_0.md`. Its section "Where to search" gives the first finding for each question. The largest excess that names a part of the curves is here the question `changes along`:

```
| changes along | which part of the residuals changes from curve to curve along a setting, read on the residuals themselves | the core along power | 28522.0 |
```

The report names no term, and its next finding along the power is the asymmetry, at about 24 000, against 29 000 for the core. The physics does: a core and an asymmetry that change with the power of the probe point to a center that moves with the power, as a light shift does, which the first model lacks. Write it into `clock/model.py`. The center at a power P becomes the clock frequency plus the light shift times P:

```python
"""A model of one's own: the centre of the line moves with the power of the probe, the light shift, from the frequency of
the clock at no power, which the model then measures."""
import numpy as np

SHARED = ("width", "clock frequency", "light shift")      # the full width, in Hz, the centre at no power less the nominal frequency, in Hz, and its shift, in Hz for each microwatt
OWN = ("height", "background")                           # of each record
START_SHARED = [1.0, 0.0, 0.0]
BOUNDS_SHARED = ([0.05, -3.0, -1.0], [10.0, 3.0, 1.0])
HELD = {"power scale": 1.0}                              # the powers read times this, calibrated within 2 per cent, which description.toml holds
NAME = "one Lorentzian line whose centre moves with the power"
EQUATION = r"$\frac{h}{1 + (2\,(x - \nu_0 - \delta\,P)/w)^2} + b$"          # the model in LaTeX, which the visual log typesets
LETTERS = {"h": "the height", r"\nu_0": "the clock frequency", r"\delta": "the light shift for each microwatt", "P": "the power", "w": "the width", "b": "the background"}          # each letter of EQUATION, which the visual log writes under it


def model(x, shared, own, design):
    centre = shared[1] + shared[2] * design["power"] * HELD["power scale"]
    return own[0] / (1.0 + (2.0 * (x - centre) / shared[0]) ** 2) + own[1]


def start_own(record):
    base = float(np.median(record.y))
    return [float(record.y.max() - base), base]
```

Run `python -m twinfit loop clock` again. The report has no finding above its critical value, so that none of its lines reads `beyond the twin`, and `clock/loop/best.md` reports:

```
- clock frequency: 0.12000 ± 0.00038 of the fit
- light shift: 0.025051 ± 0.000058 of the fit ± 0.00050 of theory
```

The clock frequency is the center at no power, in Hz from the nominal frequency. The light shift is its slope, in Hz per µW of the photodiode reading. The uncertainty that best.md labels "of theory" is the 2 percent calibration of the power. A scale error moves the slope and leaves the zero-power center unchanged, while an offset of the photodiode, which this example does not simulate, would move it. After `model.py` is replaced, the refinement procedure calls it model 0, the first model of that run. Compare both with the truth in the worked examples.

On the first model that `example clock` writes, whose shared parameter `centre` is the center of the line, a term file `clock/terms/01.py` of three lines, `from twinfit import mechanisms`, `term = mechanisms.along("centre", "power")` and `why = "the line moves with the power of the probe"`, finds the same light shift. The package asks the reason `why` of each term file, in six words or more (`twinfit/TUTORIAL.md`, section 5). The term file reads the light shift as the line of the center along the power that `best.md` derives from the amplitude of the term. It finds the same clock frequency at power 0 to the digit, but does not carry the 2 percent calibration. It also scales the center about its value at the mean power, so it fails where that center sits at the nominal frequency (`twinfit/TUTORIAL.md`, section 14). Where the physics gives the functional form, write it in `model.py`.

Each run takes one to two minutes on a laptop. The refinement procedure writes `clock/loop/` again at each run, so copy it to keep a report. `best.md` may ask for more simulated data sets, here `--sets 100`, before a value is quoted. `python -m twinfit guide tutorial` prints the tutorial and `python -m twinfit guide examples` the worked examples.

`python -m twinfit guide rubidium` shows a real case: recorded traces of the two photon line of rubidium, as plots, with what the package reads on them.

## A project from measured curves

`python -m twinfit init DIR` writes the starting files of a project: `description.toml`, a first `model.py`, an empty list of terms `list_of_terms.py`, and, for an agent, a page of its instructions and a skill. Where the noise is correlated over neighboring samples, the default estimate is too small and the twin simulates too little noise, so `python -m twinfit thin` comes first. Each curve is one comma-separated file whose first line names its columns, without a comment line or a byte order mark. The noise of the samples is given in one of five ways: one value, a column of each file, the neighboring samples, what the first model leaves, or your own noise model in `model.py`. Where the instrument joins neighboring samples, `correlated = true` under `[noise]` has the twin simulate each curve's noise with the correlation of its residuals, so that the report judges the curves against their own noise. Section 9 of the tutorial writes such a project in full.

## Commands

```
python -m twinfit example rubidium DIR  writes into DIR the synthetic traces of the real case of `guide rubidium`: eight
                                            traces of the model of five terms whose values follow their joint fit, each with
                                            the height and the noise of its recorded trace, their description and a first
                                            model of one Lorentzian line
python -m twinfit example NAME DIR [--noise L] [--kind K]
                                       writes a worked project into DIR: chromatography or nmr, or an example of twinfit/EXAMPLES.md.
                                       An example of the gallery alone takes the two options: its noise L times its own, 0 for none drawn, and its kind K, white or correlated, or counts for the examples of a counter alone
python -m twinfit init DIR             writes the starting files of a project into DIR
python -m twinfit loop DIR [--n N] [--sets S] [--max-seconds T] [--workers W] [--dictionary]
                                       fits, reads and reports each model of the project in DIR, and fits the terms written in DIR/terms,
                                       up to N term files, 10 by default, each twin on S synthetic sets, 30 by default and 30 at least.
                                       With T, a run past T seconds of the clock stops at the end of its step and is refused, and the
                                       last whole run stays in DIR/loop. DIR/loop.reuse keeps each costly step, so the next run reads
                                       back what the files, records and fit have not changed, and a stopped run goes on where it stopped. With W, the twins of each model's proposals run side by side
                                       on W cores, every core by default, with the same numbers
                                       With --dictionary, the package's own list of generic terms is set against the residuals beside
                                       your list, list_of_terms.py: asked by you alone, since the package is for the term nobody suspects
python -m twinfit terms                lists the terms of its table, the name that best.md gives each, and the form of a term file. Its first table omits `exponential_width()`, which a term file can name and which runs, a known issue of docs/ROADMAP.md
python -m twinfit card                 how to write a term file, of the package or of your own, in one page
python -m twinfit log DIR              draws the visual log of the last run in DIR
python -m twinfit wait DIR [--timeout S]  waits up to S seconds for the loop that runs in DIR, 540 by default, and prints its last page for an agent
python -m twinfit literature DIR       the brief of the search of the literature that the description asks, for an agent to run
python -m twinfit scan DIR TERM X...   fits a term whose distance, stretch, period or power is chosen, at each value X
python -m twinfit matrix DIR           what every family reads on the model of DIR, and which statistic sees which law of the noise
python -m twinfit traces DIR NAME=BAR  how many times each record is to be taken for the shared parameter NAME to reach the bar BAR, read on the twin
python -m twinfit counts DIR [--floor F] writes a copy of DIR whose curves carry the noise of a counter, from the fitted values of the best model
python -m twinfit thin DIR N           writes up to three copies of DIR beside it, each keeping one sample in every N, for a noise correlated over N samples
python -m twinfit guide                prints the protocol for an agent that drives the package
python -m twinfit guide manual         prints the older manual path, for a model that one file model.py cannot hold
python -m twinfit guide examples       prints the gallery, twinfit/EXAMPLES.md: projects of other fields with their truth
python -m twinfit guide tutorial       prints the tutorial, twinfit/TUTORIAL.md, and `guide readme` this page, each with its path
python -m twinfit guide agent-tutorial prints the tutorial for an agent, twinfit/agent/TUTORIAL.md, with its path
python -m twinfit --version            prints the number of the package
python -m twinfit guide rubidium       prints a real case, recorded traces of a line of rubidium as plots, with the folder of its figures
python -m twinfit walk [HIDDEN] [DIR]  walks one rung of that older manual path, on synthetic records with a hidden term
python -m twinfit.tutorial --check     runs every command of the tutorial again, with matplotlib, and says whether an output changed
```

The tutorial, from a first project to the best model, is `twinfit/TUTORIAL.md`. Its first project is written by `python -m twinfit example nmr my_nmr`.
