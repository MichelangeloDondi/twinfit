# twinfit

[![PyPI](https://img.shields.io/pypi/v/twinfit)](https://pypi.org/project/twinfit/) [![the five-minute example on Python 3.12 to 3.15](https://github.com/MichelangeloDondi/twinfit/actions/workflows/ci.yml/badge.svg)](https://github.com/MichelangeloDondi/twinfit/actions/workflows/ci.yml) [![MIT license](https://img.shields.io/badge/license-MIT-blue)](https://github.com/MichelangeloDondi/twinfit/blob/main/LICENSE) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24731495.svg)](https://doi.org/10.5281/zenodo.24731495)

twinfit tests whether a fitted model misses an effect, and where, by reading the fit's residuals against a digital twin of the measurement. You fit one model to several measured curves, for example spectra taken at different powers or temperatures. twinfit compares the residuals with those of a digital twin: synthetic data drawn from the fitted model with the noise estimated from the data, then fitted and analyzed in the same way. Where the real residuals stand out, it reports where on the curves the misfit sits (line core, flanks, wings or asymmetry), what shape it has, and which experimental setting it follows. It does not name the missing physics. You write the candidate term, and twinfit keeps it where its fit ends inside its bounds, the Bayesian information criterion falls by more than 2 and the twin admits the new model. A wrong term that mimics the missing one can also meet these conditions. Its rates are measured on synthetic curves: [docs/VALIDATION.md](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/VALIDATION.md).

```
pip install twinfit
```

Linux and macOS, Python 3.12 or later, the oldest Python that numpy 2.5 runs on (see Requirements and installation).

![Public cavity ring-down spectra of CO2: what the Voigt profile and the authors' profile leave](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/twinfit/examples/figures/co2_residuals.png)

*Public cavity ring-down spectra of CO2 (Mondelain et al. 2023, Zenodo record 7687926): the R(24) line at 245 K and three pressures. Left, the Voigt profile, and right, the authors' speed-dependent profile, both fitted here to every temperature at once, without the authors' drift correction. On this line, the one of four where it does so, twinfit puts the Voigt's misfit first at the line center, with the wings changing along the pressure. Over all temperatures the authors' profile lowers this line's reduced chi square from 78.6 to 7.4, and still leaves a misfit beyond its twin, for which this refit is the first suspect.*

Every result, the criteria it met and missed, and which of them came after a fit: [docs/ANALYSES.md](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/ANALYSES.md).

The package grew out of the analysis of a two-photon line of rubidium, `python -m twinfit guide rubidium`.

The five-minute example, a synthetic atomic clock, in Python:

```python
import json
from twinfit import loop
from twinfit.examples import gallery

gallery.write("clock", "clock")                # the curves, their description and the first model, in the folder clock
loop.run("clock", n=0, sets=30)                # the fit, its twin of 30 synthetic sets and the report, about a minute
first = json.load(open("clock/loop/model_0.json"))["where"]["first_of_each_question"]
print(first["where"], "|", first["changes along"])
# the asymmetry | the core along power
```

The curves are synthetic, a probe light shift planted in them, their noise seeded. The first field says where the misfit sits, the second what changes along which setting. Over 40 seeds the second field always names the power, with the asymmetry changing along it 25 times and the core 15, so this seed gives the less common answer. You name the cause, here the light shift, and write it as a term. Five minutes: the clock below. An hour: `twinfit/TUTORIAL.md`. Other fields: `twinfit/EXAMPLES.md`.

## Uses in atomic physics

Two uses come first. Before the parameters of a line-shape or calibration model are quoted, twinfit checks the model. A term that the model omits, such as a light shift or a pressure broadening, leaves a structure in the residuals unless a parameter of the model absorbs it. twinfit reports where that structure sits and along which setting it changes, at the rates below. Those rates were counted on four terms of a synthetic line, a pressure broadening among them, and the light shift is shown on the clock example alone. It does not always find them: on a synthetic line whose width grows steeply along a setting, it puts that width's place first less often than its threshold asks. And when a few measured curves must decide which terms a model needs, twinfit weighs each candidate term by the information criterion of the fit with and without it.

> Section 1 of `twinfit/TUTORIAL.md` defines the terms used on this page.

## Purpose

A model can pass the usual test of fit and still lack an effect, a broadening, a background, a drift. The missing effect biases the fitted parameters while the reduced chi square stays near one.

twinfit starts from the data. It computes statistics of the residuals and compares each with the same statistic on synthetic curves drawn from the fitted model, its twin. Where the residuals stand out, it reports what it can read of them. It names the region of the curve, the structure (a trend, a periodic pattern, a noise off its law), the size, and the setting along which the excess varies. It also reports how far each shared parameter would move if the excess were a real term. It names no physical term in advance. At each turn it reports what its statistics find, and you, or an agent in your place, propose the three most promising improvements of the model, each a physically motivated term or a refined approximation. A structure that none of its statistics resolves still appears as an excess.

In the terms of statistics, the twin is a parametric bootstrap from the fitted model (Efron and Tibshirani 1993). The report as a whole is a specification test by weighted moments of the residuals, calibrated by that bootstrap. A statistic stands out where it passes a familywise critical value: the 95th percentile, over the bootstrap sets, of each set's largest standardized statistic. The whole report is the family (Westfall and Young 1993). A term is kept where, among its conditions, the Bayesian information criterion (Schwarz 1978) falls by more than 2, positive evidence on the scale of Kass and Raftery (1995). Section 1 of `twinfit/TUTORIAL.md` maps the words of these pages to the names that the statistics literature uses, with the references.

The shares below were counted on the code of 0.1.3. Version 0.2.0 changes no file that four of those counts ran, and adds one module, read only when a description asks for it. The gallery's count was made again on the code of 0.2.0, each of its 440 draws equal to 0.1.3's. Version 0.2.1 changes words and one key of a proposal, and no number that a count reads: the tables of the counts are keyed to it. Version 0.2.2 changes pages alone, and 0.2.3 the place of one legend in a figure, and the tables are keyed to it. The shares come from synthetic curves drawn from a model of the author's own line, whose recorded case `python -m twinfit guide rubidium` shows, and from eleven synthetic projects of other fields. No share is counted on recorded data. They are in full in `docs/VALIDATION.md` of the repository, and the changes of each version in its `CHANGELOG.md`.

## For a model you already use

A precision measurement often rests on a model that has served for years: a line shape, the shift of a clock, a calibration curve. twinfit reads that model on your own curves, from your own `model.py`, and gives three things that its chi square does not:

- Where the residuals hold a structure that the twin of the fit does not: its region, its kind and the setting along which it grows. Beside it stand the shapes that would quiet it, each measured on the twin, for you or your agent to name the physical term behind it.
- How much each shared parameter changes when the fit is repeated with other loss functions, compared with the change expected for a correct model. Beside the fit's value stands the combined estimate of the families of statistics. A gap of more than about 3 of its scatter can indicate that the model lacks a term (Hausman 1978), though its power is not yet counted.
- Which parameters the curves cannot tell apart, and the combinations of them that they can.

So the value that you quote comes with a check of the model behind it, and a term that the check asks for is tried against its twin before it is kept. The five minutes below are a simplified case of this kind: a clock line whose center moves with the power of its probe. There an ordinary fit of each center, then a line through the centers against the power, gives the same numbers. What the package adds is where the miss is and along which setting, found with no prior idea where to look, and a check of what remains against the twin.

## Continuing this work

Source and the bench the shares were counted on, with the checks of its counts: https://github.com/MichelangeloDondi/twinfit. `twinfit/CONTINUING.md`, beside the file that the last line of `python -m twinfit guide readme` names, is for a researcher who takes the work over. To cite twinfit: `CITATION.cff` of the repository, which GitHub shows as "Cite this repository", with the version that `python -m twinfit --version` prints, or the DOI of every version, https://doi.org/10.5281/zenodo.24731495. It is under the MIT license, `twinfit/LICENSE`.

## Method

1. One model is fitted to all the curves at once, with parameters shared by the curves and parameters of each curve.
2. The residuals are read through families of statistics: generalized moments under several kernels, sums over windows along the abscissa and along the value, and the same on transformations of the value. The structure is read by a slow trend, by Fourier scans, by the Hilbert transform of the fitted curve and by wavelets. The cost of each residual is read by chi functions over all the residuals, in windows of position and in bands of its value. Each is compared with its value on the twin, synthetic curves drawn from the fit with the noise law of the records, fitted and read the same way.
3. The report keeps what the fitted parameters cannot produce and says where the model misses and along which setting.
4. You, or an agent in your place, write the effect as a term. twinfit keeps it if its fit ends inside its bounds, the Bayesian information criterion falls by more than 2, and the twin admits the new model. A term of solid physical ground is better added whatever any information criterion says. In its file, `keep = True` keeps it without the criterion, and `hold = True` with its theory holds it at that value. Each turn ends with three proposals for the model and three for the experiment.

![A fit that looks right, read against its twin](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/twinfit/examples/figures/against_the_twin.png)

*The best of three early blind runs of an agent on eight synthetic curves of the line of `RUBIDIUM.md`. (a, b) Turn 2, model 1, chi square 1.014 a degree of freedom. (c, d) The residuals summed in pairs of windows at six scales along the density. On a set of the twin the sums are noise about zero. (e, f) Model 1 lies beyond all 100 sets of its twin, model 3 within them.*

## Output

The best model and, for each parameter, its uncertainty in five parts kept separate. Three are its uncertainty: the standard error of the fit, the uncertainty carried from theory, and the spread over the models the records cannot tell apart. Two check the first: its coverage on the twin and its bias there. No bar is given where the records fix only a combination. best.md adds what the records tell apart of parameters correlated beyond 0.9: each combination they hold, with the bar to quote. It also gives the values in windows about the center and off the peak, each set against the fit.

![Turn by turn](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/twinfit/examples/figures/turn_by_turn.png)

*The same run, turn by turn. With model 1 the size of its term reads 31 bars too large at a chi square of 1.014. A width that varies along the density takes it to 6.9 bars, a width of each curve to 0.7, within its bars. The run found three of the four terms and missed the smallest. It is the best of three early runs, and one run scored against its truth found two of the four.*

## Shares measured on synthetic projects

Each share with its standard error. Three stand outside their thresholds, read against `docs/VALIDATION.md`, the full table, which `docs/validation.py` writes from the tables.

- The place of a hidden term, put first or tied for first: 0.760 ± 0.011 of 1600 draws, pooled over four terms, each left out of a five-term model at its full size. It is scored against the place that the package reads on noiseless traces of the same term. One place of four agrees by chance on a quarter of the draws, and on a half where two places tie (decision 6 of `docs/DECISIONS.md`). One of the four terms, the width that grows steeply along a setting, falls short of its own threshold, as the third line says. At half that size the place is put first on 0.0838 ± 0.0069 of 1600 draws, a reading with no threshold: a term of half the twin's size is rarely located.
- The setting along which the term varies, named first: 0.551 ± 0.018 of 800 draws, below its threshold of 0.60.
- The place of a width that grows steeply along a setting: 0.448 ± 0.025 of 400 draws, below its threshold of 0.60.
- What the report puts first on a bench of planted shapes, pooled over its questions of place, shape, noise and setting: 0.480 ± 0.079 of 40 draws, below its threshold of 0.50.
- False alarms on a model with nothing missing, at the default of 30 sets against the draw's own twin: 0.080 ± 0.017 of 250 draws, within its ceiling of 0.12. That ceiling is above the rate of about 0.076 that a line read on 30 sets gives by its construction, and was set while an earlier reading of 0.188 stood (`docs/DECISIONS.md` of the repository). Against the twin of the case, five right models: 0.0815 ± 0.0061 of 2000, its bar from those draws alone, the five twins each made once.
- The bar of the width that grows steeply along a setting holds the truth on 0.744 ± 0.022 of 399 draws, under a noise law read from the author's recorded traces. That is within its band of 0.62 to 0.75, which was set after earlier tables were read (`docs/DECISIONS.md`). The eight readings of this criterion run from 0.689 to 0.744.
- A term that the model does not need, refused: 1.000 of 400 draws, at least 0.993 at 95 percent. It is one spurious term, a pedestal four times wider than the line, offered last on a model that holds every true term.
- The fifth term of the synthetic model reached: 0.9725 ± 0.0082 of 400.
- Eleven projects of other fields, pooled over every question: 0.730 ± 0.021 of 440 draws, the place of the misfit alone 0.662 ± 0.037 of 160. On one project, the daily returns of a stock index, the key asked the noise for heavy tails, which the histogram's mean carries instead. The report put the misfit first in the wings, where those tails are, on 32 of 40 draws, and the key's answer on none. Whether the key or the report is at fault, no count has tested.

## What it cannot do

- It names no physical term. It says where the residuals hold a structure, of which kind and along which setting, and the term behind it is yours, or your agent's, to write.
- An effect that a parameter of the model can absorb leaves nothing in the residuals, and a model that its twin admits is not thereby complete.
- Its shares were counted on synthetic curves, whose truth is known, and three of them stand below their thresholds, as the list above says.
- Its use by an agent is not validated: the runs drawn above are the best of three early blind runs, and the one run scored against its truth found two of the four terms.
- To say along which setting a miss changes, it needs several curves taken at different values of that setting.
- While the model's mean is wrong, its answers on the noise read the miss as noise: read them once the mean is right.
- The twin draws the law of the noise that the description gives it, so a wrong law makes a wrong twin. `python -m twinfit matrix DIR` says which statistic sees which law of the noise.
- The loop reads its kept steps from the project folder with pickle, which can run code: never run it on a folder from an untrusted source.
- By default the noise of each sample is read from its neighboring samples before any fit, so the line's own curvature counts as noise where the line is sharp. Give the noise in the description where you know it.

## By hand or with an agent

`twinfit/TUTORIAL.md` takes you from a first project to the best model, `twinfit/agent/TUTORIAL.md` does the same for an agent, and `twinfit/agent/AGENT.md` lets an agent work with you. At each turn it proposes the three most likely improvements of the model. Each is a term of physical origin, with the place, the kind and the setting of the report that it fills, and its reasons. It then asks you what to do, proceeds with one of them or with something else of yours, or chooses itself and says why. Your setting decides: `DIR/agent.toml`, `chooses = "researcher"` or `chooses = "agent"`. Without an agent, the package is yours to drive. `python -m twinfit loop DIR` on your model and terms gives every reading against its twin, `python -m twinfit matrix DIR` what each family reads, and `scan` and `traces` the rest. Its statistical tools can thus be checked on your own problem. `twinfit/EXAMPLES.md` holds eleven projects of other fields.

## Requirements and installation

Python 3.12 or later, numpy 2.5 or later, scipy 1.16 or later, and matplotlib for the visual log. numpy 2.5 is the oldest numpy taken, since it convolves 12.5 times faster than numpy 1.26 on the Mac where the package was counted, and numpy 2.5 does not run on Python 3.11. The package's own code starts on Python 3.11. The bench of the repository reads its tables on the Python that made them, 3.14. On another version, its checks, except the gallery's, whose digest hashes bytes, report the tables as made from other files, and a count made again keeps its own rows. On Windows the loop cannot start, because it locks its files with `fcntl`. pip replaces older versions of numpy and scipy, so use a virtual environment of its own.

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

![The five-minute example: the misfit of one Lorentzian line against its twin](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/twinfit/examples/figures/clock_where.png)

*The five-minute example below, as twinfit draws it. Five spectra of a clock transition, at probe powers from 2 to 10 µW, are fitted with one Lorentzian line whose center is the same at every power. Each row is one spectrum's residuals in units of the noise, orange past 1.96. The report finds the asymmetry and the flanks beyond the band that the twin's 30 synthetic data sets span. The misfit is antisymmetric about the center, and its sign flips from low to high power, so the center moves with the probe power. A probe light shift is the usual cause, and a reference drifting while the powers are taken in order would look the same.*

This example is simplified. A clock line probed by a Rabi pulse is not a Lorentzian, its height or width changes with the probe power, and its noise is the projection noise of the atoms. The example keeps only a center that moves with the power, on white noise. The first model's misfit is plain, a reduced chi-square far above one, and the example shows where the package puts it.

Reading the first example: a core that changes alone could be a width that grows with power. An odd residual whose sign flips with power is a center that moves. You name the cause, here the probe light shift. The answer printed above is that of the example's seeded noise. Over 40 noise seeds the second field always names the power, "the asymmetry along power" 25 times and "the core along power" 15 times, so the line printed above is the less common answer. The report also reads "a noise that grows with the signal". Here that reading is false: the example draws white noise, and what grows is the misfit of the mean. Read the answers on the noise after the mean is fixed. On the command line the same is `python -m twinfit example clock clock`, then `python -m twinfit loop clock`. An AI agent can also drive the loop, choosing each term itself: `twinfit/agent/AGENT.md`. No agent has yet worked this example, and the agentic use is not yet validated (`docs/DECISIONS.md` of the repository, question 4). The folder must not exist yet: `gallery.write` refuses one that holds a project.

```
pip install twinfit
python -m twinfit example clock clock
python -m twinfit loop clock
```

The second line writes a project into `clock`: five resonances of a clock transition against the detuning of the probe, at 2 to 10 µW. Its first model is one Lorentzian line of one width and one center. The powers were read by a photodiode calibrated within 2 percent, which `clock/description.toml` holds as an ansatz under `power scale`. The truth of the project is in the gallery, `python -m twinfit guide examples`.

The loop fits the five curves at once, reads their residuals against 30 synthetic sets drawn from the fit, and writes `clock/loop/model_0.md`. Its section "Where to search" gives the first answer to each question. The largest excess that names a part of the curves is here the question `changes along`:

```
| changes along | which part of the residuals changes from curve to curve along a setting, read on the residuals themselves | the core along power | 28522.0 |
```

The report names no term, and its next answer along the power is the asymmetry, at about 24 000, against 29 000 for the core. The physics does: a core and an asymmetry that change with the power of the probe point to a center that moves with the power, as a light shift does, which the first model lacks. Write it into `clock/model.py`. The center at a power P becomes the clock frequency plus the light shift times P:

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

Run `python -m twinfit loop clock` again. The report finds nothing beyond the twin, and `clock/loop/best.md` reports:

```
- clock frequency: 0.12000 ± 0.00038 of the fit
- light shift: 0.025051 ± 0.000058 of the fit ± 0.00050 of theory
```

The clock frequency is the center at no power, in Hz from the nominal frequency. The light shift is its slope, in Hz per µW of the photodiode reading. The bar that best.md labels "of theory" is the 2 percent calibration of the power. A scale error moves the slope and leaves the zero-power center unchanged, while an offset of the photodiode, which this example does not draw, would move it. After `model.py` is replaced, the loop calls it model 0, the first model of that run. Compare both with the truth in the gallery.

On the first model that `example clock` writes, whose center is a shared parameter, a term file `clock/terms/01.py` with `term = mechanisms.along("center", "power")` finds the same light shift. It reads it as the line of the center along the power that `best.md` derives from the size of the term. It finds the same clock frequency at power 0 to the digit, but does not carry the 2 percent calibration. It also scales the center about its value at the mean power, so it fails where that center sits at the nominal frequency (`twinfit/TUTORIAL.md`, section 14). Where the physics gives the law, write it in `model.py`.

Each run takes about a minute on a laptop. The loop writes `clock/loop/` again at each run, so copy it to keep a report. `best.md` may ask for more synthetic sets, here `--sets 100`, before a value is quoted. `python -m twinfit guide tutorial` prints the tutorial and `python -m twinfit guide examples` the gallery.

`python -m twinfit guide rubidium` shows a real case: recorded traces of the two photon line of rubidium, as plots, with what the package reads on them.

## A project from measured curves

`python -m twinfit init DIR` writes the starting files of a project: `description.toml`, a first `model.py`, an empty list of terms `list_of_terms.py`, and, for an agent, a page of its instructions and a skill. Where the noise is correlated over neighboring samples, the default estimate reads it too small and the twin draws too little noise, so `python -m twinfit thin` comes first. Each curve is one comma-separated file whose first line names its columns, without a comment line or a byte order mark. The noise of the samples is given in one of five ways: one value, a column of each file, the neighboring samples, what the first model leaves, or your own law in `model.py`. Where the instrument joins neighboring samples, `correlated = true` under `[noise]` has the twin draw each curve's noise correlated as its residuals say, so that the report judges the records against their own noise. Section 9 of the tutorial writes such a project in full.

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
python -m twinfit terms                lists the terms of its table, the name that best.md gives each, and the form of a term file. Its first table gives no paragraph for `exponential_width()`, which a term file can name and which runs: docs/ROADMAP.md, section 4, is the repair of that table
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
