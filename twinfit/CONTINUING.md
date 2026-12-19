# Continuing this work

For a researcher who takes over twinfit: what the package is, where its parts are, what was measured, what to run in the first hour, and where each line of work starts. Section 1 of `TUTORIAL.md` defines the terms.

## The package and its example

twinfit is a general-purpose tool. One model is fitted jointly to several curves, for example spectra at several temperatures. twinfit compares statistics of the residuals with their values on a parametric bootstrap of the fit, the twin: synthetic curves simulated from the fitted model with the noise model of the data, fitted and analyzed in the same way. It reports where the model fails, the shape of the residual structure and the control parameter along which it changes. The researcher writes the missing term.

The worked example, and the test bench on which the package was measured, is a line of my own experiment. A five-term model of that line simulates synthetic curves of known truth, on which the rates of `docs/VALIDATION.md` were measured, together with eleven synthetic projects of other fields. The five values of the model have these sources:

| value | source |
|---|---|
| a constant width | fitted to my recorded curves, 0.037 ± 0.015 megahertz |
| the standard deviation of the frequency noise of the light source | fitted to my recorded curves, 0.369 ± 0.028 megahertz |
| two further terms | fixed at theory with their uncertainties |
| one term | taken from the literature |

`toy/README.md` gives the model, its terms and the source of each value, and the `source` fields of `toy/config.toml`, `toy/const.toml` and `toy/twin.toml` give each value's condition, fit and uncertainty. The recorded curves are private, and the package needs none of them.

## Where each part is

PyPI distributes the package and its pages: this page, the manual `README.md`, `TUTORIAL.md`, `EXAMPLES.md`, `RUBIDIUM.md` (my case, as figures), the pages for an AI agent in `agent/`, and `version.py`, the list of versions with their digests and changes. The repository, https://github.com/MichelangeloDondi/twinfit, also holds the test bench:

| path | contents | use |
|---|---|---|
| `twinfit/` | the package | use and change |
| `toy/` | the five-term model, the programs of the Monte Carlo studies, their tables, the thresholds of the criteria, `again.py` and `count.py` | checks, one realization made again, a study run again |
| `runs/` | the result of each realization of three studies, and the bootstrap of each of their cases | recomputing a table |
| `tools/met.py` | the comparison of each validation criterion of `toy/thresholds.toml` with the tables | reading the criteria |
| `docs/` | `VALIDATION.md`, `ANALYSES.md`, `ROADMAP.md`, `DECISIONS.md` | reading before any change |
| `data/noise/` | the noise model of each recorded curve, one per peak and condition: the variance of a sample, a² + b h + c h² + d s², in the height h of the curve and its slope s, with no sample of any curve | the noise of the model's realizations |

Comments in the code cite my private notes by number. None of them is needed to run or to understand the package, and `docs/DECISIONS.md` gives the reasons that matter.

## What was measured

`docs/VALIDATION.md`, written from the tables by `docs/validation.py`, lists every validation criterion. Three are not met, and one, C10, is not read, its table having been made at another version:

| criterion | rate | realizations | threshold |
|---|---|---|---|
| C1, location of a width growing steeply along a control parameter, ranked first or tied | 0.448 ± 0.025 | 400 | at least 0.60 |
| C4, control parameter along which the omitted term changes, ranked first | 0.551 ± 0.018 | 800 | at least 0.60 |
| C2, first finding on a benchmark of injected shapes, pooled over its questions | 0.480 ± 0.079 | 40 | at least 0.50 |

The other criteria are met, among them the location of an omitted term pooled over four terms, 0.760 ± 0.011 of 1600 simulated cases, the false-positive rate with twins of 30 simulated data sets, the default, 0.080 ± 0.017 of 250 simulated cases, and the coverage of the standard errors, 0.689 to 0.744 over eight values under noise models estimated from the recorded curves. The eleven projects of other fields give 0.730 ± 0.021 of 440. Not yet validated: the agent-driven workflow, use by researchers other than me, and terms beyond the fifth of the model.

## The first hour

The package runs on Python 3.12 or later. The checks of the bench need Python 3.14, because the digest of a study hashes the syntax tree of its code, which differs between versions of Python.

1. Install the package with matplotlib, which the tutorial and the figures need: `pip install "twinfit[log]"`.
2. Run the five-minute example of the manual, the clock at five probe powers.
3. Run every command of the tutorial again, on an unloaded machine, and twice where matplotlib has not yet built its font cache, since its first import prints a line that the page does not hold. It takes one to five minutes:

```bash
python -m twinfit.tutorial --check
```

It ends with "the tutorial: every output of TUTORIAL.md is what its command prints now".

4. Clone the repository and run its checks, on Python 3.14:

```bash
git clone https://github.com/MichelangeloDondi/twinfit
cd twinfit
python toy/pointing.py --check
python toy/power.py --check
python toy/gallery_count.py --check
python toy/draws.py --check
python tools/met.py M456,M505,M457,M458,M441,M444,M459 --counted
python toy/again.py "2 hidden under 1" 7
```

Each check compares the digest of a study's code with that of its table and sums the table's rows again, and passes with "made from the files as they are". `draws.py` refits the stored fits of each model on its 100 realizations, makes three again, and ends with "every model passes, and three fits of each were made again". `tools/met.py` prints the 23 readings of `docs/VALIDATION.md`, grouped by the `row` field of `toy/thresholds.toml`: 22 read, and C10 not read. `toy/again.py` makes realization 7 of that case again from its seed, in seconds to a few minutes, and ends by printing `the kept row, field for field`: the realization made again equals the retained row in every field.

## Three lines of work

- Use: the manual, `TUTORIAL.md`, and, for an AI agent, `agent/AGENT.md`.
- Test: `toy/README.md` states how each Monte Carlo study is run, by `python toy/count.py PROGRAM`, what it costs, and how one realization is made again. `docs/BUS_TEST.md` tests this page itself: whether a newcomer continues the work from PyPI and the repository alone.
- Development: `docs/ROADMAP.md` gives the next versions, the known issues, the first of which is a repair of about an hour, and the rules for a new version. `docs/DECISIONS.md` gives the design decisions and the open question.

## Rules of the work

1. A change of any file of `twinfit/` is a new version: `twinfit.version.check()` raises until `version.py` holds the new number, its digest and its changes.
2. A Monte Carlo study is run again after a change of the code it uses, and its `--check` says when. The study of the worked examples hashes the bytes of the whole package and is run again after any change of its code.
3. A validation criterion is read with `tools/met.py` against thresholds drafted before the studies. The header of `toy/thresholds.toml` and `docs/DECISIONS.md` list those set after results were seen.
