# Validation on simulated data

In simulated data the missing term is known, so the answers of the report can be compared with the truth. The spectra were simulated from a model of the rubidium line with five terms. One term or none was omitted from the model that was fitted to them.

![The rates on simulated data, each with the range that its criterion requires](figures/validation.png)

**Figure 1.** *Rates on simulated data with their standard errors. The blue bands are the ranges that the criteria require. (a) Frequency at which the report ranks the right answer first. (b) Coverage of one standard error. (c) Frequency at which the report finds a deviation in a correct model. (d) Frequency at which the refinement retains the four true terms, offered one after the other, and rejects an absent fifth.*

Of the 22 rates, which were measured with version 0.1.3, 19 lie in the required range (Fig. 1). The location of the missing self-broadening is ranked first in 44.8 ± 2.5% of 400 realizations (at least 60% required). The setting with which the missing term changes is ranked first in 55.1 ± 1.8% of 800 realizations (at least 60% required). The kind of effect in the benchmark is ranked first in 48.0 ± 7.9% of 40 realizations (at least 50% required). The first of these is an [open question](DECISIONS.md#open-question).

The effects in Fig. 1 have the size that they have in the experiment. At half of this size a deviation is detected in only 26% of the realizations. The right location is then ranked first in 8.38 ± 0.69% of all realizations (Fig. 2a).

![The rate of the right location at full and at half amplitude, and the rate at which a difference between two series is found](figures/sensitivity.png)

**Figure 2.** *Dependence of the rates on the size of the effect. (a) Frequency at which the right location is ranked first, with each omitted term at full and at half amplitude, in 400 realizations each. The gray band is the rate of a random choice after a detection. (b) Frequency at which the difference between two series of curves is found, a bump at the line center, in 30 realizations each.*

## The location study on version 1.0.0

The study of the location was repeated with version 1.0.0 on the same simulated realizations (Fig. 3). The right location is the one that the same version finds in the spectra without noise. A missing self-broadening deviates in the flanks with an excess of 5.1 and in the core with 4.6. Its location is therefore the flanks for version 1.0.0, while version 0.1.3 found the core.

![The rates of the right location, of the right setting and of false positives with versions 0.1.3 and 1.0.0](figures/version_1.png)

**Figure 3.** *The same realizations evaluated with two versions, with 95% confidence intervals. (a) Frequency at which the right location is ranked first. The gray band is the rate of a random choice. (b) Frequency at which the setting is right. The foreign gas and the laser noise change with no setting. (c) Frequency at which the report finds a deviation in a correct model. The dashed line marks the nominal 5%.*

The right location is ranked first in 79.9 ± 1.1% of 1,400 realizations (version 0.1.3: 73.6 ± 1.2%). The self-broadening is the most difficult case. Its right location is ranked first in 58.2 ± 2.5% of 400 realizations, and one of the two nearly equal locations in 92.8 ± 1.3% (version 0.1.3: 44.8 ± 2.5% and 60.5 ± 2.4%). Counted against the core, the location of the first study, the rate of version 1.0.0 is 34.5 ± 2.4%.

The right setting is ranked first in 80.5 ± 1.6% of 600 realizations of the two terms that change with the temperature (version 0.1.3: 55.0 ± 2.0%). The rate is 95.5 ± 1.0% for the self-broadening and 50.5 ± 3.5% for the transit time (version 0.1.3: 53.0 ± 2.5% and 59.0 ± 3.5%). The transit width changes by only 8% between the coldest and the hottest spectrum, so its deviation is nearly the same in all spectra.

A correct model shows a deviation in 4.0 ± 1.6% of 150 realizations (version 0.1.3: 7.3 ± 2.1%). The realizations are stored in [`version-1.0/`](../validation/version-1.0).

## Definition of the rates

### Location (C1) and setting (C4)

One of the four terms beyond the natural width is omitted. The report has to name the part of the line on which it acts (core, flanks, wings or asymmetry) and the setting with which it changes. The reference is the location that the package finds in noiseless curves, which is not an independent truth. A tie of two locations counts as right, so a random choice is right in 25% of the cases with one location and in 50% of those with two. The program is `toy/pointing.py`.

### Kind of effect (C2, C2b) and other fields (C11)

For C2 and C2b known shapes are added to curves with the noise of the rubidium spectra. Each rate is the mean over the questions of its group, so it need not correspond to a whole number of realizations. C11 pools the questions on eleven worked examples from other fields. One of these is the location, which is right in 66.2 ± 3.7% of 160 cases. The right answers were fixed before the counts. The programs are `toy/scoreboard.py` and `toy/gallery_count.py`.

### False positives (C5, C5c, C5b)

The fitted model is correct, and the report should find no deviation. C5 uses one set of simulations for each case. C5c uses simulations of each fit with the default of 30 data sets, as in normal use. C5b counts any evidence of a missing term. The programs are `toy/pointing.py` and `toy/power.py`.

### Retained terms (C6) and coverage (C7)

The refinement is offered the four terms one after the other and then an absent pedestal. C7 is the frequency at which a parameter of the final model lies within one standard error of its true value, with the noise estimated from neighboring samples or given. The 8 rates lie between 68.9% and 74.4%. The program is `toy/chosen.py`.

The comparison with seven standard residual tests at equal false-positive rates has [its own page](../validation/standard-tests/README.md). Criterion C10, an earlier comparison made with version 0.1.1, is not evaluated.

## Conditions and versions

The rates hold for these simulations. The use by a researcher outside the project, the workflow with an AI agent and models with more than five terms were not tested. Some criteria were set [after results had been seen](DECISIONS.md#thresholds-set-after-results-were-seen).

The studies were made with version 0.1.3. Later versions changed the fit and the report ([numerical notes](NUMERICS.md#versions-of-the-fit)), and only the studies of the location (Fig. 3) and of two series of curves (Fig. 2b) were repeated. The tables are evaluated for the release 1.0.0. `toy/carried.json` records the files that changed since the studies.

A setting with two values, such as two series of curves, is tested in the same way as the others. In the study of Fig. 2b (`toy/grouping.py`) version 1.0.0 finds no difference in 30 of 30 realizations without one, and the right difference in 30 of 30 with a bump of 6.7 times the noise. In the public CO₂ spectra version 0.2.0 ranked two series first for 0 of 4 lines if only the step between the series was marked, and for 1 of 4 if every field of the file names was marked. The difference was known from [the analysis](../examples/co2/README.md) before this test.

## Reproducing the numbers

The programs, their tables and the stored realizations are in [`validation/`](../validation/README.md). In that folder, with Python 3.14:

```bash
python tools/met.py M456,M505,M457,M458,M441,M444,M459 --counted     # every rate of Fig. 1
python toy/pointing.py --check                              # a table against its stored realizations
python criteria.py                                          # this page and its figures
```

The first command prints `not met` for the three rates outside their required range and ends with exit code 1. This is the published result.

A realization of the study that was repeated with version 1.0.0 is simulated again and compared with its stored row in half a minute:

```bash
python version-1.0/count.py make "2 hidden under 1" 7
```

For the studies of version 0.1.3, version 0.2.12 contains the report and repeats a realization from its seed:

```bash
git clone --branch v0.2.12 https://github.com/MichelangeloDondi/twinfit twinfit-0.2.12
cd twinfit-0.2.12
python toy/again.py "2 hidden under 1" 7
```
