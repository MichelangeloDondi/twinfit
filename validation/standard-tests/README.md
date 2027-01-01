# Twinfit against standard residual tests

A χ² test, a runs test or the residuals in bins already show when a fit misses an effect. Twinfit was compared with seven such tests on simulated data of seven experiments of atomic physics. Each test was set to the same rate of false positives as Twinfit.

![Detection rates of Twinfit and of the best of seven tests in seven experiments, and their difference](detection.png)

**Figure 1.** *Detection of an effect missing from the model. (a) Share of 300 simulated experiments in which the missing effect is detected by Twinfit and by the best of the seven tests, with the rate of false positives common to both (orange). (b) Difference of the two rates with its 95% interval, which allows for the choice of the best test.*

Twinfit is clearly ahead in one case of seven, a line that broadens with pressure. It detects the missing effect in 62% of the experiments and the best of the tests in 29%, a gain of 33 points with an interval from 18 to 43 (Fig. 1). In the other six cases the intervals reach zero. Where the residuals follow a simple trend along the experimental parameter, as in the time of flight and the trap loss, a short script that fits this trend does as well (48% and 61%). The study therefore does not support a general claim that Twinfit outperforms standard practice.

## False positives

![False-positive rates of Twinfit and of six standard tests, on correct models](false_positives.png)

**Figure 2.** *Correct models that are rejected. Each point is the share of 400 simulated experiments with a correct model in which a test at its nominal 5% (dashed) finds something. The seventh test, a trend along the experimental parameter, has no nominal level. Rates below 0.35% are drawn at this value.*

Twinfit rejects 5 to 9% of the correct models at a nominal 5% (Fig. 2). Once the seven comparisons are allowed for, the excess is significant for Rabi flopping alone. Before that correction p is 0.0005 for Rabi flopping and 0.02 for the correlated noise. If the noise of neighboring samples is correlated, the binned residuals, the runs test and the correlation of neighbors reject 87, 98 and 100% of the correct models. Twinfit had received the correlation, and these tests also have the right rate if the residuals are whitened first. The difference is therefore not counted as an advantage.

## Simulated experiments

In the time of flight the model lacks a second velocity component, and in the trap loss it lacks the loss by two-body collisions. In the trap oscillation the frequency grows with the amplitude, and in the spectral line the width grows with the pressure. The Ramsey fringes have a thermal spread of the light shift, and the Rabi flopping has a spread of the drive. The seventh case is the time of flight with a noise correlation of 0.4 between neighboring points. Each case has 400 realizations with nothing missing and 300 with the effect, 4,900 in all.

## Standard tests

Four of the seven tests are χ², χ² after whitening by the correlation of neighboring points, the residuals in bins and the mean residual in six bins of each curve. The other three are the runs test, the correlation of neighboring residuals and the largest trend of a bin along the experimental parameter. Whitening does not change the detections of χ² here, so six of the seven are distinct.

## Criteria

Four criteria were fixed before the first realization, in a private repository whose date nobody else attests. Twinfit had to be ahead on the time of flight and on the trap loss, which was not met. It also had to be ahead on the oscillation and on the line width, which was met for the line width only. No gain was expected on the Ramsey fringes and the Rabi flopping, and none was found. The false positives under correlated noise had to stay between 2 and 12%, which was met.

## Setting of the misfit

The report ranks first the parameter along which the effect changes in 21% of the realizations with an effect, from 1% to 46% by experiment.

## Versions

The study ran on version 0.2.0. Version 1.0.0 repeated the first 50 realizations of each of the 14 conditions and gave the same answer in 680 of the 700. Ramsey fringes and Rabi flopping count events, and for them the benchmark draws binomial counts (`shots.py`), which the installed package does not do.

Against four of the tests only, without the trend, the same realizations give a gain of +22 points on the time of flight, +16 on the trap loss and +38 on the line width. The trend test took most of the first two away.

## Reproduction

```bash
python confirm.py pilot tof effect 6001            # one realization
python confirm.py run "tof effect" 6001 6010       # ten, stored in kept/
python confirm.py table                            # the table of a complete study
python make_page.py                                # this page and its figures
```

A realization takes ten seconds to a minute on one core, and the whole study 14 to 80 core hours. `cases.py` and `confirm.py` hold the experiments. `confirm_sizes.json` and `confirm_older.json` come from earlier programs that are not released, so these two files cannot be made again here.
