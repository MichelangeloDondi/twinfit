# Comparison of causes: tests on simulated spectra

Several causes can leave the same deviation in a fit. Twinfit compares sets of causes by the two conditions of the [method](METHOD.md#comparison-of-causes). This page reports how often it identifies the right cause in simulated spectra, for which the truth is known, and what it reports if the right cause is not on the list. All answers are those of version 1.0.1.

A cause is called absent if the spectra do not contain it, and missing if the spectra contain it and the model or the list does not. Twinfit identifies a cause uniquely if it calls this cause needed. It identifies a group if one of several causes is needed and the data do not show which one.

## Error probability of the two conditions

The criterion B penalizes every term of a set, so it prefers a single absent cause to several present ones that together have the same form. With five causes present and an absent one equal to their sum, the first condition alone names the absent one in 83% of the simulations, and both conditions together name it in none.

The bound of 2% on naming any absent cause holds under these assumptions:

- The list contains all the causes that are present.
- The terms are linear in their sizes, and no size is at a bound.
- The noise is normal with a known size and independent from sample to sample.

With four of twenty causes present, an absent one fulfills the second condition in 1.7% of the simulations ([`limit.py`](../validation/causes/limit.py)). The bound is not proven for a group of causes, a nonlinear term, a size at a bound or a noise estimated from the residuals. The rates below include these four cases.

## Search against the exact answer

In 5,000 random problems with four to eight proposed causes the answer of version 1.0.1 was compared with a fit of every possible set ([`search.py`](../validation/causes/search.py)). The effects are linear or quadratic in their size, or have a size that cannot be zero. In 1,000 of the problems three present causes nearly cancel each other, and two absent ones can take their place. In 1,000 others the noise of neighboring samples has a declared correlation of 0.5. The size of a present cause is 6 to 40 times its standard error in a fit of this cause alone.

The search found the best set in all 5,000 problems. No absent cause is called needed. Of the 13,835 present causes 7,762 are called needed, since other causes on the list can replace the rest. In no case can another set within the limit c replace a cause that is called needed. Version 1.0.0 made this error for 2 of 1,426 needed causes in the problems with correlated noise. For a list of up to six causes the search fits every set. For seven to twelve it ranks every set to first order and fits the best ones. For more than twelve it searches step by step and does not examine every set.

This stepwise search was compared with every possible set in 1,000 further problems of the same kinds with thirteen causes. It found the best set in 864 of them, and in 984 its set lies within the limit c of the best one. No absent cause is called needed. Of the 1,084 causes that are called needed, 45 do not fulfill the first condition, since the search missed a set without them within this limit. Of these 23 stand in the 200 problems in which no size can be zero. The spectra below have twenty causes on the list, so a few of the effects that are identified uniquely there may be members of a group.

## Simulated spectra

The spectra are those of the 5S → 6S two-photon line of rubidium at 130 °C and 225 mW, calculated atom by atom. Each has 2,000 samples over 80 MHz. This is nearly the range of a full recording, of which the joint fit of the recorded spectra uses the central 50 MHz. The noise is 0.01%, 1%, 10% or 100% of that of the recordings. A spectrum contains up to twelve effects of the atoms and of the light, such as self-broadening, the transit of the atoms through the beam, the light shift and the laser noise. In twelve steps the effects reach their calculated size one after the other. Before its step an effect has 1% of this size or is absent.

The search starts from the natural line. Its list has twenty causes with their calculated sizes. Twelve are the effects above, and eight are faults of the apparatus that no spectrum contains, such as a nonlinear detector or a drift of the gain. Twinfit is not told which of them are present, and it estimates the noise from the residuals. The simulated noise is independent from sample to sample.

![Share of the effects that are identified uniquely or as members of a group, and the answers if the right cause is not on the list](figures/causes_tests.png)

**Figure 1.** *Answers of Twinfit in simulated spectra at four noise levels. (a) With every cause on the list, the effects that are visible in a spectrum with at least six standard deviations. The gray parts at 0.01% and 10% are eight and seven effects. (b) With the cause under test omitted from the list, the answers of the fits. The numbers count effects in (a) and fits in (b). The fits of five equal spectra and of twenty spectra at four temperatures are joint fits.*

## Every cause on the list

An effect counts as visible in a spectrum if the best fit without it raises χ² by at least 36, which corresponds to six standard deviations. This rise is calculated on the spectrum without noise, with the sizes of all the other effects free. An effect is visible in 965 cases over the 360 spectra (Fig. 1a). Twinfit identifies it uniquely in 774 of them and as a member of a group in 148. It does not name the other 43. An effect is not named if the rest of the list can replace it, or if the fit without it does not converge.

In none of the 360 spectra and 48 joint fits does Twinfit identify an absent effect uniquely, or name a group of which no effect is present. An effect with 1% of its size counts as present here. Of the 360 spectra 216 had not been used during the development of the program, 120 of them at the full noise. No such error in these 120 limits its rate at the full noise to 2.5% at a confidence of 95%.

Some effects always stay in a group. In a single spectrum self-broadening and a foreign gas act through one linewidth, and the Doppler background resembles a curvature of the baseline. At the full noise a single spectrum shows only the transit time. The other effects are present as well and can change the fitted values without being seen.

## Right cause omitted from the list

In 144 more spectra and 48 joint fits the effect of the step was omitted from the list (Fig. 1b). At 0.01% of the noise Twinfit reports a missing effect in 33 of the 36 single spectra and in all twelve joint fits. At the full noise it reports none, and it names a wrong effect in five of the 36 single spectra and in one of the twelve joint fits. Wrong identifications are most frequent at 1% and 10% of the noise, with 16 and 18 of the 36 single spectra and eight and four of the twelve joint fits. In 14 of the 55 fits with a wrong identification the named effect is present with 1% of its size.

A wrong effect takes the place of the missing one where both change the line in nearly the same way. A nonlinear detector can then replace the self-broadening, and a modulation of the laser frequency the laser noise. In 48 of the 55 fits χ² lies within two standard deviations of its expected value, so a good fit does not show that the list is complete. An error of the calibration can have the same effect, as a [drift of the frequency axis](../examples/two-causes/README.md#a-drift-of-the-frequency-axis) shows.

The [sums of neighboring residuals](#correlated-noise) can reveal such an error. In the single spectra Twinfit warns in 13 of the 42 fits with a wrong identification and in none of the other fits. It warns in none of the 13 joint fits with a wrong identification.

At 1% and 10% of the noise, joint fits of five spectra under the same conditions report a missing effect in none of twelve cases. Joint fits of twenty spectra at four temperatures report it in two of six cases at 1%, but at 10% they name a wrong effect in four of six. With six fits for each case no advantage of either design is established. Spectra under other conditions can separate two causes that depend on the condition in different ways.

## Correlated noise

![How often an absent cause is named if the noise of neighboring samples is correlated, and how the sums of neighboring samples show it](figures/correlated.png)

**Figure 2.** *Effect of a correlated noise. (a) Share of 2,000 simulations in which an absent cause is named (orange), and in which it also passes the raised limit (blue). The weak slow noise is white except for 15% of its variance, whose correlation falls by 3% per sample. In rows five and six the causes change the whole curve and vary as slowly as this noise, and in the last two rows they change one line in the middle of the scan. In the last row the slow part is the same in five scans. The dashed line marks 2%. (b) Variance of the sums of neighboring samples over that of independent samples, calculated for two noises with the same correlation of 0.15 between neighbors (orange and blue) and measured in the residuals of the eight recorded rubidium spectra. Above the dashed line the report of the comparison gives a warning.*

A filter, a slow detector or a drift of the laser during the scan correlates the noise of neighboring samples. The fit takes the samples as independent and then names an absent cause more often, as simulations with four of eight causes present show (Fig. 2a, [`correlated.py`](../validation/causes/correlated.py)).

The correlation of neighboring samples does not show this error alone. Both noises of Fig. 2b have a correlation of 0.15. The first falls off within a few samples and leads to a wrong identification in 1 simulation of 2,000. The second has a weak slow part, which adds up over the width of a line. For one line in a scan of 2,000 samples it leads to a wrong identification in 24% of the simulations, and in 66% if the slow part is the same in five scans.

The command `turn` therefore compares the variance of the sums of 2, 4, 8 and more neighboring residuals with that of independent samples, for each curve and for all the curves together. If the ratio exceeds 1.5 by more than chance, its report gives a warning, multiplies the limit c by the largest ratio and lists the causes that pass this raised limit. For the line it warns in every simulation, and an absent cause passes the raised limit in 1.9% of those with one scan and in 1.9% of those with five. This limit is an estimate, since a cause broader than the longest sums collects more of the noise than they show.

These rates hold for a noise of equal strength along the scan. A slow drift of the laser frequency changes the signal only on the slopes of the line, and the raised limit is then too low. If the drift changes the signal by twice the white noise where the line is steepest, an absent cause is named in 46% of the simulations and in 31% at the raised limit. The report gives a warning in 96% of these simulations. Such a drift has to be measured or offered as a cause.

A project can also declare the correlation ρ of neighboring samples, beside a stated size of the noise. Twinfit then multiplies the limit by (1 + ρ)/(1 − ρ). For a noise whose correlation falls by the factor ρ per sample, this is the largest ratio that any weighted sum can have. If ρ is given as a number, the bound of 2% therefore holds again. With `correlated = true` it is estimated from the residuals. The estimate is too small on average, and the bound is then not guaranteed. From an estimate of 0.9 on Twinfit calls no cause needed.

In 2,000 simulations with ρ = 0.55 an absent cause is named in 90 at the limit for independent samples and in 1 at the limit for the declared correlation. The latter also reduces the share of the present causes that are identified uniquely, from 77% to 50% if ρ is known and to 48% if it is estimated.

The residuals do not always show such a noise. If the causes on the list can follow every slow change of a single curve, the warning comes in only 14 of the 128 simulations with a wrong identification, and an absent cause passes the raised limit in 5.7% of all simulations (Fig. 2a, fifth row). With five repeated curves, each with its own noise, the warning comes in 95 of 96 such cases. A recording of the noise without the signal shows it directly.

In the recorded spectrum at 225 mW and 130 °C the ratio reaches 2.6. A drift of the laser during the scan increases this ratio, and so does an effect that is missing from the model. The bound of 2% is therefore not established for these spectra.

## Scope of the tests

The terms on the list come from the same physics as the spectra, so each of them has the right shape. In a real experiment the true effect can have a shape that no term on the list has. The sizes were calculated in advance, and a term is fitted up to five times its calculated size. All the spectra are of one line, and the rates can be different for other lines and fields.

The answer of Twinfit for each spectrum is in [`answers.json`](../validation/causes/answers.json), and [`count.py`](../validation/causes/count.py) counts the numbers of this page from it. The answers were calculated from the stored fits of the earlier iterations of each search. The spectra and the programs that simulate them are not in the repository.
