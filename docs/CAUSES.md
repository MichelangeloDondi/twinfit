# Comparison of causes: tests on simulated spectra

Several causes can leave the same deviation in a fit. Twinfit compares sets of causes by the two conditions of the [method](METHOD.md#comparison-of-causes). This page reports how often version 1.0.0 names the right cause in simulated spectra, for which the truth is known, and what it reports if the right cause is not on the list.

## Error probability of the two conditions

The criterion B charges every term of a set, so it prefers a single absent cause to several present ones that together have the same form. With five causes present and an absent one equal to their sum, the first condition alone names the absent one in 83% of the simulations, and both conditions together name it in none.

The bound of 2% on naming any absent cause holds under these assumptions:

- The list contains all the causes that are present.
- The terms are linear in their sizes, and no size is at a bound.
- The noise is normal with a known size and independent from sample to sample.

With four of twenty causes present, an absent one fulfills the second condition in 1.7% of the simulations ([`limit.py`](../validation/causes/limit.py)). The bound is not proven for a group of causes, a nonlinear term, a size at a bound or a noise estimated from the residuals. The rates below include these four cases.

## Search against the exact answer

In 4000 random problems with four to eight proposed causes the answer was compared with a fit of every possible set ([`search.py`](../validation/causes/search.py)). The effects are linear or quadratic in their size, or have a size that cannot be zero. In 1000 of the problems three present causes nearly cancel each other, and two absent ones can take their place. A present cause has 6 to 40 standard deviations.

The search found the best set in all 4000 problems. No absent cause is called needed. Of the 11083 present causes 6338 are called needed, since other causes on the list can replace the rest. For a list of up to six causes the search fits every set. For seven to twelve it ranks every set to first order and fits the best ones. For more than twelve it does not examine every set. It can then miss the best one, most often where several causes nearly cancel each other. The spectra below have twenty causes on the list.

## Simulated spectra

The spectra are those of the 5S → 6S two-photon line of rubidium at 130 °C and 225 mW, calculated atom by atom. Each has 2000 samples over 80 MHz, like the recorded spectra, and 0.01%, 1%, 10% or 100% of their noise. A spectrum contains up to twelve effects of the atoms and of the light, such as collisions, the transit of the atoms through the beam, the light shift and the laser noise. In twelve steps the effects reach their calculated size one after the other. Before its step an effect has 1% of this size or is absent.

The search starts from the natural line. Its list has twenty causes with their calculated sizes. Twelve are the effects above, and eight are faults of the apparatus that no spectrum contains, such as a nonlinear detector or a drift of the gain. Twinfit is not told which of them are present, and it estimates the noise from the residuals. The simulated noise is independent from sample to sample.

![Share of the effects that are named alone or as one of a group, and the answers if the right cause is not on the list](figures/causes_tests.png)

**Figure 1.** *Answers of Twinfit in simulated spectra at four noise levels. (a) With every cause on the list, the effects that a spectrum shows with at least six standard deviations. (b) With the cause under test left off the list, the answers of the fits. The numbers count effects in (a) and fits in (b). The fits of five equal spectra and of twenty spectra at four temperatures are joint fits.*

## Every cause on the list

An effect leaves at least six standard deviations in 965 cases over 360 spectra (Fig. 1a). Twinfit names it alone in 775 of them and as one of a group in 144. It does not name the other 46. An effect is not named if the rest of the list can replace it, or if the fit without it does not converge.

In none of the 360 spectra and 48 joint fits does Twinfit name an absent effect alone, or a group of which no effect is present. An effect with 1% of its size counts as present here. At the full noise 120 of the 156 spectra were new to the program, which bounds the rate of such errors there below 2.5% at a confidence of 95%.

Some effects always stay in a group. In a single spectrum the collisions and a foreign gas act through one linewidth, and the Doppler background resembles a curvature of the baseline. At the full noise a single spectrum shows only the transit time. The other effects are present as well and can change the fitted values without being seen.

## Right cause left off the list

In 144 more spectra and 48 joint fits the effect of the step was left off the list (Fig. 1b). At 0.01% of the noise Twinfit reports a missing effect in 33 of the 36 single spectra and in all twelve joint fits. At the full noise it reports none, and it names a wrong effect in five of the 36 single spectra and in one of the twelve joint fits. Wrong names are most frequent at 1% and 10% of the noise, with 16 and 18 of the 36 single spectra and eight and four of the twelve joint fits. In 14 of the 55 fits with a wrong name this effect is present, with 1% of its size.

A wrong effect takes the place of the missing one where both change the line in nearly the same way. A nonlinear detector can then stand for the collisions, and a modulation of the laser frequency for its noise. The χ² of such a fit is usually good, so a good fit does not show that the list is complete. The [sums of neighboring residuals](#noise-shared-by-neighboring-samples) can show it. In the single spectra Twinfit warns in 13 of the 42 fits with a wrong name and in none of the other fits. It warns in none of the 13 joint fits with a wrong name.

More spectra under the same conditions do not help. Spectra under other conditions can, if the two causes depend on the condition in different ways. At 1% of the noise two of six fits over four temperatures report a missing effect, and none of six over five equal spectra.

## Noise shared by neighboring samples

A filter, a slow detector or a drift of the laser during the scan makes neighboring samples share their noise. The fit takes the samples as independent and then names an absent cause more often, as simulations with four of eight causes present show (Fig. 2a, [`correlated.py`](../validation/causes/correlated.py)).

![How often an absent cause is named if neighboring samples share their noise, and how the sums of neighboring samples show it](figures/correlated.png)

**Figure 2.** *(a) Share of 2000 simulations in which an absent cause is named (orange), and in which it also passes the higher limit of the page (blue). The weak slow noise is white but for 15% of its variance, whose correlation falls by 3% a sample. In the last row this slow part is the same in five scans of the line. The dashed line marks 2%. (b) Variance of the sums of neighboring samples over that of independent samples, for two noises with the same correlation of 0.15 between neighbors and in the residuals of the eight recorded rubidium spectra. The page of `turn` warns above the dashed line.*

The correlation of neighboring samples does not show this error alone. Both noises of Fig. 2b have a correlation of 0.15. The first falls off within a few samples and leads to a wrong name in 1 simulation of 2000. The second has a weak slow part, which adds up over the width of a line. For one line in a scan of 2000 samples it leads to a wrong name in 24% of the simulations, and in 66% if the slow part is the same in five scans.

The page of `turn` therefore compares the variance of the sums of 2, 4, 8 and more neighboring residuals with that of independent samples, for each curve and for all the curves together. If the ratio exceeds 1.5 by more than chance, it gives a warning, multiplies the limit c by the largest ratio and lists the causes that pass this higher limit. For the line it warns in every simulation, and an absent cause passes the higher limit in 1.9% of those with one scan and in 1.9% of those with five. This limit is an estimate, since a cause broader than the longest sums collects more of the noise than they show.

These rates hold for a noise of equal strength along the scan. A slow drift of the laser frequency changes the signal only on the slopes of the line, and the higher limit is then too low. If the drift changes the signal by twice the white noise where the line is steepest, an absent cause is named in 46% of the simulations and in 31% at the higher limit. The page warns in 96% of them. Such a drift has to be measured or offered as a cause.

A project can also declare the correlation ρ of neighboring samples, beside a stated size of the noise. Twinfit then multiplies the limit by (1 + ρ)/(1 − ρ). For a noise whose correlation falls by the factor ρ per sample, this is the largest ratio that any weighted sum can have. If ρ is given as a number, the bound of 2% therefore holds again. With `correlated = true` it is estimated from the residuals. The estimate is too small on average, and the bound is then not guaranteed. From an estimate of 0.9 on Twinfit calls no cause needed.

In 2000 simulations with ρ = 0.55 an absent cause is named in 90 at the limit for independent samples and in 1 at the higher one. The higher limit also reduces the share of the present causes that are named alone, from 77% to 50% if ρ is known and to 48% if it is estimated.

The residuals do not always show such a noise. If the causes on the list can follow every slow change of a single curve, the warning comes in only 14 of the 128 simulations with a wrong name. With five repeated curves, each with its own noise, it comes in 95 of 96. A recording of the noise without the signal shows it directly.

In the recorded spectrum at 225 mW and 130 °C the ratio reaches 2.5. A drift of the laser during the scan would give this, and so would an effect that the model lacks. The bound of 2% is therefore not established for these spectra.

## Scope of the tests

The terms on the list come from the same physics as the spectra, so each of them has the right shape. In a real experiment the true effect can have a shape that no term on the list has. The sizes were calculated in advance, and a term is fitted up to five times its calculated size. All the spectra are of one line, and the rates can be different for other lines and fields.

The answer of Twinfit for each spectrum is in [`answers.json`](../validation/causes/answers.json), and [`count.py`](../validation/causes/count.py) counts the numbers of this page from it. Version 1.0.0 calculated the answers from the stored fits of the earlier iterations of each search. The spectra and the programs that simulate them are not in the repository.
