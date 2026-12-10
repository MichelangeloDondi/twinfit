# Does a scan of the field tell 1/R⁶ from 1/R³ without the geometry? The plan, fixed before any draw

Written on 3 December 2026, before any draw of this count was made or read, on the author's
request. `field_scan.py`, beside this file, holds the case, the draws and what is read. No number below is a result.

## The question

The two-atom page shows that a probe's line beside a cloud cannot tell a 1/R⁶ interaction from a 1/R³ one unless the
geometry of the cloud is known. On the full fine and Zeeman structure (`pair_structure.py`), the exchange pair of the
letter carries, away from θ = 0, an effective term in 1/R⁶ that falls as the field grows, while its term in 1/R³ does
not move with the field. A field scan might then tell the two laws apart with the geometry unknown. The answer is one of:

- (a) a field scan separates the two laws without the geometry.
- (b) it does not.
- (c) it does only in a regime, stated.

## The two pairs, on their full structure

- **The exchange pair**: 92S₁/₂, m_j = 1/2 and 91P₃/₂, m_j = 3/2, the letter's, its 16 Zeeman pair states
  |92S m, 91P₃/₂ m'⟩ and |91P₃/₂ m', 92S m⟩.
- **The van der Waals pair**: 92S₁/₂, m_j = 1/2 twice, with no exchange at first order, its 4 Zeeman pair states
  |92S m, 92S m'⟩.

For each pair, at each field and each angle θ of the pair to the field, the effective Hamiltonian of its Zeeman states
at second order on a pair basis of 12 GHz is E₀(B) + A(θ)/R³ + C(θ, B)/R⁶: at second order this form is exact in R, so
it is read at 20 and 30 µm and solved for A and C. Every distance then costs one diagonalisation of a small matrix.
The check of that form: its value at 10 and 15 µm against the effective Hamiltonian computed there, to 1 percent.

## The cloud, the line and the noise

- **Fields**: 3, 9 and 27 G along the quantization axis, the letter's 9 G and a factor of three either side.
- **Cloud**: the page's, one isotropic Gaussian cloud of rms s = 6, 8, 12 and 16 µm, the distance of the pair of
  density R² exp(−R²/4s²), from 2 µm to 12 s, its direction isotropic, cos θ on 16 Gauss-Legendre points over 0 to 1.
- **Line**: the probe excited in one atom of the pair, |92S 1/2, 91P 3/2⟩ for the exchange pair, the pair state itself for
  the van der Waals pair. At each distance and angle the line is the sum over every eigenstate k of its weight
  |⟨k|ψ₀⟩|² times a Lorentzian of 1 MHz full width at the eigenstate's shift, the height and floor of the page,
  0.45 and 0.03, on its 61 detunings from −15 to 15 MHz. **No two-branch model is assumed**: below about 12 µm off axis,
  where the branches mix with the other Zeeman states, the mixture enters the line as it is.
- **Noise**: first the noiseless rung, then binomial counts at the page's two conditions, 117 and 351 shots a point.

## What is read

Each pair's curves at the four clouds and the three fields are fitted with each law's model. The geometry is unknown
and the same cloud is read at every field: each cloud's rms is free and shared by its three fields. That shared
geometry, read through a term that the field moves, is what may break the degeneracy of a single field.

- **the 1/R³ model**: C₆(B)/R⁶ ± C₃g/R³, the page's two branches, one C₃ for all, a C₆ free at each field, since on
  the full structure the term in 1/R⁶ moves with the field.
- **the 1/R⁶ model**: C₆(B)/R⁶ alone, a C₆ free at each field.

The same fits at one field, 9 G, are the baseline: there the page found the two laws not told apart.

A law is told apart when the wrong law's model is refused by its χ² across the field scan and the right one is not.
At the noiseless rung the misfit is read as the χ² that 351 shots a point would give, as the page's noncentrality.

## Marks

| | mark |
|---|---|
| F1 | noiseless: the wrong model's misfit across the three fields, its rms shared, exceeds its misfit at 9 G alone, for each pair, at each cloud |
| F2 | at 351 shots, in 100 draws a cloud, the wrong model is refused at 5 percent in at least 80 percent of draws, and the right one in at most 10 percent, for both pairs |
| F3 | printed, no mark: the same at 117 shots, and at each cloud apart |

**(a)** if F1 and F2 hold at every cloud. **(b)** if F2 fails at every cloud. **(c)** otherwise, with the clouds, the
shots and the fields where it holds. Whatever the count says, the page receives it as it
falls, and the sentence on the geometry is rewritten from it.

## A note added on 3 December 2026, after the noiseless rung and before any noisy draw

The noiseless rung (`field_scan_noiseless.json`, its form checked at 10 and 15 µm to 6 × 10⁻⁶, `field_scan_check.json`)
showed two faults of these marks, and they are written here before any draw at 117 or 351 shots.

1. **Scale.** With the geometry unknown, stretching every distance by k and C₃ by k³ and C₆ by k⁶ leaves a line
   unchanged. The fits slide along that valley to their bounds, so a χ² read at them is the bound's. A comparison of the
   two laws on the same curves does not depend on the scale: the difference of their χ² is read, not each law's refusal.
2. **Nesting.** The 1/R³ model holds the 1/R⁶ model as C₃ = 0, so on the van der Waals pair it cannot be refused by its
   χ². For that pair the reading is the fitted C₃, against zero.

What the noiseless rung gives on these readings, at 351 shots: on the exchange pair, the 1/R⁶ model's χ² less the 1/R³
model's is 25.0 at 9 G alone and 82.7 at the three fields, against 75.0 for 9 G alone at three times the shots. The
field scan adds about a tenth beyond the same data at one field. The marks F1 and F2 are to be read again on these two
readings before the count goes on.

## Note of 3 December at 11:55, after 9 draws and 8 single-field draws, all set aside

In 2 of the 8 single-field draws the 1/R³ fit ended with a χ² larger than the 1/R⁶ fit's, by 18.6 and 62.3. The model
that holds the other cannot fit worse: these were local minima of one start. Each law is now fitted from its own start
and from the other law's solution, and the better kept, `both()` in `field_scan.py`, and each row keeps the excess of
the 1/R³ χ² over the 1/R⁶ one that is left. The readings and the marks are unchanged. The 9 draws and the 8 single-field
draws made with one start are kept beside the program as `*.one_start.jsonl` and read by nothing, and every draw is made
again from the first.

## Note of 3 December at 13:51, after 80 single-field draws and 58 draws, all set aside

The model's two branches, C₆/R⁶ ± C₃g/R³ in equal weight, are even in C₃, so C₃ = 0 is always a stationary point of the
1/R³ fit, its gradient there zero. A fit started at C₃ = 0 never leaves it, and the default start fell into it: 6 of the
40 single-field draws of the exchange pair and 4 of its 20 draws at the three fields and 117 shots ended at C₃ under
0.02 GHz µm³ with Δχ² under 1, while no other draw had C₃ under 10. Refitted from C₃ of 8, 20 and 50 GHz µm³ at the 1/R⁶
law's solution, two of them found C₃ of 17 and 20 and Δχ² of 6.0 and 5.0, and a draw that had not stuck went from
Δχ² 8.4 to 16.3. Against ten random starts on that draw and on one draw of the van der Waals pair, the new
fits are lower in three of the four and 0.13 higher in χ² in the fourth, the exchange pair's 1/R⁶ fit. Each 1/R³ fit now starts as well from those three values of C₃, `C3_STARTS` in `field_scan.py`, on both
pairs alike. The readings and the marks are unchanged. The draws made before are kept beside the program as
`*.c3_trap.jsonl`, read by nothing, and every draw is made again from the first.

## Note of 3 December at 20:52, after 0 single-field draws and 0 draws, all set aside

The 1/R⁶ fit was started from the first 1/R³ solution only, never from the best one the three starts of C₃ found after
it. In three draws of the van der Waals pair, the single-field draws 3 and 33 and draw 11 at the three fields, the best
1/R³ fit ends with C₃ of 0.06 to 0.56 GHz µm³, where its line is the 1/R⁶ line, and still 7.7 to 17.3 below the 1/R⁶
fit in χ². The 1/R⁶ fit's χ² was then not its least, and Δχ² too large, on both pairs, the threshold of the twin with
it. Each law is now started from the other's best point until neither gains. Each row keeps the 1/R⁶ law's χ² at the
final 1/R³ point, C₃ dropped, less its fit's, which a row must hold at zero or above, and both fits' parameters. Every
draw is made again from the first. The draws made before are kept beside the program as `*.r6_trap.jsonl`, read by
nothing. The marks, F1 to F3, and the readings of the first note are unchanged.

## Note of 4 December at 22:01, after the repaired count

The loop of `both` stopped at its cap of six rounds on a gain of the 1/R³ fit, and the 1/R⁶ fit was not started from
it again. In the repaired count, 17 single-field readings and 22 readings of the draws, all of the van der Waals pair,
each with Δχ² of 0.51 or less, kept a 1/R⁶ fit up to 0.55 above a point of its own law. The loop now closes: after the
rounds the 1/R⁶ fit is started once more from the last 1/R³ point, and a 1/R⁶ fit below the 1/R³ one is taken as the
1/R³ fit at C₃ = 0, which the nesting makes exact. Those readings are fitted again from their kept points, their data
drawn again from the seed and refused unless the kept χ² is found again, the rows before kept as `*.capped.jsonl`. The
16 draws of the van der Waals pair at 351 shots that a reboot of 4 December stopped are made with the closed loop. The
noiseless rung's summary print failed after its file was written, and its readings stand. The marks, F1 to F3, and the
readings of the first note are unchanged.

## Note of 5 December at 14:21, after the closed loop's count

The 1/R³ fit of a van der Waals draw crawls along C₃ and stops at the evaluation cap of `least_squares`, 800, its χ²
above its least. At 9 G and 1053 shots 14 of 20 van der Waals draws ended with Δχ² exactly zero, where the
noiseless rung asks a gain near 0.9, so the twin's threshold there read 0.0. One of them, fitted again from C₃ of 1, 2
and 8 GHz µm³, ended each time at the cap and above the 1/R⁶ fit, under the default tolerances and under tight ones. C₃
is now scanned and not fitted: on a grid of C₃ from 0 to 96 GHz µm³ the other parameters are fitted, each node from the
last and the first from the 1/R⁶ fit, so that at C₃ = 0 the scan is the 1/R⁶ fit itself, and the least node is refined
by a parabola. Every fit's status is counted, and each reading keeps the number of its fits that reached the cap. The cause is the step of the Jacobian: the model sums 120 bins of distance, so its χ² has fine kinks, and with the default step of `least_squares` every fit away from C₃ = 0 crawled. With a step of 1e-3 the same fits end in 17 to 52 evaluations, at different C₃ from different starts. So the 1/R³ law's least is the lowest of the scan and of free fits from the scan's best node and from the kept point. Every
reading is made again from its kept points, its data drawn again and checked, the rows before kept as
`*.unscanned.jsonl`. The shares sent on 5 December at 00:16 are withdrawn until then. The marks, F1 to F3, and the
readings of the first note are unchanged.

*Edited on 9 December 2026 in the words of its provenance alone, which named the author's working notes. The marks, the sizes and the dated notes are as committed before the first realization, in this repository's history.*

## Dated remark of 10 December 2026, on the question

The first sentence of the question, that the two-atom page shows a probe's line cannot tell a 1/R⁶ interaction from a
1/R³ one unless the geometry of the cloud is known, is the reading of the study of 0.2.2, on two branches with one C₆.
On the full structure, with the Gaussian shape of the cloud known and its size free, the model selection of the
two-atom page selects the 1/R³ law of the letter's pair at one field of 9 G. The sentence stays as it was written
before the first draw.
