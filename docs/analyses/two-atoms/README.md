# Telling a 1/R³ interaction from a 1/R⁶ one with a probe atom

*A synthetic study made with twinfit 0.2.5. It takes the pair of Rydberg states of W. Xu, A. V. Venkatramani, S. H. Cantú, T. Šumarac, V. Klüsener, M. D. Lukin and V. Vuletić, "Fast preparation and detection of a Rydberg qubit using atomic ensembles", Phys. Rev. Lett. 127, 050501 (2021), arXiv:2105.11050 (the PRL below), computes its fine and Zeeman structure with `pairinteraction` 2.7.0, and simulates the excitation line of a probe atom beside one partner atom in a cloud. It uses none of that experiment's data and does not model that experiment. The success criteria of the Monte Carlo study of the line without exchange, `FULL_STRUCTURE_MARKS.md`, were fixed before its first realization and are graded below. The plan of the model selection, `FIELD_SCAN_MARKS.md`, asked for 100 realizations per cloud and a verdict among three, and its dated notes changed what is read before the results: the model selection below is a smaller study, 20 or 40 realizations per condition over the four clouds together, and is not graded against that plan.*

The question is a small instance of Hamiltonian learning with a local probe: can the line of one probe atom tell an interaction in 1/R³ from one in 1/R⁶ when the geometry of the cloud is unknown, and can it set the strength? The answer below is yes for the power law and no for the strength, a degeneracy that a tweezer array, where the distances are set, would remove.

## Summary

- **The probe's line identifies the power law of the interaction without the cloud's size.** The pair's structure, the Gaussian shape of the cloud, the field and the line width are known. At 9 G and 117 shots per detuning, a model selection between C₆/R⁶ ± C₃g/R³ and C₆/R⁶ alone selects the 1/R³ law of the PRL pair in 39 of 40 realizations at a threshold calibrated on 40 realizations of a van der Waals pair, 34 of 40 at the χ² value 3.84, and in every realization with three fields or three times the shots, conditions whose thresholds, calibrated on 20 null realizations, are not reliable. On the noiseless curves, three fields add 8 percent to the Δχ² of one field at the same total number of shots.
- **The strength is not identified without the geometry.** A common scaling of every distance by k, of C₃ by k³ and of C₆ by k⁶ leaves the line unchanged within Δχ² = 1 over the whole grid tested, k from 0.5 to 2, so the line alone does not bound C₃ within that range, a factor of 64, nor C₆, a factor of 4096.
- **On its full structure the pair reproduces the PRL's C₃**, 23.61 against 23.6 GHz µm³. Its C₆ at θ = 0, converged with the pair basis, is 5795 GHz µm⁶, 8 percent below the PRL's 6310. A pair basis cut anywhere from 3 to 7 GHz around the pair's energy gives 6210, 1.6 percent below the PRL's value, and the pair states beyond 7 GHz bring it to the converged value, so a basis cut within a few GHz can account for most of the difference. The PRL's own basis and quantum defects are not reproduced here. Away from the axis the dipole-dipole coupling to the other Zeeman pair states adds a 1/R⁶ term that decreases as the field grows: at θ = 90°, 54000, 27900 and 16800 GHz µm⁶ at 3, 9 and 27 G.
- **A fit without the exchange term widens the line and returns a C₆ far from the PRL's.** A model with one C₆ and no 1/R³ term, fitted to realizations of the PRL pair at 1031 shots per detuning, returns over 94 realizations a median C₆ of 20425 GHz µm⁶, 3.2 times the PRL's, and a median width of 1.47 MHz, for a probe width of 1 MHz. The χ² test at 5 percent rejects 78 percent of these fits at 1031 shots and 23 percent at 344.
- **twinfit and the best of seven standard residual tests detect the missing term at rates whose difference has a 95 percent interval containing zero.** At 1031 shots twinfit detects the missing term in 90 percent of the realizations and the best test in 88 percent, a difference of +2 [-5, +10] percentage points. At 344 shots the rates are 31 and 31 percent, a difference of +0 [-25, +13].

![The model selection between 1/R³ and 1/R⁶ at 9 G](selection.png)

**Fig. 1. The model selection at 9 G and 117 shots per detuning.** *Δχ² on each of the 40 realizations of the PRL pair and the 40 of the van der Waals pair, which has no exchange. The 1/R³ law is selected to the right of the threshold calibrated on the van der Waals pair (dashed), on 39 of 40 realizations of the PRL pair. The dotted line is the χ² threshold of one added parameter.*

![The pair's energies and the fitted values](fits.png)

**Fig. 2. The pair on its full structure, and a fit without the exchange.** *Left, the energies of the PRL pair at 9 G on its full structure, near the quantization axis and near the plane normal to it, each dot sized by its weight on the excited pair state, against the PRL's two branches at θ = 0 and the shift C₆/R⁶ at the median C₆ fitted at 1031 shots per detuning. Middle and right, the C₆ and the width that the model without exchange returns on each realization, black bars the medians, the probe's width of 1 MHz in orange.*

## Model selection between 1/R³ and 1/R⁶ without the geometry

The fits of this section are least squares of `field_scan.py` with scipy and do not use twinfit: the section is a design study of what the probe's line can tell, and twinfit enters in the next section. `field_scan.py` simulates the line of the PRL pair, which has a resonant exchange in 1/R³, and of the van der Waals pair 92S₁/₂ twice, which has none, at 3, 9 and 27 G, on their full structure, for the four clouds. Each realization is fitted with both models, a line at C₆/R⁶ ± C₃g/R³ and at C₆/R⁶ alone, with the rms radii of the three larger clouds free and the first held at 6 µm, since scaling every distance by k, C₃ by k³ and C₆ by k⁶ leaves the line unchanged. The statistic is Δχ², the 1/R⁶ fit's χ² less the 1/R³ fit's, never below zero since the 1/R³ model nests the other (the smallest is 0). The 1/R³ law is selected where Δχ² exceeds the 95th percentile of the van der Waals pair's Δχ² in the same condition, the simulation-calibrated threshold. The threshold of a χ² test with one added parameter, 3.84, is given beside it.

| condition | realizations, PRL pair and van der Waals pair | calibrated threshold | PRL pair, 1/R³ selected at the calibrated threshold | the same at 3.84 | van der Waals pair, 1/R³ selected at 3.84 |
|---|---|---|---|---|---|
| 9 G alone, 117 shots | 40 and 40 | 1.7 | 39 of 40, 0.87 to 1.00 | 34 of 40, 0.70 to 0.94 | 1 of 40, 0.00 to 0.13 |
| 3, 9 and 27 G, 117 shots | 20 and 20 | 2.3 | 20 of 20, 0.83 to 1.00 | 20 of 20, 0.83 to 1.00 | 0 of 20, 0.00 to 0.17 |
| 9 G alone, 351 shots | 20 and 20 | 3.2 | 20 of 20, 0.83 to 1.00 | 20 of 20, 0.83 to 1.00 | 0 of 20, 0.00 to 0.17 |
| 3, 9 and 27 G, 351 shots | 20 and 20 | 0.0 | 20 of 20, 0.83 to 1.00 | 20 of 20, 0.83 to 1.00 | 0 of 20, 0.00 to 0.17 |
| 9 G alone, 1053 shots | 20 and 20 | 0.0 | 20 of 20, 0.83 to 1.00 | 20 of 20, 0.83 to 1.00 | 0 of 20, 0.00 to 0.17 |

The intervals are exact (Clopper-Pearson) at 95 percent. Where the calibrated threshold reads 0.0, the 1/R³ fit is no better than the 1/R⁶ fit, Δχ² below 0.05, on 20 of 20 van der Waals realizations at 3, 9 and 27 G, 351 shots and 20 of 20 van der Waals realizations at 9 G alone, 1053 shots. With 20 null realizations a calibrated threshold is itself uncertain, and the column at 3.84 is the conservative reading. On the noiseless curves at 351 shots, three fields give the PRL pair a Δχ² of 81.1 and 9 G alone 25.1, so 75.4 at the same total number of shots as the three fields: scanning the field adds little that more shots at one field do not.

With the first cloud's rms radius held at 6k µm, k from 0.5 to 2, the 1/R³ fit on the noiseless curves of the PRL pair at 117 shots per detuning gives:

| fields | slope of ln C₃ on ln k | slope of ln C₆ at 9 G on ln k | k within Δχ² = 1 of the minimum |
|---|---|---|---|
| 9 G | 2.98 | 5.96 | 0.5 to 2 |
| 3+9+27 G | 2.98 | 5.96 | 0.5 to 2 |

The slopes are those of a common scaling of the distances, 3 and 6, and no k of the grid is excluded. The line determines the power law, and the strength only with the geometry known.

6 dated notes in `FIELD_SCAN_MARKS.md` record the faults of the fits found on the realizations after the criteria were fixed, each repaired before the results above were computed again.

## The pair on its full structure

The PRL pair is 92S₁/₂, m_j = 1/2 with 91P₃/₂, m_j = 3/2 of rubidium, at 9 G. The PRL fits its pair energy at θ = 0 as C₆/R⁶ ± C₃/R³ (its Fig. S6), θ the angle of the interatomic axis to the field. `pair_structure.py` computes the pair with `pairinteraction` 2.7.0 and keeps its numbers in `pair_structure.json`.

At θ = 0 and 30 µm, C₃ is 23.61 GHz µm³ in every pair basis from 0.5 to 24 GHz. C₆ needs every pair state within about 12 GHz: it is 4126 GHz µm⁶ at 0.5 GHz, moves non-monotonically up to 8 GHz, and is 5795 within 0.1 percent from 12 to 24 GHz (5556 pair states). It is 8 percent below the PRL's value, which moves the van der Waals length scale by 1.4 percent. The PRL fits its pair energy with the two-term model, and this page diagonalizes the pair's Hamiltonian in full at 20 and 30 µm. A pair basis cut anywhere from 3 to 7 GHz gives 6210, within 1.6 percent of the PRL's value, and the states beyond 7 GHz bring C₆ down to its converged value, `python pair_structure.py letter`. The two-term model fitted at 4 to 10 µm, where the two branches mix with other pair states, gives 2417, so the range of a fit does not account for the difference. A basis cut within a few GHz can account for most of it, and the PRL's own basis and quantum defects are not reproduced here.

Away from the axis the 1/R⁶ term depends on the angle. At 9 G and 30 µm, in the pair basis of 12 GHz, where C₆ at θ = 0 is 5790 against 5795 converged, the effective constants of the two states that carry the excited pair, and the smallest overlap of those two states with it at 12 µm or less:

| θ | C₆, GHz µm⁶ | C₃, GHz µm³ | C₃ times g = abs(3cos²θ − 1)/2 | smallest overlap at 12 µm or less |
|---|---|---|---|---|
| 0.0° | 5790 | 23.61 | 23.60 | 1.00 |
| 30.0° | 28867 | 14.68 | 14.75 | 0.43 |
| 54.7° | 41102 | 0.04 | 0.00 | 0.45 |
| 90.0° | 27896 | 11.81 | 11.80 | 0.65 |

The angular factor g of the exchange holds at every angle. C₆ does not: the anisotropic dipole-dipole coupling mixes the pair with the other Zeeman pair states, split by 17 to 25 MHz between neighboring m_j at 9 G, and at second order adds a 1/R⁶ term that decreases as the field grows, the values of the summary at θ = 90° and 30 µm.

Below about 12 µm and away from the axis the two states mix with the rest of the manifold, and no two-branch model describes the pair there. The simulations on this page draw every curve from the Zeeman pair states, 16 for the PRL pair and 4 for the pair with no exchange, `field_scan.py tables`, with no two-branch model and no single C₆.

## Fitting the line without the exchange term

### The simulated system

A probe atom and a partner atom are drawn from one isotropic Gaussian cloud, of rms radius 6, 8, 12 or 16 µm per axis, one radius per curve, so that the rms distance between the two atoms is 14.7, 19.6, 29.4 or 39.2 µm. Each curve is the probe's excitation probability against the detuning from its unshifted line, averaged over the shots at each detuning: the sum over the eigenstates of the pair's Zeeman manifold of their overlap with the excited pair state times a Lorentzian at their energy, averaged over distance and angle, at 9 G along the quantization axis. The Lorentzian has a full width at half maximum of 1 MHz, a height of 0.45 and an offset of 0.03, assumptions of this example.

The signal realizations use the PRL pair. The null realizations use a pair with no resonant exchange, 92S₁/₂, m_j = 1/2 twice, on its own 4 Zeeman pair states. The fitted model leaves the exchange out on purpose: one shift C₆/R⁶ with one C₆, one width and one center shared by the curves, and a height and an offset for each curve. On the noiseless null curves it leaves a χ² of 0.02 at 100 shots per detuning, so it describes the pair with no exchange. On the noiseless signal curves it leaves 5.2, and since that χ² grows in proportion to the number of shots, the two conditions of the study, at the noncentralities 18 and 54 that the criteria fix, take 344 and 1031 shots per detuning.

The ensemble of arXiv:2105.11050 is smaller, of rms radii 2.4, 4.6 and 2.9 µm along its three axes and rms pair distance 8.4 µm (its supplement), and its detection reads the transmission of a probe through the ensemble under electromagnetically induced transparency. The clouds here are larger and the line is that of one atom: this is not a model of that experiment.

### One realization

| realization | where the residuals deviate | their shape | the parameter they change along | the statistics that see it |
|---|---|---|---|---|
| null | the core | - | - | - |
| signal | - | a structure in one place and at one scale, a wavelet of the residuals | - | ratios of moments of the distance: orders 0.5 to 4 over order 0 |

On this null realization the report finds a deviation, one of the false positives that the study measures, 6 percent at this condition. On the signal realization it reports a structure without saying where on the line it lies. A dash is a question that the report leaves without an answer.

![One realization and its residuals](example.png)

**Fig. 3. One realization of the fit without the exchange.** *One realization of the PRL pair at 1031 shots per detuning, of seed 9990, a seed outside those of the study, the model without exchange fitted, and its residuals in units of the noise.*

### The Monte Carlo study

twinfit compares the residuals with those of its digital twin, a parametric bootstrap: synthetic data drawn from the fitted model with the noise of the data, fitted and analyzed in the same way. Each standard test reads the same residuals: the χ² of the residuals in bins, the χ² of their mean in bins of each curve (map χ²), and the trend of a bin's mean residual along the cloud radius, among others (`../checks`). Each test is set at the level at which its false-positive rate equals twinfit's on the null realizations.

| condition | shots per detuning | null and signal realizations | twinfit's false-positive rate, percent | twinfit's detection rate, percent | best standard test and its detection rate, percent | difference, percentage points | cloud radius ranked first, percent of converged fits |
|---|---|---|---|---|---|---|---|
| noncentrality 18 | 344 | 120 and 100 | 6 | 31 | bins: 31 | +0 [-25, +13] | 9 |
| noncentrality 54 | 1031 | 120 and 100 | 6 | 90 | bins: 88 | +2 [-5, +10] | 66 |

Realizations whose fit did not converge, counted as not detected by any method: 17.

| criterion, fixed before the study | required | result |
|---|---|---|
| E1 | false-positive rate between 2 and 12 percent in both conditions | met: 6 and 6 percent |
| E2 | at 1031 shots, a detection rate of at least 80 percent, and the cloud radius ranked first in at least half of the converged signal realizations | met: 90 and 66 percent |
| E3 | at 1031 shots, twinfit's detection rate less the best test's not below −10 points | met: +2 [-5, +10] |

### The fitted parameters

| realizations | number | χ² accepted at 5 percent, percent | accepted with C₆ more than three standard errors from the PRL's, percent | median fitted C₆, GHz µm⁶ | median fitted width, MHz |
|---|---|---|---|---|---|
| 92S₁/₂ twice, no exchange, 344 shots | 120 | 95 | - | 22600 | 0.99 |
| the PRL pair, 344 shots | 96 | 77 | 32.3 | 17954 | 1.47 |
| 92S₁/₂ twice, no exchange, 1031 shots | 113 | 93 | - | 22567 | 1.00 |
| the PRL pair, 1031 shots | 94 | 22 | 20.2 | 20425 | 1.47 |

On the PRL pair the model returns a C₆ that is neither the PRL's nor that of the full structure at θ = 0: the 1/R⁶ term that the Zeeman manifold adds away from the axis and the missing exchange are absorbed together into one C₆ averaged over angle. The width is a median 8.1 standard errors above 1 MHz at 1031 shots. The null realizations are another pair, whose C₆ is not the PRL's, so their fourth column is not read. The fourth column is a result after the study and not a criterion.

## Reproducing these results

`FIELD_SCAN_MARKS.md` and `FULL_STRUCTURE_MARKS.md` are printed as committed before the first realization, with dated notes. `MARKS.md` is the plan of the study of 0.2.2, on two branches with one C₆, whose results are in this repository's history. `python pair_structure.py` needs `pairinteraction` 2.7.0 and writes `pair_structure.json`. `python field_scan.py tables` writes the pair's structure that every simulation here reads, and its other commands the model selection. With twinfit 0.2.5 or later installed, `python branches.py pilot triple effect 7501` makes one realization of the Monte Carlo study, `python branches.py run "triple effect" 7501 7510` ten, and `python branches.py table` its table, once all 440 realizations are made. The program that wrote `branches_sizes.json`, `example/first.json` and `example/residuals.csv` ran in the author's analysis repository, beside the queue that ran the study, and is not released here, so those files are kept as they were made. The 440 realizations of the study are in `kept/`, from which `python write_fits.py` writes `fits.csv`. The statistics, the tests and the noise model are those of `../checks/confirm.py`. `python make_page.py` writes this page.
