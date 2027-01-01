# Measurements that determine an interaction

An atom is probed on a narrow line. A cloud of atoms beside it shares one excitation, and the excited atom shifts the line of the probe by a van der Waals interaction C₆/r⁶. The distance r differs from one repetition of the experiment to the next, so the average over many repetitions broadens the line. The quantities of interest are the interaction, the size of the cloud and the jitter of its distance. This page shows which measurements determine all three.

![The lines of the two plans of measurement, and the uncertainty that each leaves on three parameters](lines.png)

**Figure 1.** *Two plans with the same number of repetitions, calculated. The probe atom (black) and its partner stand at a distance d, in units of the size of the cloud. (a) The cloud at five distances. (b) The cloud at one distance, and a single atom in its place. (c) The scatter of 200 simulated fits of the first plan (orange) and of the second (blue).*

Several distances of the cloud do not separate the three quantities. Its size and the jitter of its distance broaden the line in nearly the same way at every distance, with a correlation of −0.993. More repetitions reduce the uncertainties, but this correlation stays. In the second plan a single atom takes the place of the cloud in half of the repetitions. The atom has no size, so its line gives the interaction and the jitter, and the line of the cloud then gives the size. With a second cloud in the place of the atom, at the same distance and with as many repetitions, the size is known only to 47%.

![The uncertainties of the second plan as less is known in advance, and the shift of the cloud size if the cloud and the atom do not jitter alike](nuisance.png)

**Figure 2.** *Knowledge that the second plan requires in advance, calculated. (a) First-order uncertainties of the three parameters, with the center and the width of the unshifted line known, then fitted, and then with each mean distance known to 1% or 5% only. (b) Shift of the fitted size if the distance of the cloud jitters more or less than that of the atom and the fit takes one jitter for both. The gray band is the uncertainty of the size.*

The interaction depends most on the distances. A common error of 1% in r is an error of 6% in C₆.

The plan assumes that the atom and the cloud have the same jitter. If each has its own unknown jitter, the interaction keeps its uncertainty of 1.4%, but the size is known only to 35%. An approximate comparison of the two jitters is sufficient. If that of the cloud is 1.5 times that of the atom, the fitted size is wrong by 2.7%, and by 6.2% if it is twice as large (Fig. 2b). This holds for a jitter of a quarter of the size of the cloud, since the two add in quadrature.

## Calculation

Each plan has 61 detunings over ±6 linewidths and 2,000 repetitions at each. The first plan has the distances 2.5, 3.5, 4.5, 5.5 and 6.5. The second has the cloud at 2.75 and the atom at 3.5. The jitter is 0.25, and at a distance of 4 the shift is one linewidth. The height and the background of each curve are fitted too.

The first-order uncertainties follow from the Fisher information of the counts, which are binomial. For the second plan they are 1.4%, 3.1% and 4.1%. The fits agree with them and cover the true values on 93.5 to 94.5% at a nominal 95%. The atom alone, with all the repetitions, would give C₆ to 0.96% and the jitter to 2.9%, if its distance and the center and the width of the line are known. For the first plan first order does not hold. It gives 23%, 41% and 720%, while 103 of the 200 fits stop at a bound of the search. The orange points of Fig. 1 therefore depend on these bounds.

This is a calculation with one set of true values. The atoms are at rest, and the excitation does not decay during the probe. The line does not drift, and the readout makes no error. The interaction is isotropic, and the mean distance of the single atom is known. Atoms of the cloud closer than 0.4 to the probe are left out. Exchange interactions, C₃/r³, and an angular dependence are not included.

Twinfit itself is not used here. It tests whether a fitted line lacks a term. The question of this page comes before the measurement: which data can show the term at all.

```bash
python probe_line.py fits       # the 200 fits of each plan
python probe_line.py controls   # the second cloud and the two jitters
python probe_line.py figure     # the figures
python make_page.py             # this page
```
