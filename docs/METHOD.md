# Method

This page defines the quantities that Twinfit calculates. The [tutorial](../twinfit/TUTORIAL.md) shows how to use it, and the [validation](VALIDATION.md) how often its results are right.

## Joint fit

The curve $k$ consists of the samples $y_{ki}$ at the positions $x_{ki}$, with standard deviations $\sigma_{ki}$, and was measured at the settings $c_k$. One model $f$ describes all the curves, with parameters $\theta$ that they share and parameters $\varphi_k$ of each curve. The fit minimizes

```math
\chi^2(\theta, \varphi) = \sum_k \sum_i r_{ki}^2, \qquad r_{ki} = \frac{y_{ki} - f(x_{ki}; \theta, \varphi_k, c_k)}{\sigma_{ki}},
```

with a damped least-squares search inside the bounds of the parameters. The standard errors follow from the curvature of $\chi^2$ at the minimum. A parameter that the data determine only in combination with others gets no standard error ([numerical notes](NUMERICS.md#which-parameters-the-data-determine)).

If a correlation of the noise is declared, the fit still weights the samples as independent, and the standard errors are those of this estimate under the correlated noise. Let $A$ be the matrix of the derivatives of $f/\sigma$ by $\theta$, with the parameters of each curve projected out, and $R$ the correlation matrix of the noise. The covariance of $\theta$ is

```math
(A^T A)^{-1} A^T R A (A^T A)^{-1}.
```

## Simulated data sets

From the fitted model Twinfit draws data sets with the same positions, settings and noise,

```math
y^{(j)}_{ki} = f(x_{ki}; \hat\theta, \hat\varphi_k, c_k) + \sigma_{ki} \varepsilon^{(j)}_{ki}, \qquad j = 1 \ldots n,
```

and fits each of them in the same way as the data. The numbers $\varepsilon$ are independent and normal, or follow a first-order autoregressive process if a correlation of the noise is declared. This parametric bootstrap [1] gives the distribution of every statistic under the hypothesis that the model and the noise are right. The number $n$ is 30 by default. The name of the package comes from these data sets, the digital twin of the measurement.

## Statistics of the residuals

The distance of a sample from the center of its curve is measured in widths of the curve. Intervals of this distance form the core (below 0.5), the flanks (0.5 to 2) and the wings (2 to 8). For each interval $b$, let $z_b$ be the sum of the residuals in it, divided by the standard deviation that this sum has after the fit, and $d_b$ the same for the difference of its two sides.

**Location.** The statistic of a part of the curve is $S = \sum_b z_b^2$ over its intervals, and that of the asymmetry is $\sum_b d_b^2$ over all intervals.

**Change with a setting.** The sums $z_{kb}$ are formed for each curve. The part of the residuals that is common to all curves is removed, and the rest is projected on the setting $c$,

```math
S = \sum_b \frac{\left(\sum_k v_{kb} z_{kb}\right)^2}{\sum_k v_{kb}^2}, \qquad v_{kb} = s_{kb}(c_k - \bar c_b),
```

where $s_{kb}$ is the size that a misfit common to all curves has in the interval $b$ of curve $k$, in units of the standard deviation of the sum. The mean $\bar c_b$ of the setting has the weights $s_{kb}^2$.

**Shape.** The statistic of a shape is the largest decrease of $\chi^2$ when a function of this shape is added to the fit at first order. The shapes are a slow trend (Legendre polynomials of orders 1 to 3), a periodic function of any period, a dispersive part (the Hilbert transform of the curve) and a localized structure (a Morlet wavelet [2]).

**Noise.** Further statistics measure outliers, a variance that increases with the signal, the correlation of neighboring samples, and the skewness and the tails of the distribution.

About forty other statistics, such as generalized moments with several kernels and windows in position and value, measure how clearly the residuals deviate. They give no location.

## Excess and critical value

The statistics have different distributions. Each is therefore converted into an excess,

```math
E = \frac{S - m}{q - m},
```

where $m$ and $q$ are the median and the 95th percentile of the same statistic over the simulated data sets. An excess of 1 is the 95th percentile of one statistic. A report contains many of them, so a correct model often has some excess above 1. The critical value of a report is the 95th percentile, over the simulated data sets, of the largest excess of the whole report. It controls the probability that a correct model shows any deviation [3]. The measured values of this probability are on the page of [scope and limits](LIMITS.md#false-positives).

A test of a model through weighted moments of its residuals belongs to the class of conditional moment tests [4]. Twinfit uses the largest of them to locate the deviation, and the simulations to calibrate it.

## Selection of a term

A term adds one effect with one parameter to the model. It is retained under three conditions.

1. The fit converges inside the bounds of its parameters.
2. The Bayesian information criterion $\chi^2 + p \ln N$, with $p$ parameters and $N$ samples, decreases by more than 2 [5].
3. Fits of data simulated from the extended model return its shared parameters, with a bias, a spread and a coverage inside [stated limits](LIMITS.md#retention-of-a-term).

If a correlation of the noise is declared, the $\chi^2$ of this criterion is $r^T R^{-1} r$, where $r$ are the residuals and $R$ is the correlation matrix of the noise. It is minimized over all parameters to first order around the fit, so it depends on the model alone. An absent term is then retained as rarely as for independent samples.

A term with a theoretical value can be fixed at this value. It then adds no parameter, and its uncertainty is propagated to the others.

The terms are tested in the order of their files, and a retained term is not removed later. A term that is added after it can make it superfluous. The report therefore names a retained term whose size has become consistent with zero, and a rejected term that fits better in the place of a retained one.

## Comparison of causes

Several proposed causes are compared by a search over their combinations. A set of $m$ causes has the criterion $B = \chi^2 + m(\ln N + 2)$, and the search looks for the set with the smallest $B$. A set with a new cause and without a term of the present model is taken only if its $B$ is lower by more than 6. The search adds or exchanges up to two causes at a time. With up to six causes on the list every set is then fitted. With up to twelve every set is ranked at first order around the fit of the whole list, and the best ones are fitted. For a longer list the search can miss three or more causes that lower $\chi^2$ only together or nearly cancel each other, and the page says that not every set was examined. A set describes the curves if its $\chi^2$ exceeds the degrees of freedom by at most six standard deviations. A cause is called needed if two conditions hold:

- the best set without it, which can contain up to two causes more without the charge of $\ln N + 2$ for each, has a criterion that is larger by at least $c$
- the fit with all other causes on the list has a $\chi^2$ that is larger by at least $c$ than the fit with the whole list.

If more than six causes are compared, the first condition refers to the sets that were fitted. A declared correlation of the noise raises $c$, and a set below this limit can then remain unfitted.

Two terms can give different curves in the two orders in which they act, such as an asymmetric tail and a broadening. Whether an order matters is read from the curves at two sets of sizes. The set is then fitted in each order that changes them, one term moved at a time if more than four are concerned, and the smallest $\chi^2$ counts.

For $n$ causes on the list the limit is $c = \left[\Phi^{-1}(1 - 0.01/n)\right]^2$, and at least 6, where $\Phi$ is the cumulative normal distribution. The second condition involves no choice between sets. For linear effects and independent normal noise the probability that any absent cause fulfills it is at most 2%. If a correlation $\rho$ of neighboring samples is given as a number, $c$ is multiplied by $(1 + \rho)/(1 - \rho)$, and the bound of 2% holds again ([noise shared by neighboring samples](CAUSES.md#noise-shared-by-neighboring-samples)). If other causes can replace a cause, the group of them is reported. The [tests on simulated spectra](CAUSES.md) give the rates for nonlinear effects.

## Related methods and software

The difference between a model and the measured system is called model discrepancy. Kennedy and O'Hagan describe it by an unknown smooth function [6]. Brynjarsdóttir and O'Hagan show that the parameters are then biased without prior knowledge of this function [7]. Twinfit describes it by proposed physical terms. The search over sets of terms is a selection of variables [8].

[lmfit](https://lmfit.github.io/lmfit-py/) and [iminuit](https://scikit-hep.org/iminuit/) fit models and calculate uncertainties, and [emcee](https://emcee.readthedocs.io/) and [dynesty](https://dynesty.readthedocs.io/) sample posterior distributions. They do not search for a missing effect. Twinfit starts from a model that is already fitted, locates its deviation from the data and tests proposed terms. Its fits are least-squares fits, so a model from another program can be used as a Python function.

## References

1. B. Efron and R. J. Tibshirani, *An Introduction to the Bootstrap* (Chapman and Hall, 1993).
2. C. Torrence and G. P. Compo, *Bull. Am. Meteorol. Soc.* **79**, 61 (1998).
3. P. H. Westfall and S. S. Young, *Resampling-Based Multiple Testing* (Wiley, 1993).
4. H. J. Bierens, *Econometrica* **58**, 1443 (1990).
5. G. Schwarz, *Ann. Stat.* **6**, 461 (1978), with the scale of evidence of R. E. Kass and A. E. Raftery, *J. Am. Stat. Assoc.* **90**, 773 (1995).
6. M. C. Kennedy and A. O'Hagan, *J. R. Stat. Soc. B* **63**, 425 (2001).
7. J. Brynjarsdóttir and A. O'Hagan, *Inverse Probl.* **30**, 114007 (2014).
8. R. R. Hocking, *Biometrics* **32**, 1 (1976).
