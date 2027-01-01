# Numerical notes

This page gives the numerical checks of the fit. [Scope and limits](LIMITS.md#fit) summarizes them.

## Parameters that the data determine

![The region of the two widths allowed by the data, for one density and for three](figures/determined.png)

**Figure 1.** *Two contributions to the width of a simulated line, from curves (a) at one density and (b) at three densities. The colors give the regions allowed at one, two and three standard deviations, and the cross marks the true values.*

The width of the line in Fig. 1 is the sum of a constant part and a part proportional to the density. This program fits such curves:

```python
import numpy as np
from twinfit import fit
from twinfit.problem import Problem, Record


def model(x, shared, own, design):
    width = shared[0] + shared[1] * design["density"]
    return own[0] / (1.0 + (x / width) ** 2) + own[1]


def measured(densities):
    rng, x = np.random.default_rng(2), np.linspace(-10.0, 10.0, 201)
    return [
        Record(
            x,
            model(x, [0.6, 0.4], [1.0, 0.0], {"density": d}) + 0.01 * rng.standard_normal(x.size),
            np.full(x.size, 0.01),
            {"density": d},
            f"density {d:g}",
        )
        for d in densities
    ]


for densities in ((1.0, 1.0, 1.0), (0.5, 1.0, 2.0)):
    problem = Problem(
        measured(densities),
        model,
        ("width at zero density", "width per unit density"),
        ("height", "level"),
        [0.5, 0.5],
        lambda rec: [1.0, 0.0],
        bounds_shared=([0.0, 0.0], [5.0, 5.0]),
    )
    out = fit(problem)
    print("densities", densities)
    for j, name in enumerate(problem.shared):
        why = out.no_bar(j, problem.shared)
        print(
            f"  {name}: {out.shared[j]:.3f} ± {out.sd[j]:.3f}"
            if why is None
            else f"  {name}: {why}"
        )
```

```
densities (1.0, 1.0, 1.0)
  width at zero density: not told apart from width per unit density
  width per unit density: not told apart from width at zero density
densities (0.5, 1.0, 2.0)
  width at zero density: 0.599 ± 0.007
  width per unit density: 0.402 ± 0.006
```

The simulated values are 0.6 and 0.4. At one density the fit reports that the two parts cannot be distinguished, and at three densities it returns both.

The same check covers a parameter that the own parameters of each curve can compensate. If every line had a nonnegative extra width of its own, a decrease of the common width and an equal increase of all extra widths would give the same curves. The common width then has no standard error. The degrees of freedom count only the combinations that the data determine, and `Fit.unchanged_between` gives the interval of the parameter over which χ² was found unchanged. The value returned for such a parameter is the point at which the search stopped, which can be its starting value.

On 200 noise seeds of this example the fit converges each time and reports each time that the width is not determined. All versions from 0.0.7 to 0.2.7 returned 0.9971 ± 0.0033 for it.

## Dependence through the curvature

![Regions allowed for two parameters, straight for k = 0 and curved for k = 0.1](figures/valley.png)

**Figure 2.** *Regions allowed at one, two and three standard deviations for b and c in the model y = (a + b) x + c + k b², with a fitted, (a) for k = 0 and (b) for k = 0.1. The regions are calculated for 65 samples with a noise of 0.01. The cross marks the minimum.*

A direction that the data leave free can move another parameter. The model

```math
y = (a + b)\,x + c + k\,b^2
```

gives the same curve for all values of $b$ if $a$ and $c$ follow. For $k = 0$ the parameter $c$ stays where it is and is determined. For $k \neq 0$ it moves by $-k b^2$. This is of second order at the minimum, $b = 0$, so the derivatives there give $c$ a finite standard error although the data do not determine it (Fig. 2b). In the model $y = (a + b) x + c + k b$ the parameter $c$ moves by $-k b$, at first order.

The fit therefore moves the parameters along each free direction, by up to 4,096 times their size or to a bound, and fits the others again. A parameter that moves farther than half of its standard error while χ² increases by at most 1/4 gets no standard error. In both examples $c$ has none for $k = 0.01$ and $0.1$, and for $k = 0$ it has $\sigma/\sqrt{65}$ for 65 samples with the noise $\sigma$. `tests/test_fit.py` checks this on four noise seeds. The moves are finite in number, so a dependence that appears only beyond them is not found.

## Convergence

The fit checks each minimum along the combinations of parameters that its derivatives leave free, and it reports nonconvergence if its finite-difference derivatives are unreliable. No step leaves the bounds of the parameters. A step whose two evaluations differ only by rounding is enlarged by factors of 100, at most six times, and is accepted if its derivative agrees with that of the previous step.

Where the own parameters of each curve compensate a shared parameter exactly, all 108 test problems converge. Where they do so approximately, 198 of 240 and 143 of 200 problems converge.

Convergence does not guarantee the best minimum. A fit from a poor starting point can end where the model does not describe the data, so χ² has to be compared with its degrees of freedom and the objective across several starting points.

## Uncertainties

The standard errors are first-order estimates. They contain a correlation of the noise if the curve declares it, and `Fit.correlated` then marks the fit. Without this declaration they are too small for a parameter whose effect varies slowly from sample to sample. For the mean of 100 samples with an autoregressive coefficient of 0.9 the factor is 4.1.

A strong correlation also lowers the mean of χ², since the fit follows a larger part of such a noise. For one line of 401 samples with a coefficient of 0.9 the reduced χ² of a complete model is 0.89 on average, with a standard deviation of 0.19. The reports compare it with 1.

If a parameter is at a bound, the standard errors of the others are conditional on it. `Fit.sd_released` gives them with the bound released, and is infinite for a parameter that is then not determined.

Each combination of parameters is compared with the rounding error of its derivatives, so that an imprecise derivative does not remove a combination that the data determine weakly. For two Lorentzian heights whose widths differ by 10⁻⁶ to 3 × 10⁻⁵, 148 of the 151 fits that converge give the standard error of the linear problem to 1%, and three give none.

The coverage of the standard errors on simulated data sets, which every report contains, tests these assumptions.

## Versions of the fit

Version 0.2.8 introduced these checks, and 0.2.12 made the check along free directions independent of the origin of the parameter values. The studies of the [validation](VALIDATION.md) were made with version 0.1.3 and the comparison with standard tests with 0.2.0. A sample of 33 realizations and 800 fits was calculated again with the code of 0.2.8. All realizations and 701 fits were identical. In the other 99 fits a parameter is at a bound during the search, and they changed by at most 2.8 × 10⁻⁵ in relative terms, with no change of an outcome. The study of the location was repeated with version 1.0.0.
