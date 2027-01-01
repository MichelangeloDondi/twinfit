# Lorentzian width of the two-photon line

This page derives the first three terms of the [model of the line](README.md#the-model-of-the-line): the natural linewidth, the self-broadening and the broadening by a foreign gas that permeated the cell. An AI agent first made the derivation from a description of the experiment, without the code of the model, and its numbers were then compared with those of the code.

![Density of the rubidium vapor and Lorentzian width of the line against the temperature](../../docs/figures/density.png)

**Figure 1.** *Calculated density and width. (a) Density of saturated rubidium vapor, with the four temperatures of the spectra. (b) Lorentzian width of the line with the three contributions added one after the other. The bands are the uncertainties of the values in the [guide](README.md#the-model-of-the-line).*

## Natural linewidth

The population of the 6S state decays at the rate $\gamma_2 = 1/\tau$, with the lifetime $\tau$ = 45.57 ± 0.17 ns. The 5P states are far from resonance, so one Rabi frequency $\Omega$ of the two photons couples 5S and 6S. The coherence $\rho_{eg}$ of the two states obeys

```math
\frac{d\rho_{eg}}{dt} = -(\gamma + i\Delta)\,\rho_{eg} - \frac{i\Omega}{2}, \qquad \Delta = 2\pi(\nu_0 - \nu),
```

where $\nu$ is twice the frequency of the laser and $\nu_0$ that of the transition. In a weak field the steady state gives the population of 6S,

```math
\rho_{ee} = \frac{\Omega^2}{2\gamma_2}\,\frac{\gamma}{\gamma^2 + \Delta^2}.
```

The ground state does not decay, so the coherence decays at half the rate of the population, $\gamma = \gamma_2/2$. The line is a Lorentzian with the full width at half maximum

```math
\Gamma_\mathrm{nat} = \frac{1}{2\pi\tau} = 3.493 \pm 0.013\ \mathrm{MHz}.
```

It is the Fourier transform of the correlation function $C(t) = e^{-\pi\Gamma_\mathrm{nat}\lvert t\rvert}$.

## Self-broadening

The electric dipole matrix element between 5S and 6S vanishes by parity. The interaction of an excited atom with an atom in the ground state is therefore of the van der Waals type, $-C_6/R^6$. In a collision it shifts the frequency of the transition, and the coherence acquires a random phase $\varphi$. A collision lasts about 10 ps. For the cross sections below, the mean time between two collisions of an atom is at least 0.6 µs, so the collisions are independent (impact approximation). At the density $n$, with a cross section $\sigma$ and a mean relative speed $\bar v$, their average multiplies the coherence by

```math
\exp\left[-n\sigma\bar v\left(1 - \langle e^{-i\varphi}\rangle\right)t\right].
```

The real part of the exponent broadens the line in proportion to the density, by $\beta_\mathrm{self} n/n_0$ with

```math
\beta_\mathrm{self} = \frac{n_0}{\pi}\,\sigma\bar v\,\langle 1 - \cos\varphi\rangle, \qquad n_0 = 10^{15}\ \mathrm{cm}^{-3}.
```

The imaginary part shifts its center, which is free in each fit. The density follows from the vapor pressure,

```math
n(T) = \frac{p(T)}{k_B T}, \qquad p(T) = 101325\ \mathrm{Pa} \times 10^{\,4.312 - 4040\,\mathrm{K}/T},
```

and it increases by a factor of 48 from 70 to 130 °C (Fig. 1a). At 130 °C the mean relative speed is 450 m/s. For an effective cross section $\sigma\langle 1 - \cos\varphi\rangle$ between $10^{-13}$ and $10^{-12}$ cm² the coefficient $\beta_\mathrm{self}$ then lies between 1.4 and 14 MHz. The guide takes 3.50 ± 0.75 MHz, from a measurement on the 7S state that theory transfers to 6S. At 130 °C the self-broadening is then 0.12 MHz.

## Broadening by a foreign gas

Helium that permeated the glass broadens the line by the same mechanism. Permeation takes years, so the number of helium atoms in the closed cell is constant during a measurement and does not follow the vapor pressure of rubidium. For a van der Waals interaction the product of cross section and speed increases as $T^{3/10}$, by 5% from 70 to 130 °C. The model neglects this increase and takes a constant width $\beta$.

## Line shape

The three processes are independent, so their factors of $C(t)$ multiply. The line remains a Lorentzian, with the width

```math
W(T) = \Gamma_\mathrm{nat} + \beta_\mathrm{self}\,\frac{n(T)}{n_0} + \beta,
```

which is 3.65 MHz at 130 °C (Fig. 1b).

## Area and height

The Rabi frequency of the two photons is proportional to the intensity of the beam. The integral of $\rho_{ee}$ over the detuning is $\pi\Omega^2/2\gamma_2$ and does not contain $\gamma$. Collisions therefore move a part of the signal from the center of the line to its wings and leave its area unchanged. With the power $P$ of the beam

```math
\mathrm{area} \propto P^2\,n(T), \qquad \mathrm{height} \propto \frac{P^2\,n(T)}{W(T)}.
```

The area increases by a factor of 81 from 25 to 225 mW and by a factor of 48 from 70 to 130 °C.

## Parameters that the spectra determine

The five spectra at different powers have one density and determine only the sum $W$ at 130 °C. The four temperatures change the density by a factor of 48 and separate the self-broadening from the constant width. The natural linewidth and the broadening by the gas are both constant, so the spectra determine only their sum. The natural linewidth is therefore taken from the lifetime.

## Effects outside this derivation

The guide adds the noise of the laser frequency and the transit time of the atoms, which are not Lorentzian. The model does not contain the light shift, which follows the intensity over the profile of the beam and makes the line asymmetric in proportion to the power. It also leaves out the saturation at the highest powers, the Doppler background of photon pairs from one direction, 0.9 GHz wide at 130 °C, and the bandwidth of the detector.
