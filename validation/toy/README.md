# Programs of the validation

These programs simulate eight spectra of a two-photon line of rubidium from a model of five terms, omit one term from the fit and count the answers of the report. The [validation page](../../docs/VALIDATION.md) gives the results in the terms of the literature. This page describes the model, the studies and how to repeat them.

## Words of the programs

The programs, their tables and their outputs use short names.

- *detail k*: the model with the first k of the five terms
- *draw*: one realization, the eight spectra simulated from one seed
- *hidden term*: the omitted term. A model without it is fitted to spectra that contain it
- *right model*: the true model, fitted to its own spectra
- *twin* and *set*: the fitted model as a simulator, and one data set simulated from it
- *place*: the location of the deviation, which is the core, the flanks, the wings or the asymmetry
- *false alarm*: a deviation found in a right model
- *count*, *unit* and *row*: a simulation study, one of its realizations, and the result of this realization, a line of JSON in [`runs/`](../runs)
- *wave*: a batch of realizations that ran together

## The model of the line

![The factors of the correlation function, the line with one and with five contributions, and its width after each contribution](../../docs/figures/line.png)

**Figure 1.** *Contributions to the line, calculated with the values below. (a) Factors of C(t) at 130 °C: the Lorentzian widths, the laser noise and the transit, with their product (dashed). (b) The line with the natural linewidth alone (dashed) and with all five contributions, each over its height. (c) Full width at half maximum as the contributions are added one after the other, at 70 and 130 °C.*

The spectrum is the Fourier transform of a correlation function C(t) of three factors, with the time t in µs and all widths in MHz. The frequency ν and the widths are those of the transition, twice the laser frequency:

```math
C(t)=e^{-\pi W(T)\lvert t\rvert}\,e^{-2\pi^2\sigma_L^2t^2}\,\frac{1}{1+(2\pi b(T)t)^2},\qquad L(\nu)=\int C(t)\,e^{2\pi i\nu t}\,dt
```

```math
W(T)=\Gamma_\mathrm{nat}+\beta_\mathrm{self}\,\frac{n(T)}{n_0}+\beta,\qquad b(T)=\Gamma_\mathrm{tr}\sqrt{T/T_0}
```

The five terms, each with its name in `config.toml`, are

1. the natural linewidth $\Gamma_\mathrm{nat}$ = 3.493 ± 0.013 MHz (`natural_width`), from the lifetime of 45.57 ± 0.17 ns of the 6S state (Gomez and others, 2005)
2. the self-broadening with the coefficient $\beta_\mathrm{self}$ = 3.50 ± 0.75 MHz per $n_0=10^{15}$ cm⁻³ (`collisions`), from the measured coefficient of the 7S state (Zameroski and others, 2014), transferred to 6S by theory
3. the broadening by a foreign gas that permeated the cell, $\beta$ = 0.037 ± 0.015 MHz (`gas_width`), from the joint fit of the recorded spectra
4. the frequency noise of the laser with the standard deviation $\sigma_L$ = 0.369 ± 0.028 MHz (`laser_noise`), from the same fit
5. the transit of the atoms through the beam $\Gamma_\mathrm{tr}$ = 1.040 ± 0.024 MHz (`transit`), which is $u/(2\pi w_0)$ for the most probable speed $u$ at $T_0$ = 403.15 K and the waist $w_0$ = 43.0 ± 1.0 µm.

The uncertainty of $\beta_\mathrm{self}$ is that of an earlier estimate. The [repository of the experiment](https://github.com/MichelangeloDondi/Rb-5S-6S-analysis) now gives ± 0.4. The studies fix terms 2 and 5 at these values and fit the others.

The density n(T) follows from the vapor pressure of rubidium. The area of a spectrum is proportional to P² n(T), with a height of 4.24 V at 225 mW and 130 °C. `const.toml` and `config.toml` hold every value with its source, and [`DERIVATION.md`](DERIVATION.md) derives the first three terms. At 130 °C the transit adds 1.50 MHz to the width of the line, the laser noise 0.21 MHz, the self-broadening 0.12 MHz and the gas 0.04 MHz (Fig. 1c).

## The spectra

The powers are 25, 75, 125, 175 and 225 mW at 130 °C, and the temperatures 70, 90, 110 and 130 °C at 225 mW. The spectrum at 225 mW and 130 °C belongs to both series. Each spectrum has 1,177 samples from −25 to 25 MHz around the peak at 993.4192 nm.

`traces.py` adds normal noise with the variance a² + b h + c h² + d s², where h is the signal and s its slope. The coefficients of each recorded spectrum are in `data/noise/noise_laws.json`. The seed contains the detail, the power, the temperature and the number of the draw. `twin.py` simulates spectra with the heights of the recorded ones, and no study uses it.

## The studies

- **`pointing.py`** counts the location, the setting and the false positives (criteria C1, C4, C5 and C5c). It takes 400 realizations of each omitted term at full and at half size and 400 of each right model. Table `pointing.json`, rows `runs/pointing_*`, 27.6 hours in all batches.
- **`power.py`** counts how often a deviation is found (C5b), in 30 realizations of each omitted term and 50 of each right model. Table `power.json`, rows in `runs/`, 3.7 hours.
- **`scoreboard.py`** counts the kind of effect (C2 and C2b) in 36 questions of five groups, among them a benchmark and questions held out during the development. Table `scoreboard.json`.
- **`chosen.py`** offers the four terms to the refinement one after the other, then an absent one (C6 and C7), in 400 realizations. Table `chosen.json`, 39 hours.
- **`gallery_count.py`** repeats the questions on the eleven [worked examples](../../twinfit/EXAMPLES.md) (C11), 40 realizations each. Table `gallery.json`, rows `runs/gallery_count_*`.
- **`grouping.py`** counts how often a difference between two series of curves is found. Table `grouping.json`.
- **`benchmark.py`** compared version 0.1.1 with common tests (C10). The later [comparison](../standard-tests/README.md) replaces it.

The reference for the location is the report of the package on spectra without noise, `EXPECTED` in `pointing.py`. This reference therefore depends on the package itself. I set the criteria in `thresholds.toml`, some of them again after I had seen tables ([design decisions](../../docs/DECISIONS.md)).

## Checking the tables

In the folder `validation/`, with Python 3.14:

```bash
python toy/pointing.py --check
python toy/power.py --check
python toy/chosen.py --check
python toy/scoreboard.py --check
python toy/gallery_count.py --check
python toy/draws.py --check
python criteria.py --check
python tools/met.py M456,M505,M457,M458,M441,M444,M459 --counted
```

Each check compares a table with the digest of the code and of the values that made it. The digests contain the syntax trees of the programs, which change between versions of Python. The last command prints the 22 rates of the validation page. Three of them lie outside their required range: 0.448 (C1), 0.551 (C4) and 0.480 (C2).

The tables were made with version 0.1.3 of the package, and their digests are those of the code of version 0.2.7. [`carried.json`](carried.json) lists each file that changed since then, with its checksums, the changed lines and the reason. The checks accept exactly these changes. Of the realizations, 33 rows of the worked examples and 800 fits of `draws.py` were repeated with version 0.2.8. All rows and 701 fits were equal. In the other 99 fits a width is at its lower bound during the search, and their values changed by at most 2.8 × 10⁻⁵ of themselves.

## Repeating a study

One realization of `pointing.py` is repeated with version 0.2.12, which contains the report of these studies. From a clone of the tag `v0.2.12`:

```bash
python toy/again.py "2 hidden under 1" 7
```

It takes about half a minute and ends with `the kept row, field for field`.

`count.py` repeats a whole study or a part of it with the present package. `--draws K` limits the realizations, `--only TEXT` selects the conditions whose name contains TEXT, and `--workers N` uses N cores. Rows that are stored are not simulated again, so move them away first, in a copy of the folder `validation/`:

```bash
cp -R . ../validation_copy
cd ../validation_copy
mv runs/gallery_count_pedestal_*.jsonl toy/carried.json ../
python toy/count.py gallery_count --workers 4 --only pedestal --draws 3
```

A realization of this example takes about 13 s of one core. With the present package the new rows differ from the stored ones, because the report changed in version 1.0.0. The study of the location with version 1.0.0 is in [`version-1.0/`](../version-1.0).

## Adding a sixth term

1. `toy/terms/NAME.py` defines `width(T_celsius, values, const)`, a width in MHz that is added to W, or `factor(t, T_celsius, values, const)`, a factor of C(t), or both. They read `values["NAME"]`.
2. `const.toml` receives `NAME = 6` under `[details]`.
3. `config.toml` receives 6 in `details` under `[folder]`, and the tables `[detail.6]` and `[parameter.NAME]` with the same entries as those of the other terms.
4. `pointing.py` receives `EXPECTED[NAME]` and `WRITTEN[NAME]`.
5. `chosen.py` receives `NAME` in `ORDER` and `WHY`, and in `HELD` if it is fixed at a value from theory. The 5 in `fits.synthetic(5, …)` becomes 6 there, in `scoreboard.py` and in `noiseless.py`.

All studies except `gallery_count.py` then have to be repeated.

## Material outside the repository

- The recorded spectra are private. `real.py` reads them, so the conditions `his`, `his law` and `his report` of `chosen.py` and the check of `convergence.py` cannot be repeated.
- The results of the single realizations of `scoreboard.py` and `chosen.py` are not stored. `count.py scoreboard` simulates the first again.
- The programs that fit the recorded spectra and those of the job queue of my computer are not included. `noiseless.py` needs this queue.
- `broad.py`, `sign.py`, `rehearsal.py`, `tiers.py` and `agent_example.py` belong to earlier studies. The pages quote only the result of `broad.py`, in the [roadmap](../../docs/ROADMAP.md) and the design decisions. The tables of these programs are older than the package or are not included, so their checks end with an error.
