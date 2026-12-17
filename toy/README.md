# The toy model, the bench of twinfit

This folder holds the bench on which [`twinfit`](../twinfit/README.md) was measured: a model of my two photon line of rubidium from 5S to 6S and the programs that count what the package does on traces simulated from it. [`../twinfit/CONTINUING.md`](../twinfit/CONTINUING.md) is the successor's first page.

## 1. The toy and its words

The toy has five nested levels, called *details* in `const.toml` [details]: detail $k$ holds the first $k$ terms of section 2. A trace is the signal in V against the frequency $\nu$ in MHz at one power $P$ in mW and one temperature $T_\mathrm{C}$ in °C. The programs and tables of the bench use their own short names, which this page uses so that it matches what they print:

| name in the bench | standard term |
|---|---|
| draw | a realization: the 8 synthetic traces simulated from one seed |
| right model | the true model, fitted to traces of its own detail |
| hidden term | the omitted term: the model of detail $k-1$, with the free parameters of detail $k$ but the new term, fitted to traces of detail $k$ (none for $k=3$) |
| set | a bootstrap realization: a synthetic copy of the traces simulated from the twin, the fitted model with its noise model used as a simulator, a parametric bootstrap |
| false alarm | a false positive: a statistic beyond the bootstrap critical value on a true model |
| share | a rate: the fraction of realizations on which something happens |
| place | the location of the residual structure that the report names: the core, the flanks, the wings or the asymmetry |
| count | a Monte Carlo study |
| unit, condition, row | a realization or a part of a bootstrap, a named group of units, one JSON line of [`../runs/`](../runs/) in a file named with the digest of the code and values it depends on |
| wave, queue | a batch of units run together, and the job queue of my machine, which runs the batches |

The twin of a case is built once from the case's first realization, the twin of a realization's own fit for each realization. Section 1 of [`TUTORIAL.md`](../twinfit/TUTORIAL.md) defines the package's terms.

**Environment.** Every command ran on an arm64 Mac, not on Linux, with Python 3.14.6, numpy 2.5.2 and scipy 1.18.0, and every check passed again with Python 3.14.10, numpy 2.5.4 and scipy 1.18.1. The wheel on PyPI holds `twinfit/` alone, so the bench is obtained by cloning https://github.com/MichelangeloDondi/twinfit and running from its root. The digest of a count hashes the syntax tree of its code, which differs between versions of Python, so under another version of Python the checks of the counts whose digest hashes that tree report their tables as made from other files, while `gallery_count.py` hashes bytes and passes on both (its digest was computed again on Python 3.12.13 and 3.14.6): the tables are read on the Python that made them, 3.14, and a count made again on another Python has its own rows under its own digest.

## 2. The line and its five terms

Widths are in MHz: $W$ and $\Gamma_\mathrm{nat}$ are Lorentzian full widths at half maximum, $\sigma_L$ is the standard deviation of a Gaussian, $\Gamma_\mathrm{tr}$ a rate. A trace is built on the Fourier transform $L(\nu)$ of an even function $C(t)$, $t$ in µs, of three factors.

$$C(t)=e^{-\pi W(T)\lvert t\rvert}\,e^{-2\pi^2\sigma_L^2t^2}\,\frac{1}{1+(2\pi b(T)t)^2},\qquad L(\nu)=\int C(t)\,e^{2\pi i\nu t}\,dt$$

$$W(T)=\Gamma_\mathrm{nat}+\beta_\mathrm{self}\,\frac{n(T)}{n_0}+\beta,\qquad b(T)=\Gamma_\mathrm{tr}\sqrt{T/T_0}$$

Here $T=T_\mathrm{C}+273.15$ is in kelvin. The density is $n(T)=p(T)/k_BT$ in cm$^{-3}$, $p(T)=101325\text{ Pa}\times10^{A-B/T}$, $A=4.312$, $B=4040$ K (`const.toml` [density]), with $n_0=10^{15}$ cm$^{-3}$ and $T_0=403.15$ K. The area of a trace goes as $P^2n(T)$, set so that the trace at 225 mW and 130 °C has the height 4.24 V (`const.toml` [reference_height]).

|detail|term, symbol, `config.toml` name|value, unit|source|
|---|---|---|---|
|1|natural width, $\Gamma_\mathrm{nat}$, `natural_width`|3.493 ± 0.013 MHz|$1/(2\pi\tau)$, $\tau=45.57\pm0.17$ ns, Gomez 2005 (`const.toml`)|
|2|collisions between rubidium atoms, $\beta_\mathrm{self}$, `collisions`|3.50 ± 0.75 MHz per $10^{15}$ atoms per cm³|129 ± 13 kHz per mTorr on 7S, Zameroski and others 2014, carried to 6S (`config.toml`)|
|3|permeated gas, $\beta$, `gas_width`|0.037 ± 0.015 MHz|joint fit of the 8 recorded traces (`config.toml`)|
|4|laser noise, $\sigma_L$, `laser_noise`|0.369 ± 0.028 MHz|the same fit|
|5|transit, $\Gamma_\mathrm{tr}$, `transit`|1.040 ± 0.024 MHz|$u/(2\pi w_0)$ at $T_0$, $u$ the most probable speed of $^{85}$Rb (`const.toml` [atom]), $w_0=43.0\pm1.0$ µm that I adopted in place of a fit of the recorded traces (`const.toml` [beam]), the standard deviation from the waist's alone|

The main fit frees the natural width in details 1 and 2, the gas width from 3 and the laser noise from 4, and holds collisions and the transit at theory, freeing them only in a fit beside it, as a test, on all 8 traces (`config.toml` [detail.N]). The uncertainty of $\beta_\mathrm{self}$ is the error of the carry from 7S to 6S alone: the carry is also off by a third on average, in one direction, which no uncertainty holds (`config.toml`). The gas width, constant to about 5 per cent in [`DERIVATION.md`](DERIVATION.md) section 3, is exactly constant here and absorbs every constant width the model lacks (`DERIVATION.md` section 6(b)). `DERIVATION.md` derives details 1 to 3 alone, and its section 7 lists what that model leaves out, among it the toy's transit and laser noise.

## 3. The eight traces

The power sweep is 25, 75, 125, 175 and 225 mW at 130 °C, the temperature sweep 70, 90, 110 and 130 °C at 225 mW, sharing the trace at 225 mW and 130 °C: 8 traces (`const.toml` [conditions]) of one hyperfine peak, 993.4192 nm in `config.toml` [recorded], each of 1177 points from $-25$ to $25$ MHz (`const.toml` [axis]). Three heights of the trace at 225 mW and 130 °C appear in the files: 4.24 V, the model's reference (`const.toml` [reference_height]), 4.48 V, the first repetition fitted alone, and 4.277 V, fitted jointly under the fifth model (`twin.toml` [heights]), which `twin.py` simulates with.

## 4. The twin and how a trace is simulated

`traces.py` simulates the model's own traces, which `pointing.py`, `power.py`, `draws.py` and the synthetic runs of `chosen.py` take through `fits.synthetic`: the signal of section 2 plus Gaussian noise of variance $a^2+bh+ch^2+ds^2$, with $h$ the signal in V and $s$ its slope in V per MHz. `scoreboard.py` adds noise of its own to its noiseless signal (seed $[2026,10,19]$ and the draw number), its field group and `gallery_count.py` simulate the package's examples, and `benchmark.py` simulates nothing. The 32 noise models, with coefficients $a$ (V), $b$ (V) and $c$, one for each peak and each of the 8 traces, and $d=0.00135\pm0.00026$ MHz², one for all, are in `../data/noise/noise_laws.json`. The seed of `traces.py` is $[2026,10,12]$ (`const.toml` [seed]), then the detail, the power, the temperature and, for a draw other than 0, its number.

`twin.py` simulates synthetic traces that follow the recorded traces in height and noise (`twin.toml`). This is not the twin of the package, and no count uses it. `twin.toml` also holds a laser noise for each trace, 0.169 to 0.627 MHz, seven of them fitted alone and the one at 225 mW and 70 °C the joint value, and `twin.py` simulated each trace with its own until I chose the one value for all eight traces, `one_for_all = true` in `twin.toml`, which `twin.py` and 0.1.1 carry: every trace is simulated with the one value of the joint fit, 0.369 ± 0.028 MHz, which the model and its fits hold. [`../twinfit/examples/rubidium_twin`](../twinfit/examples/rubidium_twin) holds its draw 0 at detail 5, up to the rounding of the files.

## 5. The counts

`pointing.py` has 13 cases: for each of details 2 to 5 the term hidden at the size of the twin and at half of it, and a right model for each of details 1 to 5. `EXPECTED` says where: the core for collisions, gas and laser noise, the flanks for the transit, and a change along $T$ for collisions and transit. That place is the package's own report on noiseless traces, `places.json`, and not a truth independent of the package: C1 scores whether the report finds on noisy traces what it found without noise.

|program|what it counts, criteria of `thresholds.toml`|draws and sets|table, stored rows|cost|
|---|---|---|---|---|
|`pointing.py`|where the report points for each hidden term, and the false alarm of each right model: C1, C4, C5, C5c|100 draws on each hidden case at the size of the twin and at a half. Right 400 against the twin of the case, 50 against its own at 30 sets. Twin of a case 100 sets|`pointing.json`. `../runs/pointing_*`|504 waves, 99426.4 s in `pointing.json`|
|`power.py`|12 of those cases, no right model of detail 5: how often the package says something is missing: C5b|hidden 30, right 50, cut window 30 (width read on the whole window and parts of it). 200 sets|`power.json`, its rows counted again at 0.1.1 and leaving with this release in `runs/`|35 waves, 13199.5 s in `power.json`|
|`benchmark.py`|the package, the usual checks, the chi square and the package with them, on the draws of `power.py`, all but the package at a false alarm of 5 per cent: C10|those of `power.py`|`benchmark.json`|not recorded|
|`scoreboard.py`|the blind report (no term named) on 36 questions in five groups (bench 8, held-out 6, toy 13, field 8, waist 1): C2, C2b|5 draws a question in bench and toy, 20 in the rest. 100 sets|`scoreboard.json`. Readings not shipped|1602 units, not recorded|
|`chosen.py`|the refinement procedure offered the toy's four terms in order, then a pedestal that the toy lacks and it should reject: C6, C7|100 draws with the noise read from neighboring samples, 100 with the toy's noise model, and 6 single runs on one draw and on the recorded traces. 30 sets|`chosen.json`. Units not shipped|203 waves, 206 units, 140237.2 s in `chosen.json`|
|`gallery_count.py`|another field, the 11 projects of [`../twinfit/examples`](../twinfit/examples): C11|40 draws a project, 30 sets|`gallery.json`. `../runs/gallery_count_*`|not recorded|

The cost is the sum of the seconds of the queue's waves, not the elapsed time. I drafted the thresholds, and some were set again after tables were read (`../docs/DECISIONS.md`). Of the 250 right draws read against their own twin, 20 exceed its critical value at 30 sets (`pointing.json`) and 19 at 100 sets (`../runs/pointing_own100_*`, made at 0.1.0 by no program here and not shipped at this release).

## 6. Checking and reproducing

```bash
python toy/pointing.py --check
python toy/power.py --check
python toy/chosen.py --check
python toy/scoreboard.py --check
python toy/gallery_count.py --check
python toy/draws.py --check
python docs/validation.py --check
```

On Python 3.14 each check prints that its table was made `from the files as they are`, and on its error output the files that it read as `carried.json` declares them, `draws.py` prints `every model passes`, and the last names `docs/VALIDATION.md`. On another version of Python the checks that hash syntax trees report their tables as made from other files. `convergence` passes on my tree alone, since its digest reads files that are not public.

The tables and their stored rows were not made again on 0.2.8, which changed the fit, and they hold the digests that the code of 0.2.7 computes. [`carried.json`](carried.json) names each file that 0.2.8 changed, the sha256 of its bytes then and now, the lines that changed and what they were, and why. A digest reads such a file as its code of 0.2.7 while the file holds exactly the bytes named, so the tables keep the digests of the code that made them, and any other change of the file makes every count that runs it stale. Its `evidence` lists what was made again on the code of 0.2.8 as it stood on 16 December 2026, before the last changes of its fit, with the declaration taken out: 33 rows of the study of the worked examples (3 of the 40 draws of each of its 11 examples), every row equal to the stored one, and the 100 draws of 8 of the 10 models of `toy/draws.json`, 800 fits, of which 701 are equal to the stored ones. The other 99 are fits of one model, the one with four widths free, in which the laser-noise width stands at its lower bound during the search: the derivative step of 0.2.8 stays inside that bound, their values move by 2.8e-5 of themselves at most and their standard deviations by 2.2e-8, and no fit, share or verdict of that model changes. No row of the pointing, power, chosen, scoreboard or scale counts was made again. The sample shows that the changes leave a fit as it was where they do not act, and the tests of the package, not the counts, check what they do where they act.

```bash
python tools/met.py M456,M505,M457,M458,M441,M444,M459 --counted
```

It prints the 23 readings of [`../docs/VALIDATION.md`](../docs/VALIDATION.md), grouped by the `row` field of `thresholds.toml`. Three are not met, and C10 is not read, its table having been made at 0.1.1:

```text
  C1, the place, collisions: 0.448 +- 0.025 on 400, at least 0.60: NOT MET
  C4, the setting, pooled over the terms that change along one: 0.551 +- 0.018 on 800, at least 0.60: NOT MET
  C2, the kind on the bench: 0.480 +- 0.079 on 40, at least 0.50: NOT MET
```

`again.py` makes one draw of `pointing.py` again from its seed, and lists the 13 cases given no argument.

```bash
python toy/again.py "2 hidden under 1" 7
```

It ends `draw 7 of '2 hidden under 1' made again in N s: the kept row, field for field`, where N was 34 seconds of one core on my machine on 10 December 2026. The seconds here and below are those of my machine.

`count.py` makes a count without the queue, `--draws K` keeping units 1 to $K$ of each condition of draws, and `--only TEXT` the conditions whose name holds TEXT. In a copy, move the rows to remake aside:

```bash
cp -R . ../twinfit-try
cd ../twinfit-try
mv runs/gallery_count_pedestal_*.jsonl ../pedestal_kept.jsonl
python toy/count.py gallery_count --workers 4 --only pedestal --draws 3
grep -c -F -x -f ../pedestal_kept.jsonl runs/gallery_count_pedestal_*.jsonl
```

The last line begins `3 units made in 13 s. The count is not whole, so toy/gallery.json is left as it is`, and `grep` prints `3`: the rows made are among the 40 stored. A whole recount by `count.py` equals the committed table draw by draw, not byte for byte, since it writes the rows in the order they end. In the copy again, since these write tables:

```bash
python toy/count.py power --workers 8 --only cut_window
python toy/pointing.py table
python toy/benchmark.py table .
```

The first makes the draws of power that `../runs/` lacks, none at this release, since its rows, counted again at 0.1.1, ship there, and writes `power.json`, which lacks the section `cut_window` if written before. Each table equals the committed one but for `queue` (`tools/autoqueue.py` stands in for the queue, which counted no waves), and the column `before` of `pointing.json`, and the column `package` of each, which reads the version of the package at the remake and so differs from a table counted at an earlier version.

## 7. Adding a sixth term

1. `toy/terms/NAME.py`: `width(T_celsius, values, const)` (a width in MHz added to $W$), `factor(t, T_celsius, values, const)` (a factor of $C(t)$) or both, reading `values["NAME"]`.
2. `const.toml`: `NAME = 6` under [details].
3. `config.toml`: `details = [..., 6]` under [folder], `[detail.6]` (`name`, `free`, `freed`) and `[parameter.NAME]` (`enters = 6`, `true`, `uncertainty`, `start`, `lower`, `upper`, `unit`, `what`, and `kind = "theory"` for a fixed value).
4. `pointing.py`: `EXPECTED[NAME]` and `WRITTEN[NAME]`, as for the four terms.
5. `chosen.py`: `NAME` in `ORDER` and `WHY`, `HELD` for a value of theory, and the 5 of `fits.synthetic(5, …)` changed to 6: it, `scoreboard.py` and `noiseless.py` simulate at detail 5.

A missing `[detail.6]` raises `KeyError` at the first fit, a missing `EXPECTED` entry only when `pointing.py` writes its table, after its draws. Every count but that of `gallery_count.py` must then be made again, since the digest moves: their checks say the tables were made from other files, and the check of `draws.py` says model 6 has none, which `draws.py` makes when given 6 as its argument. Make the counts with `count.py`: `pointing.py table` alone writes a table of no case, which its `--check` passes.

## 8. What is not shipped

- `real.py` reads my recorded traces, which are private: the conditions named `his`, `his law` and `his report` of `chosen.py` need them, so its table cannot be written.
- Not here: `adopt.py`, `noise.py`, `build.py` and `pages.py` (they fit the recorded traces and build my pages), `noiseless.json`, `rehearsal.json` and `places.json`, the package's own report on noiseless traces, from which `EXPECTED` of `pointing.py` was read. `noiseless.py` exits with an error outside my job queue.
- The table of `scoreboard.py` needs no recorded trace, but 0 of its 72 reports are stored: `count.py` makes them when given `scoreboard`.
