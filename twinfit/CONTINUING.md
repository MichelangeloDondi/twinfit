# Maintenance

This page is for a person who continues the development of Twinfit without the author. It describes the program, how its results are reproduced and how a version is released.

## Structure of the program

![The modules of the program in the order in which a run uses them](https://raw.githubusercontent.com/MichelangeloDondi/twinfit/main/docs/figures/architecture.png)

**Figure 1.** *Modules of the package in the order of a run. The docstring of each module states what it calculates.*

The repository has four other folders. `docs/` contains the method, the validation, the limits and the [roadmap](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/ROADMAP.md), `examples/` the analyses of published data, `validation/` the programs and tables of the simulated studies, and `tests/` the tests. The page of the project on PyPI is `twinfit/PAGE.md`. It repeats the first page of the repository in general words, because the package names no physical system outside its examples.

## Words of the code

The comments and the names in the code use some words of their own.

- *record*: one measured curve with its settings
- *twin*: the data sets simulated from the fitted model
- *turn* or *rung*: one model in the series of refinements, with its candidate terms
- *bar*: the standard error of a parameter
- *reading*: the value of a statistic of the residuals, and *excess*: this value on the scale of the simulations
- *misfit*: what a model leaves of the curves above the noise, and *fall*: a decrease of χ²
- *held*: fixed at a value, and *told apart*: determined separately by the data
- *lever*: a change of the experiment that could be made
- *stamp*: the digest of a version, written into `version.py`

## The first hour

1. Install the development version and run the tests, as [CONTRIBUTING.md](https://github.com/MichelangeloDondi/twinfit/blob/main/CONTRIBUTING.md) describes. They take about four minutes.
2. Work through the [tutorial](TUTORIAL.md). `python -m twinfit.tutorial --check` runs all its commands again and compares every output with the page, in about five minutes.
3. Read the [method](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/METHOD.md) and the [design decisions](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/DECISIONS.md).
4. Reproduce the validation, as described below.

## Reproducing the results

The studies of the location, of the detection and of other fields are stored with every simulated realization. For the kind of effect and for the refinement only the tables are stored. In the folder `validation/`, with Python 3.14,

```bash
python tools/met.py M456,M505,M457,M458,M441,M444,M459 --counted   # every rate against its criterion
python toy/pointing.py --check                                     # one table against its realizations
python causes/count.py                                             # the comparison of causes
python causes/search.py                                            # its search against the exact answer
python version-1.0/count.py                                        # the location study with version 1.0.0
```

take less than two minutes. The first command prints `not met` for the three rates outside their required range and ends with exit code 1. This is the published result. `python toy/count.py PROGRAM --workers N` simulates the realizations of a study that are not stored, on N cores. `python version-1.0/count.py all FOLDER 400` repeats the study of the location with another version. To repeat a whole study, first move its rows in `runs/` and the file `toy/carried.json` to another folder, as section 6 of the [guide of these programs](https://github.com/MichelangeloDondi/twinfit/blob/main/validation/toy/README.md) describes. A whole study takes between one and several hours on ten cores.

A realization of the study that was repeated with version 1.0.0 is simulated again and compared with its stored row in half a minute:

```bash
python version-1.0/count.py make "2 hidden under 1" 7
```

For the studies of version 0.1.3, version 0.2.12 repeats a realization from its seed:

```bash
git clone --branch v0.2.12 https://github.com/MichelangeloDondi/twinfit twinfit-0.2.12
cd twinfit-0.2.12
python toy/again.py "2 hidden under 1" 7
```

The figures are drawn by the programs `make_*.py` in `docs/figures/` and by the program in the folder of each example.

## Changing the program

- `twinfit/version.py` stores a digest of the files of the package. Every change receives a new version number, and `python -m twinfit.version --stamp` writes the digest.
- A change of a statistic or of the fit requires the studies that use it to be repeated. The `--check` of a study tells whether its table still belongs to the code.
- The names, commands and files of `tests/interface.json` stay the same in every version 1.x.

## Releasing a version

1. Write the new number into `twinfit/version.py`, `CITATION.cff`, `CHANGELOG.md` and the links of `twinfit/PAGE.md`, the page that PyPI shows. In `version.py` the dictionary `VERSIONS` also needs an entry of this number with `"digest": "PENDING"` and its changes. `python -m twinfit.version --stamp` then writes the digest.
2. Run the tests, `python -m twinfit.tutorial --check` and `python validation/criteria.py --check`.
3. Build the distribution with `python -m build`, install the wheel in a new environment and run the tests there.
4. Push the branch `next` and wait for the tests on GitHub.
5. Merge it into `main`, tag the commit as `vX.Y.Z` and publish a release on GitHub with the wheel and the source distribution that were tested. Zenodo then stores the version under the DOI of the project.
6. Run the workflow `publish` on GitHub with the number of the version. It uploads the two files of the release to PyPI.

## Material held only by the author

The recorded spectra of [`RUBIDIUM.md`](RUBIDIUM.md) are private. The package does not need them. The study `toy/chosen.py` uses them for a part of its results, and the check of `toy/convergence.py` and the figures of recorded spectra cannot be repeated without them. The accounts on GitHub, PyPI and Zenodo belong to the author. If the author cannot be reached, the MIT license permits a fork under a new name, and [PEP 541](https://peps.python.org/pep-0541/) describes how an abandoned name on PyPI is transferred.

## Open work

The [roadmap](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/ROADMAP.md) lists the next versions and the known issues. One of these, a search that ends at a bound and is reported as not converged, is a suitable first task. The [bus test](https://github.com/MichelangeloDondi/twinfit/blob/main/docs/BUS_TEST.md) examines whether these pages are sufficient, and a report of your experience with them is welcome.
