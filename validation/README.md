# Validation

This folder contains the programs and the stored results of the [validation](../docs/VALIDATION.md).

[![The rates on simulated data, each with the range that its criterion requires](../docs/figures/validation.png)](../docs/VALIDATION.md)

[`toy/`](toy/README.md) simulates eight spectra of a rubidium line from a model of five terms, omits one term from the fit and counts the answers of the report. It contains the model, one program for each study and one table for each result.

[`standard-tests/`](standard-tests/README.md) compares Twinfit with seven standard tests of the residuals on simulated data of seven experiments.

[`causes/`](causes) contains the answer of Twinfit for each simulated spectrum of the [comparison of causes](../docs/CAUSES.md), and `count.py` counts them. `search.py` compares the search with a fit of every possible set in 5,000 random problems and in 1,000 with a longer list, `limit.py` calculates the error probability of the two conditions, and `correlated.py` the effect of a correlated noise.

[`version-1.0/`](version-1.0) contains the study of the location with version 1.0.0 on the same simulated realizations. `count.py` sums its rows, repeats a realization from its seed and repeats the whole study with another version.

[`runs/`](runs) contains the result of every simulated realization of the studies of the location, of the detection and of other fields, from which their tables are summed. For the kind of effect and for the refinement only the tables are stored. [`data/noise/`](data/noise) contains the noise model of each recorded spectrum. `tools/met.py` compares the tables with the criteria, `criteria.py` writes the validation page, and `threshold_size.py` calculates the false positives that the finite number of simulated data sets causes.

Run the programs from this folder:

```bash
python tools/met.py M456,M505,M457,M458,M441,M444,M459 --counted     # every rate against its criterion
python toy/pointing.py --check                                       # a table against its stored realizations
```

The first command prints `not met` for the three rates outside their required range and ends with exit code 1. This is the published result.

The checks need Python 3.14, because they compare the syntax trees of the programs, which change between versions of Python. `twinfit` in this folder is a link to the package, so that the studies run on the code beside them.
