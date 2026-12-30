# Contributing

Questions, problem reports, new terms and corrections of the documentation are welcome.

## Questions and problem reports

Open an [issue](https://github.com/MichelangeloDondi/twinfit/issues). For a problem please give

- the version, from `python -m twinfit --version`, with the versions of Python and of the operating system
- the command and its whole output
- a project folder that shows the problem, with simulated curves if your data are private.

If a result looks wrong, state the result that you expect and why. A wrong result is treated before every other issue.

## Development installation

```bash
git clone https://github.com/MichelangeloDondi/twinfit
cd twinfit
python -m venv .venv
source .venv/bin/activate
python -m pip install -e ".[log]" pytest ruff
python -m pytest -q tests
```

The tests take about three minutes. They also run on GitHub for each pull request, with Python 3.12 to 3.15 on Linux and with Python 3.14 on macOS.

## Pull requests

1. For a larger change open an issue first.
2. Add a test that fails without the change.
3. Run `ruff check .` and `ruff format .`.
4. Describe the change in one sentence, with the reason for it.

A change of a statistic or of the fit can change the rates on the [validation page](docs/VALIDATION.md). [Maintenance](twinfit/CONTINUING.md) describes which studies have to be repeated and how a version is released.

## A new term

The terms of the package are functions in `twinfit/mechanisms.py`. A new one needs its formula, a reference to its derivation, the meaning and the bounds of its parameter, and a test with simulated curves that recovers a known value.

## Conduct and license

Everybody who takes part follows the [code of conduct](CODE_OF_CONDUCT.md). Contributions are published under the [MIT license](LICENSE) of the package.
