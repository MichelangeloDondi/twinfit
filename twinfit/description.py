"""The description of a problem: what a researcher writes before any fit, for the package to read.

The input of the package, with or without an agent, is the description of the data collection and
nothing more: how many traces, in which conditions, what the physical problem is. Optional addenda
may follow: an initial model, papers to read, manuals of the instruments, ansatz about parameters
with their uncertainty. The description is one file in TOML, and its paths are read from the folder
that holds it:

    [problem]
    name = "..."
    what = "the physical problem, in words, for the researcher or the agent who chooses the terms"
    abscissa = "time"               the name of the abscissa, and its unit
    abscissa_unit = "s"
    abscissa_offset = 0.0           optional: a number taken from the abscissa of every trace as it
                                    is read, so that the curves sit near zero, as 587.6 for lines
                                    near 587.6 nm. The model then reads the abscissa less it, and so
                                    does every place that the output gives
    value = "signal"
    value_unit = "V"

    [covariates.concentration]      each condition under which a trace was taken, with its unit
    unit = "mM"

    [[trace]]                       one table a trace: its file, its columns, the value of each
                                    covariate
    file = "traces/one.csv"
    columns = ["time_s", "signal_V"]
    concentration = 2.0

    [noise]                         the standard deviation of each sample: one column of the files,
                                    one number, read
    from = "neighbours"             from neighbouring samples ("neighbors" is read as well), a law
                                    in the height, as twinfit.noise.from_neighbours does, or
                                    "residuals": a law of the variance in the height of the curve
                                    above its foot, a + b h + c h^2, read from the second
                                    differences of what the first model leaves, which a smooth
                                    misfit does not reach, as twinfit.noise.from_residuals does, or
                                    "model": the law of the researcher, variance(mean, record, own)
                                    in model.py, set at the fitted mean of each curve and fitted
                                    again until it settles, as twinfit.noise.settle does

    [output]                        optional: who reads the output of the loop. "people": the visual
                                    log and the
    for = ["people", "agents"]      pages model_K.md, "agents": a page of each model for an agent,
                                    brief_K.md, of 400 words at most. Both by default. best.md and
                                    the tables are written for both

    [literature]                    optional: the search of the literature by an agent, which
                                    `python -m twinfit
    search = "local"                literature DIR` briefs: none, the default, local, the papers
                                    held in `folder`,
    folder = "papers"               online, or both. The agent writes literature.md beside the
                                    description, which best.md names. `model` and `effort`, both
                                    optional, name the model of this agent and its effort

    [setup.gain]                    optional: each instrument and setting of the data collection, in
                                    words, with its
    words = "the gain of the        value, its uncertainty and its unit where they are known, and
                                    whether it was
      detector"                     measured, assumed or not recorded. The package reads no physics
                                    in it: it is for
    value = 1e6                     whoever chooses the terms, and a lever of kind setup names one
                                    of them
    unit = "V/A"
    known = "set"                   one of measured, set, from its maker, assumed, not recorded

    [addenda]                       all optional
    model = "model.py"              a file that defines model, SHARED, OWN and start_own, as
                                    agent/problem_template.py
    papers = ["paper.pdf"]
    manuals = ["manual.pdf"]
    [addenda.ansatz.width]          a value that the researcher holds before the fit, with its
                                    uncertainty: a covariate
    value = 3.5                     that every record gives at that value, or a key of the
                                    dictionary HELD of the model
    uncertainty = 0.75              file, which the model reads. The loop refuses an ansatz on
                                    anything else, a fitted parameter among them, since it would put
                                    no bar on the others
    [addenda.lever.gain]            a change of the experiment that the researcher could make, and
                                    how it enters the twin:
    kind = "noise"                  one of the kinds of proposals.KINDS, with its factor, or for a
                                    covariate its name
    factor = 0.5                    and its new values, and in `at` the conditions of the traces
                                    that the new records start from. The words say what the change
                                    is, for the researcher
    words = "a higher gain of the detector, which halves the noise of each sample"
    [addenda.lever.width]           a better characterization of the setup: the uncertainty of a
                                    value held in the
    kind = "characterization"       ansatz, `of`, times the factor, under one
    of = "width"
    factor = 0.5
    words = "a measurement of the width before the run, to half its uncertainty"
    [addenda.lever.mirror]          a change of an item of the setup, `of`: measured on the twin
                                    where the model holds a
    kind = "setup"                  value of that name, as a characterization with its factor, and
                                    otherwise named in
    of = "gain"                     the proposals with the words that no term of the model reads it
                                    yet
    words = "the gain measured at each setting"

    description = read("description.toml")          refuses what is missing or does not agree, in
                                                    plain words
    records = description.records()                 one twinfit.Record a trace, its design the
                                                    covariates
    description.varies(), description.fixed()       the covariates that change across the traces,
                                                    and those that do not
    description.levers()                            the levers of the experiment, each a dict with
                                                    its name
    description.setup                               the items of the setup, each a dict with its
                                                    words

A covariate that does not change across the traces is one along which no reading can tell anything:
the report of where to search says so of it, and it is said here once. The package reads no physics
in the description: its words are for whoever chooses the terms."""

from __future__ import annotations

import csv
import re
import tomllib
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np

from .noise import flat, from_neighbours
from .problem import Record, even

# the part of a step within which an abscissa read from a file is put on its equal steps: the
# rounding of a file, which dropped the widths of the candidates in silence
ROUNDING = 1e-3

# the ways a description may give the noise of each sample: "residuals" reads a law in the height of
# the curve from what the first model leaves, and "model" the law that model.py gives as
# variance(mean, record, own)
NOISE = ("column", "value", "neighbours", "residuals", "model")
# who reads the output of the loop, `[output] for`: the visual log and the pages for people, a page
# of each model for an agent, both by default
OUTPUT = ("people", "agents")
# `[literature] search`: the papers held in a folder, those found online, both, or no search
SEARCH = ("none", "local", "online", "both")
LEVERS = ("noise", "samples", "span", "repeats", "covariate", "characterization", "setup")
# how an item of the setup is known: a gain is set, an aperture is from its maker
# the ways a lever enters the twin, as proposals.KINDS says each
KNOWN = ("measured", "set", "from its maker", "assumed", "not recorded")


@dataclass
class Description:
    """A problem as its researcher describes it, read from one file. `home` is the folder its paths
    are read from."""

    name: str
    what: str
    abscissa: tuple
    value: tuple
    covariates: dict
    traces: list
    noise: dict
    addenda: dict = field(default_factory=dict)
    home: Path = Path(".")
    offset: float = 0.0  # taken from the abscissa of every trace as it is read
    order: str = ""  # in which order the curves were taken, which a drift follows
    # the instruments and settings of the data collection: the agent chose terms knowing the
    # conditions and the noise, and nothing of the setup
    setup: dict = field(default_factory=dict)
    output: tuple = OUTPUT  # who reads the output of the loop
    # the search of the literature that an agent runs
    literature: dict = field(default_factory=lambda: {"search": "none"})

    def varies(self) -> list:
        """The covariates whose value changes across the traces: the only ones along which a
        behaviour can be read."""
        return [name for name in self.covariates if len({t[name] for t in self.traces}) > 1]

    def fixed(self) -> list:
        """The covariates that take one value in every trace: nothing can be read along them."""
        return [name for name in self.covariates if name not in self.varies()]

    def levers(self) -> list:
        """The levers of the experiment that the addenda give, each a dict with its name, its kind
        and its words."""
        return [dict(entry, name=name) for name, entry in (self.addenda.get("lever") or {}).items()]

    def correlation(self) -> float:
        """The correlation of neighboring samples that the noise is given with, 0 where none is, or
        where it is to be read from the residuals (`read_from_the_residuals`)."""
        given = self.noise.get("correlated", False)
        return 0.0 if isinstance(given, bool) else float(given)

    def records(self) -> list:
        """One Record a trace: its abscissa rising, its values, the standard deviation of each
        sample from the noise of the description, and its design, the value of each covariate. An
        abscissa whose every point lies within `ROUNDING` of a step from equal steps is put on them:
        a file rounds its abscissa, and the kernel of a width beside the line counts in steps and
        refuses steps that differ by the last digit kept: with an abscissa rounded to a millionth of
        its unit, the Gaussian and Lorentzian widths were left out of every candidate. Wider
        differences are kept as they are, and the report says
        what they leave unread."""
        out = []
        for k, trace in enumerate(self.traces):
            # a spreadsheet can put a byte order mark before the first name
            with open(self.home / trace["file"], newline="", encoding="utf-8-sig") as f:
                rows = list(csv.DictReader(f))
            if len(rows) < 3:
                raise ValueError(
                    f"trace {k + 1}: {trace['file']} holds {('no line', 'one line', 'two lines')[len(rows)]} "
                    "of values under its first line, and a curve needs three or more"
                )
            columns = trace.get("columns") or list(rows[0])[:2]
            lacking = [
                c
                for c in columns
                + ([self.noise["column"]] if self.noise["from"] == "column" else [])
                if c not in rows[0]
            ]
            # the first line names the columns, separated by commas: a comment, a tab or another
            # name left a KeyError with no file in it
            if lacking:
                raise ValueError(
                    f"trace {k + 1}: {trace['file']} has the columns "
                    f"{', '.join(c for c in rows[0] if c) or 'none'} on its first line, and the "
                    f"description asks {', '.join(lacking)}: the first line of a file names its "
                    "columns, separated by commas"
                )
            where = f"trace {k + 1}: {trace['file']}"
            wide = next((i for i, row in enumerate(rows, 2) if None in row), None)
            if wide:  # a decimal comma parts a number in two
                raise ValueError(
                    f"{where}, line {wide}: more values than the {len(rows[0]) - (None in rows[0])} "
                    "columns that the first line names. Write numbers with a decimal point"
                )
            x = numbers(rows, columns[0], where) - self.offset
            # sorted before the noise of neighbours is read: rows in another order read it five
            # times too large
            order = np.argsort(x, kind="stable")
            x, y = x[order], numbers(rows, columns[1], where)[order]
            try:
                x = even(x, ROUNDING)
            except ValueError:
                # steps that differ by more than a file's rounding: kept, and where.where names the
                # widths that they leave unread
                pass
            how = self.noise["from"]
            if how == "column":
                sd = numbers(rows, self.noise["column"], where)[order]
            elif how == "value":
                sd = np.full(x.shape, float(self.noise["value"]))
            else:
                sd = np.full(x.shape, flat(x, y))
            out.append(
                Record(
                    x,
                    y,
                    sd,
                    {name: trace[name] for name in self.covariates},
                    name=trace.get("name", trace["file"]),
                    correlation=self.correlation(),
                )
            )
        # a law in the height of the curve for every record, where one value a record left the bar
        # of a width 2.4 times too narrow
        if self.noise["from"] == "neighbours" and out:
            out = [replace(r, sd=sd) for r, sd in zip(out, from_neighbours([r.y for r in out]))]
        return out


def read_from_the_residuals(noise: dict) -> bool:
    """Whether the correlation of the noise is read from the residuals, `correlated = true`."""
    return noise.get("correlated") is True


def numbers(rows: list, column: str, where: str) -> np.ndarray:
    """The values of a column of a file. A refusal names the file, the line and the cell."""
    out = np.empty(len(rows))
    for i, row in enumerate(rows):
        cell = row.get(column)
        try:
            out[i] = float(cell)
        except (TypeError, ValueError):
            raise ValueError(
                f"{where}, line {i + 2}: "
                + (
                    f"no value of {column}, and each line needs one"
                    if cell is None or not str(cell).strip()
                    else f"the {column} is {str(cell).strip()!r}, which is not a number. Write numbers "
                    "with a decimal point, and leave out the samples without a value"
                )
            ) from None
    return out


KEYS = {
    "": {"problem", "covariates", "trace", "noise", "addenda", "setup", "output", "literature"},
    "setup.*": {"words", "value", "uncertainty", "unit", "known"},
    "output": {"for"},
    "literature": {"search", "folder", "model", "effort", "words"},
    "problem": {
        "name",
        "what",
        "abscissa",
        "abscissa_unit",
        "value",
        "value_unit",
        "abscissa_offset",
        "order",
    },
    # `group` marked a setting of two values before version 1, and each is tested now
    "covariates.*": {"unit", "group"},
    "noise": {"from", "value", "column", "correlated"},
    "addenda": {"model", "ansatz", "lever", "papers", "manuals", "notes", "list_of_terms"},
    # what a description may hold: a lever under [addenda.lvr] was dropped in silence
    "addenda.ansatz.*": {"value", "uncertainty"},
    "addenda.lever.*": {"kind", "factor", "words", "covariate", "values", "of", "at"},
}


def unknown(data: dict) -> list:
    """The keys and tables of a description that the package does not read, each with its place: a
    misspelt one is otherwise dropped in silence, as a lever under [addenda.lvr], and a key that the
    package does not know, as an order of the curves under a name of one's own, is read by
    nothing."""
    out = [k for k in data if k not in KEYS[""]]
    for table in ("problem", "noise", "addenda"):
        out += [f"{table}.{k}" for k in (data.get(table) or {}) if k not in KEYS[table]]
    for name, entry in (data.get("covariates") or {}).items():
        out += [f"covariates.{name}.{k}" for k in (entry or {}) if k not in KEYS["covariates.*"]]
    for name, entry in (data.get("setup") or {}).items():
        out += [f"setup.{name}.{k}" for k in (entry or {}) if k not in KEYS["setup.*"]]
    for kind in ("ansatz", "lever"):
        for name, entry in ((data.get("addenda") or {}).get(kind) or {}).items():
            out += [
                f"addenda.{kind}.{name}.{k}"
                for k in (entry or {})
                if k not in KEYS[f"addenda.{kind}.*"]
            ]
    return out


def read(path) -> Description:
    """Read and check the description of a project.

    Parameters
    ----------
    path : str or Path
        The file `description.toml`.

    Returns
    -------
    Description
        The curves with their settings and units, the noise and the further entries.

    Raises
    ------
    ValueError
        An entry is missing or wrong, such as a file that does not exist, a setting without a value
        or a unit, or a constant without an uncertainty. The message names it.
    """
    path = Path(path)
    data = tomllib.loads(path.read_text())
    if (data.get("noise") or {}).get("from") == "neighbors":  # either spelling
        data["noise"]["from"] = "neighbours"
    strange = unknown(data)
    if strange:
        raise ValueError(
            f"the description {path.name} holds {', '.join(strange)}, which the package "
            "reads nowhere: a misspelt name, or a key of its own. The order in which "
            'the curves were taken goes in [problem] as order = "...", and a note of '
            'your own in [addenda] as notes = "..."'
        )
    problem = data.get("problem") or {}
    missing = [
        key
        for key in ("name", "what", "abscissa", "value")
        if not str(problem.get(key, "")).strip()
    ]
    if missing:
        raise ValueError(
            f"the description {path.name} gives no {', '.join(missing)} in [problem]: "
            "the package and whoever chooses the terms read them"
        )
    covariates = data.get("covariates") or {}
    for name, entry in covariates.items():
        if not str((entry or {}).get("unit", "")).strip():
            raise ValueError(f'the covariate {name!r} has no unit: write unit = "...", or "none"')
    traces = data.get("trace") or []
    if not traces:
        raise ValueError(f"the description {path.name} has no [[trace]]: it describes no data")
    for k, trace in enumerate(traces):
        if not (path.parent / str(trace.get("file", ""))).is_file():
            raise ValueError(
                f"trace {k + 1}: its file {trace.get('file')!r} is not found next to the "
                "description"
            )
        lacking = [name for name in covariates if name not in trace]
        if lacking:
            raise ValueError(
                f"trace {k + 1}, {trace['file']}: no value of {', '.join(lacking)}. Every "
                "trace gives every covariate"
            )
        for name in covariates:  # a number with its unit in quotes was left out without a word
            said = trace[name]
            if isinstance(said, str) and re.match(r"\s*[-+.]?\d", said):
                raise ValueError(
                    f"trace {k + 1}, {trace['file']}: {name} = {said!r} is a text. Write the number "
                    f"alone, and its unit in [covariates.{name}]"
                )
    noise = dict(data.get("noise") or {})
    # the default law where the table gives no other, as `correlated = true` alone
    noise.setdefault("from", "neighbours")
    if noise.get("from") not in NOISE:
        raise ValueError(
            f"the noise is given from {noise.get('from')!r}: it is one of {', '.join(NOISE)}"
        )
    if noise["from"] == "column" and not noise.get("column"):
        raise ValueError(
            'the noise is given from a column, and no column is named: write column = "..."'
        )
    if noise["from"] == "value" and not float(noise.get("value", 0.0)) > 0.0:
        raise ValueError(
            "the noise is given as one value, and none above zero is written: write value = ..."
        )
    given = noise.get("correlated", False)
    if not isinstance(given, bool) and not (isinstance(given, (int, float)) and 0.0 <= given < 1.0):
        raise ValueError(
            f"[noise] correlated = {given!r}: write correlated = true for a noise that neighboring "
            "samples share, whose correlation is then read from the residuals, or the correlation of "
            "two neighboring samples as a number from 0 to below 1"
        )
    if noise.get("correlated") and noise["from"] in ("neighbours", "neighbors", "residuals"):
        raise ValueError(
            "[noise] correlated = true needs the size of the noise. Samples that share their noise "
            "differ less from their neighbors than independent ones, so a size read from them is too "
            'small: measure it on a flat part of a curve and write from = "value" with value = ..., or '
            'give it as from = "column" or from = "model"'
        )
    output = (data.get("output") or {}).get("for", list(OUTPUT))
    if isinstance(output, str):
        output = [output]
    if not output or any(who not in OUTPUT for who in output):
        raise ValueError(
            f'[output] for = {output!r}: write for = ["people"], ["agents"] or '
            '["people", "agents"], who reads the output of the loop'
        )
    literature = dict(data.get("literature") or {"search": "none"})
    if literature.get("search", "none") not in SEARCH:
        raise ValueError(
            f"[literature] search = {literature.get('search')!r}: it is none, local, online or both"
        )
    setup = data.get("setup") or {}
    for name, item in setup.items():
        if not isinstance(item, dict) or not str(item.get("words", "")).strip():
            raise ValueError(
                f'the item {name!r} of the setup has no words: write words = "...", what '
                "the instrument or the setting is"
            )
        if any(
            k in item and not isinstance(item[k], (int, float)) for k in ("value", "uncertainty")
        ) or ("uncertainty" in item and "value" not in item):
            raise ValueError(
                f"the item {name!r} of the setup: value and uncertainty are numbers, and an "
                "uncertainty goes with a value"
            )
        if item.get("known", "measured") not in KNOWN:
            raise ValueError(
                f"the item {name!r} of the setup is known as {item.get('known')!r}: write "
                f"known = one of {', '.join(KNOWN)}"
            )
    addenda = data.get("addenda") or {}
    for name, ansatz in (addenda.get("ansatz") or {}).items():
        if "value" not in ansatz or not float(ansatz.get("uncertainty", 0.0)) > 0.0:
            raise ValueError(
                f"the ansatz on {name!r} has no value or no uncertainty above zero: a value "
                "held before the fit carries the bar that it puts on the others"
            )
    for name, lever in (addenda.get("lever") or {}).items():
        kind = lever.get("kind")
        if kind not in LEVERS:
            raise ValueError(
                f"the lever {name!r} is of kind {kind!r}: it is one of {', '.join(LEVERS)}"
            )
        if not str(lever.get("words", "")).strip():
            raise ValueError(
                f'the lever {name!r} has no words: write words = "...", what the change of '
                "the experiment is"
            )
        if kind == "covariate":
            if (
                lever.get("covariate") not in covariates
                or not lever.get("values")
                or not all(isinstance(v, (int, float)) for v in lever["values"])
            ):
                raise ValueError(
                    f"the lever {name!r} adds records along a covariate: write covariate = one "
                    f"of {', '.join(covariates) or 'none, since none is given'}, and values = "
                    "[...], numbers"
                )
            at = lever.get("at") or {}
            if any(key not in covariates for key in at) or not any(
                all(t.get(key) == value for key, value in at.items()) for t in traces
            ):
                raise ValueError(
                    f"the lever {name!r} starts from the trace at {at}: no trace is at those "
                    "conditions"
                )
        elif kind == "characterization":
            if lever.get("of") not in (addenda.get("ansatz") or {}) or not (
                isinstance(lever.get("factor"), (int, float)) and 0 < lever["factor"] < 1
            ):
                # which ansatz there are, or that there is none
                held = sorted(addenda.get("ansatz") or {})
                raise ValueError(
                    f"the lever {name!r} narrows a value held by the description: write of = the "
                    "name of an ansatz, "
                    + (
                        f"one of {', '.join(held)}"
                        if held
                        else "and the description holds none: an ansatz under [addenda.ansatz.NAME] "
                        "first"
                    )
                    + (
                        f", where it names {lever.get('of')!r}"
                        if lever.get("of") is not None and lever.get("of") not in held
                        else ""
                    )
                    + ", and factor = the share of its uncertainty that a better characterization "
                    "leaves, above zero and under one"
                )
        elif kind == "setup":
            if lever.get("of") not in setup:
                raise ValueError(
                    f"the lever {name!r} changes an item of the setup: write of = the name of an "
                    "item under [setup], "
                    + (
                        f"one of {', '.join(sorted(setup))}"
                        if setup
                        else "and the description gives none"
                    )
                )
            if "factor" in lever and not (
                isinstance(lever["factor"], (int, float)) and 0.0 < lever["factor"] < 1.0
            ):
                raise ValueError(
                    f"the lever {name!r}: its factor is the share of the uncertainty of the item "
                    "that the change leaves, above zero and under one"
                )
        elif kind == "repeats":
            if not (isinstance(lever.get("factor"), int) and lever["factor"] >= 2):
                raise ValueError(
                    f"the lever {name!r} repeats each record: write factor = a whole number, two "
                    "or more"
                )
        elif not (isinstance(lever.get("factor"), (int, float)) and lever["factor"] > 0):
            raise ValueError(
                f"the lever {name!r} multiplies by a factor: write factor = a number above zero"
            )
    if addenda.get("model") and not (path.parent / addenda["model"]).is_file():
        raise ValueError(
            f"the initial model {addenda['model']!r} is not found next to the description"
        )
    return Description(
        name=problem["name"],
        what=problem["what"],
        abscissa=(problem["abscissa"], problem.get("abscissa_unit", "")),
        value=(problem["value"], problem.get("value_unit", "")),
        covariates=covariates,
        traces=traces,
        noise=noise,
        addenda=addenda,
        home=path.parent,
        offset=float(problem.get("abscissa_offset", 0.0)),
        order=str(problem.get("order", "")),
        setup={
            name: dict(item, known=item.get("known", "measured")) for name, item in setup.items()
        },
        output=tuple(output),
        literature=dict({"search": "none", "folder": "papers"}, **literature),
    )
