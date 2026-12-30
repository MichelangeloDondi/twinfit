"""The loop without an agent, which is the same as the loop of an agent but that the senior
researcher decides which term to add, once the statistical machinery has said where to search a new
one.

    python -m twinfit loop DIR --n N [--sets S]
    run(DIR, n=N, sets=S)                    the same, from Python, with its summary returned
    run(DIR, n=N, sets=S, report=False)      only what keeps or refuses a term: no report of where
                                             to search and no proposals, for a count of many draws.
                                             Each model says that it was not read

DIR holds the description, `description.toml` (description.py), whose addenda name the file of the
initial model, and the terms that the researcher writes, one file each, `terms/01.py`, `terms/02.py`
and so on. The file of the model defines `model(x, shared, own, design)`, `SHARED`, `OWN`,
`START_SHARED` and `start_own(record)`, and may define `centre(shared, own, design)` with `CENTRE`,
the name of the own parameter that places a curve (`center` with `CENTER` is read as well),
`bounds_own(record)`, `BOUNDS_SHARED`, `NAME` and `HELD`, a dictionary of the values that the model
reads and does not fit. An ansatz of the description sets a value of `HELD`, or a covariate that
every record gives at its value, and carries its uncertainty into the bar of theory of every other
value of the output. A term file defines `term`, a `twinfit.mechanisms.Mechanism`, and `why`, the
researcher's reason in a sentence of six words or more.

Each run reads every file again from the start and remakes the same analysis, so the folder alone
holds it. Its record is the notebook in `DIR/loop/notebook`, which is written again at each run.
Each model is a rung of the notebook:

  1. the model is fitted, and its twin, whose prediction is stamped before it runs, admits the fit
     or does not
  2. the report of where to search and the six proposals, in `DIR/loop/model_N.json` and
     `DIR/loop/model_N.md`
  3. the next term file, if it is there: its term is fitted from the fit and read on synthetic sets
     that hold it, then kept when its fit ends inside its bounds, its Bayesian criterion is lower
     than that of the model before by more than best.TIED, and the twin admits the larger model. A
     term refused leaves the model as it was, with its reason, and the next file is read against the
     same model

The loop stops at the first term file that is not there, and says which file to write, or after `n`
term files. Its output is that of best.py on the models kept, in `DIR/loop/best.json` and
`DIR/loop/best.md`."""

from __future__ import annotations

import fcntl
import importlib.util
import inspect
import json
import math
import os
import time
import tomllib
import re
import shutil
from dataclasses import replace
from pathlib import Path

import numpy as np

from .best import TIED, best, own_bars
from .candidates import ALONG
from .description import read as read_description, read_from_the_residuals
from .fit import fit, under_the_noise
from .identify import identify
from .linear import Linear
from .noise import check as noise_check
from .notebook import FIT, MIN_SETS, Notebook
from .problem import Problem
from .proposals import noise_leads, proposals, with_fixed_values
from .pool import asking, how_many
from .refine import carried, develop_one, held_on_the_twin, on_the_twin
from .twin import ENDED, admission, bands
from .uncertainty import chi_square_sd, judged, no_exponent
from .where import where

NEEDED = ("model", "SHARED", "OWN", "START_SHARED", "start_own")
# the first model where the description names none: one peak or dip of one width, on its own height,
# place and baseline
GENERIC = Path(__file__).resolve().parent / "agent" / "model_template.py"
# the questions whose answer points to where a term is missing: seen by says how a misfit is read,
# and the noise is a question of its own
ACTIONABLE = ("where", "shape", "what", "changes along", "matched")
NOISE_KINDS = {
    "a noise that grows with the signal": "Where the description gives no `[noise]`, the package reads its law in the "
    "height of the curve from neighbouring samples, the default, from = "
    '"neighbours". On a curve sharper than three samples read it from what '
    'the first model leaves, from = "residuals", and compare the chi square a '
    "degree of freedom of the two. Where you know it, give it as a column of "
    'the curves, from = "column" and column = its name, or as a law of your '
    'own in model.py, from = "model". '
    # the page named a column and a counter alone,
    # and the way that held on a trace of a
    # photomultiplier was in the tutorial alone
    "For a counter it is the root of the fitted counts and not of the counts of "
    "the records, which move with their own noise: section 9 of the tutorial "
    "gives the five ways and their keys.",
    "glitches": "The residuals hold samples far from the curve, more than the noise allows. "
    "A glitch is such a sample alone, in one record and among its neighbours: "
    "where they stand at one abscissa in several records, or in one band of the "
    "height of the curve, they are no glitches, and the law of the noise there "
    "is too small or the model misses there, which the check of the noise by "
    "bands of the height tells. Look at the samples of largest whitened "
    "residual, which the report of the model names with how many share their "
    "abscissa with another record, and where the instrument explains them, "
    # the report named as glitches 20 samples at the same abscissas in four
    # records, where the fitted law of the noise dipped
    "give those samples a larger noise in a column of the curves, or leave them "
    "out of the files.",
    "a noise correlated from sample to sample": "The package draws the noise of each sample apart from the others, unless "
    "the description writes correlated = true under [noise], so the bars of the "
    "fit are too small where it is correlated, as a filter of the detector "
    "leaves it. Keep one sample in every few, as many as the correlation spans, "
    # the kinds of the report that are read
    # in the noise and not in the mean
    "so that the noise of those kept is apart, or read the bars as too small.",
}
NO_BAR = (
    "the fit gives it no finite bar, as for a parameter at a bound of its "
    "search or one that the records cannot tell from another. Look at its "
    "bounds in the model, and at what else in the model moves the curve as it "
    "does"
)


def glitch_samples(problem, result, beyond: float = 5.0, most: int | None = 20) -> list:
    """The samples whose whitened residual, the residual over the noise of its sample, is beyond
    `beyond` in size, the largest first and at most `most`: each with its curve, its abscissa and
    that residual. The report names glitches and prints these samples."""
    out = []
    for k, rec in enumerate(problem.records):
        r = (rec.y - problem.predict(k, result.shared, result.own[k])) / rec.sd
        out += [(rec.name, float(x), float(v)) for x, v in zip(rec.x, r) if abs(v) > beyond]
    return sorted(out, key=lambda s: -abs(s[2]))[:most]  # `most` None: every one


def correlation_given(problem) -> dict:
    """The correlation of the noise that each curve of a problem declares, {} where none does."""
    return {rec.name: float(rec.correlation) for rec in problem.records if rec.correlation}


def centers_of(problem, result) -> dict:
    """The place from which the report counts the parts of each curve: its center, or the middle of
    its abscissa where the model names no center."""
    out = {}
    for k, rec in enumerate(problem.records):
        c = problem.centre_of(k, result.shared, result.own[k])
        out[rec.name] = float(0.5 * (rec.x[0] + rec.x[-1])) if c is None else c
    return out


def correlation_span(problem, result, under: float = 0.05, most: int = 200) -> tuple:
    """The correlation of neighbouring whitened residuals at one sample, and the number of samples
    at which it falls under `under` in size, each the median over the curves, the second None where
    it does not fall within `most`. The report prints it where it advises to keep one sample in
    every few, as many as the correlation spans."""
    first, spans = [], []
    for k, rec in enumerate(problem.records):
        r = (rec.y - problem.predict(k, result.shared, result.own[k])) / rec.sd
        r = r - r.mean()
        total = float(r @ r)
        if r.size < 3 or total <= 0.0:
            continue
        rho = [float(r[:-j] @ r[j:]) / total for j in range(1, min(most, r.size - 1) + 1)]
        first.append(rho[0])
        spans.append(next((j + 1 for j, c in enumerate(rho) if abs(c) < under), None))
    if not first:
        return None, None
    found = sorted(x for x in spans if x is not None)
    return float(np.median(first)), (found[len(found) // 2] if len(found) == len(spans) else None)


# the fewest samples of a curve that a copy of thin keeps: thin refuses fewer, and the report does
# not advise it
THIN_KEPT = 10


def thin_said(problem, span: int, how: str) -> str:
    """The clause of a page that advises thin over `span` samples, `how` its words, or why it does
    not: where one sample in every `span` keeps fewer than THIN_KEPT of the shortest curve, a copy
    cannot be fitted, and thin refuses it. A report advised `thin DIR 180` on curves of 1081
    samples, which kept 6."""
    shortest = min(len(r.x) for r in problem.records)
    if shortest // span < THIN_KEPT:
        return (
            f"falls under 0.05 at {span} samples, where one sample in every {span} keeps "
            f"{shortest // span} of the {shortest} of the shortest curve, too few to "
            "fit, so thinning cannot tell a noise correlated that far from a term that "
            "the curves lack. "
        )
    return f"falls under 0.05 at {span} samples, {how.format(span=span)}. "


def noise_said(problem, result) -> dict:
    """The check of the noise that the twin cannot make: the mean squared whitened residual in six
    bands of the height of the fitted line, which is one under a right model with a right noise, and
    whether each band is one within three standard errors. Where it is not, the bars of the fit are
    wrong by about the root of that number. Where many samples share one height, as on the baseline
    of a curve whose wings are flat, some bands are empty and fewer are read: the sentence says how
    many."""
    rows = noise_check(problem, result)
    right = all(abs(r["mean_squared_residual"] - 1.0) <= 3.0 * r["standard_error"] for r in rows)
    fewer = (
        ""
        if len(rows) == 6
        else "Fewer than six bands are read where many samples lie at one height, as on "
        "a flat baseline. "
    )
    said = (
        "The mean squared whitened residual, the residual over the noise of its "
        f"sample squared, in {len(rows)} bands of the height of the fitted curve "
        "above its lowest value, from low to high: "
        + ", ".join(f"{r['mean_squared_residual']:.2f}" for r in rows)
        + ", where 1 is right. "
        + fewer
        + (
            "Each is 1 within three standard errors."
            if right
            else "Not every band is 1 within three standard errors: there the noise that the "
            "description gives is not that of the records, or the model misses. Where "
            "the report finds an answer of the curve beyond the twin, a place, a kind "
            "or a setting, read it first as the model that misses, and read this check "
            "again once the term is in. Where the answer that leads is one of the "
            "noise, a noise that grows with the curve or glitches, the noise comes "
            "first, as the section of the proposals says. Where nothing stands beyond "
            "the twin and a band still is not 1, the noise is wrong there: a band above "
            "1 says that the stated noise is too small at that height, and the bars of "
            "the fit too small by about the square root of the band, and a band under 1 "
            'the reverse. `[noise] from = "residuals"` in the description reads it '
            "from the second "
            # the sentence asked a reading that no key gave
            "differences of what the first model leaves, which a term that the model "
            "lacks, smooth over three samples, does not reach, or give a law of your "
            "own."
        )
    )
    # each band outside with its standard error: "best.md says how" stood over the general paragraph
    # alone, and bands of 1.11 to 1.14 read as a failure with no measure of how far
    if not right:
        out = [r for r in rows if abs(r["mean_squared_residual"] - 1.0) > 3.0 * r["standard_error"]]
        said += (
            " The bands outside: "
            + ", ".join(
                f"{r['mean_squared_residual']:.2f} +- {r['standard_error']:.2f}, "
                f"{abs(r['mean_squared_residual'] - 1.0) / r['standard_error']:.1f} of its "
                "standard errors from 1"
                for r in out
            )
            + "."
        )
    # bands read as independent while the same report measured a correlation of 0.70 at one sample
    if not right:
        rho, span = correlation_span(problem, result)
        if rho is not None and abs(rho) > 0.3:
            said += (
                f" The whitened residuals of neighbouring samples correlate at {rho:.2f}, so "
                "the standard errors of these bands, which take the samples apart, are too "
                "small"
                + (
                    f" by about the root of {span}, the samples over which the correlation falls"
                    if span
                    else ""
                )
                + ": read them again on the samples thinned, and not as a noise stated wrong."
            )
    return {"bands": rows, "right": right, "said": said}


def equation_of(source) -> str:
    """The equation of the first model: EQUATION of its file, in mathtext, or else the expression
    that its function `model` returns, as it is written. The visual log writes it at each turn."""
    said = getattr(source, "EQUATION", "")
    if said:
        return str(said)
    try:
        lines = inspect.getsource(source.model).splitlines()
    except (OSError, TypeError, AttributeError):
        return ""
    back = [line.strip()[len("return ") :] for line in lines if line.strip().startswith("return ")]
    return back[-1] if back else ""


def effects_of(iterations: list, index: int) -> tuple:
    """What each term of model `index` does to its curves at its fit: the model at the fit less the
    same model with the parameter of that term at 0, where every term of the package is absent, all
    else held. The first model has no term, and each of its shared parameters is moved by one bar of
    its fit instead. Returns the rows that name each effect and the arrays, x{r} the abscissa of
    record r and e{j}_{r} effect j on it, in the units of the values, and p{j}_{r} the change by one
    bar of shared parameter j."""
    it = iterations[index]
    problem, result = it["problem"], it["result"]
    # a term held at its theory adds no shared parameter: its cell is set to 0 and back (a held term
    # had no panel)
    held = it.get("held") or {}
    by = {row["model"]: row for row in iterations}
    chain, at = [], it
    while at.get("after"):
        if at.get("parameter") in problem.shared or (
            at.get("parameter") in held and callable(held[at["parameter"]][2])
        ):
            chain.insert(0, at)
        at = by.get(at["after"], {})
    shared, own = (
        np.asarray(result.shared, dtype=float),
        [np.asarray(row, dtype=float) for row in result.own],
    )
    bars = result.sd
    moves = [
        (
            row["added"],
            row["parameter"],
            problem.shared.index(row["parameter"]) if row["parameter"] in problem.shared else None,
            "at zero",
        )
        for row in chain
    ] or [(name, name, j, "one bar") for j, name in enumerate(problem.shared)]
    rows, arrays = (
        [],
        {f"x{r}": np.asarray(rec.x, dtype=float) for r, rec in enumerate(problem.records)},
    )

    def change(place, how, value):
        """The change of every curve when the parameter at `place` is moved: at zero, or by one
        bar."""
        moved = shared.copy()
        moved[place] = value
        out = {}
        for r in range(len(problem.records)):
            fitted = np.asarray(problem.predict(r, shared, own[r]), dtype=float)
            out[r] = (
                fitted - np.asarray(problem.predict(r, moved, own[r]), dtype=float)
                if how == "at zero"
                else np.asarray(problem.predict(r, moved, own[r]), dtype=float) - fitted
            )
        return out

    for j, (label, name, place, how) in enumerate(moves):
        try:
            if place is None:  # a held term: the cell of its theory at 0, then back at its centre
                centre, bar, setting = held[name]
                fitted = [
                    np.asarray(problem.predict(r, shared, own[r]), dtype=float)
                    for r in range(len(problem.records))
                ]
                setting(0.0)
                try:
                    got = {
                        r: fitted[r] - np.asarray(problem.predict(r, shared, own[r]), dtype=float)
                        for r in range(len(problem.records))
                    }
                finally:
                    setting(centre)
                value, spread, how = float(centre), float(bar), "held"
            else:
                value, spread = float(shared[place]), float(bars[place])
                got = change(place, how, 0.0 if how == "at zero" else value + spread)
                # a term whose parameter at zero leaves no curve, as a tail of scale 0 that replaces
                # the line: moved by one bar instead (a panel of nan)
                if how == "at zero" and not all(np.all(np.isfinite(v)) for v in got.values()):
                    got, how = change(place, "one bar", value + spread), "one bar"
            if not all(np.all(np.isfinite(v)) for v in got.values()):
                continue
        except (ValueError, FloatingPointError, IndexError, ZeroDivisionError):
            continue
        arrays.update({f"e{j}_{r}": v for r, v in got.items()})
        rows.append(
            {"name": label, "parameter": name, "value": value, "bar": spread, "how": how, "key": j}
        )
    # the change by one standard error of each shared parameter, p{j}_{r}, for the visual log
    for j, spread in enumerate(bars):
        if not np.isfinite(spread):
            continue
        try:
            got = change(j, "one bar", float(shared[j]) + float(spread))
        except (ValueError, FloatingPointError, IndexError, ZeroDivisionError):
            continue
        if all(np.all(np.isfinite(v)) for v in got.values()):
            arrays.update({f"p{j}_{r}": v for r, v in got.items()})
    return rows, arrays


def write_equations(out_dir: Path, iterations: list) -> Path:
    """equations.json of a run: for each model of the loop, the model it extends, the term it adds,
    the formula of that term, mathtext with f the model before it and a its parameter, the names of
    its shared and own parameters, its records with the median noise of each, and what each of its
    terms does to its curves, whose arrays are effects_{k}.npz beside it. Written after each model,
    so that the visual log of a run that was stopped still has the models it reached."""
    out_dir = Path(out_dir)
    k = len(iterations) - 1
    rows_of_effects, arrays = effects_of(iterations, k)
    np.savez(out_dir / f"effects_{k}.npz", **arrays)
    path = out_dir / "equations.json"
    rows = json.loads(path.read_text()) if path.is_file() and k else []
    it = iterations[k]
    # a term held at its theory: its centre and bar, for its line of the equation
    at = (it.get("held") or {}).get(it.get("parameter"))
    rows = rows[:k] + [
        {
            "model": it["model"],
            "after": it.get("after"),
            "added": it["added"],
            "formula": it.get("formula", ""),
            "parameter": it.get("parameter"),
            "held_at": [float(at[0]), float(at[1])]
            if at is not None and it.get("parameter") not in it["problem"].shared
            else None,
            "file": it.get("file"),
            "letters": it.get("letters") or {},
            "shared": list(it["problem"].shared),
            "own": list(it["problem"].own),
            "records": [rec.name for rec in it["problem"].records],
            "noise": [float(np.median(rec.sd)) for rec in it["problem"].records],
            "effects": rows_of_effects,
        }
    ]
    path.write_text(json.dumps(rows, indent=1) + "\n")
    return path


def _module(path: Path, label: str, held: dict | None = None, names=None):
    """A file of the folder as a module. `held`: the dictionary HELD of the model file, which a term
    file then reads by the same name, so that an ansatz on a number of a term reaches the term as it
    reaches the model.
    `names`: the module of the model file, whose public names, its functions and its constants, a
    term file then reads by their names, with no import, for instance the response of an
    instrument."""
    spec = importlib.util.spec_from_file_location(label, path)
    module = importlib.util.module_from_spec(spec)
    if names is not None:
        module.__dict__.update({k: v for k, v in vars(names).items() if not k.startswith("_")})
    if held is not None:
        module.HELD = held
    try:
        spec.loader.exec_module(module)
    except (NameError, ImportError, SyntaxError, AttributeError, TypeError, IndexError) as err:
        # a file that fails as it is read is refused in words, with no trace of the code
        hint = (
            ". A term file reads HELD only where model.py defines it"
            if isinstance(err, NameError) and "HELD" in str(err)
            else ". A term file reads the names of model.py, its functions and its "
            "constants, by their names and with no import: write them so"
            if isinstance(err, ImportError) and getattr(err, "name", None) == "model"
            else ""
        )
        raise ValueError(
            f"{Path(path).name} could not be read: {type(err).__name__}: {err}{hint}"
        ) from None
    return module


def list_of_terms(d, source=None) -> tuple:
    """The researcher's list of terms: the file that `list_of_terms` names under [addenda] of the
    description, whose `TERMS` is a list of terms written as a term file writes one, Mechanisms of
    the package or of one's own. `init` writes it empty, and the package holds none: with no list
    the report reads the residuals alone. A file that is missing, or that holds anything but terms,
    or two terms of one name, is refused."""
    named = d.addenda.get("list_of_terms")
    if not named:
        return ()
    path = d.home / str(named)
    if not path.is_file():
        raise ValueError(
            f"the description names {named} as the list of terms, and the folder holds "
            "no such file: write it with TERMS = [], or take the line out of [addenda]"
        )
    from .mechanisms import Mechanism

    got = getattr(
        _module(path, "list_of_terms", getattr(source, "HELD", None), source), "TERMS", None
    )
    if not isinstance(got, (list, tuple)) or not all(isinstance(m, Mechanism) for m in got):
        raise ValueError(
            f"{named} must hold TERMS, a list of terms written as a term file writes "
            "one, Mechanisms of the package or of your own: it holds "
            f"{type(got).__name__}"
        )
    names = [m.name for m in got]
    if len(set(names)) < len(names):
        raise ValueError(
            f"{named} names {sorted({n for n in names if names.count(n) > 1})[0]} twice: "
            "the report tells the terms of the list by their names"
        )
    return tuple(got)


def initial(folder: Path, with_module: bool = False):
    """The description of the folder, the problem of its initial model on the records that the
    description gives, and the name of the own parameter that places a curve, or None. With
    `with_module`, the module of the model file too: its `HELD` is the one that the model reads,
    whatever the model is, a function, a partial or an object."""
    d = read_description(folder / "description.toml")
    filled = [key for key in ("name", "what") if "TO FILL" in str(getattr(d, key, ""))]
    # a project whose name and what still read TO FILL ran with no word, and every report quotes
    # them
    if filled:
        raise ValueError(
            f"description.toml still reads TO FILL in {' and '.join(filled)}: the "
            "reports quote them, so write the problem in words there first"
        )
    # a model of one's own left beside a description that does not name it would be passed over for
    # the generic one
    if not d.addenda.get("model") and (d.home / "model.py").is_file():
        raise ValueError(
            "the folder holds model.py and the description names no first model: write "
            'model = "model.py" under [addenda], or remove model.py to start from the '
            "generic model of the package"
        )
    # the description alone, with no model: the generic model of the package
    path = d.home / d.addenda["model"] if d.addenda.get("model") else GENERIC
    m = _module(path, "initial_model")
    lacking = [
        name
        for name in NEEDED
        if not hasattr(m, name)
        and not (name == "START_SHARED" and callable(getattr(m, "start_shared", None)))
    ]
    if lacking:
        raise ValueError(f"the file of the initial model defines no {', '.join(lacking)}")
    # the other spelling, CENTER and center, is read as well: unread, it left a report without a
    # word on the core and the wings, and nothing said why
    if hasattr(m, "CENTER") and not hasattr(m, "CENTRE"):
        m.CENTRE, m.centre = m.CENTER, getattr(m, "center", None)
    named, placed = getattr(m, "CENTRE", None), getattr(m, "centre", None)
    if named is not None and named not in m.OWN:
        raise ValueError(
            f"the model names {named!r} as its CENTER, and its own parameters are "
            f"{', '.join(m.OWN)}: CENTER is the own parameter that places a curve"
        )
    if (named is None) != (placed is None):
        raise ValueError(
            "the model gives "
            + (
                "CENTER and no function center"
                if placed is None
                else "a function center and no CENTER"
            )
            + ": the report reads the core and the wings of a curve from both, or from "
            "neither"
        )
    bounds = getattr(m, "BOUNDS_SHARED", None)
    records = d.records()
    # starts read from the curves, where the model reads them: a width started at 1.0 for a line
    # 0.016 wide moved no curve
    starts = (
        m.start_shared(records) if callable(getattr(m, "start_shared", None)) else m.START_SHARED
    )
    try:
        out = (
            d,
            Problem(
                records,
                m.model,
                m.SHARED,
                m.OWN,
                starts,
                m.start_own,
                getattr(m, "centre", None),
                getattr(m, "NAME", "the initial model"),
                bounds,
                getattr(m, "bounds_own", None),
            ),
            getattr(m, "CENTRE", None),
        )
    except ValueError as err:
        # "one start for each shared parameter" with no file and no count, after a pasted model kept
        # the bounds of the one before
        if "start" not in str(err) and "bounds" not in str(err):
            raise
        held = (
            "none"
            if bounds is None
            else " and ".join(str(len(part)) for part in bounds)
            if all(hasattr(part, "__len__") for part in bounds)
            else "not two lists"
        )
        raise ValueError(
            f"{path.name}: {err}: SHARED names {len(m.SHARED)}, the starts of the shared "
            f"parameters hold {len(starts)}, and the lower and upper bounds of "
            f"BOUNDS_SHARED hold {held}. Give one start and one lower and one upper "
            "bound for each shared parameter, or leave BOUNDS_SHARED out"
        ) from None
    of_the_right_length(out[1], path.name)
    return out + (m,) if with_module else out


def of_the_right_length(problem, name: str) -> None:
    """Refuses a model that gives another number of values than a curve has samples, and a curve with
    no more samples than it has parameters of its own. numpy says of the first that two shapes do
    not broadcast, with no file and no curve."""
    for k, rec in enumerate(problem.records):
        if rec.x.size <= len(problem.own):
            raise ValueError(
                f"{rec.name or f'curve {k + 1}'} has {rec.x.size} samples, and the model has "
                f"{len(problem.own)} parameters of its own for each curve: give more samples"
            )
        got = problem.predict(k, problem.start_shared, problem.own_start(k)).shape
        if got != rec.x.shape:
            raise ValueError(
                f"{name}: for the {rec.x.size} samples of {rec.name or f'curve {k + 1}'} the model "
                f"gives {f'{got[0]} values' if len(got) == 1 else f'an array of shape {got}'}. "
                "Return one value for each sample"
            )


def far_from_zero(problem) -> str:
    """Why a fit may not end, where the abscissa sits far from zero against the span of the curves:
    the fit takes the derivative by a parameter with a step that grows with the size of the
    parameter, so the place of a curve at 587.6 nm moved by steps of 0.006 nm, a third of the width
    of a line 0.02 nm wide, and the first fit did not end. An empty string where the abscissa is
    near zero."""
    lo, hi = (
        min(float(np.min(r.x)) for r in problem.records),
        max(float(np.max(r.x)) for r in problem.records),
    )
    middle, span = 0.5 * (lo + hi), (hi - lo) or 1.0
    # a first fit can fail where the abscissa stands at thirteen of its spans from zero
    if abs(middle) < 3.0 * span:
        return ""
    return (
        f". The abscissa sits at {middle:.6g}, {abs(middle) / span:.0f} times its "
        "span from zero, the span from the least abscissa of the curves to the "
        "largest, and the fit then may move the place of a curve by steps too "
        f"coarse for its width: write abscissa_offset = {middle:.6g} under [problem] "
        "of the description, and the model then reads the abscissa less it"
    )


AGAIN = 4  # the searches more that a first fit gets, each from where the last one stopped
SEARCH = 80  # the steps of one search, the default of the fit
# the steps that a synthetic set of a twin gets in one search, as many as the first fit of the
# records gets in its searches
STEPS = SEARCH * (AGAIN + 1)


def searched(problem):
    """The fit of a first model from its starts, and again from where each search stopped while it
    has not ended, up to AGAIN times. A search takes 80 steps at most: a first model whose one
    centre stands more than a width from the curves of the higher pressures came to its minimum in
    161, and was refused as a fit that did not end, whatever its starts and its bounds."""
    return _on(problem, fit(problem, max_iter=SEARCH))


def _on(problem, result):
    """The same fit, gone on from where it stopped while it has not ended, up to AGAIN times."""
    for _ in range(AGAIN):
        if result.converged:
            break
        result = fit(problem, shared0=result.shared, own0=result.own, max_iter=SEARCH)
    return result


def why_no_end(problem) -> str:
    """What may keep a first fit from ending, read from its starts and its records, beyond an
    abscissa far from zero: a start of the place of a curve near an end of its abscissa, as the
    template's start takes the end of a sloping baseline for a dip, and a curve so narrow in the
    unit of the abscissa that the search, which steps each own parameter by at least a hundred
    millionth of the largest own value of its curve, moves its place by a share of its width. A
    newcomer met "look at its starts and its bounds" twelve times, for a line 0.0015 nm wide of 3000
    counts and for a start on the edge of a slope, and the refusal named neither."""
    said = []
    ends, narrow, outside = [], [], []
    start = (
        np.asarray(problem.start_shared, dtype=float)
        if np.size(problem.start_shared)
        else np.zeros(0)
    )
    for k, rec in enumerate(problem.records):
        x, y = np.asarray(rec.x, dtype=float), np.asarray(rec.y, dtype=float)
        try:
            own = problem.own_start(k)
            place = (
                problem.centre_of(k, start, own)
                if getattr(problem, "centre", None) is not None
                else None
            )
        except Exception:
            # a start that cannot be read says nothing here: the refusal before names it
            continue
        span = float(np.ptp(x)) or 1.0
        if place is not None and not x.min() - span <= place <= x.max() + span:
            outside.append((rec.name, place, float(x.min()), float(x.max())))
        elif place is not None and min(abs(place - x.min()), abs(place - x.max())) < 0.05 * span:
            ends.append(rec.name)
        up = np.abs(y - np.median(y))
        wide = float(np.ptp(x[up >= 0.5 * up.max()])) if up.max() > 0 else span
        if own.size and wide > 0 and 1e-5 * 1e-3 * float(np.max(np.abs(own))) > 1e-3 * wide:
            narrow.append((rec.name, wide, float(np.max(np.abs(own)))))
    # an offset declared and the starts left in the abscissa as recorded: "did not end in 5
    # searches" with no word of the frame
    if outside:
        name, place, lo, hi = outside[0]
        said.append(
            f"The starts put the place of {name} at {place:.6g}, outside its abscissa, "
            f"which runs from {lo:.6g} to {hi:.6g}: where the description gives "
            "abscissa_offset, the model reads the abscissa less it, so the starts and "
            "the bounds of a place are written less it too"
        )
    if ends:
        said.append(
            f"The start that start_own gives puts the place of {', '.join(ends[:3])} "
            "near an end of its abscissa: on a sloping baseline the sample farthest "
            "from the median can be an end of the curve, so start from the largest "
            "distance from a straight line through the two ends of each curve"
        )
    if narrow:
        name, wide, top = narrow[0]
        said.append(
            f"The curve {name} is about {wide:.3g} wide in the unit of the abscissa, "
            f"where its largest own value is {top:.3g}, and the search steps its place "
            f"by at least {1e-8 * top:.3g}, a share of that width: write the abscissa in "
            "a unit in which a curve is about 1 wide, or the values in one in which its "
            "height is about 1"
        )
    return "".join(f". {s}" for s in said)


def held_of(ansatz: dict, problem, values: dict | None = None) -> dict:
    """The values that the description holds in its ansatz, as best.uncertainty takes them, {name:
    (centre, bar, at)}: at(value) is the problem of the model with that value in its place. It is a
    covariate that every record gives at the value of the ansatz, set to the new value in every
    record, or a value that the model file reads from its dictionary `HELD`, here `values`, which
    the model reads when it is computed. An ansatz on anything else is refused: it would carry no
    bar onto the other values, and the output would say that nothing is held."""
    out = {}
    for name, a in (ansatz or {}).items():
        centre, bar = float(a["value"]), float(a["uncertainty"])
        if all(name in rec.design for rec in problem.records):
            given = sorted({float(rec.design[name]) for rec in problem.records})
            if any(abs(v - centre) > 1e-9 * max(abs(centre), 1.0) for v in given):
                raise ValueError(
                    f"the ansatz holds {name} at {centre:g}, and the records give "
                    f"{', '.join(f'{v:g}' for v in given)}: a covariate held by an ansatz has "
                    "its value in every record"
                )
            out[name] = (
                centre,
                bar,
                lambda v, name=name: problem.with_records(
                    [replace(r, design=dict(r.design, **{name: v})) for r in problem.records]
                ),
            )
        elif values is not None and name in values:

            def at(v, name=name):
                values[name] = v
                return problem

            out[name] = (centre, bar, at)
        else:
            raise ValueError(
                f"the ansatz on {name!r} names neither a covariate of the records nor a "
                "value that the model file holds in its dictionary HELD: it would put no "
                "bar on the others"
            )
    return out


def _criterion(problem, result, like=None) -> float:
    """The Bayesian information criterion of a fitted model, with the chi square of the noise that the
    curves of `like` declare, by default its own (`uncertainty.judged`)."""
    fitted = problem.samples - result.dof
    return float(judged(problem, result, like) + fitted * math.log(problem.samples))


def _gain(problem, result, larger, bigger) -> float:
    """The decrease of the criterion from a fitted model to the one with a term more, both with the
    correlation of the noise that the larger one has."""
    return _criterion(problem, result, larger) - _criterion(larger, bigger)


def hold_in(problem, result, term) -> tuple:
    """The working model with a term held at the centre that the theory gives, `term.theory =
    (centre, bar)`: no parameter is added, and nothing is fitted. Returns the problem and the entry
    of the held values, {parameter: (centre, bar, cell)}."""
    if term.theory is None:
        raise ValueError(
            f"{term.name}: a term held by the loop needs the centre and the bar that the "
            "theory gives, as `theory=(centre, bar)`"
        )
    centre, bar = (float(v) for v in term.theory)
    cell = {"value": centre}
    n = len(problem.shared)
    wrapped = term.wrap(problem.model, problem, n)

    def model(x, shared, own, design):
        return wrapped(x, np.append(np.asarray(shared, dtype=float), cell["value"]), own, design)

    # what it is made of, for a term after it that writes the whole line again and must know what
    # the line holds
    model.held_term = (wrapped, cell)
    held = Problem(
        problem.records,
        model,
        problem.shared,
        problem.own,
        list(result.shared),
        [np.array(row, dtype=float) for row in result.own],
        problem.centre,
        f"{problem.name} with {term.name} held at {centre:g}",
        problem._bounds_shared,
        problem._bounds_own,
    )
    return held, {term.parameter: (centre, bar, cell)}


def held_term(problem, result, term):
    """The working model with a term held at the centre that the theory gives (`hold_in`), and its
    fit. The value sits in a cell that `at` of the output moves one bar either way, through every
    model built on this one, so that the bar of the theory reaches each other value. Returns the
    problem, its fit, and the entry of the held values, {parameter: (centre, bar, cell)}."""
    held, entry = hold_in(problem, result, term)
    return held, fit(held, result.shared, result.own), entry


def held_terms(holding: dict, problem) -> dict:
    """The held terms as the output takes held values, {name: (centre, bar, at)}: `at(value)` sets
    the cell of the term and gives the problem of this model, whose model reads the cell."""
    return {
        name: (centre, bar, (lambda value, c=cell, p=problem: (c.update(value=float(value)), p)[1]))
        for name, (centre, bar, cell) in holding.items()
    }


def residuals(problem, result, path: Path) -> None:
    """The residuals of a fit, one line a sample: the curve, its abscissa, its value, the fitted
    value, the residual and its noise."""
    import csv

    with open(path, "w", newline="") as f:
        out = csv.writer(f)
        out.writerow(["curve", "abscissa", "value", "fitted", "residual", "noise"])
        for k, rec in enumerate(problem.records):
            fitted = np.asarray(problem.predict(k, result.shared, result.own[k]), dtype=float)
            out.writerows(
                [rec.name, f"{x:.10g}", f"{y:.10g}", f"{m:.10g}", f"{y - m:.6g}", f"{s:.6g}"]
                for x, y, m, s in zip(rec.x, rec.y, fitted, rec.sd)
            )


def _rung(
    book,
    rung,
    by,
    problem,
    result,
    d,
    sets,
    folder,
    k,
    centre,
    report: bool = True,
    held: dict | None = None,
    exclude=(),
    refused=(),
    reuse=None,
    code: str = "",
    terms=(),
    dictionary: bool = False,
) -> dict:
    """One model as a rung of the notebook: its fit, its twin, its report of where to search and its
    six proposals. With `reuse`, a `twinfit.reuse.Reuse`, each costly step is read back where a run
    before computed it from the same `code`, the digest of the files that make the model, and the
    same records and fit."""

    def again(label, compute, *parts):
        return (
            compute()
            if reuse is None
            else reuse(label, compute, code, problem, result, sets, *parts)
        )

    residuals(problem, result, folder / f"residuals_{k}.csv")
    lin = Linear(problem, result)
    book.open_rung(rung, by=by)
    book.step("intake", rung, {"records": len(problem.records), "samples": problem.samples})
    book.step(
        "identify",
        rung,
        identify(lin)
        if problem.shared
        else {
            "parameters": {},
            "weakest": None,
            "why": "the model has no shared parameter: there is nothing to identify",
        },
    )
    stamp = f"twin of {rung}"
    book.stamp(
        stamp,
        "The fit of this model returns, on its own synthetic sets at the noise of "
        "the records, the values that made them, "
        # a name of the code in a page for the researcher
        "within the bands of the rule of the twin: its bias, its spread and its "
        "coverage.",
        rung,
    )
    # the sets of the twin side by side, as the proposals
    adm = again(
        "the twin of a model",
        lambda: admission(
            problem, result, sets=sets, start="fit", workers=how_many(None, sets), each=True
        ),
    )
    book.step("twin", rung, {"admission": adm}, stamp=stamp)
    book.grade(
        stamp,
        holds=adm["admitted"],
        what_came=adm["rule"] + (". Admitted" if adm["admitted"] else ". Not admitted"),
    )
    book.admit(FIT, rung)
    book.step(
        "fit",
        rung,
        {
            "shared": dict(zip(problem.shared, result.shared.tolist())),
            "standard_deviations": dict(zip(problem.shared, result.sd.tolist())),
        },
    )
    # the bar of the chi square where neighbouring samples correlate: the visual log gave that of
    # independent samples alone, 0.015 where the guide gave 0.096
    rho, span = correlation_span(problem, result)
    book.step(
        "read",
        rung,
        {
            "chi_square": result.chi2,
            "degrees_of_freedom": result.dof,
            "correlation_of_neighbours": rho,
            "samples_of_the_correlation": span,
        },
    )
    if not report:
        book.step(
            "propose",
            rung,
            {
                "candidates": [],
                "leading_set": {},
                "not_read": "the loop was run for a count, with no report of where to search and no "
                "proposals",
            },
        )
        table = {
            "model": rung,
            "terms_by": by,
            "chi_square": result.chi2,
            "degrees_of_freedom": result.dof,
            "reduced_chi_square_sd": chi_square_sd(problem, result.dof),
            "correlation_of_the_noise": correlation_given(problem),
            "names_a_center": problem.centre is not None,
            "centers": centers_of(problem, result),
            "criterion": _criterion(problem, result),
            "admitted_on_the_twin": adm["admitted"],
            "rule_of_the_twin": adm["rule"],
            "measured_on_the_twin": adm["measured"],
            "bands_are_wider_than_stated": adm["bands_are_wider_than_stated"],
            "simulations": simulations_of(adm),
            "noise": noise_said(problem, result),
            "parameters": _values(problem, result),
        }
        book.step(
            "report",
            rung,
            {
                "what_it_does_not_show": "where to search and the proposals: this run reads only what keeps or "
                "refuses a term",
                "default_choice": None,
            },
        )
        (folder / f"model_{k}.json").write_text(json.dumps(table, indent=1, default=float) + "\n")
        return table
    # the key of the reuse names the list, whose file the code digest holds too
    listed = (
        "blind"
        if not terms and not dictionary
        else "the researcher's list: "
        + "; ".join(m.name for m in terms)
        + ("; the package's dictionary" if dictionary else "")
    )
    report = again(
        "the report of a model",
        lambda: where(
            problem,
            result,
            sets=sets,
            fixed=d.fixed(),
            centre=centre,
            terms=terms,
            dictionary=dictionary,
        ),
        d.fixed(),
        centre,
        listed,
    )
    six = again(
        "the proposals of a model",
        lambda: proposals(
            problem,
            result,
            report,
            d.levers(),
            sets=sets,
            held=held,
            exclude=exclude,
            refused=refused,
            setup=d.setup,
            terms=terms,
        ),
        # no proposal of a term that the model holds, and one refused before says so
        report,
        d.levers(),
        held,
        exclude,
        refused,
        d.setup,
        listed,
    )
    from .unsuspected import before_the_name

    known = again(
        "the known parameters before the term is named",
        lambda: before_the_name(problem, result, report, centre, dictionary),
        report,
        centre,
        listed,
    )
    book.step(
        "propose",
        rung,
        {
            "candidates": six["for_the_model"],
            "leading_set": report["first_of_each_question"],
            "where": report,
            "proposals": six,
        },
    )
    book.step(
        "report",
        rung,
        {
            "what_it_does_not_show": "the cause of what is missing: the report names a place, a class, a "
            "covariate and a family of statistics, and the term of physical origin that "
            "fills them is the researcher's choice",
            "default_choice": None,
        },
    )
    table = {
        "model": rung,
        "terms_by": by,
        "chi_square": result.chi2,
        "degrees_of_freedom": result.dof,
        "reduced_chi_square_sd": chi_square_sd(problem, result.dof),
        "correlation_of_the_noise": correlation_given(problem),
        "names_a_center": problem.centre is not None,
        "centers": centers_of(problem, result),
        "criterion": _criterion(problem, result),
        "admitted_on_the_twin": adm["admitted"],
        "rule_of_the_twin": adm["rule"],
        "measured_on_the_twin": adm["measured"],
        "bands_are_wider_than_stated": adm["bands_are_wider_than_stated"],
        "simulations": simulations_of(adm),
        "noise": noise_said(problem, result),
        "where": report,
        "proposals": six,
        "known_before_the_name": known,
        "parameters": _values(problem, result),
        "mode": report["mode"],
    }
    (folder / f"model_{k}.json").write_text(json.dumps(table, indent=1, default=float) + "\n")
    if "people" in d.output:
        from .details import counted_from, model_page

        page = counted_from(model_page(table, problem, result, folder), problem)
        (folder / f"model_{k}.md").write_text(no_exponent(page))
    if "agents" in d.output:  # the output for agents: `[output] for` in the description
        (folder / f"brief_{k}.md").write_text(brief(table, problem, result, k, folder))
    return table


def noise_from_residuals(problem, result, passes: int = 2):
    """The first model fitted again with the noise of each sample from the law that
    `twinfit.noise.from_residuals` reads in what the fit leaves, twice, from the fit before:
    `[noise] from = "residuals"` in the description. The records of every later model carry that
    noise, and the twin draws its sets with it."""
    from .noise import from_residuals

    for _ in range(passes):
        curves = [
            np.asarray(problem.predict(k, result.shared, result.own[k]), dtype=float)
            for k in range(len(problem.records))
        ]
        sds = from_residuals([rec.y - c for rec, c in zip(problem.records, curves)], curves)
        problem = problem.with_records(
            [replace(rec, sd=sd) for rec, sd in zip(problem.records, sds)]
        )
        result = _on(problem, fit(problem, result.shared, result.own))
        if not result.converged:
            raise ValueError(
                "the fit of the first model with the noise read from its residuals did not "
                "end: give the noise as a column or a value"
            )
    return problem, result


def after_the_run(folder, out: dict) -> Path | None:
    """The page for an agent of the last model, brief_K.md, made right at the end of the run. When
    its model was fitted, the page could not know which terms would be refused after it. It names
    each file refused after that model with its reason, and the next free number of terms/."""
    loop_dir = Path(folder) / "loop"
    briefs = sorted(loop_dir.glob("brief_*.md"), key=lambda p: int(p.stem.split("_")[1]))
    if not briefs:
        return None
    last = briefs[-1]
    taken = (
        [int(p.stem) for p in (Path(folder) / "terms").glob("[0-9][0-9].py")]
        if (Path(folder) / "terms").is_dir()
        else []
    )
    free = f"terms/{max(taken, default=0) + 1:02d}.py"
    text = re.sub(r"terms/\d\d\.py", free, last.read_text())
    gone = [r for r in out.get("refused") or [] if r.get("file")]
    if gone:
        said = (
            "Tried after this model and refused, not to be written again: "
            + "; ".join(f"terms/{r['file']}, {r['why']}" for r in gone)
            + "."
        )
        text = text.replace("\nNext:", "\n" + said + "\n\nNext:", 1)
    last.write_text(text)
    return last


def _values(problem, result) -> dict:
    """The shared parameters of a fit, each with its value and its bar, as model_K.json keeps
    them."""
    return {n: [float(v), float(s)] for n, v, s in zip(problem.shared, result.shared, result.sd)}


def moved(folder, k: int, names) -> list:
    """How each parameter of model `k` stood at every model before it, read from the model_J.json of
    `folder`: a value that falls where a term enters is a share that the term took. Read at the
    last model alone, one width can stand for two widths of the model together. A line a parameter
    that some earlier model holds."""
    if folder is None:
        return []
    past = {}
    for j in range(k):
        path = Path(folder) / f"model_{j}.json"
        held = json.loads(path.read_text()).get("parameters") if path.exists() else None
        for name, (v, s) in (held or {}).items():
            past.setdefault(name, []).append((j, v, s))
    return [
        f"- {name}: " + ", ".join(f"{' ± '.join(_pm(v, s))} at model {j}" for j, v, s in past[name])
        for name in names
        if name in past
    ]


def chi_bar(chi: float, dof: int, rho, span) -> str:
    """The chi square for each degree of freedom with the bar of a right model, as the visual log
    gives it, `log.chi_said`: that of independent samples, and where neighbouring residuals
    correlate, that bar times the root of the samples over which they correlate."""
    alone = math.sqrt(2.0 / max(dof, 1))
    wide = (
        f", ± {alone * math.sqrt(span):.2g} if its noise correlates over {span} "
        "samples as these residuals do"
        if rho is not None and abs(rho) > 0.3 and span and span > 1
        else ""
    )
    # one standard deviation, the ± of every bar, where best.md gives three: "within" read as a
    # tolerance, and a longer line cut the slide's first sentence
    return (
        f"chi square per degree of freedom {chi / max(dof, 1):.3f}, a right model "
        f"gives 1 ± {alone:.2g} if its samples are independent{wide}."
    )


def noise_first(table: dict) -> str:
    """The sentence that says the noise comes first, or nothing, by the rule of `noise_leads`, at
    the head of where to search and in the brief. The page said it only under the list of every
    answer, after a table that put the core first, and the brief said write terms/01.py with
    proposal 1, while the proposals for the experiment read another rule, the first kind of the
    question what whatever the misfit of the mean."""
    answers = (table.get("where") or {}).get("answers", [])
    noise = noise_leads(answers)
    if not noise:
        return ""
    got = next(
        (a for a in answers if a.get("question") == "what" and a.get("answer") == noise), None
    )
    excess = (
        f", excess {got['excess']:.3g} above every answer of the mean,"
        if got and got.get("excess") is not None
        else ","
    )
    return (
        "The noise comes first: the first kind beyond the twin of the question what "
        f"is {noise}{excess} which no term file holds."
    )


def brief(table: dict, problem, result, k: int, folder=None) -> str:
    """The page of one model for an agent, brief_K.md, under 400 words, since an agent reads its own
    conversation again at each step: the fit, the twin, the parameters, the answers beyond the
    twin, the three proposals for the model with their term files, the three for the experiment, and
    the next step by the rule of the loop, with how each value stood at the models before, read from
    the model_J.json of `folder`. model_K.md stays the page for people, and model_K.json holds
    everything."""
    dof = max(int(table.get("degrees_of_freedom") or 1), 1)
    lines = [
        f"# Model {k}, for an agent",
        "",
        "Fit: "
        f"{chi_bar(table['chi_square'], dof, *correlation_span(problem, result))} "
        f"Bayesian criterion {table['criterion']:.1f}, lower is better.",
        (
            "Twin: admitted on the synthetic sets of this report. best.md reads the "
            "best model again on other sets: quote a value only where best.md calls neither the "
            "values provisional nor the standard errors not reliable."
            if table.get("admitted_on_the_twin")
            # "admitted" read as quotable, while best.md refused the same model on its own sets
            else "Twin: NOT admitted on the synthetic sets of this report: quote no value of "
            "this model."
        ),
    ]
    if problem.shared:
        lines.append(
            "Parameters: "
            + "; ".join(
                f"{n} {' ± '.join(_pm(float(v), float(s)))}"
                if np.isfinite(s)
                else f"{n} {float(v):.6g}, no bar: {result.no_bar(j, problem.shared)}"
                for j, (n, v, s) in enumerate(zip(problem.shared, result.shared, result.sd))
            )
            + "."
        )
        if history := moved(folder, k, problem.shared):
            lines += [
                "How each value stood at the models before, where a fall is a share that a "
                "later term took:"
            ] + history
    where = table.get("where") or {}
    beyond = [a for a in where.get("answers", []) if a.get("beyond_the_twin")]
    lines.append(
        "Answers beyond the twin: "
        + (
            "; ".join(
                f"{a['question']}: {a['answer']}, excess {a['excess']:.2g}" for a in beyond[:4]
            )
            if beyond
            else "none, so the records ask for no more term"
        )
        + "."
    )
    tie = (where.get("tied_with_the_first") or {}).get("where") or []
    if tie:  # two places that the records do not tell apart, named as one answer
        lines.append(
            "The first place, "
            f"{(where.get('first_of_each_question') or {}).get('where')}, is tied with "
            f"{' and '.join(tie)}: the records do not tell which leads, so a term of "
            "either place is as asked."
        )
    lead = noise_first(table)
    if lead:
        kind = noise_leads(where.get("answers", []))
        # the page sent to model_K.md, which the card says is for people, for the key of the copy
        lines.append(
            lead + " It is read in the noise of each sample, in a copy of the folder made "
            "without loop/ and agent/. "
            + NOISE_KINDS.get(kind, f"model_{k}.md says how under its list of every answer.")
        )
    props = table.get("proposals") or {}
    if props.get("for_the_model"):
        lines += ["", "Proposals for the model, each measured on the twin:"]
        for i, r in enumerate(props["for_the_model"][:3]):
            said = (
                f"{i + 1}. {r['term']}: "
                f"`{r.get('as_a_term_file') or r.get('no_term_of_the_package') or 'no term file'}`, "
                f"{'beyond' if r.get('beyond_the_twin') else 'within'} the twin"
            )
            if r.get("gain_in_chi_square") is not None:
                said += f", fall of chi square {r['gain_in_chi_square']:.1f}"
            if r.get("refused_before"):
                said += f", refused before: {r['refused_before']}"
            lines.append(said)
    if props.get("for_the_experiment"):
        lines += [
            "",
            "Proposals for the experiment, the error of the known values with the "
            "change over that under the records"
            + ", each with the uncertainty of the fixed values" * with_fixed_values(props)
            + ": "
            + "; ".join(
                f"{r['lever']} {r['error_over_that_under_the_records']:.2f}"
                for r in props["for_the_experiment"][:3]
            )
            + ".",
        ]
    nxt = f"terms/{k + 1:02d}.py"
    lines += [
        "",
        (
            "Next: the noise first, in a copy of the folder, then "
            + nxt
            + " there from the proposals of its report."
            if lead and beyond
            else "Next: write "
            + nxt
            + " with proposal 1, or the term of physics that it stands for, its reason in "
            "`why`, then run the loop again."
            if beyond
            else "Next: stop. A term that the physics asks and the records cannot show is "
            "held at its theory in " + nxt + " with hold = True."
        ),
        f"model_{k}.md is the page for people, model_{k}.json holds everything.",
    ]
    return "\n".join(lines) + "\n"


def _pm(value: float, bar: float) -> tuple:
    """A value and its bar as the page prints them: the bar at two significant digits, the value at
    the same decimals."""
    if not (bar > 0.0 and math.isfinite(bar)):
        return f"{value:.6g}", f"{bar:.2g}"
    d = max(0, 1 - int(math.floor(math.log10(bar))))
    return f"{value:.{d}f}", f"{bar:.{d}f}"


def _two(x: float) -> str:
    """A bar at two significant digits in plain decimals, 0.000085 and not 8.5e-05 among plain
    numbers."""
    if not (x > 0.0 and math.isfinite(x)):
        return f"{x:g}"
    d = max(0, 1 - int(math.floor(math.log10(x))))
    return f"{x:.{d}f}"


def _one(v: float) -> str:
    """A number at one decimal, with 0.0 where it rounds to minus zero: the reports printed -0.0."""
    said = f"{v:.1f}"
    return "0.0" if said == "-0.0" else said


def simulations_of(adm: dict) -> dict:
    """What the fits of the simulated data sets gave, as numbers: the share that converged, and of
    each parameter the bias, the standard deviation and the coverage, with their limits."""
    return {
        "sets": adm["sets"],
        "converged": adm["ended"],
        "limits": adm.get("bands") or {},
        "parameters": adm["parameters"],
        "deviations": adm.get("deviations") or {},
        "why_not": adm.get("why_not") or [],
    }


def _white(d):
    """The description `d` with its noise read as white, for `noise_settled` to settle its law
    first."""
    import copy

    white = copy.copy(d)
    white.noise = dict(d.noise, correlated=False)
    return white


def noise_settled(d, problem, result, source):
    """The first model fitted again with the noise that the description asks: read from its
    residuals, `[noise] from = "residuals"`, or from the researcher's law of model.py, `from =
    "model"`, and as it stands otherwise. The loop and `scan` and `matrix` read the first model
    through it alike: `model_of` left the noise as the records gave it, so that on a folder whose
    noise is read from the residuals `scan` gave a fall of 21.7 to a term that the loop refused, and
    636 to a pedestal that the loop kept at a fall of 222."""
    # the twin draws each curve's noise correlated as its residuals' differences say
    if read_from_the_residuals(d.noise):
        from .twin import correlated

        problem, result = noise_settled(_white(d), problem, result, source)
        problem = correlated(problem, result)
        return problem, under_the_noise(problem, result)
    # the law of the noise read from what the first model leaves
    if d.noise["from"] == "residuals":
        return noise_from_residuals(problem, result)
    # the researcher's law, `variance(mean, record, own)` of model.py, settled at the fit of the
    # first model
    if d.noise["from"] == "model":
        if not callable(getattr(source, "variance", None)):
            raise ValueError(
                "the description gives the noise from the model, and model.py defines no "
                "variance(mean, record, own): the variance of each sample from the fitted "
                "mean of its curve, the curve and its own parameters"
            )
        from .noise import with_law

        # from the fit that the search found, as twinfit.noise.settle does from a fit of its own
        for _ in range(2):
            problem = with_law(problem, result, source.variance)
            result = fit(problem, result.shared, result.own)
        if not result.converged:
            raise ValueError(
                "the fit of the first model with the noise of its law did not end: look at "
                "the law, or give the noise as a column"
            )
    return problem, result


def with_its_correlation(d, problem, result) -> tuple:
    """A model and its fit with the correlation of the noise read from what this model leaves, where
    the description says `correlated = true`. A model that lacks an effect leaves residuals that
    correlate, so what was read under it does not hold for the next one."""
    if not read_from_the_residuals(d.noise):
        return problem, result
    from .twin import correlated

    problem = correlated(problem, result)
    return problem, under_the_noise(problem, result)


def model_of(folder, skip=None) -> tuple:
    """The model that the term files of a folder give, fitted as `scan` and `matrix` read it: the
    first model with the noise that the description asks, `noise_settled`, then each term file in
    turn, kept by the Bayesian criterion alone or by its file's `keep = True`, a term that gives its
    theory and says `hold` held at it, and the file `skip` left out. No twin is run. Returns the
    problem, the fit, the name of the centre, the files used, the dictionary HELD of model.py with
    the ansatz of the description in it, and model.py's module."""
    # a folder that is not a project ended in a traceback
    if not (Path(folder) / "description.toml").is_file():
        raise ValueError(
            f"{folder} holds no description.toml: give the folder of a project, as "
            "`python -m twinfit init DIR` writes it"
        )
    d, problem, centre, source = initial(Path(folder), with_module=True)
    held = getattr(source, "HELD", None)
    # the values of the ansatz in HELD, as the loop sets them
    for name, a in (d.addenda.get("ansatz") or {}).items():
        if held is not None and name in held:
            held[name] = float(a["value"])
    result = searched(problem)
    # the noise of the loop: without it `scan` read another criterion than the loop's
    problem, result = noise_settled(d, problem, result, source)
    used = []
    # the model that the term files give, by the criterion or by a file's keep = True
    for path in sorted((Path(folder) / "terms").glob("[0-9][0-9].py")):
        if skip is not None and path.resolve() == Path(skip).resolve():
            continue
        term = getattr(_module(path, f"term_{path.stem}", held, source), "term", None)
        if term is None:
            continue
        if term.theory is not None and getattr(
            _module(path, f"term_{path.stem}", held, source), "hold", False
        ):
            problem, result = with_its_correlation(d, *held_term(problem, result, term)[:2])
            used.append(f"{path.name}, held")
            continue
        try:
            got = develop_one(problem, result, term)
        except ValueError:
            # a term that builds on one that the criterion left out, which stopped the scan whole
            continue
        # keep = True as the loop reads it
        if (
            got["ended"]
            and not got["at_its_bound"]
            and (
                _gain(problem, result, got["_problem"], got["_fit"]) > TIED
                or getattr(_module(path, f"term_{path.stem}", held, source), "keep", False)
            )
        ):
            problem, result = with_its_correlation(d, got["_problem"], got["_fit"])
            used.append(path.name)
    return problem, result, centre, used, held, source


def matrix(folder, top: int = 5) -> dict:
    """What every family of statistics says on the records of a folder, for a researcher at the
    command line. On the model that the term files give, fitted as `scan` fits it: the reading of
    each family on the residuals, a chi square with its degrees of freedom and its level under a
    right model at first order, the shape of the noise, `where.noise_shape`, and the noise matrix,
    `families.noise_matrix`, which statistic sees which law of the noise by simulation. No list of
    terms is read. No twin is run: the loop's report gives the twin's levels, and a reading here is
    the evidence beside them."""
    from .families import catalogue, family, noise_matrix
    from .where import noise_shape

    problem, result, centre, used, _, _ = model_of(folder)
    lin = Linear(problem, result)
    readings = {}
    for name in catalogue(centre):
        try:
            readings[name] = family(lin, name, centre).reading()
        except (ValueError, np.linalg.LinAlgError) as why:
            readings[name] = {"refused": str(why)}
    r = np.asarray(lin.r, dtype=float)
    ordered = [
        r[lin.rows_of(k)][np.argsort(np.asarray(rec.x, dtype=float), kind="stable")]
        for k, rec in enumerate(problem.records)
    ]
    return {
        "folder": str(folder),
        "beside": used,
        "readings": readings,
        "noise": noise_shape(ordered),
        "noises": noise_matrix(lin, centre),
        "correlation": max((float(r.correlation or 0.0) for r in problem.records), default=0.0),
    }


def matrix_page(out: dict) -> str:
    """The page that `python -m twinfit matrix DIR` prints: the response of each family of statistics
    to the residuals, the shape of their distribution, and which statistic responds to which noise."""
    from .details import NAMES

    others = {
        "the opponent: the runs test of the signs, record by record": "runs test of the signs",
        "the opponent: Durbin and Watson, the lag one correlation, record by record": "Durbin-Watson "
        "test",
        "every statistic at one line, as the report reads them": "largest excess of all statistics",
    }
    named = lambda name: others.get(name) or NAMES.get(name, name)  # noqa: E731
    model = (
        f"the first model with {', '.join(out['beside'])}" if out["beside"] else "the first model"
    )
    phi = out.get("correlation")
    lines = [
        "# Statistics of the residuals",
        "",
        f"Residuals of {out['folder']} with {model}. "
        + (
            f"The noise of the curves is correlated, with up to {phi:.2f} between neighboring samples. "
            "The tables take the samples as independent, so the probabilities of the first one are too "
            "small, also for a complete model. The report of `loop` calibrates the same statistics on "
            "simulated data with this correlation."
            if phi
            else "The probabilities of the first table hold at first order. The report of `loop` "
            "calibrates the same statistics on simulated data."
        ),
        "",
        "## Response to the residuals",
        "",
        "The χ² of each family of statistics for a complete model, with its covariance. A small "
        + (
            "probability indicates a deviation."
            if not phi
            else "probability can come from a deviation or from the correlation."
        ),
        "",
        "| statistics | χ² | degrees of freedom | probability |",
        "|---|---|---|---|",
    ]
    read = {n: r for n, r in out["readings"].items() if "refused" not in r}
    for name, r in sorted(read.items(), key=lambda kv: kv[1]["level"]):
        lines.append(
            f"| {named(name)} | {r['chi_square']:.1f} | {r['degrees_of_freedom']} | {r['level']:.2g} |"
        )
    lost = [(n, r["refused"]) for n, r in out["readings"].items() if "refused" in r]
    if lost:
        lines += ["", "Not calculated:", ""] + [f"- {named(n)}: {why}" for n, why in lost]
    lines += [
        "",
        "## Distribution of the residuals",
        "",
        "In units of their standard errors for a normal distribution, "
        + " and ".join(
            f"the {'skewness' if 'skewed' in n else 'excess kurtosis'} is {v:.2f}"
            for n, v in out["noise"].items()
        )
        + ". A deviation of the curves changes both values.",
    ]
    nm = out.get("noises")
    if nm:
        from .families import NOISE_WORDS

        kinds = list(nm["chance"])
        lines += [
            "",
            "## Response to the noise",
            "",
            f"Probability that a statistic exceeds its 95th percentile for normal noise, if the noise has "
            f"another distribution with the same variance. Each noise was simulated {nm['draws']} times. "
            f"The nominal value is {nm['level']:g}, and near it a value has a standard error of "
            f"{math.sqrt(2.0 * nm['level'] * (1.0 - nm['level']) / nm['draws']):.2g}.",
            "",
            "| statistics | " + " | ".join(kinds) + " |",
            "|---|" + "---|" * len(kinds),
        ]
        for name in nm["statistics"]:
            lines.append(
                f"| {named(name)} | "
                + " | ".join(f"{nm['chance'][k][name]:.2f}" for k in kinds)
                + " |"
            )
        lines += [""] + [f"- {kind}: {NOISE_WORDS[kind]}" for kind in kinds]
    return "\n".join(lines) + "\n"


def scan(folder, expression: str, values) -> dict:
    """A term whose argument is a choice and not a fitted parameter, the distance of `second`, the
    stretch of `pedestal` or of `tail`, the period of `periodic`, tried at each of `values`:
    `expression` is the term with x in the place of that argument, as "second(x)" or "tail(x,
    'upper')", read among the terms of mechanisms.py. Each is fitted beside the model that the term
    files of the folder give, each kept there by the Bayesian criterion alone or by its file's `keep
    = True`, and the row says whether its fit ended inside its bounds, the fall of the criterion,
    and the size with its bar. No twin is run: the scan says where to look, and the loop, with the
    term written at the chosen value, decides whether it is kept."""
    from . import mechanisms

    folder = Path(folder)
    # a path from DIR or from where the command runs, to a term file of the researcher's own, which
    # defines term_at(x)
    own = (
        (
            folder / expression
            if (folder / expression).is_file() or not Path(expression).is_file()
            else Path(expression)
        )
        if expression.strip().endswith(".py")
        else None
    )
    if own is None and "x" not in expression:
        raise ValueError(
            f"the term {expression!r} holds no x: write x where the scanned value goes, "
            "as second(x)"
            + (
                ". along has no number to choose: write it in a term file, and the loop "
                "fits its size"
                if expression.strip().startswith("along(")
                else ""
            )
        )
    if own is not None and not own.is_file():
        raise ValueError(
            f"{expression}: no such file, from {folder} or from where the command runs"
        )
    problem, result, centre, used, held, source = model_of(folder, skip=own)
    made = None  # the term of a file of one's own at the number x, where one is scanned
    if own is not None:
        made = getattr(_module(own, "term_scanned", held, source), "term_at", None)
        if made is None:
            raise ValueError(
                f"{expression}: a term file of your own is scanned when it defines "
                "term_at(x), the term at the number x, beside term = term_at(...) for the "
                "loop"
            )
    rows = []

    def line_of(v: float) -> str:
        return (
            f"term = term_at({v:.12g})"
            if own is not None
            else "term = mechanisms." + re.sub(r"\bx\b", f"{v:.12g}", expression)
        )

    for v in values:
        try:
            # a whole number as one: level(2.0) was named "level power 2.0" and fitted beside the
            # kept level(2)
            term = _term_at(made, own, expression, mechanisms, v)
        except NameError as why:
            raise ValueError(
                f"{expression}: {why}. A term is one of `python -m twinfit terms`, and a "
                "word in it is written in quotes, as tail(x, 'upper')"
            ) from None
        except SyntaxError:
            raise ValueError(
                f"{expression} is not a term with x in it, as second(x) or tail(x, 'upper')"
            ) from None
        # a term that the model holds already was scanned beside itself, and gave a size of -0 with
        # a bar of 1992
        if term.parameter in problem.shared:
            if all(_held_at(made, own, expression, mechanisms, w, problem) for w in values):
                raise ValueError(
                    f"{term.parameter} is a parameter of the model that the term files give "
                    "already: scan a term that it does not hold, or scan it in a folder without "
                    "its term file"
                )
            rows.append(
                {
                    "x": float(v),
                    "term": term.name,
                    "line": line_of(float(v)),
                    "how": "held already by a term file",
                    "ended": False,
                    "fall_of_the_criterion": None,
                    "size": None,
                    "bar": None,
                    "shared": {},
                }
            )
            # the other values are scanned: the whole call was refused for the one that a file held
            continue
        got = develop_one(problem, result, term)
        line = line_of(float(v))  # the line of a term file that holds this term
        bar = got.get("parameter", {}).get("bar")
        if "_fit" not in got:
            how = "no fit"
        elif got["ended"] and not got["at_its_bound"]:
            # the model can hold the same term under another name
            how = "ended" if bar is not None and math.isfinite(bar) else "not determined"
        else:
            how = "at a bound of its size" if got["ended"] else "did not end"
        rows.append(
            {
                "x": float(v),
                "term": term.name,
                "line": line,
                "how": how,
                "why_not": str(got.get("why_not") or "").removeprefix("its search failed: "),
                "ended": bool(got["ended"] and not got["at_its_bound"]),
                "fall_of_the_criterion": _gain(problem, result, got["_problem"], got["_fit"])
                if "_fit" in got
                else None,
                "size": got.get("parameter", {}).get("value"),
                "bar": bar,
                # how the chosen x moves the other values: a width quoted at one distance moved
                # 1.2 bars across the range
                "shared": dict(zip(problem.shared, (float(s) for s in got["_fit"].shared)))
                if "_fit" in got
                else {},
            }
        )
    if rows and all(r["how"] == "no fit" for r in rows):
        raise ValueError(f"{expression} cannot be added to this model: {rows[0]['why_not']}")
    top, within, edge, parabola, beside = profile_top(rows, values, line_of)
    return {
        "expression": expression,
        "beside": used,
        "rows": rows,
        "best": top,
        "within_one": within,
        "at_the_edge": edge,
        "from_a_parabola": parabola,
        "next_to_no_end": beside,
        "minimum": minimum_of(rows, line_of),
    }


def minimum_of(rows: list, line_of) -> dict | None:
    """The minimum of the criterion over the values of a scan, and the range within 1 of it, one
    standard error, where the scan determines them. None where no fit ended.

    `why` is empty where it does. Otherwise it is "end" where the lowest value is the first or the
    last of the scan, "failed" where a fit beside it or inside the range did not end, "edge" where
    the criterion rises by less than 1 up to an end, "several" where it is higher by less than 1 at
    another place of the scan, beyond a value where it is higher by 1, "same" where three values or
    more beside each other give the same fit, as the position of a step between two samples does,
    and "steps" where the steps that were used are wider than the range. No term is then to be
    written.

    The position is that of a parabola through the lowest value and one value on each side, its
    neighbors, or farther ones where the criterion changes by less than 0.05 up to these. The range
    is interpolated in the root of the rise of the criterion, which is linear in x for a parabola.
    Read off the scanned values it was too narrow by up to one step on each side."""
    every = list({float(r["x"]): r for r in sorted(rows, key=lambda r: r["x"])}.values())
    good = [bool(r["ended"]) and r["fall_of_the_criterion"] is not None for r in every]
    if not any(good):
        return None
    at = max(
        (i for i, ended in enumerate(good) if ended),
        key=lambda i: every[i]["fall_of_the_criterion"],
    )
    # the values without a failed fit between them and the lowest one
    first = next((i + 1 for i in range(at, -1, -1) if not good[i]), 0)
    last = next((i - 1 for i in range(at, len(good)) if not good[i]), len(good) - 1)
    x = np.array([float(r["x"]) for r in every])
    rise = every[at]["fall_of_the_criterion"] - np.array(
        [r["fall_of_the_criterion"] if ended else np.nan for r, ended in zip(every, good)]
    )
    sides = (range(at - 1, first - 1, -1), range(at + 1, last + 1))
    # the nearest value on each side at which the criterion is higher by 1, or the last one there is
    out = {
        "x": float(x[at]),
        "between": tuple(
            float(x[next((i for i in side if rise[i] >= 1.0), other)])
            for side, other in zip(sides, (max(first - 1, 0), min(last + 1, len(good) - 1)))
        ),
        "failed": [],
        "ends": [],
    }
    left, right = out["between"]
    out["others"] = [
        float(v)
        for v, r in zip(x, rise)
        if r < 1.0 and not min(left, x[at]) <= v <= max(right, x[at])
    ]
    if at in (0, len(good) - 1):
        return out | {"why": "end", "determined": False}
    failed = [float(x[i]) for i in (at - 1, at + 1) if not good[i]]
    if failed:
        return out | {"why": "failed", "failed": failed, "determined": False}
    # equal numbers and not close ones, which small steps give
    alike = rise <= 1e-12 * (1.0 + abs(every[at]["fall_of_the_criterion"]))
    low = next((i + 1 for i in range(at, first - 1, -1) if not alike[i]), first)
    high = next((i - 1 for i in range(at, last + 1) if not alike[i]), last)
    if high - low >= 2 and high < last:
        return out | {"why": "same", "same": (float(x[low]), float(x[high])), "determined": False}
    if high - low >= 2 and last == len(good) - 1:
        return out | {"why": "edge", "ends": [float(x[last])], "determined": False}
    if high - low >= 2:
        return out | {"why": "failed", "failed": [float(x[last + 1])], "determined": False}
    i, j = at - 1, at + 1
    while max(rise[i], rise[j]) < 0.05 and (i > first or j < last):
        i, j = max(i - 1, first), min(j + 1, last)
    if max(rise[i], rise[j]) <= 0.0:
        return out | {"why": "edge", "ends": [float(x[0]), float(x[-1])], "determined": False}
    a, b, _ = np.polyfit(x[[i, at, j]] - x[at], rise[[i, at, j]], 2)
    # the lowest value of the scan brackets the minimum with its neighbors
    step = float(np.clip(-b / (2.0 * a), x[at - 1] - x[at], x[at + 1] - x[at]))
    center, least = float(x[at]) + step, min(a * step**2 + b * step, 0.0)
    widest, ends = max(x[at] - x[i], x[j] - x[at]), []
    for way, stop, whole in ((-1, first, 0), (1, last, len(good) - 1)):
        end, height = center, 0.0
        for m in range(at, stop + way, way):
            if (x[m] - center) * way <= 0.0:
                continue  # the lowest value stands on the other side of the center
            root = math.sqrt(max(rise[m] - least, 0.0))
            widest = max(widest, abs(x[m] - end))
            if root >= 1.0:
                end += (1.0 - height) / (root - height) * (x[m] - end)
                break
            end, height = float(x[m]), root
        else:
            if stop == whole:
                out["ends"].append(float(x[stop]))
            else:
                out["failed"].append(float(x[stop - 1 if whole == 0 else stop + 1]))
        ends.append(float(end))
    half = (ends[1] - ends[0]) / 2.0
    why = (
        "failed"
        if out["failed"]
        else "several"
        if out["others"]
        else "edge"
        if out["ends"]
        else "steps"
        if widest > 2.0 * half * (1.0 + 1e-9)
        else ""
    )
    if why:
        return out | {"why": why, "within_one": tuple(ends), "determined": False}
    place = round(center, max(0, 1 - int(math.floor(math.log10(half)))))
    return out | {
        "x": place,
        "line": line_of(place),
        "why": "",
        "within_one": tuple(ends),
        "determined": True,
    }


def profile_top(rows: list, values, line_of) -> tuple:
    """The top of the profile of a scan: the row of the largest fall of the criterion among the fits
    that ended, the values within 1 of it, whether they reach an end of the values scanned, whether
    a parabola through the three falls about the largest gives the top, and the values beside the
    largest whose fit did not end. The parabola is taken only through three neighbouring values of
    the scan that all ended, and its top only between the outer two: through the ended values on
    either side of a gap where the fits did not end it gave a top at 42 where the largest fall stood
    at 200."""
    ended = [r for r in rows if r["ended"] and r["fall_of_the_criterion"] is not None]
    top = max(ended, key=lambda r: r["fall_of_the_criterion"]) if ended else None
    # the profile at one standard deviation: the criterion of models of one size differs as their
    # chi square
    near = sorted(
        r["x"]
        for r in ended
        if top is not None and r["fall_of_the_criterion"] >= top["fall_of_the_criterion"] - 1.0
    )
    edge = bool(near) and (
        near[0] == min(float(v) for v in values) or near[-1] == max(float(v) for v in values)
    )
    within, parabola = ((near[0], near[-1]) if near else None), False
    every = sorted(rows, key=lambda r: r["x"])
    at = next((i for i, r in enumerate(every) if r is top), None)
    # with no top, nothing beside it: `at - 1` on None stopped a scan of a pedestal bounded at zero
    # whose every fit stood at its bound
    beside = [
        every[i]["x"]
        for i in ((at - 1, at + 1) if at is not None else ())
        if 0 <= i < len(every) and not every[i]["ended"]
    ]
    # the range under the step of the values: a parabola through the three falls about the largest
    # gives it, where a finer scan asked for a finer one again
    if near and near[0] == near[-1] and at is not None and 0 < at < len(every) - 1 and not beside:
        xs, fs = (
            [every[i]["x"] for i in (at - 1, at, at + 1)],
            [every[i]["fall_of_the_criterion"] for i in (at - 1, at, at + 1)],
        )
        a, b, _ = np.polyfit(xs, fs, 2)
        if a < 0.0 and xs[0] <= -b / (2.0 * a) <= xs[2]:
            centre, half = -b / (2.0 * a), 1.0 / math.sqrt(-a)
            within, parabola = (centre - half, centre + half), True
            digits = max(0, 1 - int(math.floor(math.log10(half)))) if half > 0 else 3
            # the value to write is the top of the parabola: the scan recommended a value outside
            # the range that it printed
            top = dict(
                top, x=round(centre, digits), line=line_of(round(centre, digits)), scanned=top["x"]
            )
    return top, within, edge, parabola, beside


def _term_at(made, own, expression: str, mechanisms, v):
    """The term of a scan at the value v: the term file of one's own at v, or the expression with v
    in the place of x, a whole number passed as one, so that a copy of a kept `level(2)` is
    refused."""
    return (
        made(float(v))
        if own is not None
        else eval(
            expression,
            {"__builtins__": {}},
            {
                **{k: getattr(mechanisms, k) for k in dir(mechanisms) if not k.startswith("_")},
                "x": int(v) if float(v).is_integer() else float(v),
            },
        )
    )


def _held_at(made, own, expression: str, mechanisms, v, problem) -> bool:
    """Whether the term of a scan at the value v adds a parameter that the model holds already."""
    return _term_at(made, own, expression, mechanisms, v).parameter in problem.shared


def _named(path: Path, err: Exception) -> ValueError:
    """A refusal met while a term file is fitted or read on its twin, with the file named: the loop
    stopped on "record '': a value or an abscissa is not a number" and named no file, where a term
    of one's own overflowed."""
    if isinstance(err, IndexError):
        return ValueError(
            f"{path.name}: {err}. Its wrap reads own[k] or shared[k] past those that the "
            "model holds: own[k] in the order of OWN, shared[:n] those before the term "
            "and shared[n] its own"
        )
    # a misspelt setting was followed by a sentence on values that are not numbers
    if "not a number" not in str(err) and "overflow" not in str(err):
        return ValueError(f"{path.name}: {err}")
    return ValueError(
        f"{path.name}: {err}. The term gives a value that is not a number somewhere, "
        "as an exponential that overflows: compute its wrap on the curves alone, "
        "with the starts of the model"
    )


# a function that the command sets to say each step of the loop as it starts: 8.5 minutes went by
# with no word, and its cost grew with each term
TALK = None


_STATUS = None  # the file of the progress of the run in course, and its start


def _say(text: str) -> None:
    """Says a step of the loop where the command asked for it, and nothing elsewhere."""
    if TALK is not None:
        TALK(text)
    if _STATUS is not None:
        try:
            _STATUS[0].write_text(
                json.dumps(
                    {
                        "at": time.strftime("%Y-%m-%d %H:%M:%S"),
                        "seconds": round(time.time() - _STATUS[1]),
                        "said": text,
                    }
                )
                + "\n"
            )
        except OSError:
            pass


def by_a_hair(adm: dict) -> bool:
    """Whether the twin refused a fit only by statistics that each miss their band by less than
    their own standard error on the sets read: a bias over the spread within one over the root of
    the sets, a spread within one over the root of twice the sets, a coverage within the root of
    0.95 times 0.05 over the sets. Every search must have ended as the rule asks, and nothing else
    may be named. A right term was refused at 100 sets alone, its coverage 0.88 against a band from
    0.885, and kept at 30, 50, 150, 200 and 500."""
    b, n = adm.get("bands"), int(round(adm.get("ended", 0.0) * adm.get("sets", 0)))
    if (
        adm.get("admitted")
        or not b
        or n < 30
        or adm.get("ended", 0.0) < ENDED
        or adm.get("why_not")
    ):
        return False
    misses = []
    for c in adm.get("parameters", {}).values():
        if c is None:
            return False
        if (
            c.get("bias_over_spread") is not None
            and not abs(c["bias_over_spread"]) < b["bias_over_spread_under"]
        ):
            misses.append((abs(c["bias_over_spread"]) - b["bias_over_spread_under"]) * math.sqrt(n))
        lo, hi = b["spread_over_bound"]
        if c.get("spread_over_bound") is not None and not lo <= c["spread_over_bound"] <= hi:
            misses.append(
                max(lo - c["spread_over_bound"], c["spread_over_bound"] - hi) * math.sqrt(2.0 * n)
            )
        lo, hi = b["coverage"]
        if c.get("coverage") is not None and not lo <= c["coverage"] <= hi:
            misses.append(max(lo - c["coverage"], c["coverage"] - hi) / math.sqrt(0.95 * 0.05 / n))
    return bool(misses) and max(misses) <= 1.0


def too_few(twin: dict) -> str:
    """Why a term whose twin ended on too few sets is refused: the fits with it ended on fewer
    synthetic sets than a reading needs, which is how a term that the records cannot hold apart from
    those before it shows itself."""
    # "0 of 30", then "run with --sets 100", then "0 of 100", for a right term whose sets the twin
    # read in one search of 80 steps
    if not twin["read"]:
        return (
            f"on its twin the fits with it ended on none of its {twin['sets']} synthetic "
            f"sets, each searched in {STEPS} steps, so more sets will not read it: the "
            "records do not hold it apart from the terms before it, or its search does "
            "not end, as where its curve jumps as a parameter moves. A term of one's "
            "own is written smooth in its parameters. For a term of the package, write "
            "the law that it stands for in `model.py` in its place, as the gallery's "
            "clock writes the shift of its line along the power"
        )
    return (
        f"on its twin the fits with it ended on {twin['read']} of {twin['sets']} "
        f"synthetic sets, and a term is read on {MIN_SETS} synthetic sets at least: "
        # "read on 30 at least" read beside "ended on 20 of 30", and a step at the place kept
        # searches from ending
        "the records do not hold it apart from the terms before it, or its search "
        "does not end, as where its curve jumps as a parameter moves: write it "
        "smooth in its parameters"
    )


def term_file(path: Path, m) -> None:
    """Refuses a term file that does not hold a term and its reason, naming which of the three it
    lacks: one message for the three left a researcher to guess."""
    from .mechanisms import Mechanism

    if not hasattr(m, "term"):
        raise ValueError(
            f"{path.name} defines no `term`: `python -m twinfit card` says how a term "
            "file is written"
        )
    if not isinstance(m.term, Mechanism):
        raise ValueError(
            f"{path.name}: `term` is a {type(m.term).__name__}, and a term is a twinfit "
            "Mechanism, as `python -m twinfit card` writes it"
        )
    import inspect

    try:
        takes = len(inspect.signature(m.term.wrap).parameters)
    except (TypeError, ValueError):
        takes = 3
    if takes != 3:  # a wrap of two arguments ended the loop on a trace of the code
        raise ValueError(
            f"{path.name}: the wrap of its Mechanism takes {takes} arguments, and it "
            "takes three, wrap(model, problem, n): section 11 of the tutorial gives one"
        )
    if not hasattr(m, "why"):  # "holds 0 words" where the file wrote no why
        raise ValueError(
            f'{path.name} defines no `why`: write why = "...", the reason of the '
            "researcher for the term, in six words or more"
        )
    words = len(str(m.why).split())
    if words < 6:
        raise ValueError(
            f"{path.name}: `why`, the reason of the researcher for the term, holds "
            f"{words} words, and it takes six or more"
        )


def run(
    folder,
    n: int = 10,
    sets: int = 30,
    report: bool = True,
    max_seconds: float | None = None,
    workers: int | None = None,
    dictionary: bool = False,
) -> dict:
    """Fit the model of a project, test its term files one after the other and write the reports.

    Parameters
    ----------
    folder : str or Path
        The folder of the project.
    n : int
        The largest number of term files that are tested.
    sets : int
        The number of simulated data sets for each model.
    report : bool
        Whether the statistics of the residuals and the proposed changes of the experiment are
        calculated for each model. Without them the run is shorter.
    max_seconds : float, optional
        The run ends between two of its steps once so many seconds have passed.
    workers : int, optional
        The number of processes. By default every core, or the number in TWINFIT_WORKERS. The numbers
        of the run do not depend on it.
    dictionary : bool
        Whether the reports name typical physical causes of each kind of deviation.

    Returns
    -------
    dict
        `best` and `terms` are the name of the final model and its terms, `kept` and `refused` the
        term files with their results, `write_next` the next term file, `noise` the check of the
        noise, and `output["parameters"]` the values with their uncertainties. The files
        `loop/best.json` and `loop/model_K.json` hold all the numbers.

    Notes
    -----
    The output of the last run is kept until this one ends, and a run that stops on an error or is
    killed leaves it as it was. A lock allows one run at a time in a folder.
    """
    folder = Path(folder)
    if not folder.is_dir():
        near = (
            sorted(
                p.name
                for p in folder.parent.glob(folder.name.split("_thin_")[0] + "_thin_*")
                if p.is_dir()
            )
            if "_thin_" in folder.name and folder.parent.is_dir()
            else []
        )
        if near:  # a copy of thin named from memory, `_2` for `_1`, was sent to init
            raise ValueError(
                f"{folder} is no folder: the copies that thin wrote beside it are {', '.join(near)}"
            )
        raise ValueError(
            f"{folder} is no folder: `python -m twinfit init {folder}` writes one to "
            f"fill, and `python -m twinfit example nmr {folder}` a worked one"
        )
    lock = (folder / ".twinfit.lock").open("a+")
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        lock.seek(0)
        held = lock.read().strip()
        lock.close()
        raise ValueError(
            f"another run of the loop works in {folder}"
            + (f", process {held}" if held else "")
            + ": wait for it to end, or run in a copy of the folder, since two runs in "
            "one folder destroy each other's output"
        ) from None
    lock.seek(0)
    lock.truncate()
    lock.write(f"{os.getpid()}\n")
    lock.flush()
    began, cpu, ended = time.time(), _cpu_seconds(), "a fault"
    try:
        with asking(workers):
            out = _kept_through(folder, n, sets, report, max_seconds, dictionary)
            ended = "ended"
            after_the_run(folder, out)
            return out
    finally:
        try:
            cost(folder, began, _cpu_seconds() - cpu, how_many(workers, 10**6), ended)
        finally:
            lock.close()


COSTS = "loop.costs.tsv"  # beside loop/: a line a run of the loop, what it cost


def _cpu_seconds() -> float:
    """The CPU of this process and of the workers it has waited for, in seconds."""
    import resource

    return sum(
        getattr(resource.getrusage(who), f)
        for who in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN)
        for f in ("ru_utime", "ru_stime")
    )


def cost(folder: Path, began: float, cpu: float, workers: int, ended: str) -> Path:
    """A line of `loop.costs.tsv` in the folder for a run of the loop: when it began, its seconds,
    the CPU of the run and of its workers in seconds, the workers it could use, the version of the
    package and how it ended. The cost of an analysis is then read from the folder, whoever started
    the run: an agent that starts the loop in the background leaves its CPU out of its own count."""
    from .version import __version__

    path = Path(folder) / COSTS
    new = not path.exists()
    with path.open("a") as f:
        if new:
            f.write("began\tseconds\tcpu_seconds\tworkers\tversion\tended\n")
        f.write(
            f"{time.strftime('%Y-%m-%d %H:%M:%S', time.localtime(began))}\t{time.time() - began:.1f}\t{cpu:.1f}\t{workers}\t{__version__}\t{ended}\n"
        )
    return path


def _kept_through(
    folder: Path,
    n: int,
    sets: int,
    report: bool,
    max_seconds: float | None,
    dictionary: bool = False,
) -> dict:
    """run, in a folder that this process holds alone."""
    out_dir, kept = folder / "loop", folder / "loop.before"
    if kept.exists():
        # a run killed before it ended: the last whole run comes back, and what the killed one left
        # is set aside
        if (kept / "best.md").exists() and not (out_dir / "best.md").exists():
            if out_dir.exists():
                if (folder / "loop.killed").exists():
                    shutil.rmtree(folder / "loop.killed")
                out_dir.rename(folder / "loop.killed")
            kept.rename(out_dir)
        else:
            shutil.rmtree(kept)
    if out_dir.exists():
        out_dir.rename(kept)
    try:
        try:
            out = _run(folder, n, sets, report, max_seconds, dictionary)
        except ValueError as err:
            # any refusal of a run on an abscissa far from zero names that cause too: the twin's
            # fits fail on it as the first fit does
            try:
                hint = "" if "abscissa_offset" in str(err) else far_from_zero(initial(folder)[1])
            except Exception:
                # a description or a model that cannot be read says so in the refusal itself
                hint = ""
            if hint:
                raise ValueError(str(err) + hint) from None
            raise
    except BaseException as err:
        if out_dir.exists():
            shutil.rmtree(out_dir)
        if kept.exists():
            kept.rename(out_dir)
            stale(out_dir, err)
        raise
    if kept.exists():
        shutil.rmtree(kept)
    return out


def seen_by_beyond(answers: list) -> list:
    """The families of statistics that stand beyond the twin in a report, its answers of seen by,
    which name no term: a noise of the root of the counts of the records stood beyond it in three
    families while the command said that the records ask for no more."""
    return [a["answer"] for a in answers if a["question"] == "seen by" and a["beyond_the_twin"]]


def asks_no_term(answers: list) -> bool:
    """Whether a report asks for no term: no answer of where, shape, what or changes along stands
    beyond the twin. A family of statistics past its line, an answer of seen by, names no term, and
    the loop said write the next file where only those stood past it."""
    return not any(a["beyond_the_twin"] for a in answers if a["question"] in ACTIONABLE)


def stale(out_dir: Path, err: BaseException) -> None:
    """Marks the output that a refused run puts back as that of the run before it: best.md was read
    as the answer to a run that had been refused. REFUSED.md says why, and the first line of best.md
    says that the page is older than the last run. The next run that ends writes both again."""
    # an interrupt read "was refused: ."
    said = f"The run of {time.strftime('%Y-%m-%d %H:%M:%S')} was " + (
        "interrupted"
        if isinstance(err, KeyboardInterrupt)
        else f"refused: {err or type(err).__name__}"
    )
    (out_dir / "REFUSED.md").write_text(
        f"# The last run was refused\n\n{said}\n\nThe other files of this folder are "
        "those of the run before it, which ended.\n"
    )
    page = out_dir / "best.md"
    if page.exists() and not page.read_text().startswith("**Not the last run**"):
        page.write_text(
            f"**Not the last run**: {said}. This page is of the run before it: "
            "REFUSED.md says why.\n\n" + page.read_text()
        )
    numbers = out_dir / "best.json"
    # a program that read best.json got the numbers of the run before with no word
    if numbers.exists():
        try:
            held = json.loads(numbers.read_text())
            held["stale"] = said
            numbers.write_text(json.dumps(held, indent=1, default=float) + "\n")
        except (ValueError, OSError):
            pass


def builds_on(term, problem, refused: list) -> str | None:
    """Why a term is not read, where it changes a parameter that the model does not hold: the term
    file that adds it was refused, or it is named wrong. The second file of a recipe of two stopped
    the whole loop when the first had been refused."""
    # along(p, key) names itself "p changes along key"
    named = (
        term.name.split(ALONG.rstrip())[0]
        if term.family == "grows with a covariate" and ALONG.rstrip() in term.name
        else None
    )
    if named is None or named in problem.shared:
        return None
    by = [r for r in refused if r.get("parameter") == named]
    if by:
        return (
            f"it changes {named!r}, the parameter of {by[-1]['term']} in "
            f"{by[-1]['file']}, which was refused: a term that builds on a refused term "
            "is not fitted"
        )
    return None


def in_place(iterations: list, refused: list, made: dict, kept: list) -> list:
    """The models in which a term refused by the Bayesian criterion takes the place of the term kept
    just before it, each fitted on the model before that kept term and set aside: best() holds it in
    the spread over the models where its criterion is within TIED of the model of the kept term, and
    names it where it is lower by more. Two causes of one misfit fit alike, and the one written
    first was kept while the other, fitted on top of it, added nothing: a dead time and a width that
    grows with the intensity tied within 0.1 of the criterion, eight bars of the width apart, and
    the page said that the records ask for no more. Each refused entry that was fitted so gets
    `in_place`, with the file it stands for and its criterion less that of the model of the kept
    term."""
    by = {it["model"]: it for it in iterations}
    fitted = {k["term"]: k["file"] for k in kept if "held_at" not in k}
    out = []
    for r in refused:
        on = by.get(r.get("on"))
        # `too_few`: its twin on top of the kept term read too few sets
        unread = r["why"].startswith("on its twin the fits with it ended on")
        # a right term refused by the twin behind a wrong one kept first, told to move a bound that
        # a term of the package does not take
        if (
            not (
                unread or r["why"].startswith(("the Bayesian criterion", "the twin does not admit"))
            )
            or on is None
            or not on.get("after")
            or on.get("added") not in fitted
            or r["file"] not in made
        ):
            continue
        # not fitted in the place of the kept term, and said so: two causes can fit alike
        if unread:
            r["not_fitted_in_place"] = {"of": fitted[on["added"]], "term": on["added"]}
            continue
        base = by[on["after"]]
        try:
            developed = develop_one(base["problem"], base["result"], made[r["file"]])
        except (ValueError, IndexError):
            continue
        if not developed["ended"] or developed["at_its_bound"]:
            continue
        less = _criterion(on["problem"], on["result"]) - _criterion(
            developed["_problem"], developed["_fit"], on["problem"]
        )
        r["in_place"] = {
            "of": fitted[on["added"]],
            "term": on["added"],
            "criterion_less": float(less),
        }
        out.append(
            {
                "model": f"{on['model']} with {r['file']} in the place of {fitted[on['added']]}",
                "problem": developed["_problem"],
                "result": developed["_fit"],
                "added": r["term"],
                "after": base["model"],
                "aside": True,
                "tried": [],
                "refused": [],
                "held": base.get("held"),
            }
        )
    return out


def dropped(problem, result, larger, bigger) -> list:
    """The own parameters that moved a curve under the model before a term and move none under the
    model with it: a term that replaces the line and returns a curve of its own drops what it does
    not add again, as a baseline, and the loop kept such a tail 16 bars from its truth, its baseline
    printed with no bar."""
    out = []
    for j, name in enumerate(problem.own):
        if j >= len(larger.own) or larger.own[j] != name:
            continue
        moves = []
        for p, r in ((problem, result), (larger, bigger)):
            own = np.array(r.own[0], dtype=float)
            step = 1e-3 * (abs(own[j]) + 1.0)
            up = own.copy()
            up[j] += step
            base = p.predict(0, r.shared, own)
            moves.append(
                bool(
                    np.any(
                        np.abs(p.predict(0, r.shared, up) - base)
                        > 1e-9 * (np.max(np.abs(base)) + 1e-300)
                    )
                )
            )
        if moves[0] and not moves[1]:
            out.append(name)
    return out


def _run(
    folder,
    n: int = 10,
    sets: int = 30,
    report: bool = True,
    max_seconds: float | None = None,
    dictionary: bool = False,
) -> dict:
    """The loop on a folder, up to `n` term files. Returns what was kept, what was refused, the file
    to write next, and the output of best.py. Fewer than 30 synthetic sets are refused: the notebook
    asks that many of a twin."""
    if sets < 30:
        raise ValueError(
            "the twin of each model needs 30 synthetic sets at least, so that its "
            f"coverage and its bias can be read: {sets} were asked"
        )
    folder = Path(folder)
    # refused before anything is written into the folder: a run on --help made a folder of that name
    if not (folder / "description.toml").is_file():
        raise ValueError(
            f"{folder} holds no description.toml: `python -m twinfit init {folder}` "
            f"writes one to fill, and `python -m twinfit example nmr {folder}` a worked "
            "one"
        )
    # run() moved the last one aside: each run remakes the analysis from the files of the folder
    out_dir = folder / "loop"
    out_dir.mkdir(parents=True)
    began = time.time()
    global _STATUS
    # what the run is doing, after each of its steps, for whoever waits on it
    _STATUS = (out_dir / "STATUS.json", began)

    from .reuse import Reuse, code_of

    reuse = Reuse(folder)  # what the runs before computed from the same files, read back
    code = code_of(folder)

    # a run stops at its budget only once it has computed a step anew, so the next run reads it back
    # and goes further
    def budget(step: str) -> None:
        if max_seconds is not None and time.time() - began > max_seconds and reuse.computed:
            raise ValueError(
                f"the run stopped at its budget of {max_seconds:g} seconds, {step}, after "
                f"{time.time() - began:.0f}: a larger `--max-seconds`, fewer term files or "
                "fewer sets end it"
            )

    book = Notebook(out_dir / "notebook")
    d, problem, centre, source = initial(folder, with_module=True)
    terms = list_of_terms(d, source)  # the researcher's, empty by default
    ansatz = d.addenda.get("ansatz") or {}
    if not d.addenda.get("model"):  # the description alone
        _say(
            "the description names no model, so a generic one is fitted, one peak or dip with a "
            "height, a center and a baseline for each curve. Write the model of your curves in "
            "model.py and name it under [addenda]"
        )
    # every term file read before the first fit: a reason of two words refused after three models
    # were fitted
    for k in range(1, n + 1):
        early = folder / "terms" / f"{k:02d}.py"
        if not early.is_file():
            break
        m_early = _module(early, f"early_{k:02d}", getattr(source, "HELD", None), source)
        term_file(early, m_early)
        try:
            m_early.term.wrap(problem.model, problem, len(problem.shared))
        except ValueError as err:  # a setting that the records do not carry, said after "is fitted"
            if "carry no setting" in str(err):
                raise ValueError(f"{early.name}: {err}") from None
        except Exception:
            # a term that reads what a kept term adds is wrapped on that model only, later
            pass
    # the values that the model file holds, which an ansatz sets
    values = getattr(source, "HELD", None)
    for name, a in ansatz.items():
        if values is not None and name in values:
            values[name] = float(a["value"])
    # an ansatz that would put no bar is refused before the first fit
    held_of(ansatz, problem, values)
    try:
        result = searched(problem)
    except KeyError as err:
        # the model reads a setting by another name: the refusal gave the key alone
        raise ValueError(
            f"the model reads {err} from the settings of a curve, `design`, and the "
            "settings that the description gives are "
            f"{', '.join(problem.records[0].design) or 'none'}"
        ) from None
    except ValueError as err:
        # the message pointed at the start of the shared parameter alone, and the fault was in
        # start_own
        if "moves no curve" in str(err):
            one = (
                [
                    key
                    for key in problem.records[0].design
                    if len({str(r.design.get(key)) for r in problem.records}) == 1
                    and len(problem.records) > 1
                ]
                if problem.records
                else []
            )
            raise ValueError(
                f"{err}, and at start_own: a curve started away from its peak or its dip, or "
                "at no height, is moved by no shared parameter. A start far from the value "
                "that the records ask moves no curve either, as a width started at 1.0 for "
                "a line 0.016 wide: give START_SHARED the scale of the curves"
                + (
                    ". A parameter that multiplies a setting minus a value that every curve "
                    f"takes moves no curve: {', '.join(one)} takes one value over all the curves"
                    if one
                    else ""
                )
                # a shift per bar on one curve, whose pressure less 1 was 0
                + (
                    ". A parameter that multiplies a setting minus its one value moves no curve "
                    "where there is one curve alone"
                    if len(problem.records) == 1
                    else ""
                )
            ) from None
        raise
    if not result.converged:
        raise ValueError(
            f"the fit of the initial model did not end in {AGAIN + 1} searches of "
            f"{SEARCH} steps at most"
            + (
                f", the last of which stopped after {result.iterations} "
                f"step{'s' * (result.iterations != 1)}, where no step lowered its chi square "
                "any more"
                if result.iterations < SEARCH
                else ""
            )
            + f", its chi square {result.chi2 / max(result.dof, 1):.4g} for each degree of "
            "freedom: look at its starts and its bounds before the loop"
            + far_from_zero(problem)
            + why_no_end(problem)
        )
    problem, result = noise_settled(d, problem, result, source)
    rung = "model 0"
    _say(
        f"model 0: fit of the first model, {sets} simulated data sets and the statistics of the "
        "residuals"
    )
    _rung(
        book,
        rung,
        "the initial model of the description, from its addenda",
        problem,
        result,
        d,
        sets,
        out_dir,
        0,
        centre,
        report,
        held_of(ansatz, problem, values),
        reuse=reuse,
        code=code,
        terms=terms,
        dictionary=dictionary,
    )
    budget(f"after {rung}")
    iterations = [
        {
            "model": rung,
            "problem": problem,
            "result": result,
            "added": problem.name,
            "tried": [],
            "refused": [],
            "held": held_of(ansatz, problem, values),
            "formula": equation_of(source),
            # each letter of EQUATION with its meaning, which the visual log writes under it
            "letters": {
                str(k): str(v) for k, v in (getattr(source, "LETTERS", None) or {}).items()
            },
        }
    ]
    write_equations(out_dir, iterations)
    kept, refused, nxt, holding, made = [], [], None, {}, {}
    for i in range(1, n + 1):
        path = folder / "terms" / f"{i:02d}.py"
        if not path.is_file():
            nxt = str(path.relative_to(folder))
            break
        budget(f"before {path.name}")
        # the term files read so far make every model from here
        code = code_of(folder, *(folder / "terms" / f"{j:02d}.py" for j in range(1, i + 1)))
        m = _module(path, f"term_{i:02d}", values, source)
        term_file(path, m)
        term = m.term
        made[path.name] = term
        iterations[-1]["tried"].append(term.name)
        built = builds_on(term, problem, refused)
        if built:
            refused.append(
                {"term": term.name, "file": path.name, "why": built, "parameter": term.parameter}
            )
            iterations[-1]["refused"].append({"term": term.name, "why": built})
            continue
        if getattr(m, "hold", False):  # a term that stands on theory is held at it, not fitted
            # the fits at the centre of the theory and one bar either side
            told = carried(problem, result, term)
            larger, bigger, entry = held_term(problem, result, term)
            larger, bigger = with_its_correlation(d, larger, bigger)
            if not (told["ended"] and bigger.converged):
                refused.append(
                    {
                        "term": term.name,
                        "file": path.name,
                        "why": "the fit with it held at the centre that the theory gives, or one bar from "
                        "it, did not end",
                    }
                )
                iterations[-1]["refused"].append({"term": term.name, "why": refused[-1]["why"]})
                continue
            stamp = f"{term.name} held on the twin of {rung}"
            book.stamp(
                stamp,
                f"Synthetic sets drawn with {term.name} at sizes from its theory, its centre "
                "and its bar, and fitted with it held at the centre, give back the other "
                "values.",
                rung,
            )
            twin = reuse(
                "the twin of a held term",
                lambda: held_on_the_twin(
                    problem,
                    result,
                    told,
                    sets=sets,
                    max_iter=STEPS,
                    table_of=None,
                    workers=how_many(None, sets),
                ),
                code,
                problem,
                result,
                told,
                sets,
                report,
            )
            budget(f"after the twin of {path.name}")
            # not read in a count, as for a fitted term
            twin.setdefault("share_of_sets_in_which_something_is_seen", None)
            if twin["read"] < MIN_SETS:
                book.note(stamp, too_few(twin))
                refused.append({"term": term.name, "file": path.name, "why": too_few(twin)})
                iterations[-1]["refused"].append({"term": term.name, "why": too_few(twin)})
                continue
            book.step("candidate on the twin", rung, dict(twin, term_file=path.name), stamp=stamp)
            book.grade(
                stamp,
                holds=twin["read"] >= 2,
                what_came=f"{twin['read']} of {twin['sets']} sets ended",
            )
            holding.update(entry)
            book.choose(rung, term.name, "held", by=str(m.why))
            problem, result = larger, bigger
            before, rung = rung, f"model {len(iterations)}"
            now = held_of(ansatz, problem, values) | held_terms(holding, problem)
            _rung(
                book,
                rung,
                str(m.why),
                problem,
                result,
                d,
                sets,
                out_dir,
                len(iterations),
                centre,
                report,
                now,
                [k["term"] for k in kept] + [term.name],
                refused,
                reuse=reuse,
                code=code,
                terms=terms,
                dictionary=dictionary,
            )
            budget(f"after {rung}")
            iterations.append(
                {
                    "model": rung,
                    "problem": problem,
                    "result": result,
                    "added": term.name,
                    "after": before,
                    "tried": [],
                    "refused": [],
                    "held": now,
                    "formula": term.formula,
                    "parameter": term.parameter,
                    "file": path.name,
                }
            )
            write_equations(out_dir, iterations)
            kept.append(
                {
                    "term": term.name,
                    "file": path.name,
                    "model": rung,
                    "held_at": entry[term.parameter][0],
                    "bar_of_the_theory": entry[term.parameter][1],
                    "why": str(m.why),
                }
            )
            continue
        _say(
            f'{path.name}: fit with "{term.name.replace(" changes along ", " changes with ")}" and '
            f"{sets} simulated data sets"
        )
        try:
            developed = develop_one(problem, result, term)
        except (ValueError, IndexError) as err:
            # REFUSED: record '': a value or an abscissa is not a number, with no file named, and a
            # trace of the code for own[k] out of range
            raise _named(path, err) from None
        why_not, hair, fall = None, False, None
        if not developed["ended"] or developed["at_its_bound"]:
            # the value, its start and the bounds: a width refused so at its bound gave none of
            # them, and a researcher read the source to find that its setting was taken raw
            got = developed.get("parameter") or {}
            said = (
                f", {got['name']} at {got['value']:.4g} from its start at "
                f"{got['started_at']:.4g}, its bounds {term.lower:.4g} and {term.upper:.4g}"
                if "value" in got
                else ""
            )
            why_not = (
                developed.get("why_not")
                or f"its fit ended at the bound of its own parameter{said}, where the term is "
                "absent or as large as it may be"
            )
            # a term that replaces the line, after a kept term, was sent to its starts and its
            # bounds
            if "moves no curve" in why_not and kept:
                why_not += (
                    ". A term that replaces the line and calls no `model` drops the terms kept "
                    "before it, whose parameters then move no curve: such a term goes first, as "
                    "01.py, in a copy without the files before it"
                )
            # a tail of 1/t started at 0, refused with no word of its start
            if "does not give a number at the start" in why_not:
                why_not += (
                    ". The start of the term, or one of the model, gives a value that is not a "
                    "number: start a parameter that the curve divides by away from zero, and "
                    "compute the wrap on the curves alone, with the starts of the model, before "
                    "the loop"
                )
            # a shift of the line along the power, on a model whose place is own to each curve, was
            # refused for its steps and not for its cause
            if "no step lowered" in why_not:
                why_not += (
                    ". A term that moves the curves as an own parameter of each curve already "
                    "moves them gives its search no step: read whether one holds the same "
                    "freedom, and write it in `model.py` in its place"
                )
        else:
            stamp = f"{term.name} on the twin of {rung}"
            book.stamp(
                stamp,
                f"Synthetic sets drawn from the model with {term.name} at its fitted size "
                "give back that size within its bar, and the working model is moved by it.",
                rung,
            )
            try:
                # the twin of a term on every core: one of 30 sets can take an hour on one core
                twin = reuse(
                    "the twin of a term",
                    lambda: on_the_twin(
                        problem,
                        result,
                        developed,
                        sets=sets,
                        max_iter=STEPS,
                        table_of=None,
                        workers=how_many(None, sets),
                    ),
                    code,
                    problem,
                    result,
                    developed,
                    sets,
                    report,
                )
            except ValueError as err:
                # the value that is not a number met where the twin drew its sets
                raise _named(path, err) from None
            # not read in a count, where no table of candidates is made on its sets
            twin.setdefault("share_of_sets_in_which_something_is_seen", None)
            # the notebook refuses a candidate read on fewer, and the loop stopped there with a
            # trace of the code
            if twin["read"] < MIN_SETS:
                book.note(stamp, too_few(twin))
                # the model it was tried on: `in_place` names the comparison that was not made
                refused.append(
                    {"term": term.name, "file": path.name, "why": too_few(twin), "on": rung}
                )
                iterations[-1]["refused"].append({"term": term.name, "why": too_few(twin)})
                continue
            book.step("candidate on the twin", rung, dict(twin, term_file=path.name), stamp=stamp)
            back = twin.get("what_the_whole_procedure_returns", {}).get(term.parameter, {})
            book.grade(
                stamp,
                holds=bool(back) and abs(back.get("bias_in_scatters", 99.0)) < 1.0,
                what_came=f"its size comes back {back.get('bias_in_scatters', float('nan')):.2f} "
                "scatters from what was put in",
            )
            larger, bigger = with_its_correlation(d, developed["_problem"], developed["_fit"])
            developed.update(_problem=larger, _fit=bigger)
            gain = _gain(problem, result, larger, bigger)
            adm = reuse(
                "the twin of a larger model",
                lambda: admission(larger, bigger, sets=sets, start="fit"),
                code,
                larger,
                bigger,
                sets,
            )
            budget(f"after the twin of {path.name}")
            lost = dropped(problem, result, larger, bigger)
            if lost:
                why_not = (
                    f"with it, the curve reads no {', '.join(lost)}, which the model before it "
                    "read: a term that returns a curve of its own and does not call `model` "
                    "drops what it does not add again, so add it to the curve that its wrap "
                    "returns, as `+ own[k]` for a baseline, section 11 of the tutorial"
                )
            elif gain <= TIED and not getattr(m, "keep", False):
                # a term of solid physical ground passes the criterion, keep = True in its file
                # the opening, "the Bayesian criterion", is what toy/chosen.py reads
                moved = f"rises by {-gain:.2f}" if gain < 0 else f"falls by only {gain:.2f}"
                why_not = (
                    f"the Bayesian criterion {moved} with it, where it must fall by more than "
                    f"{TIED:g}: these records do not tell the model with it from the model "
                    "without it. A term of solid physical ground is better kept whatever the "
                    "criterion says: write keep = True in its file"
                )
            elif not adm["admitted"]:
                why_not = "the twin does not admit the fit of the model with it: " + "; ".join(
                    adm.get("why_not", []) + adm["failed"] or [adm["rule"]]
                )
                # what the records say of the model that the twin alone refused, which best.md names
                hair, fall = by_a_hair(adm), float(gain)
                got = developed.get("parameter") or {}
                # a refusal with no size and no fall, so that nothing said whether 60 minutes at 100
                # sets were worth it
                why_not += f". With it the Bayesian criterion falls by {gain:.1f}" + (
                    f", and {got['name']} is fitted at {' ± '.join(_pm(got['value'], got['bar']))}"
                    if math.isfinite(got.get("bar", math.nan)) and "name" in got
                    else ""
                )
                # a right term refused at 100 sets alone by 0.005 of coverage, and the command said
                # write the next term
                if hair:
                    why_not += (
                        ". Each statistic that fails misses its band by less than its own standard "
                        f"error on these {sets} sets, so the refusal is a draw of the twin as much "
                        "as a verdict on the term: "
                        # the statistic that failed, with its value and its band
                        "run the loop again on another number of sets, 200 or 500, before the term "
                        "is set aside"
                    )
                table_before = out_dir / f"model_{len(iterations) - 1}.json"
                # a slope refused at 100 sets alone, while the model without it missed the same
                # bands
                if (
                    table_before.is_file()
                    and not json.loads(table_before.read_text())["admitted_on_the_twin"]
                ):
                    why_not += (
                        ". The model without it is not admitted by its twin either, so this refusal "
                        "does not choose between the two, while the Bayesian criterion falls by "
                        f"{gain:.1f} with it. A bias read on {sets} sets has a standard error of "
                        f"{1.0 / math.sqrt(sets):.2g} of a spread, and a band missed by less than "
                        "that can be met at another number of sets: read both models on 200 sets, "
                        "and quote neither before its twin admits it"
                    )
                # a true step refused at 30 sets and kept at 50, 70 and 100, with no word
                if sets < 100:
                    why_not += (
                        f". Read on {sets} sets, a refusal by the twin can turn on more: `--sets "
                        "100` reads it again before the term is set aside"
                    )
        if why_not is not None:
            refused.append(
                {
                    "term": term.name,
                    "file": path.name,
                    "why": why_not,
                    "parameter": term.parameter,
                    "by_a_hair": hair,
                    "on": rung,
                }
                | ({"criterion_falls": fall} if fall is not None else {})
                | (
                    {"size": developed["parameter"]["value"], "bar": developed["parameter"]["bar"]}
                    # what the records say of its size
                    if developed.get("ended")
                    and not developed.get("at_its_bound")
                    and math.isfinite(developed.get("parameter", {}).get("bar", math.nan))
                    else {}
                )
            )
            # into best.json: the gallery said "refused" of a term refused by a hair on 30 sets and
            # kept on 100
            iterations[-1]["refused"].append({"term": term.name, "why": why_not, "by_a_hair": hair})
            continue
        book.choose(rung, term.name, "fitted", by=str(m.why))
        report_before = out_dir / f"model_{len(iterations) - 1}.json"
        # a cosine that the report put within its twin, kept with no word
        asked = (
            any(
                a["beyond_the_twin"]
                for a in json.loads(report_before.read_text())["where"]["answers"]
            )
            if report and report_before.is_file()
            else None
        )
        problem, result = developed["_problem"], developed["_fit"]
        before, rung = rung, f"model {len(iterations)}"
        now = held_of(ansatz, problem, values) | held_terms(holding, problem)
        _rung(
            book,
            rung,
            str(m.why),
            problem,
            result,
            d,
            sets,
            out_dir,
            len(iterations),
            centre,
            report,
            now,
            [k["term"] for k in kept] + [term.name],
            refused,
            reuse=reuse,
            code=code,
            terms=terms,
            dictionary=dictionary,
        )
        budget(f"after {rung}")
        iterations.append(
            {
                "model": rung,
                "problem": problem,
                "result": result,
                "added": term.name,
                "after": before,
                "tried": [],
                "refused": [],
                "held": now,
                "formula": term.formula,
                "parameter": problem.shared[-1],
                "file": path.name,
            }
        )
        write_equations(out_dir, iterations)
        kept.append(
            {
                "term": term.name,
                "file": path.name,
                "model": rung,
                "parameter": term.parameter,
                "why": str(m.why),
                "asked": asked,
            }
            # kept by keep = True alone, the criterion against it
            | ({"by_its_ground": True, "criterion_falls": float(gain)} if gain <= TIED else {})
        )
    try:
        # a term held at its theory, or kept by its ground, stays in the model: the best was once
        # chosen among models that lacked it
        held_models = {k["model"] for k in kept if "held_at" in k or k.get("by_its_ground")}
        first = max((i for i, it in enumerate(iterations) if it["model"] in held_models), default=0)
        budget("before best.md")
        _say(
            f"final model: uncertainties of the parameters from {max(sets, 30)} simulated data sets"
        )
        swapped = [
            s
            for s in in_place(iterations, refused, made, kept)
            if s["after"] in {it["model"] for it in iterations[first:]}
        ]
        window, tried_on = (
            {it["model"] for it in iterations[first:]},
            {it["model"]: it.get("after") for it in iterations},
        )
        # a comparison that was not made is said only where one that was made would stand in the
        # page: inside its window
        for r in refused:
            if r.get("not_fitted_in_place") and tried_on.get(r.get("on")) not in window:
                del r["not_fitted_in_place"]
        output = reuse(
            "the best model",
            lambda: best(
                iterations[first:] + swapped,
                sets=max(sets, 30),
                start="fit",
                workers=how_many(None, max(sets, 30)),
                centre=centre,
            ),
            # each held value carries its bar of theory: the fit made again at the value
            # less and more one bar
            code,
            [
                (
                    it["model"],
                    it["problem"],
                    it["result"],
                    it.get("held"),
                    it.get("added"),
                    it.get("after"),
                    it.get("aside"),
                )
                for it in iterations[first:] + swapped
            ],
            max(sets, 30),
        )
        by, at, chain = {it["model"]: it for it in iterations}, iterations[first].get("after"), []
        # the terms of the models before the held one: "Its terms" named the held term alone
        while at:
            chain.insert(0, by[at]["added"])
            at = by[at].get("after")
        output["terms"] = chain + output["terms"]
        output["tried_and_refused"] = [
            dict(r, iteration=it["model"]) for it in iterations[:first] for r in it["refused"]
        ] + output["tried_and_refused"]
        output["before"] = [
            {
                "model": it["model"],
                "added": it.get("added"),
                "after": it.get("after"),
                "chi_square": float(it["result"].chi2),
                "fitted_parameters": int(it["problem"].samples - it["result"].dof),
                # best.md's table began at the held or kept term without a word
                "criterion": _criterion(it["problem"], it["result"], iterations[-1]["problem"]),
                "ended": bool(it["result"].converged),
                "before": iterations[first].get("added"),
            }
            for it in iterations[:first]
        ]
    finally:
        for name, a in ansatz.items():
            if values is not None and name in values:
                values[name] = float(a["value"])
    chosen = next(it for it in iterations if it["model"] == output["best"])
    chosen_problem, chosen_result = chosen["problem"], chosen["result"]
    plain = {k: v for k, v in output.items() if k != "iterations"} | {
        "iterations": output["iterations"]
    }
    noise = noise_said(chosen_problem, chosen_result)
    plain["noise"] = noise
    plain["own_parameters"] = [
        {
            "record": rec.name,
            "settings": dict(rec.design),
            **{name: {"value": v, "bar_of_the_fit": b} for name, (v, b) in row.items()},
        }
        # each curve's own values, as the time of each eclipse
        for rec, row in zip(chosen_problem.records, own_bars(chosen_problem, chosen_result))
    ]
    plain["own_trends"] = own_trends(plain["own_parameters"])
    lo, hi = (
        min(float(np.min(r.x)) for r in chosen_problem.records),
        max(float(np.max(r.x)) for r in chosen_problem.records),
    )
    plain["level_unit"] = (0.5 * (lo + hi), 0.5 * (hi - lo) or 1.0)  # as mechanisms.level takes it
    plain["per_unit"] = per_unit(chosen_problem, chosen_result)
    plain["abscissa_offset"] = d.offset
    plain["places"] = places(chosen_problem, chosen_result)
    plain["abscissa_unit"] = d.abscissa[1]
    plain["setup"] = d.setup  # the instruments and settings that the description gives
    plain["generic"] = not d.addenda.get("model")
    plain["order"] = d.order
    plain["chi_square_per_degree"] = float(chosen_result.chi2) / max(int(chosen_result.dof), 1)
    held = sorted(
        {name for c in output["parameters"].values() for name in c["bar_of_theory"]["of_each"]}
    )
    plain["held_that_moves_nothing"] = [
        name
        for name in held
        if all(not c["bar_of_theory"]["of_each"].get(name) for c in output["parameters"].values())
    ]
    last = (
        json.loads((out_dir / f"model_{len(iterations) - 1}.json").read_text()) if report else None
    )
    quiet = bool(last) and asks_no_term(last["where"]["answers"])
    leads = noise_leads(last["where"]["answers"]) if last else None
    past = (
        [
            a
            for a in last["where"]["answers"]
            if a["beyond_the_twin"] and a["question"] in ACTIONABLE
        ]
        if last
        else []
    )
    weak = len(past) == 1 and past[0]["excess"] < 1.5 * last["where"]["largest_excess_on_the_twin"]
    # "these values are quoted with that said" over lines that each said not yet to be quoted
    # one answer just past its line: the guide stops there, and the command said write the next file
    plain["quoted_with_that_said"] = with_caution(weak, sets, leads)
    first_past = (
        None
        if quiet or not last
        else next(
            (
                f"{a['question']}: {a['answer']}"
                for a in sorted(last["where"]["answers"], key=lambda a: -a["excess"])
                if a["beyond_the_twin"] and a["question"] in ACTIONABLE
            ),
            None,
        )
    )
    lacks = (
        f"the last report leads with {leads}, which the noise of the samples must "
        "hold before this value is read"
        if leads
        else (
            f"the last report has one answer just past its line, {first_past}, as a "
            "model that lacks nothing shows on some of its synthetic sets: `--sets 100` "
            "reads it again before these values are quoted"
            if sets < 100
            else f"the last report has one answer just past its line on {sets} sets, "
            f"{first_past}, as a model that lacks nothing shows on some of its synthetic "
            "sets: `--sets 500` is the check that may follow, and where it stays past "
            "there, the model may lack a term, which its proposals name"
            if sets < 500
            else f"the last report has one answer just past its line on {sets} sets, "
            f"{first_past}, which a model that lacks nothing shows on few of them: the "
            "model may lack a term, which its proposals name"
        )
        if weak and first_past
        # the command said the loop stops and best.md said write the next file and quote
        # nothing
        else f"the last report still has an answer beyond its twin, {first_past}, so the "
        "model may lack a term, and a term kept in its place can move this value"
        if first_past
        else None
    )
    plain["one_answer_just_past"] = weak
    plain["consistent_with_zero"] = [
        {
            "term": k["term"],
            "file": k["file"],
            "size": [
                output["parameters"][k["parameter"]]["value"],
                output["parameters"][k["parameter"]]["bar_of_the_fit"],
            ],
        }
        for k in small_kept(kept, output)
    ]
    plain["no_term_worth"] = no_term_worth(last, kept, refused)
    # a noise of the root of the counts of the records, read beyond the twin by three families, and
    # the command said the records ask for no more
    plain["seen_by_beyond"] = seen_by_beyond(last["where"]["answers"] if last else [])
    plain["noise_leads"], plain["the_last_report_asks"] = leads, lacks
    from .summary import without_a_place

    # what no part, shape or setting of the last report describes. The path does not end there
    plain["without_a_place"] = other = without_a_place(last) if last else None
    asks = bool(other and not other["slight"])
    stop = stop_sentence(
        leads,
        weak,
        plain["no_term_worth"],
        quiet and not asks,
        f"terms/{len(iterations):02d}.py",
        sets,
    )
    # the brief of the last model says of the end of the path what best.md and the console say
    if report and stop:
        agree_brief(out_dir / f"brief_{len(iterations) - 1}.md", stop)
    # where the description takes the noise: the command named the differences of neighbouring
    # samples beside a noise given as a value
    plain["noise_from"] = d.noise.get("from")
    # a column of the root of the observed counts raised families of statistics to hundreds beyond
    # the twin while the check of the noise passed
    plain["noise_from_a_column"] = d.noise.get("from") == "column"
    # files after the first number missing, which the loop does not read
    hidden = sorted(
        p.name for p in (folder / "terms").glob("[0-9][0-9].py") if nxt and p.name > Path(nxt).name
    )
    # files past --n, which the loop left in silence
    beyond = sorted(
        p.name for p in (folder / "terms").glob("[0-9][0-9].py") if not nxt and int(p.stem) > n
    )
    # said by the command alone, and best.md held no word of it
    plain["not_read"] = (
        [
            f"{', '.join(hidden)}, since {Path(nxt).name} is missing and the loop reads "
            "the term files in their order up to the first that is"
        ]
        if hidden
        else []
    ) + ([f"{', '.join(beyond)}, since --n {n} reads {n} term files"] if beyond else [])
    # the table of the best model, whose twin its report reads
    best_table = out_dir / f"{str(output['best']).replace(' ', '_')}.json"
    by_its_report = (
        best_table.is_file()
        and json.loads(best_table.read_text()).get("admitted_on_the_twin") is False
    )
    # a bar quoted where the report of the same model said that its twin does not admit the fit
    if by_its_report or output.get("admitted_on_the_twin") is False:
        output["parameters"] = {
            name: dict(
                c,
                admitted_on_the_twin=False,
                refused_by="its report" if by_its_report else "this page",
            )
            for name, c in output["parameters"].items()
        }
    # a verdict that a program reads, where it parsed the prose of best.md
    plain["quotable"] = {
        name: not not_quoted(
            dict(c, sets=max(sets, 30)),
            noise["right"],
            None if plain["quoted_with_that_said"] else lacks,
        )
        for name, c in output["parameters"].items()
    }
    (out_dir / "best.json").write_text(json.dumps(plain, indent=1, default=float) + "\n")
    from .details import best_page, counted_from
    from .steps import settings_in

    units = settings_in(Path(folder) / "description.toml")[1]
    page = best_page(output, noise, plain, refused, nxt, max(sets, 30), kept, quiet, out_dir, units)
    page = counted_from(page, chosen_problem)
    # the search of the literature that [literature] asks, physics beside the data
    if (Path(folder) / "literature.md").is_file():
        page += (
            "\n## Literature\n\n`literature.md` lists the terms that were found in the literature, with "
            "their sizes and references. Add one as a term file with its reference in `why`.\n"
        )
    (out_dir / "best.md").write_text(no_exponent(page))
    if report and best_table.is_file():
        # the result on one page. A figure that cannot be drawn does not lose the run
        try:
            from .summary import write as write_summary

            write_summary(
                out_dir,
                chosen_problem,
                chosen_result,
                json.loads(best_table.read_text()),
                plain,
                tomllib.loads((Path(folder) / "description.toml").read_text(encoding="utf-8")),
            )
        except Exception as err:  # noqa: BLE001
            _say(f"report.md was not written: {type(err).__name__}, {err}")
    misnamed = sorted(
        p.name
        for p in (folder / "terms").glob("*.py")
        if not (len(p.stem) == 2 and p.stem.isdigit())
    )
    reuse.prune()  # a whole run: what the files of the folder no longer make goes
    return {
        "steps_read_back": reuse.read,
        "steps_computed": reuse.computed,
        "kept": kept,
        "refused": refused,
        "write_next": nxt,
        "best": output["best"],
        "terms": output["terms"],
        "output": output,
        "noise": noise,
        "notebook": str(book.folder),
        "noise_from": plain["noise_from"],
        "not_read": hidden,
        "not_read_past_n": beyond,
        "n": n,
        "nothing_beyond_the_twin": quiet,
        "one_answer_just_past": weak,
        "consistent_with_zero": plain["consistent_with_zero"],
        "without_a_place": plain["without_a_place"],
        "misnamed": misnamed,
        "noise_leads": leads,
        "the_last_report_asks": lacks,
        "report": f"model_{len(iterations) - 1}.md",
        "sets": sets,
        "own_trends": plain["own_trends"],
        "seen_by_beyond": plain["seen_by_beyond"],
        "noise_from_a_column": plain["noise_from_a_column"],
        "no_term_worth": plain["no_term_worth"],
        "ties": [
            f"{r['file']} in the place of {r['in_place']['of']}"
            for r in refused
            if r.get("in_place") and abs(r["in_place"]["criterion_less"]) < TIED
        ],
        "better_set_aside": [
            f"{r['file']} in the place of {r['in_place']['of']}"
            for r in refused
            if r.get("in_place") and r["in_place"]["criterion_less"] >= TIED
        ],
        "not_compared": [
            f"{r['file']} in the place of {r['not_fitted_in_place']['of']}"
            for r in refused
            if r.get("not_fitted_in_place")
        ],
    }


def stop_sentence(
    leads: str | None, weak: bool, no_term_worth: bool, quiet: bool, nxt: str, sets: int = 30
) -> str | None:
    """The one sentence of the end of a path, for the brief of the last model, in the order of
    best.md: the noise first, one answer just past its line, no answer left worth a term, nothing
    beyond the twin. None where the path goes on. One answer just past its line is read again on 100
    sets below 100, and on 500 at 100 or more, where the sentence advised `--sets 100` after a run
    of 100."""
    if leads:
        return (
            f"Next: stop, the noise first. The first kind beyond the twin is {leads}, "
            "which a term file cannot hold: a copy of the folder whose noise holds it, "
            "then the loop on the copy."
        )
    if weak and sets < 100:
        return (
            "Next: stop. One answer stands just past its line in the last report, as a "
            "model that lacks nothing shows on some of its synthetic sets: `--sets 100` "
            "reads it again before a term is written."
        )
    if weak and sets < 500:
        # from 100 sets the next step is named
        return (
            "Next: stop. One answer stands just past its line in the last report, read "
            f"on {sets} sets, as a model that lacks nothing shows on some of its "
            "synthetic sets: `--sets 500` is the check that may follow, and where it "
            "stays past there, the model may lack a term, which its proposals name."
        )
    if weak:
        # at 500 sets the sentence sent to 500 sets
        return (
            "Next: stop. One answer stands just past its line in the last report, read "
            f"on {sets} sets, which a model that lacks nothing shows on few of them: the "
            "model may lack a term, which its proposals name, and a term is written "
            "from its physics."
        )
    if no_term_worth:
        return (
            "Next: stop. The last term tried was refused, and no proposal beyond the "
            "twin gains in chi square what a term of one parameter pays to be kept: no "
            "answer left is worth a term. A term that the physics asks for is held at "
            f"its theory, in {nxt} with hold = True."
        )
    if quiet:
        return (
            "Next: stop. No answer of where, what or along stands beyond the twin: the "
            "records ask for no more term. A term that the physics asks for is held at "
            f"its theory, in {nxt} with hold = True."
        )
    return None


def agree_brief(path, sentence: str) -> bool:
    """Writes `sentence` in the place of the line of the brief that begins with Next, and says
    whether it did."""
    path = Path(path)
    if not path.is_file():
        return False
    lines = path.read_text().split("\n")
    at = [k for k, line in enumerate(lines) if line.startswith("Next: ")]
    if not at:
        return False
    lines[at[-1]] = sentence
    path.write_text("\n".join(lines))
    return True


def no_term_worth(last: dict | None, kept: list, refused: list) -> bool:
    """Whether no answer left is worth a term: the last term file tried was refused, and no proposal
    for the model of the last report that stands beyond its twin gains in chi square more than a
    term of one parameter must pay to be kept, TIED and the logarithm of the samples, which the
    degrees of freedom bound from below. The command asked for a next term there, and asked it four
    times where the proposals beyond the twin gained 0.2 and 0.1 and one within it 9.7. A proposal
    of an older report, with no word of its twin, is read as beyond it."""
    if not last or not refused or (kept and kept[-1]["file"] > refused[-1]["file"]):
        return False
    props = (last.get("proposals") or {}).get("for_the_model") or []
    dof = last.get("degrees_of_freedom")
    cost = TIED + (math.log(int(dof) + 1) if dof else 0.0)
    gains = [p.get("gain_in_chi_square") for p in props if p.get("beyond_the_twin", True)]
    return bool(props) and all(g is not None and g < cost for g in gains)


def own_trends(own_rows: list) -> list:
    """Each own value of the model that follows a setting along a line: a constant through its
    values across the curves lies beyond three standard deviations of its chi square, and a line
    through them within them. Each with the slope per unit of the setting and its bar, the chi
    square about the line and the number of curves. A line through the place of each curve, 400 of
    its bars across five powers, was left to the reader as "read them down each column", and the
    report, which reads the shared parameters alone, said that the records ask for no more.
    `own_rows` is the table of best.json: one row a curve, its settings and each own value with its
    bar."""
    out = []
    if len(own_rows) < 3:
        return out
    names = [k for k in own_rows[0] if k not in ("record", "settings")]
    keys = [
        k
        for k, v in (own_rows[0].get("settings") or {}).items()
        if isinstance(v, (int, float)) and not isinstance(v, bool)
    ]
    for name in names:
        v = np.array([float(r[name]["value"]) for r in own_rows])
        s = np.array([float(r[name]["bar_of_the_fit"] or 0.0) for r in own_rows])
        if not np.all(s > 0):
            continue
        w = 1.0 / s**2
        flat = float(np.sum(w * (v - np.sum(w * v) / np.sum(w)) ** 2))
        n = v.size
        if flat <= (n - 1) + 3.0 * math.sqrt(2.0 * (n - 1)):
            continue  # one value for every curve holds
        found = len(out)
        for key in keys:
            z = np.array([float(r["settings"][key]) for r in own_rows])
            if np.ptp(z) == 0.0:
                continue
            A = np.column_stack([np.ones(n), z]) * np.sqrt(w)[:, None]
            coef, *_ = np.linalg.lstsq(A, v * np.sqrt(w), rcond=None)
            chi = float(np.sum(w * (v - coef[0] - coef[1] * z) ** 2))
            if n > 2 and chi <= (n - 2) + 3.0 * math.sqrt(2.0 * (n - 2)):
                cov = np.linalg.inv(A.T @ A)
                out.append(
                    {
                        "own": name,
                        "setting": key,
                        "slope": float(coef[1]),
                        "bar": float(math.sqrt(cov[1, 1])),
                        "chi_square": chi,
                        "degrees_of_freedom": n - 2,
                        "curves": n,
                    }
                )
        # it moves beyond its bars along no line of a setting: a place that stepped 40 bars between
        # two temperatures was not named
        if len(out) == found:
            out.append(
                {
                    "own": name,
                    "setting": None,
                    "chi_square": flat,
                    "degrees_of_freedom": n - 1,
                    "curves": n,
                }
            )
    return out


def per_unit(problem, result) -> list:
    """For each shared parameter that changes along a setting by a term of `along` of power 1, p (1
    + a z), z the setting less its mean over the curves, over its standard deviation with their
    number: p is the value at the mean of the setting, and its growth per unit of the setting is a p
    over that deviation, with the bar that the covariance of the fit gives the two."""
    out = []
    names = list(problem.shared)
    for j, name in enumerate(names):
        if " along " not in name or name.endswith("^2"):
            continue
        p, key = name.rsplit(" along ", 1)
        if p not in names or not all(key in r.design for r in problem.records):
            continue
        i = names.index(p)
        z = np.array([float(r.design[key]) for r in problem.records])
        mean, sd = float(z.mean()), float(z.std())
        if sd == 0.0:
            continue
        a, v = float(result.shared[j]), float(result.shared[i])
        grad = np.array([a / sd, v / sd])  # by p, then by a
        C = np.asarray(result.cov, dtype=float)[np.ix_([i, j], [i, j])]
        var = float(grad @ C @ grad)
        # the terms stacked on its size, each the size of the one before along the same setting: p
        # (1 + a z (1 + b z (1 + ...)))
        chain = [name]
        while f"{chain[-1]} along {key}" in names:
            chain.append(f"{chain[-1]} along {key}")
        where = [i] + [names.index(c) for c in chain]
        values = np.array([float(result.shared[k]) for k in where])
        Cc = np.asarray(result.cov, dtype=float)[np.ix_(where, where)]

        # the parameter at a standardized setting, through the whole chain: the first term alone
        # gave a width at 0 K of 0.711 where the model gave 1.154
        def along(q, zc):
            inner = 1.0
            for size in q[:0:-1]:
                inner = 1.0 + size * zc * inner
            return q[0] * inner

        def value_and_bar(zc):
            steps = 1e-6 * (np.abs(values) + 1e-6)
            g = np.array(
                [
                    (
                        along(values + np.eye(len(values))[k] * steps[k], zc)
                        - along(values - np.eye(len(values))[k] * steps[k], zc)
                    )
                    / (2.0 * steps[k])
                    for k in range(len(values))
                ]
            )
            w = float(g @ Cc @ g)
            return along(values, zc), math.sqrt(w) if w > 0 else None

        # the value at each value of the setting, with the bar that the covariance gives: the two
        # are not independent
        at = []
        for value in sorted(set(z.tolist())):
            at.append((value,) + value_and_bar((value - mean) / sd))
        z0 = (0.0 - mean) / sd
        # the value where the setting is zero, by the line, with the bar of the covariance
        zero = value_and_bar(z0)
        # zero within one span of the values taken, as 0 mW beside 2 to 10, and not 0 K beside 290
        # to 320
        near = z.min() - np.ptp(z) <= 0.0 <= z.max() + np.ptp(z)
        out.append(
            {
                "parameter": p,
                "setting": key,
                "mean": mean,
                "deviation": sd,
                "per_unit": a * v / sd,
                "bar": math.sqrt(var) if var > 0 else None,
                "at": at,
                "at_zero": zero if near else None,
                "chain": chain,
            }
        )
    return out


def numbered(name: str, others: list) -> bool:
    """Whether the name of a kept term holds a number of its own, chosen by hand, once the names of
    the other parameters are taken out of it: "f0 along pressure" was said to hold a chosen number,
    the 0 of f0."""
    rest = name
    for other in sorted(others, key=len, reverse=True):
        if other != name:
            rest = re.sub(rf"(?<!\w){re.escape(other)}(?!\w)", " ", rest)
    return re.search(r"(?<![A-Za-z_])\d", rest) is not None


def places(problem, result) -> list:
    """The shared parameters that are a place: each moves the place of every curve, as the model's
    `centre` reads it, by as much as it moves. The model reads the abscissa less its offset, and a
    researcher copied a resonance at 75.00009 kHz as "f0: 0.00009 ± 0.00017", with the offset in a
    sentence after the list."""
    if problem.centre is None:
        return []
    out = []
    for j, name in enumerate(problem.shared):
        base = np.asarray(result.shared, dtype=float)
        step = 1e-6 * max(abs(float(base[j])), 1.0)
        moved = base.copy()
        moved[j] += step
        try:
            ratios = [
                (
                    problem.centre_of(k, moved, result.own[k])
                    - problem.centre_of(k, base, result.own[k])
                )
                / step
                for k in range(len(problem.records))
            ]
        except Exception:  # a centre that cannot be read at the fit says nothing of a place
            continue
        if ratios and all(abs(r - 1.0) < 1e-4 for r in ratios):
            out.append(name)
    return out


def back_from_offset(c: dict, plain: dict) -> str:
    """A place read less the offset of the abscissa, given again with the offset added back and the
    unit of the abscissa, or nothing where no offset is given or the place has no bar."""
    offset = plain.get("abscissa_offset") or 0.0
    if not offset or c.get("bar_of_the_fit") is None or not math.isfinite(c["bar_of_the_fit"]):
        return ""
    value, bar = _pm(c["value"] + offset, c["bar_of_the_fit"])
    unit = f" {plain['abscissa_unit']}" if plain.get("abscissa_unit") else ""
    return (
        f", that is {value} ± {bar}{unit} with the offset of the abscissa, {offset:g}, added back"
    )


def not_quoted(c: dict, noise_right: bool, lacks: str | None = None) -> list:
    """Why a parameter is not yet to be quoted, from its five parts, or nothing: one place for every
    line of "To quote", since the lines of a growth along a setting gave values with no caution
    where the noise failed its check."""
    if c.get("bar_of_the_fit") is None:
        return [f"it is not told apart from {', '.join(c.get('not_told_apart_from') or [])}"]
    if not math.isfinite(c["bar_of_the_fit"]):
        return [NO_BAR]
    why = []
    if c.get("admitted_on_the_twin") is False:
        why.append(
            "the twin does not admit the fit of this model, as its report says, so its "
            "bars are not to be read: where a statistic misses its band by little, more "
            "sets, `--sets 500`, read it again"
            if c.get("refused_by", "its report") == "its report"
            # the twin of the report and that of this page draw their own sets, and can disagree
            else "the twin of this page does not admit the fit of this model on its own "
            "synthetic sets, where the twin of its report did on its sets: read the "
            "coverage of each parameter below, and run more sets to tell the two apart"
        )
    if not noise_right:
        why.append(
            "the noise fails its check, which a missing term causes as well as a noise stated wrong"
        )
    # a shared width 15 bars from its truth, under a wrong kept term, was given with no word while
    # the last report still asked for a term
    if lacks:
        why.append("the last report asks for more, as the paragraph above says")
    lo, hi = bands(int(c.get("sets", 30)))["coverage"]
    # one rule with the twin: two standard deviations refused at 500 sets a coverage of 0.93 that
    # the band of the twin, 0.92 to 0.98, admitted
    if c["coverage_on_the_twin"] is not None and not lo <= c["coverage_on_the_twin"] <= hi:
        why.append(
            f"its coverage, {c['coverage_on_the_twin']:.2f}, is outside {lo:.3g} to "
            f"{hi:.3g}, the band of the rule of the twin on {int(c.get('sets', 30))} "
            "sets"
        )
    if c["bias_on_the_twin_in_bars"] is not None and abs(c["bias_on_the_twin_in_bars"]) > 1.0:
        why.append(
            f"its bias on the twin is {c['bias_on_the_twin_in_bars']:.2f} bars, and "
            "best.json gives the value less it"
        )
    if c.get("absent_from"):
        why.append(
            f"{', '.join(c['absent_from'])}, which the records do not tell from this "
            "model, has no such parameter, so the records do not say that its term is "
            "there"
        )
    return why


def with_caution(weak: bool, sets: int, leads) -> bool:
    """Whether the values of best.md are quoted with the answer just past its line said beside them:
    one answer just past its line, read on 100 sets or more, where the noise does not lead. The loop
    stops there, and best.md quoted nothing before 500 sets, hours more, so that a researcher who
    followed the rule of stopping ended with no number to write."""
    return bool(weak and sets >= 100 and not leads)


def twin_alone(refused) -> list:
    """The refused terms that the twin alone refused while the Bayesian criterion falls by more than
    TIED with them, fitted on the model before them or in the place of the term kept before them:
    the records prefer the model with such a term."""
    return [
        r
        for r in refused
        if str(r.get("why", "")).startswith("the twin does not admit")
        and max(
            r.get("criterion_falls") or 0.0, (r.get("in_place") or {}).get("criterion_less", 0.0)
        )
        > TIED
    ]


def small_kept(kept: list, output: dict) -> list:
    """The kept terms whose value in the best model is within two bars of none: not those held at
    their theory, and not those kept by their file's keep = True, which the file keeps whatever the
    criterion (best.md told the reader to try the model without the cosine that its file kept)."""
    pars = output["parameters"]
    return [
        k
        for k in kept
        if "held_at" not in k
        and not k.get("by_its_ground")
        and k.get("parameter") in pars
        and pars[k["parameter"]]["bar_of_the_fit"]
        and abs(pars[k["parameter"]]["value"]) < 2.0 * pars[k["parameter"]]["bar_of_the_fit"]
    ]
