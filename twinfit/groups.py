"""The opt-in grouping reading: a covariate that the description marks `group = true` is read even where it takes two
values, a numeric code of two groups of curves, such as two series of recordings. A covariate that is not a number in
every record is not read, a grouping or not, and a code of more than two values is read by the package's own reading,
as a trend along it.

    [covariates.series]
    unit = "none"
    group = true                    read the covariate as a grouping of the curves, even with two values

Left to itself, the report reads a setting only where it takes more than two values, since two values say nothing of a
trend (`twinfit.candidates.covariates_of`). A grouping is read as one: the sum of `twinfit.where.changes` along it is
then the difference of the two groups' means of each place's readings, set against its twin as every other answer.

This module changes no file of the package that the counts of the validation ran, so that their tables, which carry the
digests of those files, stand. It is reached only where a description marks a covariate so, from the command line,
`python -m twinfit loop FOLDER`, and in Python through `reading(names)`, and for that run alone it sets three functions
of the package, `twinfit.where.changes`, `twinfit.candidates._numeric_covariates` and the records of
`twinfit.description.Description`, to the forms below, and the key `group` of a covariate to admitted. Outside it they
are the package's own. The workers of a run are forked from it, `twinfit.pool`, and so read the same forms.
"""
from __future__ import annotations

import dataclasses
import tomllib
from contextlib import contextmanager
from pathlib import Path

import numpy as np

GROUPS = "__groups__"          # the key of a record's design that names the covariates read as groupings, never a number and so no covariate


def marked(folder) -> tuple:
    """The covariates that the description of a project folder marks `group = true`, in its order. Raises where a mark
    is not a boolean."""
    path = Path(folder) / "description.toml"
    if not path.is_file():
        return ()
    covariates = tomllib.loads(path.read_text()).get("covariates") or {}
    names = []
    for name, entry in covariates.items():
        if "group" in (entry or {}):
            if not isinstance(entry["group"], bool):
                raise ValueError(f"the covariate {name!r} has group = {entry['group']!r}: write group = true, to read it as a grouping of the curves even with two values, or leave it out")
            if entry["group"]:
                names.append(name)
    return tuple(names)


def groups_of(problem) -> tuple:
    """The covariates that the records of a problem name as groupings, none by default."""
    return tuple(problem.records[0].design.get(GROUPS, ())) if problem.records else ()


@contextmanager
def reading(names: tuple):
    """For the run inside it, the covariates `names` are read as groupings: the records of a description name them in
    their design, a covariate of two values among them is read as a setting, and `changes` reads along it. Restored on
    leaving, even on an error."""
    from . import candidates, description, where
    names = tuple(names)
    saved = (where.changes, candidates._numeric_covariates, description.Description.records, set(description.KEYS["covariates.*"]))
    own_changes, own_numeric, own_records = saved[:3]

    def records(self) -> list:
        return [dataclasses.replace(r, design={**r.design, GROUPS: names}) for r in own_records(self)]

    def numeric(problem) -> list:
        keys = own_numeric(problem)
        for key in groups_of(problem):
            vals = [rec.design.get(key) for rec in problem.records]
            if key not in keys and all(isinstance(v, (int, float)) and not isinstance(v, bool) for v in vals) and len(set(vals)) == 2:
                keys.append(key)
        return keys

    def changes(problem, result) -> dict:
        out = own_changes(problem, result)
        grouped = [k for k in groups_of(problem) if k in numeric(problem)]
        if not grouped:
            return out
        rows = where.by_position_and_record(problem, result)
        for key in grouped:
            z = np.array([float(rec.design[key]) for rec in problem.records])
            z = z - z.mean()
            if len(set(np.round(z, 12))) != 2 or not np.any(z):          # a grouping of more values the package's own reading has read already
                continue
            z = z / np.sqrt(z @ z)
            for place, pick, side in [(name, pick, "both_sides") for name, pick in where.PLACES] + [("the asymmetry", lambda r: True, "one_side_less_the_other")]:
                trend = [float(np.nansum(z * np.asarray(r[side], dtype=float))) for r in rows if pick(r)]
                if trend:
                    out[("changes along", f"{place} along {key}")] = float(sum(t * t for t in trend))
        return out

    where.changes, candidates._numeric_covariates, description.Description.records = changes, numeric, records
    description.KEYS["covariates.*"] = saved[3] | {"group"}
    try:
        yield names
    finally:
        where.changes, candidates._numeric_covariates, description.Description.records = own_changes, own_numeric, own_records
        description.KEYS["covariates.*"] = saved[3]
