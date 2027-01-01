"""The study of toy/pointing.py repeated on the code of version 1.0.0: the same simulated
realizations, each from its seed, read by the report of this version. `rows/` holds what the report
gave on each, and the rows of the first study, made with version 0.1.3, are in `runs/`. The right
place of a term is the one that the same version finds on the spectra without noise, as in the first
study: `noiseless.json` holds it for 1.0.0, and `toy/pointing.py` for 0.1.3.

    python version-1.0/count.py                      the rates of both, from the stored rows
    python version-1.0/count.py --write              the same, written to version-1.0/rates.json
    python version-1.0/count.py make CASE DRAW       one realization made again from its seed and
                                                     set beside its row, on one core in seconds to a
                                                     minute
    python version-1.0/count.py all FOLDER DRAWS     the whole study on the package beside this
                                                     folder, for another version: the simulations of
                                                     each fit, DRAWS realizations of each case, 400 in
                                                     this study, and the places without noise. With
                                                     the names of cases only these, so that several
                                                     processes can share the work
    python version-1.0/count.py rates FOLDER         the rates of such a folder

A case is named in quotes, as in the table: python version-1.0/count.py make "2 hidden under 1" 7
"""

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
# validation/, which holds toy/ and a link to the package
ROOT = next(p for p in HERE.parents if (p / "toy" / "pointing.py").is_file())
sys.path.insert(0, str(ROOT))

from toy import analysis, fits, model, pointing, power  # noqa: E402

from twinfit import twin, where  # noqa: E402

FIRST = "c8ee17b14c18"  # the digest under which runs/ keeps the rows of the first study
KINDS = (("hidden", "a term left out"), ("own", "a right model, against its own simulations"))


def rows_of(path: Path) -> dict:
    return (
        {r["draw"]: r for r in map(json.loads, path.read_text().splitlines())}
        if path.is_file()
        else {}
    )


def name_of(case: str, own: bool) -> str:
    return ("own_" if own else "") + case.replace(" ", "_").replace(",", "")


def leading(q: dict) -> list:
    """The two first places of a term on the spectra without noise, read along a setting where the
    report reads them so."""
    along = q["first"]["changes along"]
    ranked = (
        [
            a[0].rpartition(" along ")[0]
            for a in q["changes along"]
            if along and a[0].endswith(along[along.index(" along ") :])
        ]
        if along
        else [a[0] for a in q["where"]]
    )
    return ranked[:2]


def given(row: dict) -> set:
    """The places that a report gives: the first one and those that it does not tell from it."""
    return {row["first"].get("where"), *((row.get("tied") or {}).get("where") or [])} - {None}


def share(right: list) -> list:
    """The share of the true ones and its standard error."""
    s = sum(right) / len(right)
    return [round(s, 4), round((s * (1 - s) / len(right)) ** 0.5, 4)]


def placed(rows: list, *places: str) -> list:
    """The share of the rows whose first place, alone or tied, is one of these."""
    return share([bool(given(r) & set(places)) for r in rows])


def as_given(rows: list, place: str) -> dict:
    """What stands behind the rate of `placed`: how often the place is the first of its report and
    how often the only one, how many places the reports give, and how often as many of the four
    places drawn at random would hold it."""
    sizes = [len(given(r)) for r in rows]
    return {
        "the first of the report": share([r["first"].get("where") == place for r in rows]),
        "the only one": share([given(r) == {place} for r in rows]),
        "at random": round(sum(sizes) / (4 * len(rows)), 4),
        "reports with 0, 1, 2, 3 and 4 places": [sizes.count(k) for k in range(5)],
    }


def rates(root: Path = ROOT, home: Path = HERE) -> list:
    """For each case the rates of the two versions on the realizations that both hold. `home`: the
    folder with the rows and the places without noise of the later version."""
    const, config = model.load(root / "toy", root)
    found = json.loads((home / "noiseless.json").read_text())
    # the place of each term on the spectra without noise, by the report of 1.0.0
    without = {q["term"]: q["first"]["where"] for q in found.values()}
    two = {q["term"]: leading(q) for q in found.values()}
    out = []
    for own in (False, True):
        for case in pointing.cases(config):
            now = rows_of(home / "rows" / f"{name_of(case[0], own)}.jsonl")
            before = rows_of(root / "runs" / f"pointing_{name_of(case[0], own)}_{FIRST}.jsonl")
            both = [
                k
                for k in sorted(now)
                if k in before and "failed" not in now[k] and "failed" not in before[k]
            ]
            if both and (case[5] is None or case[5] in without):
                said = {}
                for label, rows in (("0.1.3", before), ("1.0.0", now)):
                    c = pointing.shares([rows[k] for k in both], case[5])
                    said[label] = {
                        q: [round(c[q]["share"], 4), round(c[q]["standard_error"], 4)]
                        for q in ("place", "setting", "something_beyond_the_twin")
                        if q in c
                    }
                    if case[5]:
                        if label == "1.0.0":
                            said[label]["place"] = placed([rows[k] for k in both], without[case[5]])
                            said[label]["the place of the first study"] = placed(
                                [rows[k] for k in both], pointing.EXPECTED[case[5]]["where"]
                            )
                        said[label]["one of the two first places"] = placed(
                            [rows[k] for k in both], *two[case[5]]
                        )
                        said[label]["the places given"] = as_given(
                            [rows[k] for k in both],
                            without[case[5]]
                            if label == "1.0.0"
                            else pointing.EXPECTED[case[5]]["where"],
                        )
                out.append(
                    {
                        "case": case[0],
                        "term": case[5],
                        **(
                            {
                                "right place": {
                                    "0.1.3": pointing.EXPECTED[case[5]]["where"],
                                    "1.0.0": without[case[5]],
                                },
                                "the two first places": two[case[5]],
                            }
                            if case[5]
                            else {}
                        ),
                        "half size": "at 0.5" in case[0],
                        "against its own simulations": own,
                        "realizations": len(both),
                        "failed": sum("failed" in r for r in now.values()),
                        **said,
                    }
                )
    return out


def pooled(found: list, version: str) -> dict:
    """The location over the four terms at their full size, a rate for all the realizations."""
    of = [r for r in found if r["term"] and not r["half size"]]
    n = sum(r["realizations"] for r in of)
    mean = lambda q: sum(r["realizations"] * q(r[version]) for r in of) / n  # noqa: E731
    given = lambda q: lambda r: r["the places given"][q]  # noqa: E731
    out = {
        "realizations": n,
        "among the places given": mean(lambda r: r["place"][0]),
        "the first of the report": mean(lambda r: given("the first of the report")(r)[0]),
        "the only one": mean(lambda r: given("the only one")(r)[0]),
        "at random": mean(given("at random")),
        "reports with 0, 1, 2, 3 and 4 places": [
            sum(
                r[version]["the places given"]["reports with 0, 1, 2, 3 and 4 places"][k]
                for r in of
            )
            for k in range(5)
        ],
    }
    if version == "1.0.0":
        out["among them the place of the first study"] = mean(
            lambda r: r["the place of the first study"][0]
        )
    return {k: round(v, 4) if isinstance(v, float) else v for k, v in out.items()}


def simulations_of(case: tuple, home: Path, const: dict, config: dict) -> list:
    """The statistics of the data sets simulated from the fit of a case, made once for its folder."""
    file = home / "rows" / f"null_{name_of(case[0], False)}.json"
    if not file.is_file():
        _, made, detail, free, sizes, _ = case
        spectra = fits.synthetic(made, const, power.drawn_with(config, sizes), 1)
        problem, result, _ = analysis.at(detail, spectra, const, config, free)
        sets = twin.replicas(problem, result, pointing.SETS, seed=23)
        read = [where._one_set((s, result, 80, analysis.CENTRE)) for s in sets]
        rows = [{"|".join(k): v for k, v in s.items()} for s in read if s is not None]
        file.write_text(json.dumps(rows))
    return [{tuple(k.split("|", 1)): v for k, v in s.items()} for s in json.loads(file.read_text())]


def without_noise(case: tuple, null: list, const: dict, config: dict) -> dict:
    """Where the report of this version finds a term left out of spectra without noise."""
    _, made, detail, free, _, term = case
    spectra = [dict(r, y=r["signal"]) for r in fits.synthetic(made, const, config, 1)]
    problem, result, _ = analysis.at(detail, spectra, const, config, free)
    r = where.where(problem, result, sets=30, null=null, centre=analysis.CENTRE)

    def ranked(question: str) -> list:
        of = [a for a in r["answers"] if a["question"] == question]
        rows = [(a["answer"], round(float(a["excess"]), 3)) for a in of]
        return sorted(rows, key=lambda row: -row[1])

    return {
        "term": term,
        "critical value": round(float(r["largest_excess_on_the_twin"]), 3),
        "first": r["first_of_each_question"],
        "tied": r.get("tied_with_the_first"),
        "where": ranked("where"),
        "changes along": ranked("changes along")[:5],
        "the reference of the first study": pointing.EXPECTED[term]["where"],
    }


def whole(home: Path, draws: int, only: list, root: Path = ROOT) -> None:
    """The study of the location on the package beside this folder: the rows that `home` lacks, and
    the places without noise."""
    const, config = model.load(root / "toy", root)
    (home / "rows").mkdir(parents=True, exist_ok=True)
    for case in pointing.cases(config):
        name, term = case[0], case[5]
        if "at 0.5" in name or (only and name not in only):
            continue
        # a right model is read against its own simulations, as `loop` reads it
        null = simulations_of(case, home, const, config) if term else None
        file = home / "rows" / f"{name_of(name, term is None)}.jsonl"
        have = rows_of(file)
        for draw in range(1, draws + 1):
            if draw not in have:
                row = pointing.one((*case[:5], draw, const, config, null))[2]
                with file.open("a") as out:
                    out.write(json.dumps(dict(row, draw=draw)) + "\n")
        if term:
            places = home / "noiseless.json"
            found = json.loads(places.read_text()) if places.is_file() else {}
            found[name] = without_noise(case, null, const, config)
            places.write_text(json.dumps(found, indent=1) + "\n")
        print(f"{name}: {len(rows_of(file))} realizations", flush=True)


def again(case: str, draw: int, root: Path = ROOT) -> tuple:
    """The row of a realization made again, and the row that is stored."""
    const, config = model.load(root / "toy", root)
    asked = next((c for c in pointing.cases(config) if c[0] == case), None)
    if asked is None:
        raise SystemExit(
            f"no case {case!r}: the cases are "
            + ", ".join(repr(c[0]) for c in pointing.cases(config))
        )
    null = [
        {tuple(k.split("|", 1)): v for k, v in s.items()}
        for s in json.loads((HERE / "rows" / f"null_{name_of(case, False)}.json").read_text())
    ]
    made = pointing.one((*asked[:5], draw, const, config, null))[2]
    kept = {
        k: v
        for k, v in rows_of(HERE / "rows" / f"{name_of(case, False)}.jsonl")[draw].items()
        if k != "draw"
    }
    return json.loads(json.dumps(made)), kept


if __name__ == "__main__":
    if sys.argv[1:2] == ["make"] and len(sys.argv) == 4:
        made, kept = again(sys.argv[2], int(sys.argv[3]))
        for key in sorted(set(made) | set(kept)):
            print(
                f"{key}: {'the same' if made.get(key) == kept.get(key) else 'DIFFERS'}\n  "
                f"made again: {json.dumps(made.get(key))}\n  stored:     "
                f"{json.dumps(kept.get(key))}"
            )
        print("the stored row, field for field" if made == kept else "NOT the stored row")
        sys.exit(0 if made == kept else 1)
    if sys.argv[1:2] == ["all"] and len(sys.argv) >= 4:
        whole(Path(sys.argv[2]), int(sys.argv[3]), sys.argv[4:])
        sys.exit(0)
    of = Path(sys.argv[2]) if sys.argv[1:2] == ["rates"] and len(sys.argv) == 3 else HERE
    if of == HERE and sys.argv[1:] not in ([], ["--write"]):
        print(__doc__)
        sys.exit(1)
    found = rates(home=of)
    for r in found:
        print(
            f"{r['case']}{', against its own simulations' if r['against its own simulations'] else ''}: "
            f"{r['realizations']} realizations"
        )
        for label, version in (("0.1.3", "0.1.3"), ("1.0.0", "1.0.0" if of == HERE else "beside")):
            print(
                f"  version {version}: "
                + ", ".join(
                    f"{q.replace('_', ' ').replace('the twin', 'chance')} {100 * v[0]:.1f} ± "
                    f"{100 * v[1]:.1f}%"
                    for q, v in r[label].items()
                    if q != "the places given"
                )
            )
            if "the places given" in r[label]:
                g = r[label]["the places given"]
                print(
                    f"    the first of the report {100 * g['the first of the report'][0]:.1f}%, the "
                    f"only one {100 * g['the only one'][0]:.1f}%, at random "
                    f"{100 * g['at random']:.1f}%, reports with 0, 1, 2, 3 and 4 places: "
                    f"{g['reports with 0, 1, 2, 3 and 4 places']}"
                )
    if len([r for r in found if r["term"] and not r["half size"]]) == 4:
        for label in ("0.1.3", "1.0.0"):
            print(f"the location over the four terms, version {label}: {pooled(found, label)}")
    if "--write" in sys.argv:
        (HERE / "rates.json").write_text(json.dumps(found, indent=1) + "\n")
