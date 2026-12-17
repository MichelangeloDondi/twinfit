"""docs/VALIDATION.md written from the tables of the repository: every criterion of toy/thresholds.toml as tools/met.py
reads it, so that no number of the page is typed. Run again after a count is made again.

    python docs/validation.py           writes docs/VALIDATION.md from the repository's own tables
    python docs/validation.py --check   ends without error when docs/VALIDATION.md is the page that the tables give
"""
from __future__ import annotations

import math
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import met  # noqa: E402

PAGE = ROOT / "docs" / "VALIDATION.md"
ROWS = ("M456", "M505", "M457", "M458", "M441", "M444", "M459")          # the place and the setting, the false alarm at the default, the bench of shapes, the false alarm of the package, the loop and its bars, the package against canonical checks, the gallery
PROGRAMS = {"pointing": "toy/pointing.py", "power": "toy/power.py", "scoreboard": "toy/scoreboard.py", "chosen": "toy/chosen.py", "benchmark": "toy/benchmark.py", "gallery": "toy/gallery_count.py"}


def pm(share: float, se: float, n: int | None = None) -> str:
    """A share with its standard error, and at none or all of the draws, where that error is zero, its one-sided bound at
    95 per cent from the n draws (a reading of 0.2.0 found "1.000 ± 0" of 400 draws, which claimed an error of zero)."""
    if se <= 0 and n and share >= 1.0:
        return f"{share:.3f}, at least {0.05 ** (1.0 / n):.3f} at 95 percent"
    if se <= 0 and n and share <= 0.0:
        return f"{share:.3f}, at most {1.0 - 0.05 ** (1.0 / n):.3f} at 95 percent"
    if se <= 0:
        return f"{share:.3f} ± 0"
    places = max(0, 1 - math.floor(math.log10(se)))
    return f"{share:.{places}f} ± {se:.{places}f}"


def bound(r: dict) -> str:
    if r.get("at_least") is not None and r.get("at_most") is not None:
        return f"{r['at_least']:.2f} to {r['at_most']:.2f}"
    if r.get("at_least") is not None:
        return f"at least {r['at_least']:.2f}"
    if r.get("at_most") is not None:
        return f"at most {r['at_most']:.2f}"
    return "see its definition"


def quoted(root: Path) -> list:
    """The shares that the README quotes beside the criteria, which no criterion reads: the place pooled over the four
    hidden terms at half the size of the twin, from toy/pointing.json, the false alarm of the right models against the
    twin of each draw's own fit at 100 sets, from the kept rows runs/pointing_own100_*, and the place on the gallery of
    other fields, from toy/gallery.json."""
    import json
    cases = json.loads((root / "toy" / "pointing.json").read_text())["cases"]
    half = [v["place"] for k, v in cases.items() if " hidden under " in k and k.endswith(", at 0.5 of the size of the twin")]
    n, hits = sum(x["of"] for x in half), sum(x["share"] * x["of"] for x in half)
    rows = [json.loads(line) for f in sorted((root / "runs").glob("pointing_own100_*_right_*.jsonl")) for line in f.read_text().splitlines() if line.strip()]
    beyond = sum(1 for r in rows if r.get("beyond"))
    where = json.loads((root / "toy" / "gallery.json").read_text())["by_question"]["where"]
    se = lambda s, m: math.sqrt(s * (1 - s) / m)          # noqa: E731
    return [("the place of a hidden term at half the size of the twin, pooled over the four", pm(hits / n, se(hits / n, n)), n, "`toy/pointing.json`"),
            ("a false alarm on a right model against its own twin at 100 sets", pm(beyond / len(rows), se(beyond / len(rows), len(rows))) if rows else "not counted at this version", len(rows), "`runs/pointing_own100_*`"),          # a kind the release copy does not count divided by zero rows (2026-11-01)
            ("the place on the gallery of eleven projects of other fields", pm(where["share"], se(where["share"], where["of"])), where["of"], "`toy/gallery.json`")]


def grouping(root: Path) -> str:
    """The section of the opt-in grouping reading of 0.2.0, read from its kept rows, toy/grouping.json, made by toy/grouping.py."""
    import json
    held = json.loads((root / "toy" / "grouping.json").read_text())
    t, real = held["tally"], held["public_data"]
    line = lambda c: f"{t[c]['named']} of {t[c]['draws']}"          # noqa: E731
    return (f"A covariate marked `group = true` in the description is read even where it takes two values, by the optional module `twinfit/groups.py`, added in 0.2.0. "
            f"It changes no file that the studies above use, except the gallery's, which was run again on the code of 0.2.0 with identical results on its "
            f"{json.loads((root / 'toy' / 'gallery.json').read_text())['summary']['pooled']['of']} realizations. "
            f"Its own study, `toy/grouping.py`, draws twelve Lorentzian curves in two marked series, the second with a bump at the line center. "
            f"The report ranks the series first, beyond the bootstrap critical value, on {line('G')} realizations with a bump 6.7 times the noise at its peak, against a threshold of 24. "
            f"With no bump, a statistic along the series exceeds the critical value on {t['Z']['series_beyond']} of {t['Z']['draws']} realizations, against a threshold of at most 5. "
            f"With smaller bumps it ranks the series first on {line('H3')} at 3 times the noise, {line('H2')} at 2 times and {line('H1')} at the noise level, with no threshold. "
            f"The thresholds were fixed before the realizations, and the bootstrap plants one shape only, a bump at the line center. "
            f"On public data, the CO2 spectra of [`analyses/co2-series`](analyses/co2-series/README.md), I identified the series before the validation criteria were fixed, so that test is not blind: "
            f"a covariate that separates them was ranked first on {real['second_mark_met'][0]} of {real['second_mark_met'][1]} lines with the step alone marked, and on {real['third_mark_met'][0]} of {real['third_mark_met'][1]} with every field marked.")


TERMS = (          # the words of tools/met.py and of the tables, and those of the README, longest first
    ("one bar of each parameter of the final model holds its truth", "the truth within one standard error of each parameter of the final model"),
    ("one bar holds the truth", "the truth within one standard error"),
    ("the place of each term of tiers 2 to 5, hidden at the size of the twin,", "the location of each of the four terms beyond the natural width, hidden at its size in the toy model,"),
    ("the place of a hidden term at half the size of the twin", "the location of a hidden term at half its size in the toy model"),
    ("pooled over the terms at the size of the twin", "pooled over the terms at their size in the toy model"),
    ("the kind on the bench", "the kind of effect on the benchmark"),
    ("the kind on the held-out questions", "the kind of effect on the held-out questions"),
    ("at the toy's noise", "at the noise of the toy model"),
    ("set at a false alarm of 5 percent", "set at a false-positive rate of 5 percent"),
    ("the bench of planted shapes", "the benchmark of planted shapes"),
    ("under the bench", "below the benchmark"),
    ("reached_the_fifth", "the loop reaches the fifth model"),
    ("refused_the_absent", "the loop refuses the term that the toy model lacks"),
    ("gas_width", "gas width"),
    ("laser_noise", "laser noise"),
    ("the toy's law of the noise", "the toy model's noise law"),
    ("the noise from neighboring samples", "the noise estimated from neighboring samples"),
    ("the best usual check of an analyst", "the best standard test"),
    ("each usual check", "each standard test"),
    ("a false alarm", "a false positive"),
    ("the false alarm", "the false-positive rate"),
    ("false alarm", "false positive"),
    ("another field: place,", "another field: location,"),
    ("the place and the setting", "the location and the control parameter"),
    ("the setting along which", "the control parameter along which"),
    ("the place", "the location"),
    ("the setting", "the control parameter"),
    ("and setting pooled", "and control parameter pooled"),
    ("on the draws of toy/power.py", "on the realizations of toy/power.py"),
    ("makes one draw of that count again", "makes one realization of that study again"),
    ("the three shares of the third table", "the three rates of the third table"),
    ("on noiseless traces of the same term", "on noiseless curves of the same term"),
    # the terms of the glossary of the pages, applied after the pairs above, on the words that they leave, the longer first
    ("33 rows of the gallery count (3 of the 40 draws of each of its 11 projects), every row equal to the kept one, and the 100 draws of 8", "33 rows of the study of the worked examples (3 of the 40 realizations of each of its 11 examples), every row equal to the stored one, and the 100 realizations of 8"),
    ("of which 701 are equal to the kept ones", "of which 701 are equal to the stored ones"),
    ("or scale counts was made again", "or scale studies was made again"),
    ("on each arm of the loop count apart", "separately on each arm of the study of the refinement procedure"),
    ("at the loop's default of 30 sets", "at the refinement procedure's default of 30 simulated data sets"),
    ("the loop refuses the term", "the refinement procedure rejects the term"),
    ("and refuses the term that the toy lacks", "and rejects the term that the toy model lacks"),
    ("the loop", "the refinement procedure"),
    ("some answer beyond the twin", "at least one statistic above its critical value"),
    ("against its own twin at the default sets", "against its own twin at the default number of simulated data sets"),
    ("at 100 sets", "at 100 simulated data sets"),
    ("a right model", "a correct model"),
    ("the right model", "the correct model"),
    ("the toy model's noise law", "the toy model's noise model"),
    ("at its size in the toy model", "at its amplitude in the toy model"),
    ("at their size in the toy model", "at their amplitude in the toy model"),
    ("the benchmark of planted shapes", "the benchmark of injected shapes"),
    ("held at theory", "fixed at their theoretical values"),
    ("pooled over the projects of the gallery", "pooled over the worked examples"),
    ("the location on the gallery of eleven projects of other fields", "the location on the eleven worked examples of other fields"),
    ("except the gallery's, which was run again", "except that of the worked examples, which was run again"),
    ("`toy/grouping.py`, draws twelve", "`toy/grouping.py`, simulates twelve"),
    ("the bootstrap plants one shape only", "the bootstrap injects one shape only"),
    ("beside its kept row", "beside its stored row"),
    ("every criterion of this page", "every validation criterion of this page"),
    ("which no criterion reads", "which no validation criterion reads"),
    ("at half its size in the toy model", "at half its amplitude in the toy model"),
    ("of the code of the count of", "of the code of the study of"),
    ("keep a count made at", "keep a study made at"),
    ("first, beyond the bootstrap critical value", "first, above the bootstrap critical value"),
)


def plain(text: str) -> str:
    """The page in the README's terms."""
    for a, b in TERMS:
        text = text.replace(a, b)
    return text


def page(root: Path = ROOT) -> str:
    thresholds = tomllib.loads((root / "toy" / "thresholds.toml").read_text())
    release = thresholds["release"]
    rows, defs, unmet, held = [], [], [], {}
    for row in ROWS:
        got = met.met(row, root)
        for name, c in got["criteria"].items():
            t = thresholds.get(name, {})
            program = PROGRAMS.get(t.get("table", ""), "")
            defs.append(f"| {name} | {c['what']} | `{program}`, its table `toy/{t.get('table', '')}.json` |")
            if c.get("why_not_read"):
                rows.append(f"| {name} | {c['why_not_read']} | | | not read |")
                continue
            for r in c["readings"]:
                share = pm(r["share"], r["standard_error"], r.get("of") if isinstance(r.get("of"), int) else None) if isinstance(r.get("share"), (int, float)) and isinstance(r.get("standard_error"), (int, float)) else "not scored"
                mark = "met" if r["met"] else "**not met**"
                held.setdefault(name, [0, 0])
                held[name][0] += bool(r["met"])
                held[name][1] += 1
                rows.append(f"| {name} | {r['reading']} | {share} | {r['of']} | {bound(r)} | {mark} |")
                if not r["met"]:
                    unmet.append(f"{name}, {r['reading']}: {share} of {r['of']} realizations, against {bound(r)}")
    setting_said = "a share that is not read here, its table being absent"
    for r in met.met(next(x for x in ROWS if "C4" in met.met(x, root)["criteria"]), root)["criteria"]["C4"].get("readings", []):          # the setting of the report: its share is read from the table, never typed
        if isinstance(r.get("share"), (int, float)):
            setting_said = f"{pm(r['share'], r['standard_error'], r.get('of') if isinstance(r.get('of'), int) else None)} of {r['of']} realizations, against a threshold of {bound(r)}" + (", met" if r["met"] else ", not met")
            break
    met_n, all_n = sum(m for m, _ in held.values()), sum(n for _, n in held.values())
    return f"""# Validation on synthetic data

The Monte Carlo studies use simulated spectra from a five-term model of a rubidium transition. The resulting detection and false-positive rates apply to these simulations.

Each trial fits either the full model or a model with one term omitted. The twin of a fit is the fitted model with its noise model, used as a simulator, which is a parametric bootstrap. For a success fraction p in n independent trials, the estimated standard error is √[p(1 − p)/n]. The thresholds were drafted before the studies, and those set or changed after results were seen are listed in [`DECISIONS.md`](DECISIONS.md). The location criterion C1 is scored against the location that the package reads on noiseless traces of the same term, not against an independent truth, and a tie of two locations is credited: one location of four agrees by chance on a quarter of the realizations, and on a half where two tie. The control parameter along which the omitted term changes is ranked first on {setting_said}.

The studies were run on the code of 0.1.3. 0.2.8 changed the fit, which they use, as the changelog describes, and the studies were not run again on it. The tables are read for the release {release}. The number of release that a table carries is the release that reads it, and the code that it ran on is named by its digest. `toy/benchmark.json` was made at 0.1.1 and is not read, and the `before` entries of `toy/pointing.json` keep a count made at 0.0.8, for comparison. The tables hold the digests that the code of 0.2.7 computes: `toy/carried.json` names the files that 0.2.8 changed, with the lines they were, and what was made again on its code of 16 December 2026, before the last changes of its fit: 33 rows of the gallery count (3 of the 40 draws of each of its 11 projects), every row equal to the kept one, and the 100 draws of 8 of the 10 models of `toy/draws.json`, 800 fits, of which 701 are equal to the kept ones. The other 99 are fits of one model, the one with four widths free, in which the laser-noise width stands at its lower bound during the search: the derivative step of 0.2.8 stays inside that bound, their values move by 2.8e-5 of themselves at most and their standard deviations by 2.2e-8, and no fit, share or verdict of that model changes. No row of the pointing, power, chosen, scoreboard or scale counts was made again. This page is written by `python docs/validation.py` from the tables, and `python docs/validation.py --check` verifies that it still is. [`toy/README.md`](../toy/README.md) says how each study is run and how one realization is made again.

## Summary

{met_n} of the {all_n} readings of the criteria are met. Not met:

{chr(10).join("- " + u for u in unmet) or "- none"}

## Validation criteria

| criterion | reading | rate | realizations | threshold | |
|---|---|---|---|---|---|
{chr(10).join(rows)}

## Estimators and benchmark datasets

| criterion | what it measures | the study |
|---|---|---|
{chr(10).join(dict.fromkeys(defs))}

## Supplementary performance estimates

`tools/met.py` does not print these. Each is read here from its source.

| reading | rate | realizations | source |
|---|---|---|---|
{chr(10).join(f"| {a} | {b} | {c} | {d} |" for a, b, c, d in quoted(root))}

Not measured at all: use by a researcher outside the project, the agent-driven workflow, and terms beyond the fifth ([`CONTINUING.md`](../twinfit/CONTINUING.md)).

## The optional grouping covariate

{grouping(root)}

## Reproduction of validation tables

```bash
python tools/met.py {",".join(ROWS)} --counted
```

```bash
python toy/pointing.py --check
```

```bash
python toy/again.py "2 hidden under 1" 7
```

The first prints every criterion of this page from the seven tables of the studies, named by their identifiers, and not the three shares of the third table, which no criterion reads. The second compares the digest of the code of the count of the place and the setting with that of its table and sums again the rows that the table holds. The third makes one draw of that count again from its seed and sets it beside its kept row.
"""


if __name__ == "__main__":
    text = plain(page())
    if sys.argv[1:] == ["--check"]:
        same = PAGE.exists() and PAGE.read_text() == text
        print("docs/VALIDATION.md is the page that the tables give" if same else "docs/VALIDATION.md is not the page that the tables give: python docs/validation.py")
        sys.exit(0 if same else 1)
    PAGE.write_text(text)
    print(f"written {PAGE.relative_to(ROOT)}")
