"""docs/VALIDATION.md and its two figures, written from the tables of this folder: every criterion
of toy/thresholds.toml as tools/met.py reads it, so that no number of the page is typed. Run again
after a study is made again. The figures need matplotlib, the page and its check do not.

    python validation/criteria.py           writes docs/VALIDATION.md, docs/figures/validation.png
                                            and sensitivity.png
    python validation/criteria.py --check   ends without error when docs/VALIDATION.md is the page
                                            that the tables give
"""

from __future__ import annotations

import json
import math
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parent  # validation/, which holds toy/, runs/ and tools/
DOCS = ROOT.parent / "docs"
sys.path.insert(0, str(ROOT / "tools"))
import met  # noqa: E402

PAGE = DOCS / "VALIDATION.md"
# the location and the control parameter, the false positives at the default, the benchmark of
# shapes, the false positives of the package, the procedure and its standard errors, the package
# against standard tests, the other fields
ROWS = ("M456", "M505", "M457", "M458", "M441", "M444", "M459")
TERM = {
    "collisions": "self-broadening",
    "gas_width": "foreign gas",
    "laser_noise": "laser noise",
    "transit": "transit time",
}


def pm(share: float, se: float, n: int | None = None) -> str:
    """A share in percent with its standard error, two digits of it, and at none or all of the
    realizations, where that error is zero, its one-sided bound at 95 percent."""
    if se <= 0 and n and share >= 1.0:
        return f"100%, at least {100 * 0.05 ** (1.0 / n):.1f}% at 95% confidence,"
    if se <= 0 and n and share <= 0.0:
        return f"0%, at most {100 * (1.0 - 0.05 ** (1.0 / n)):.1f}% at 95% confidence,"
    places = max(0, 1 - math.floor(math.log10(100 * se)))
    return f"{100 * share:.{places}f} ± {100 * se:.{places}f}%"


def bound(r: dict) -> str:
    low, high = r.get("at_least"), r.get("at_most")
    if low is not None and high is not None:
        return f"between {100 * low:.0f}% and {100 * high:.0f}%"
    return f"at least {100 * low:.0f}%" if low is not None else f"at most {100 * high:.0f}%"


def read(root: Path = ROOT) -> dict:
    """{criterion: its readings}, as tools/met.py reads them, and why one is not read."""
    out = {}
    for row in ROWS:
        for name, c in met.met(row, root)["criteria"].items():
            out[name] = c.get("why_not_read") or c["readings"]
    return out


def said(name: str, r: dict) -> str:
    """The words of one reading on the figure and in the text."""
    term = next((TERM[k] for k in TERM if k in r["reading"]), None)
    if name == "C1":
        return f"location, {term}" if term else "location, all four terms"
    if name == "C7":
        return (
            f"{term}, "
            f"{'noise model given' if 'law' in r['reading'] else 'noise estimated from the data'}"
        )
    return {
        "C4": "setting of the experiment",
        "C2": "kind of effect, benchmark",
        "C2b": "kind of effect, held-out set",
        "C11": "other fields, all questions",
        "C5": "against the simulations of the case",
        "C5c": "against its own, 30 data sets",
        "C5b": "any evidence of a missing term",
    }.get(name) or ("all four terms retained" if "reached" in r["reading"] else "absent term rejected")


def quoted(root: Path = ROOT) -> dict:
    """What the page says beside the criteria: the location of each hidden term at its full
    amplitude and at half of it, the location on the worked examples of other fields, and the study
    of the optional grouping."""
    cases = json.loads((root / "toy" / "pointing.json").read_text())["cases"]
    full = {
        v["term"]: v["place"]
        for k, v in cases.items()
        if " hidden under " in k and not k.endswith("at 0.5 of the size of the twin")
    }
    half = {
        v["term"]: v["place"]
        for k, v in cases.items()
        if k.endswith("at 0.5 of the size of the twin")
    }
    seen = {
        v["term"]: v["something_beyond_the_twin"]
        for k, v in cases.items()
        if k.endswith("at 0.5 of the size of the twin")
    }
    pooled = lambda d: (
        sum(x["share"] * x["of"] for x in d.values()) / (n := sum(x["of"] for x in d.values())),
        n,
    )  # noqa: E731
    return {
        "full": full,
        "half": half,
        "half pooled": pooled(half),
        "half detected": pooled(seen),
        "where": json.loads((root / "toy" / "gallery.json").read_text())["by_question"]["where"],
        "grouping": json.loads((root / "toy" / "grouping.json").read_text()),
    }


def figures(root: Path = ROOT) -> None:
    sys.path.insert(0, str(DOCS / "figures"))
    import style
    import matplotlib.pyplot as plt

    held, q = read(root), quoted(root)
    panels = (
        (
            "a",
            ("C1", "C4", "C2", "C2b", "C11"),
            (30, 100),
            [40, 60, 80, 100],
            [0.235, 0.56, 0.255, 0.36],
        ),
        ("b", ("C7",), (55, 85), [60, 70, 80], [0.755, 0.56, 0.235, 0.36]),
        ("c", ("C5", "C5c", "C5b"), (0, 15), [0, 5, 10, 15], [0.235, 0.33, 0.255, 0.12]),
        ("d", ("C6",), (75, 100), [80, 90, 100], [0.235, 0.12, 0.255, 0.08]),
    )
    fig = plt.figure(figsize=(style.WIDE, 9.2))
    for n, names, span, ticks, box in panels:
        rows = [(name, r) for name in names for r in held[name] if isinstance(held[name], list)]
        ax = fig.add_axes(box)
        labels = [said(name, r) for name, r in rows]
        # its two groups, by the noise that the fit is given, each under a line of its own
        if n == "b":
            groups = [("noise estimated from the data", rows[:4]), ("noise model given", rows[4:])]
            rows, labels = [], []
            for title, part in groups:
                rows += [None, *part]
                labels += [title, *(said(name, r).split(",")[0] for name, r in part)]
        for y, row in enumerate(rows[::-1]):
            if row is None:
                continue
            name, r = row
            low = 100 * r["at_least"] if r["at_least"] is not None else span[0]
            high = 100 * r["at_most"] if r["at_most"] is not None else span[1]
            ax.barh(y, high - low, 0.74, left=low, color="#DCEBF5", lw=0, zorder=0)
            color = style.BLUE if r["met"] else style.ORANGE
            ax.errorbar(
                100 * r["share"],
                y,
                xerr=100 * r["standard_error"],
                fmt="o",
                color=color,
                mfc=color if r["met"] else "white",
                mew=1.8,
                ms=8,
                lw=1.8,
                zorder=3,
                clip_on=False,
            )
        if n == "b":
            ax.axvline(68.27, color=style.GRAY, lw=1.2, ls=(0, (4, 3)), zorder=1)
        ax.set(
            xlim=span,
            ylim=(-0.6, len(rows) - 0.4),
            xticks=ticks,
            yticks=range(len(rows)),
            yticklabels=labels[::-1],
            xlabel="share of the realizations (%)",
        )
        ax.tick_params(axis="y", length=0)
        for text, row in zip(ax.get_yticklabels(), rows[::-1]):
            if row is None:
                text.set_color("#555555")
                text.set_fontstyle("italic")
        fig.text(box[0] - (0.232 if box[0] < 0.5 else 0.215), box[1] + box[3] + 0.012, f"({n})")
    key = fig.add_axes([0.52, 0.12, 0.47, 0.33])
    key.set(xlim=(0, 1), ylim=(0, 1))
    key.axis("off")
    for y, mark, words in (
        (0.62, "band", "required range"),
        (0.45, "met", "rate inside the range"),
        (0.28, "not", "rate outside the range"),
        (0.11, "line", "nominal coverage, 68.3%"),
    ):
        if mark == "band":
            key.add_patch(plt.Rectangle((0.02, y - 0.045), 0.09, 0.09, color="#DCEBF5", lw=0))
        elif mark == "line":
            key.plot([0.065, 0.065], [y - 0.06, y + 0.06], color=style.GRAY, lw=1.2, ls=(0, (4, 3)))
        else:
            color = style.BLUE if mark == "met" else style.ORANGE
            key.errorbar(
                0.065,
                y,
                xerr=0.045,
                fmt="o",
                color=color,
                mfc=color if mark == "met" else "white",
                mew=1.8,
                ms=8,
                lw=1.8,
            )
        key.text(0.15, y, words, va="center", fontsize=14.5)
    style.save(fig, DOCS / "figures" / "validation.png")

    fig, (a, b) = plt.subplots(1, 2, figsize=(style.WIDE, 4.1), gridspec_kw={"wspace": 0.3})
    order = sorted(q["full"], key=lambda k: -q["full"][k]["share"])
    lift = {"collisions": 0, "gas_width": 0, "laser_noise": 2, "transit": -2}
    for k, color in zip(order, (style.BLUE, style.GREEN, style.AMBER, style.ORANGE)):
        ys = [100 * q["half"][k]["share"], 100 * q["full"][k]["share"]]
        a.errorbar(
            [0.5, 1.0],
            ys,
            yerr=[100 * q["half"][k]["standard_error"], 100 * q["full"][k]["standard_error"]],
            fmt="o-",
            color=color,
            lw=2,
            ms=7,
        )
        a.text(1.03, ys[1] + lift[k], TERM[k], color=color, va="center")
    a.axhspan(25, 50, color=style.PALE, lw=0, zorder=0)
    a.text(0.42, 37.5, "random", color="#555555", fontsize=14.5, va="center")
    a.set(
        xlim=(0.4, 1.46),
        ylim=(0, 112),
        xticks=[0.5, 1.0],
        xticklabels=["half", "full"],
        yticks=[0, 50, 100],
        xlabel="amplitude of the omitted term",
        ylabel="right location first (%)",
    )
    style.letter(a, "a")
    tally = q["grouping"]["tally"]
    size, share = zip(
        *[
            (s, tally[c]["named"] / tally[c]["draws"])
            for s, c in ((0.0, "Z"), (1.0, "H1"), (2.0, "H2"), (3.0, "H3"), (6.7, "G"))
        ]
    )
    b.plot(size, [100 * x for x in share], "o-", color=style.BLUE, lw=2, ms=7, clip_on=False)
    b.set(
        xlim=(0, 7),
        ylim=(0, 112),
        xticks=[0, 2, 4, 6],
        yticks=[0, 50, 100],
        xlabel="height of the bump / noise",
        ylabel="difference found (%)",
    )
    style.letter(b, "b")
    style.save(fig, DOCS / "figures" / "sensitivity.png")


def pooled(rates: list, version: str, question: str) -> tuple:
    """The share over several cases, its standard error and the realizations."""
    n = sum(r["realizations"] for r in rates)
    s = sum(r[version][question][0] * r["realizations"] for r in rates) / n
    return s, math.sqrt(s * (1 - s) / n), n


def repeated(root: Path = ROOT) -> str:
    """The study of the location repeated on version 1.0.0, from version-1.0/rates.json, or nothing
    where it is not there."""
    held = root / "version-1.0" / "rates.json"
    if not held.is_file():
        return ""
    rates = json.loads(held.read_text())
    clean = {
        q["term"]: q for q in json.loads((held.parent / "noiseless.json").read_text()).values()
    }["collisions"]
    near = [a for a in clean["changes along"] if a[0].endswith(" along T")][:2]
    whole = [r for r in rates if r["term"] and not r["half size"]]
    # the terms that change along a setting, those of C4
    moving = [r for r in whole if r["term"] in ("collisions", "transit")]
    right = [r for r in rates if r["against its own simulations"]]
    wide = next(r for r in whole if r["term"] == "collisions")
    slow = next(r for r in whole if r["term"] == "transit")
    place = [pooled(whole, v, "place") for v in ("1.0.0", "0.1.3")]
    setting = [pooled(moving, v, "setting") for v in ("1.0.0", "0.1.3")]
    alarm = [pooled(right, v, "something_beyond_the_twin") for v in ("1.0.0", "0.1.3")]
    now, was, late, before = wide["1.0.0"], wide["0.1.3"], slow["1.0.0"], slow["0.1.3"]
    a, b = (k.removesuffix(" along T") for k, _ in near)
    return f"""## The location study on version 1.0.0

The study of the location was repeated with version 1.0.0 on the same simulated realizations (Fig. 3). The right location is the one that the same version finds in the spectra without noise. A missing self-broadening deviates in {a} with an excess of {near[0][1]:.1f} and in {b} with {near[1][1]:.1f}. Its location is therefore {clean["first"]["where"]} for version 1.0.0, while version 0.1.3 found {wide["right place"]["0.1.3"]}.

![The rates of the right location, of the right setting and of false positives with versions 0.1.3 and 1.0.0](figures/version_1.png)

**Figure 3.** *The same realizations evaluated with two versions, with 95% confidence intervals. (a) Frequency at which the right location is ranked first. The gray band is the rate of a random choice. (b) Frequency at which the setting is right. The foreign gas and the laser noise change with no setting. (c) Frequency at which the report finds a deviation in a correct model. The dashed line marks the nominal 5%.*

The right location is ranked first in {pm(*place[0])} of {place[0][2]:,} realizations (version 0.1.3: {pm(*place[1])}). The self-broadening is the most difficult case. Its right location is ranked first in {pm(*now["place"])} of {wide["realizations"]} realizations, and one of the two nearly equal locations in {pm(*now["one of the two first places"])} (version 0.1.3: {pm(*was["place"])} and {pm(*was["one of the two first places"])}). Counted against {wide["right place"]["0.1.3"]}, the location of the first study, the rate of version 1.0.0 is {pm(*now["the place of the first study"])}.

The right setting is ranked first in {pm(*setting[0])} of {setting[0][2]} realizations of the two terms that change with the temperature (version 0.1.3: {pm(*setting[1])}). The rate is {pm(*now["setting"])} for the self-broadening and {pm(*late["setting"])} for the transit time (version 0.1.3: {pm(*was["setting"])} and {pm(*before["setting"])}). The transit width changes by only 8% between the coldest and the hottest spectrum, so its deviation is nearly the same in all spectra.

A correct model shows a deviation in {pm(*alarm[0])} of {alarm[0][2]} realizations (version 0.1.3: {pm(*alarm[1]).rstrip(",")}). The realizations are stored in [`version-1.0/`](../validation/version-1.0).

"""


def page(root: Path = ROOT) -> str:
    release = tomllib.loads((root / "toy" / "thresholds.toml").read_text())["release"]
    held, q = read(root), quoted(root)
    every = [(name, r) for name, rs in held.items() if isinstance(rs, list) for r in rs]
    good = sum(bool(r["met"]) for _, r in every)
    numbers = (
        "zero",
        "one",
        "two",
        "three",
        "four",
        "five",
        "six",
        "seven",
        "eight",
        "nine",
        "ten",
        "eleven",
        "twelve",
    )
    word = lambda n: numbers[n] if n < len(numbers) else str(n)  # noqa: E731
    told = {
        "C1": "The location of the missing self-broadening",
        "C4": "The setting with which the missing term changes",
        "C2": "The kind of effect in the benchmark",
    }
    missed = " ".join(
        f"{told[name]} is ranked first in "
        f"{pm(r['share'], r['standard_error'], r['of'])} of {r['of']} realizations "
        f"({bound(r)} required)."
        for name, r in every
        if not r["met"]
    )
    cover = [r["share"] for r in held["C7"]]
    half, n_half = q["half pooled"]
    seen, _ = q["half detected"]
    t, real = q["grouping"]["tally"], q["grouping"]["public_data"]
    of = lambda c: f"{t[c]['named']} of {t[c]['draws']}"  # noqa: E731
    where = q["where"]
    return f"""# Validation on simulated data

In simulated data the missing term is known, so the answers of the report can be compared with the truth. The spectra were simulated from a model of the rubidium line with five terms. One term or none was omitted from the model that was fitted to them.

![The rates on simulated data, each with the range that its criterion requires](figures/validation.png)

**Figure 1.** *Rates on simulated data with their standard errors. The blue bands are the ranges that the criteria require. (a) Frequency at which the report ranks the right answer first. (b) Coverage of one standard error. (c) Frequency at which the report finds a deviation in a correct model. (d) Frequency at which the refinement retains the four true terms, offered one after the other, and rejects an absent fifth.*

Of the {len(every)} rates, which were measured with version 0.1.3, {word(good)} lie in the required range (Fig. 1). {missed} The first of these is an [open question](DECISIONS.md#open-question).

The effects in Fig. 1 have the size that they have in the experiment. At half of this size a deviation is detected in only {100 * seen:.0f}% of the realizations. The right location is then ranked first in {pm(half, math.sqrt(half * (1 - half) / n_half))} of all realizations (Fig. 2a).

![The rate of the right location at full and at half amplitude, and the rate at which a difference between two series is found](figures/sensitivity.png)

**Figure 2.** *Dependence of the rates on the size of the effect. (a) Frequency at which the right location is ranked first, with each omitted term at full and at half amplitude, in 400 realizations each. The gray band is the rate of a random choice after a detection. (b) Frequency at which the difference between two series of curves is found, a bump at the line center, in 30 realizations each.*

{repeated(root)}## Definition of the rates

### Location (C1) and setting (C4)

One of the four terms beyond the natural width is omitted. The report has to name the part of the line on which it acts (core, flanks, wings or asymmetry) and the setting with which it changes. The reference is the location that the package finds in noiseless curves, which is not an independent truth. A tie of two locations counts as right, so a random choice is right in 25% of the cases with one location and in 50% of those with two. The program is `toy/pointing.py`.

### Kind of effect (C2, C2b) and other fields (C11)

For C2 and C2b known shapes are added to curves with the noise of the rubidium spectra. Each rate is the mean over the questions of its group, so it need not correspond to a whole number of realizations. C11 pools the questions on eleven worked examples from other fields. One of these is the location, which is right in {pm(where["share"], where["standard_error"])} of {where["of"]} cases. The right answers were fixed before the counts. The programs are `toy/scoreboard.py` and `toy/gallery_count.py`.

### False positives (C5, C5c, C5b)

The fitted model is correct, and the report should find no deviation. C5 uses one set of simulations for each case. C5c uses simulations of each fit with the default of 30 data sets, as in normal use. C5b counts any evidence of a missing term. The programs are `toy/pointing.py` and `toy/power.py`.

### Retained terms (C6) and coverage (C7)

The refinement is offered the four terms one after the other and then an absent pedestal. C7 is the frequency at which a parameter of the final model lies within one standard error of its true value, with the noise estimated from neighboring samples or given. The {len(cover)} rates lie between {100 * min(cover):.1f}% and {100 * max(cover):.1f}%. The program is `toy/chosen.py`.

The comparison with seven standard residual tests at equal false-positive rates has [its own page](../validation/standard-tests/README.md). Criterion C10, an earlier comparison made with version 0.1.1, is not evaluated.

## Conditions and versions

The rates hold for these simulations. The use by a researcher outside the project, the workflow with an AI agent and models with more than five terms were not tested. Some criteria were set [after results had been seen](DECISIONS.md#thresholds-set-after-results-were-seen).

The studies were made with version 0.1.3. Later versions changed the fit and the report ([numerical notes](NUMERICS.md#versions-of-the-fit)), and only the studies of the location (Fig. 3) and of two series of curves (Fig. 2b) were repeated. The tables are evaluated for the release {release}. `toy/carried.json` records the files that changed since the studies.

A setting with two values, such as two series of curves, is tested in the same way as the others. In the study of Fig. 2b (`toy/grouping.py`) version 1.0.0 finds no difference in {t["Z"]["draws"] - t["Z"]["named"]} of {t["Z"]["draws"]} realizations without one, and the right difference in {of("G")} with a bump of 6.7 times the noise. In the public CO₂ spectra version 0.2.0 ranked two series first for {real["second_mark_met"][0]} of {real["second_mark_met"][1]} lines if only the step between the series was marked, and for {real["third_mark_met"][0]} of {real["third_mark_met"][1]} if every field of the file names was marked. The difference was known from [the analysis](../examples/co2/README.md) before this test.

## Reproducing the numbers

The programs, their tables and the stored realizations are in [`validation/`](../validation/README.md). In that folder, with Python 3.14:

```bash
python tools/met.py {",".join(ROWS)} --counted     # every rate of Fig. 1
python toy/pointing.py --check                              # a table against its stored realizations
python criteria.py                                          # this page and its figures
```

The first command prints `not met` for the three rates outside their required range and ends with exit code 1. This is the published result.

A realization of the study that was repeated with version 1.0.0 is simulated again and compared with its stored row in half a minute:

```bash
python version-1.0/count.py make "2 hidden under 1" 7
```

For the studies of version 0.1.3, version 0.2.12 contains the report and repeats a realization from its seed:

```bash
git clone --branch v0.2.12 https://github.com/MichelangeloDondi/twinfit twinfit-0.2.12
cd twinfit-0.2.12
python toy/again.py "2 hidden under 1" 7
```
"""


if __name__ == "__main__":
    text = page()
    if sys.argv[1:] == ["--check"]:
        same = PAGE.exists() and PAGE.read_text() == text
        print(
            "docs/VALIDATION.md is the page that the tables give"
            if same
            else "docs/VALIDATION.md is not the page that the tables give: python "
            "validation/criteria.py"
        )
        sys.exit(0 if same else 1)
    PAGE.write_text(text)
    figures()
    print(
        "written docs/VALIDATION.md, docs/figures/validation.png and docs/figures/sensitivity.png"
    )
