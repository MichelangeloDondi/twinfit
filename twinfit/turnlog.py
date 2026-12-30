"""The visual log of a series of iterations: why one term was chosen and another one was not, for a
reader who did not follow them.

    python -m twinfit turnlog DIR

It writes DIR/turns/log.pdf, the pictures DIR/turns/log/01.png, 02.png and so on, and
DIR/turns/log.md with all of them. The numbers and the curves come from the files that
`python -m twinfit turn DIR` wrote. The words come from DIR/notes/0N.toml, one for each iteration,
written by the researcher or the agent who chose:

    [[effects]]                        stage 2, each effect considered: what it is, its physics in a
                                       sentence, where that is worked out
    name = "..."                       and stage 3, its size: what it would do here, a number with
                                       its unit, and how it was estimated
    physics = "..."
    source = "..."
    size = 0.0
    unit = "..."
    estimate = "..."
    by = "blind"                       where a helper named it
    in_the_model = "..."               where a parameter of the model holds it already

    [[outside]]                        beside stage 4, each fit that a program of one's own made for
                                       this turn, the failed ones too
    what = "..."
    gave = "..."
    led_to = "..."

    [choice]                           stages 4 and 5
    chosen = "file.py"                 the candidate that was copied to terms/, or "none"
    why = "..."                        over the others, on the physics and on the statistics
    against = "..."                    what speaks against it

    [model]                            stage 6
    equation = "..."                   the model with the new term, mathtext
    says = "..."                       what the new term does to the curve, in a sentence

    [[red_team]]                       stage 7, one for each point of the two helpers
    by = "blind"                       who did not know the choice, or "informed"
    names = ["...", "..."]             the effects that the helper named, each among the effects
                                       with its size
    found = "..."
    answer = "..."

    [result]                           stages 8 and 9
    says = "..."

    [experiment]                       stage 10: three changes of the setup, of its characterization
                                       or of the data collection
    ways = ["...", "...", "..."]

    [[open]]                           stage 10 too: what the curves cannot tell apart after this
                                       turn, and the measurement that would decide it
    between = ["...", "..."]           the causes that would leave the same
    decides = "..."                    the measurement, and what each cause would show there

An iteration has ten stages with at least one slide each, a figure with its caption: the statistics
of the residuals, the possible causes, their expected size, the candidates side by side, the choice,
the new model, the reviews, the fit, the improvement and the changes of the experiment. A stage
without data and without a note has no slide, and the command names what the notes lack. The log
ends on the parameters in each iteration, the relevance of each term, the effects that were not
tested and the open questions. Nothing here chooses or judges."""

from __future__ import annotations

import json
import math
import tomllib
from pathlib import Path

import numpy as np

from . import panels, steps
from .compare import singled_out
from .look import own_look
from .slides import (
    AMBER,
    BLUE,
    BOTTOM,
    GRAY,
    GREEN,
    INK,
    LEFT,
    ORANGE,
    PALE,
    RIGHT,
    TOP,
    letter,
    panel,
    portions,
    rounded,
    upper,
    write,
)
from .slides import Book as Slides

STAGES = 10
AT_ONCE = 4  # the effects of one slide
MOST = 9  # the rows of one panel, at most


class Run:
    """What the turns wrote in a folder, and the notes beside them."""

    def __init__(self, folder):
        from .turns import OPEN, effects, kept_tries

        self.folder = Path(folder)
        self.turns = self.folder / "turns"
        self.path = json.loads((self.turns / "path.json").read_text())
        of = [m["model"] for m in self.path["path"]]
        self.models = [json.loads((self.turns / f"model_{k}.json").read_text()) for k in of]
        self.files = [m["file"] for m in self.path["path"]]
        self.last = max(
            [k for k in range(1, 100) if (self.folder / "notes" / f"{k:02d}.toml").is_file()] or [0]
        )
        self.open = OPEN
        self.effects, self.tries = effects(self.folder), kept_tries(self.folder)
        m = self.turns / "matters.json"
        self.matters = json.loads(m.read_text()) if m.is_file() else None
        settings, units, problem = steps.settings_in(self.folder / "description.toml")
        fits = {
            i: {
                "chi_square": m["chi_square"],
                "degrees_of_freedom": m["degrees_of_freedom"],
                "reduced_chi_square_sd": m.get("reduced_chi_square_sd"),
                "correlation_of_the_noise": m.get("correlation_of_the_noise"),
                "names_a_center": m.get("names_a_center", True),
                "centers": m.get("centers"),
            }
            for i, m in enumerate(self.models)
        }
        # the form that the slides of steps.py read
        self.read = {
            "residuals": {
                i: steps.curves_in(self.turns / f"residuals_{k}.csv")
                for i, k in enumerate(of)
                if (self.turns / f"residuals_{k}.csv").is_file()
            },
            "tables": {
                i: dict(fits[i], where=m["report"])
                for i, m in enumerate(self.models)
                if m.get("report")
            },
            # of every model, also of one that was followed at once by another and has no report
            "fits": fits,
            "settings": settings,
            "units": units,
            "problem": problem,
        }

    def note(self, turn: int) -> dict:
        p = self.folder / "notes" / f"{turn:02d}.toml"
        return tomllib.loads(p.read_text()) if p.is_file() else {}

    def model_of(self, turn: int) -> int:
        """The model on which a turn works: the last one written by the term files of the turns
        before it."""
        return max(
            (i for i, f in enumerate(self.files) if f is None or int(f[:2]) < turn), default=0
        )

    def after(self, turn: int) -> int | None:
        return next((i for i, f in enumerate(self.files) if f and int(f[:2]) == turn), None)

    def candidates(self, turn: int) -> dict | None:
        for p in sorted(self.turns.glob("candidates_*.json")):
            t = json.loads(p.read_text())
            if t.get("turn") == turn:
                return t
        return None

    def curves(self, k: int) -> steps.Curves:
        return steps.Curves(self.read, k)

    def averaged(self, k: int, n: int = 48) -> tuple:
        """The residuals of all curves of a model, averaged in intervals, in standard errors: about
        their centers, where the model names one and there are several curves."""
        c = self.curves(k)
        about = len(c.names) > 1 and c.centered
        x = [c.of[q][:, 0] - (c.at[q] if about else 0.0) for q in c.names]
        z = [c.of[q][:, 3] / c.of[q][:, 4] for q in c.names]
        parts = list(zip(x, z, c.phi.values()))
        x = np.concatenate(x)
        middle, got, _ = steps.cells(parts, float(x.min()), float(x.max()), n)
        seen = np.isfinite(got)
        return middle[seen], got[seen]

    def axis(self, table: dict | None = None) -> str:
        """The label of the abscissa of `averaged`, or of the residuals in the table of the
        candidates, which stand about the center where the model has one."""
        named = all(t.get("names_a_center", True) for t in self.read["tables"].values())
        many = len(self.read["residuals"].get(0, {})) > 1 and named
        if table is not None and table.get("about_the_center"):
            return steps.axis(self.read) + ", from the center"
        return steps.axis(self.read) + (", from the center" if many else "")

    def won(self, turn: int) -> str:
        """The file of the chosen candidate."""
        return Path(str(self.note(turn).get("choice", {}).get("chosen", "none"))).name


def size_said(size, unit: str) -> str:
    """The size of an effect with its unit."""
    return f"{rounded(float(size))} {steps.in_units('', str(unit))}".strip()


def sentence(text: str) -> str:
    """A text of the notes with a capital letter and a full stop."""
    text = upper(str(text).strip())
    return text + ("" if not text or text[-1] in ".!?" else ".")


class Book:
    """The slides of a log."""

    def __init__(self, run: Run):
        self.run = run
        self.slides = Slides(str(run.read["problem"].get("name") or ""))

    def new(self, title: str, turn: int | None = None, stage: int | None = None):
        step = f"iteration {turn}, stage {stage} of {STAGES}" if turn else ""
        return self.slides.slide(title, step)

    # ---- the ten stages

    def statistics(self, turn: int) -> None:
        k, step = self.run.model_of(turn), f"iteration {turn}, stage 1 of {STAGES}"
        if turn == 1:
            steps.slide_fit(self.slides, self.run.read, k, step)
        if k in self.run.read["tables"]:
            steps.slide_statistics(self.slides, self.run.read, k, step)

    def effects(self, turn: int) -> None:
        rows = self.run.note(turn).get("effects", [])
        parts = portions(rows, AT_ONCE)
        for i, here in enumerate(parts, 1):
            title = "Possible causes of the deviation"
            fig, step = self.new(title, turn, 2), (TOP - BOTTOM + 0.02) / AT_ONCE
            for j, r in enumerate(here):
                y = TOP - 0.02 - j * step
                name, physics = upper(str(r.get("name", ""))), sentence(r.get("physics", ""))
                write(fig, LEFT, y, name, 0.29, 18.0, 3, fontweight="bold", color=BLUE)
                write(fig, 0.37, y, physics, RIGHT - 0.37, 17.0, 3, color=INK)
            sources = "; ".join(dict.fromkeys(str(r["source"]) for r in here if r.get("source")))
            part = f", part {i} of {len(parts)}" if len(parts) > 1 else ""
            self.slides.add(
                fig,
                title,
                f"The effects considered in this iteration and their physics{part}."
                + (f" Sources: {sources}." if 0 < len(sources.split()) <= 24 else ""),
            )

    def sizes(self, turn: int) -> None:
        """The expected size of each effect, over the smallest one that these curves could show."""
        rows = [
            r
            for r in self.run.note(turn).get("effects", [])
            if isinstance(r.get("size"), (int, float))
        ]
        became = {" ".join(e["name"].lower().split()): e for e in self.run.effects}
        parts = portions(rows, AT_ONCE)
        for i, here in enumerate(parts, 1):
            of = [became.get(" ".join(str(r.get("name", "")).lower().split()), {}) for r in here]
            up = [e.get("up_to") for e in of]
            title = "Expected size of each effect"
            fig = self.new(title, turn, 3)
            drawn = any(up)
            if drawn:
                ax = panel(fig, 0.24, 0.48)
                for j, v in enumerate(up):
                    if v:
                        ax.barh(j, v, 0.5, color=BLUE if v >= 1 else "0.7")
                ax.axvline(1.0, color=INK, lw=1.4, ls=(0, (4, 3)))
                ax.set_xscale("log")
                ax.set_xlim(0.1, 3 * max([v for v in up if v] + [10.0]))
                panels.scale_of_decades(ax)
                panels.rows_of(ax, [r.get("name", "") for r in here], 24)
                ax.set_ylim(len(here) - 0.5, -0.5)
                ax.set_xlabel("largest deviation (std. errors)")
            x, step = (0.51 if drawn else 0.37), (TOP - BOTTOM) / max(len(here), 3)
            for j, r in enumerate(here):
                y = (
                    TOP - (j + 0.5) * (TOP - BOTTOM) / len(here) + 0.055
                    if drawn
                    else TOP - 0.02 - j * step
                )
                if not drawn:
                    name = upper(str(r.get("name", "")))
                    write(fig, LEFT, y, name, 0.29, 18.0, 3, fontweight="bold", color=BLUE)
                said = size_said(r["size"], r.get("unit", ""))
                y = write(fig, x, y, said, RIGHT - x, 17.0, fontweight="bold")
                write(fig, x, y - 0.002, str(r.get("estimate", "")), RIGHT - x, 15.5, 2, color=GRAY)
            part = f" Part {i} of {len(parts)}." if len(parts) > 1 else ""
            self.slides.add(
                fig,
                title,
                (
                    "Largest deviation of the curves that each effect can cause at its expected size. Left of the "
                    "dashed line it is too small to be seen. At the right: the expected size and its estimate."
                    if drawn
                    else "The expected size of each effect and its estimate, written before any fit."
                )
                + part,
            )

    @staticmethod
    def ranked(t: dict, won: str = "") -> list:
        """The candidates as their files stand, and where there are more than the slides hold, in
        the order that twinfit gives them, the chosen one first."""
        if len(t["candidates"]) <= 3:
            return t["candidates"]
        place = {f: i for i, f in enumerate(t["order"])}
        return sorted(
            t["candidates"], key=lambda r: (Path(r["file"]).name != won, place.get(r["file"], 99))
        )

    def side_by_side(self, turn: int) -> None:
        t = self.run.candidates(turn)
        if not t or not t["candidates"]:
            return
        rows = self.ranked(t, self.run.won(turn))[:3]
        title = "Candidates side by side"
        fig = self.new(title, turn, 4)
        wide = (1.0 - 0.07 - 0.02 * (len(rows) - 1)) / len(rows)
        axes = []
        for i in range(len(rows)):
            left = 0.07 + i * (wide + 0.02)
            a = panel(fig, left, left + wide, 0.53, 0.93)
            axes.append((a, panel(fig, left, left + wide, 0.0, 0.4)))
            if len(rows) < 3:
                axes[-1][1].set_xlabel(self.run.axis(t))
        expected = panels.side_by_side(axes, t["before"], rows)
        if len(rows) >= 3:
            steps.common_label(fig, 0.535, self.run.axis(t))
        out = len(t["candidates"]) - len(rows)
        self.slides.add(
            fig,
            title,
            f"Residuals of model {self.run.model_of(turn)} (before, orange) and after the fit of each candidate "
            r"(blue), averaged, in standard errors. $\Delta$BIC is the change of the Bayesian information criterion."
            + (" Green: the change that the term would cause at its expected size." * expected)
            + (f" Further candidates: {steps.counted(out)}." if out else ""),
        )

    def together(self, turn: int) -> None:
        """The best set of all candidates: what the curves need beside the others."""
        t = (self.run.candidates(turn) or {}).get("together") or {}
        rows = t.get("rows") or {}
        inside = [r for r in rows.values() if r["state"] == "needed"]
        if not inside:
            return

        def size(r: dict) -> float:
            """The bar of a term. A margin of zero is one too: another cause does as well, or the fit
            of all the others without this one did not end."""
            rise = r.get("margin")
            return max(float((r.get("chi_square_rises") or 0.0) if rise is None else rise), 0.0)

        inside.sort(key=lambda r: -size(r))
        inside, more = inside[:MOST], max(len(inside) - MOST, 0)
        outside = [
            r["name"] for r in rows.values() if r["state"] in ("not needed", "aside", "same")
        ]
        title = "Best set of all candidates"
        fig = self.new(title, turn, 4)
        ax = panel(fig, 0.27, 0.7)
        limit = float(t.get("close") or 6.0)
        top = max([*map(size, inside), 3.0 * limit])
        wide = top > 40.0 * limit
        least = 0.3 * limit if wide else 0.0
        for j, r in enumerate(inside):
            sure = singled_out(r, t)
            color = BLUE if sure else "0.7"
            ax.barh(j, max(size(r), least) - least, 0.5, left=least, color=color)
            if r.get("value") is not None:
                said = steps.pm(r["value"], r.get("bar"))
                said += ", at its bound" if r.get("at_the_limit") else ""
                if r.get("rises_in_the_whole_table", 0.0) is None:
                    said += "\nno convergence without it"
                elif r.get("margin") is not None and size(r) < 0.05:
                    said += "\nas good without it"
                steps.beside(ax, j, said)
        known = t.get("limit_is_known", True)
        if known:
            ax.axvline(limit, color=INK, lw=1.4, ls=(0, (4, 3)))
        if wide:
            ax.set_xscale("log")
            ax.set_xlim(least, 1.6 * top)
            panels.scale_of_decades(ax)
        else:
            ax.set_xlim(0.0, 1.1 * top)
        panels.rows_of(ax, [r["name"] for r in inside], 26)
        ax.set_xlabel("rise of the criterion without the term")
        said = (
            "In the fitted sets without each term the criterion is higher by at least so much."
            + " Dashed: its limit." * known
            + f" At the right: the fitted values. $\\chi^2$ is {t['chi_square']:,.1f} for "
            f"{t['degrees_of_freedom']:,} degrees of freedom."
        )
        if not known:
            said += " No limit is known for this noise, so no cause is called needed."
        if outside:
            from .summary import listed

            few = listed(outside) if len(outside) <= 2 else f"{steps.counted(len(outside))} causes"
            said += f" Outside this set: {few}."
        if more:
            said += f" Further terms of the set: {steps.counted(more)}."
        others = len(t.get("as_good") or []) - 1
        if known and others > 0:
            # a set with a needless term beside a better one is not in `as_good`
            said += (
                " Another set lies within the limit."
                if others == 1
                else f" At least {steps.counted(others)} other sets lie within the limit."
            )
        self.slides.add(fig, title, said)

    def beside(self, turn: int) -> None:
        """The fits made beside an iteration, by `try` or by a program of one's own. What was tried
        before the candidates were written is a part of the ground of the choice."""
        from .turns import reduced_of

        parts = portions([r for r in self.run.tries if r["turn"] == turn], MOST)
        for i, here in enumerate(parts, 1):
            title = "Quick fits beside the iteration"
            fig = self.new(title, turn, 4)
            ax = panel(fig, 0.36, 0.97)
            ends = []
            for j, r in enumerate(here):
                a, b = reduced_of(r)
                ends += [a, b]
                ax.plot([a, b], [j, j], "-", color="0.75", lw=3, zorder=1)
                ax.plot([a], [j], "o", color=ORANGE, ms=10)
                inside = BLUE if r["ended"] else "white"
                ax.plot([b], [j], "o", mfc=inside, mec=BLUE, mew=2, ms=10)
            ax.axvline(1.0, color=INK, lw=1.4, ls=(0, (4, 3)), zorder=0)
            if max(ends) > 5.0 * min(ends):
                ax.set_xscale("log")
                panels.scale_of_decades(ax)
            panels.rows_of(ax, [" + ".join(r["terms"]) for r in here], 38)
            ax.set_ylim(len(here) - 0.5, -0.5)
            ax.set_xlabel(r"reduced $\chi^2$")
            part = f" Part {i} of {len(parts)}." if len(parts) > 1 else ""
            self.slides.add(
                fig,
                title,
                r"Reduced $\chi^2$ of the model before (orange) and after (blue) the terms of a quick fit were "
                "added, one fit in each row. Open circles: the fit did not end. Dashed line: a complete "
                f"model.{part}",
            )
        for here in portions(self.run.note(turn).get("outside", []), 2):
            title = "Fits with other programs"
            fig, step = self.new(title, turn, 4), (TOP - BOTTOM + 0.02) / 2
            for j, r in enumerate(here):
                y = TOP - 0.02 - j * step
                what, gave = sentence(r.get("what", "")), sentence(r.get("gave", ""))
                write(fig, LEFT, y, what, 0.31, 17.0, 3, fontweight="bold", color=BLUE)
                write(fig, 0.39, y, gave, 0.3, 17.0, 4)
                led = sentence(f"led to {r['led_to']}") if r.get("led_to") else ""
                write(fig, 0.73, y, led, RIGHT - 0.73, 17.0, 4, color=GREEN)
            self.slides.add(
                fig,
                title,
                "Fits made for this iteration with a program outside Twinfit, their result and what they led "
                "to (green).",
            )

    def choice(self, turn: int) -> None:
        n, t = self.run.note(turn).get("choice", {}), self.run.candidates(turn)
        won = self.run.won(turn)
        rows = self.ranked(t, won)[:5] if t else []
        if not n:
            return
        name = next((r["name"] for r in rows if Path(r["file"]).name == won), None)
        title = f"Choice: {name}" if name else "No candidate is chosen"
        fig = self.new(title, turn, 5)
        words = [(q, w) for q, w in (("For", n.get("why")), ("Against", n.get("against"))) if w]
        if rows:
            ax = panel(fig, 0.24, 0.55 if words else 0.95)
            falls = [r["falls_in_all"] if r.get("ended") else 0.0 for r in rows]
            colored = [GREEN if Path(r["file"]).name == won else "0.7" for r in rows]
            panels.falls(ax, falls, colored, [bool(r.get("ended")) for r in rows])
            panels.rows_of(ax, [r["name"] for r in rows], 24)
        x, y = (0.6, TOP - 0.01) if rows else (LEFT, TOP - 0.02)
        for head, text in words:
            color = GREEN if head == "For" else ORANGE
            y = write(fig, x, y, head, RIGHT - x, 17.0, fontweight="bold", color=color)
            y = write(fig, x, y - 0.004, sentence(text), RIGHT - x, 16.5) - 0.03
        said = []
        if rows:
            said.append(
                "Decrease of the Bayesian information criterion by each candidate"
                + (", with the chosen one in green." if name else ".")
                + steps.part_of(len(rows), len(t["candidates"]), "candidates")
            )
        if words:
            said.append("At the right: the reasons." if rows else "The reasons of the choice.")
        self.slides.add(fig, title, " ".join(said))

    def model(self, turn: int) -> None:
        n = self.run.note(turn).get("model", {})
        k, j = self.run.model_of(turn), self.run.after(turn)
        said = str(n.get("equation") or "")
        if not said and j is not None:
            said = str(self.run.models[j].get("formula") or "")
        if j is None and not said:
            return
        added = steps.term_name(self.run.models[j]["added"]) if j is not None else ""
        title = f"Model {j}: {added}" if j is not None else "The model is not changed"
        fig = self.new(title, turn, 6)
        if said:
            typed = said if "$" in said else f"${said}$"
            wide = 0.42 if j is not None else RIGHT - LEFT
            steps.formula(fig, typed, LEFT, 0.5 * (TOP + BOTTOM), wide, 24.0)
        if j is not None:
            a, b = self.run.curves(k), self.run.curves(j)
            ax = panel(fig, 0.57 if said else 0.075, 1.0)
            key, names, _ = b.sweeps()[0]
            for q in (q for q in names if q in a.of):
                was, now = a.of[q][:, 2], b.of[q][:, 2]
                change = 100.0 * (now - was) / (float(np.ptp(now)) or 1.0)
                x, y = steps.averaged(b.of[q][:, 0], change, n=400)
                ax.plot(x, y, "-", lw=2.0, color=b.color(q, key))
            ax.axhline(0.0, color=GRAY, lw=0.9)
            ax.margins(x=0.0, y=0.12)
            ax.locator_params(axis="both", nbins=6)
            ax.set_xlabel(steps.axis(self.run.read))
            ax.set_ylabel("change of the fit (% of the height)")
            steps.key_of(ax, b, names, key)
        caption = [sentence(n["says"])] if n.get("says") else []
        if j is not None:
            where = "At the right: change" if said else "Change"
            by = (
                "the removal of the term" if self.run.models[j].get("takes_out") else "the new term"
            )
            caption.append(f"{where} of the fitted curves by {by}.")
        self.slides.add(fig, title, " ".join(caption))

    def reviews(self, title: str, rows: list, turn: int | None = None, stage: int | None = None):
        """The points of the two reviews side by side, each with its answer under it."""
        by = {
            name: [r for r in rows if str(r.get("by") or "informed") == name]
            for name in ("blind", "informed")
        }
        most = max(map(len, by.values()))
        for i in range(0, most, 2):
            both = [name for name, got in by.items() if got[i : i + 2]]
            fig = self.new(title, turn, stage)
            wide = 0.43 if len(both) > 1 else RIGHT - LEFT
            for c, name in enumerate(both):
                x, head = LEFT + c * 0.49, f"{upper(name)} review"
                y = write(fig, x, TOP - 0.01, head, wide, 18.0, fontweight="bold")
                for r in by[name][i : i + 2]:
                    y = write(fig, x, y - 0.02, sentence(r.get("found", "")), wide, 16.5, 4)
                    said = sentence(r.get("answer", ""))
                    y = write(fig, x, y - 0.006, said, wide, 16.5, 5, color=GREEN)
            part = f", part {i // 2 + 1} of {-(-most // 2)}" if most > 2 else ""
            blind = " The blind reviewer did not know the choice." if "blind" in both else ""
            gone = [name for name, got in by.items() if not got]
            blind += f" The {gone[0]} review is missing." if gone else ""
            self.slides.add(
                fig,
                title,
                f"Objections of the reviews (black) and the answers (green){part}.{blind}",
            )

    def review(self, turn: int) -> None:
        self.reviews("Reviews of the choice", self.run.note(turn).get("red_team", []), turn, 7)

    def last_review(self) -> None:
        f = self.run.folder / "notes" / "last.toml"
        if f.is_file():
            rows = tomllib.loads(f.read_text()).get("red_team", [])
            self.reviews("Reviews of the final answer", rows)

    def fit(self, turn: int) -> None:
        j = self.run.after(turn)
        if j is None:
            return
        steps.slide_fit(self.slides, self.run.read, j, f"iteration {turn}, stage 8 of {STAGES}")
        self.values(j, turn)

    def values(self, j: int, turn: int) -> None:
        """The parameters of a model: the parts of their uncertainty and their distance from what is
        known of them."""
        from .turns import cost

        m = self.run.models[j]
        of = (m.get("known") or {}).get("values") or {}
        names = list(m["values"])[:MOST]
        if len(names) < 2 and not of:
            return
        title = f"Parameters of model {j}"
        fig = self.new(title, turn, 8)
        a = panel(fig, 0.22, 0.57 if of else 0.75)
        rows, fixed = {}, []
        for n in names:
            v, bar = m["values"][n]
            trades = n in (m.get("trades") or {})
            rows[steps.term_name(n)] = {"value": v, "bar": None if trades else bar}
            part = cost(m, n)
            fixed.append(0.0 if math.isnan(part) or part <= 0.05 * (bar or 0.0) else part)
        panels.precision(a, rows)
        for i, (n, part) in enumerate(zip(names, fixed)):
            if part and m["values"][n][0]:
                a.plot([100.0 * part / abs(m["values"][n][0])], [i], "D", ms=9, color=AMBER)
        said = [
            "Standard error of each shared parameter as a part of its value"
            + (", and the contribution of the fixed values (diamonds)" if any(fixed) else "")
        ]
        if of:
            b = panel(fig, 0.64, 1.0)
            b.axvspan(-panels.LIMIT, panels.LIMIT, color=PALE, lw=0)
            b.axvline(0.0, color=GRAY, lw=1.0)
            far = 4.0
            for i, (n, part) in enumerate(zip(names, fixed)):
                if n not in of:
                    continue
                v, bar = m["values"][n]
                known, sd = of[n]["known"]
                apart = (v - known) / (math.hypot(bar or 0.0, sd, part) or 1.0)
                far = max(far, 1.2 * abs(apart))
                color = GREEN if abs(apart) <= panels.LIMIT else ORANGE
                b.plot([apart], [i], "o", ms=11, color=color)
            b.set_xlim(-far, far)
            b.set_yticks([])
            b.set_ylim(*a.get_ylim())
            b.set_xlabel("difference from the known value (std. dev.)")
            letter(a, "a"), letter(b, "b")
            said.append(
                "Difference from the independently known value, with the 95% interval in gray"
            )
            said = [f"({q}) {s}" for q, s in zip("ab", said)]
        first = [
            f"{steps.term_name(n)} = {steps.pm(*m['values'][n])}"
            + (f" ± {float(f'{part:.2g}'):g} (fixed values)" if part else "")
            for n, part in list(zip(names, fixed))[:3]
        ]
        some = steps.part_of(len(names), len(m["values"]), "parameters")
        self.slides.add(fig, title, ". ".join(said) + f". The fit gives {', '.join(first)}.{some}")

    def improved(self, turn: int) -> None:
        j, k = self.run.after(turn), self.run.model_of(turn)
        if j is None:
            return
        old, new = self.run.models[k], self.run.models[j]
        removed = bool(new.get("takes_out"))
        title = "Effect of the removal" if removed else "Improvement by the new term"
        fig = self.new(title, turn, 9)
        common = [n for n in new["values"] if n in old["values"]]
        names = common[:MOST]
        a = panel(fig, 0.07, 0.5 if names else 0.95)
        a.axhspan(-panels.LIMIT, panels.LIMIT, color=PALE, lw=0)
        for q, color, word in ((k, ORANGE, "before"), (j, BLUE, "after")):
            a.plot(*self.run.averaged(q), "o-", color=color, ms=5, lw=1.6, label=word)
        a.legend(loc="best")
        a.margins(x=0.0, y=0.12)
        a.set_xlabel(self.run.axis())
        a.set_ylabel("residual (std. errors)")
        per = [m["chi_square"] / max(m["degrees_of_freedom"], 1) for m in (old, new)]
        said = (
            r"Averaged residuals. The reduced $\chi^2$ changes from "
            f"{rounded(per[0], 3)} to {rounded(per[1], 3)}"
        )
        if names:
            b = panel(fig, 0.74, 1.0)
            of = [(steps.term_name(n), old["values"][n][0], *new["values"][n]) for n in names]
            panels.moves(b, of)
            letter(a, "a"), letter(b, "b")
            said = f"(a) {said}. (b) Parameters before (open) and after (blue)"
        said += "." + steps.part_of(len(names), len(common), "parameters")
        if len(new["values"]) == 1:
            ((n, got),) = new["values"].items()
            said += f" The fit gives {steps.term_name(n)} = {steps.pm(*got)}."
        note = self.run.note(turn).get("result", {}).get("says")
        self.slides.add(fig, title, f"{sentence(note)} {said}" if note else said)

    def experiment(self, turn: int) -> None:
        from .turns import for_others, one_of_each_kind

        j = self.run.after(turn)
        m = self.run.models[self.run.model_of(turn) if j is None else j]
        ways = [str(w) for w in self.run.note(turn).get("experiment", {}).get("ways", [])][:3]
        best = one_of_each_kind(m["improvements"])[:3] if m.get("improvements") else []
        best = [r for r in best if len(r["of_each"]) > for_others(r)]
        if not ways and not best:
            return
        title = "Improvements of the experiment"
        fig, said = self.new(title, turn, 10), []
        if best:
            ax = panel(fig, 0.25, 0.53 if ways else 0.9)
            panels.experiment(ax, [(r["name"], r["ratio"], None) for r in best], 26)
            said.append(
                "Calculated mean error of the shared parameters after a change of the experiment, relative to the present one"
                + (", with the known values counted" if best[0].get("with_known_values") else "")
                + "."
                + " Of a value known twice as well it is the mean of the others."
                * any(map(for_others, best))
            )
        x, y = (0.58, TOP - 0.02) if best else (LEFT, TOP - 0.02)
        for i, w in enumerate(ways, 1):
            fig.text(x, y, f"{i}", fontsize=19, fontweight="bold", color=GREEN, va="top")
            y = write(fig, x + 0.025, y, sentence(w), RIGHT - x - 0.025, 17.0) - 0.03
        if ways:
            where = "At the right: proposals" if best else "Proposals"
            said.append(f"{where} for this experiment.")
        self.slides.add(fig, title, " ".join(said))

    # ---- the whole run

    def glance(self) -> None:
        """The residuals of every model side by side."""
        models = self.run.models[:6]
        if len(models) < 2:
            return
        title = "Residuals of each model"
        fig = self.new(title)
        cols = len(models) if len(models) <= 3 else math.ceil(len(models) / 2)
        rows = math.ceil(len(models) / cols)
        wide, tall = (1.0 - 0.06 - 0.055 * (cols - 1)) / cols, (0.94 - 0.24 * (rows - 1)) / rows
        for i, m in enumerate(models):
            r, c = divmod(i, cols)
            left, top = 0.06 + c * (wide + 0.055), 0.94 - r * (tall + 0.24)
            ax = panel(fig, left, left + wide, top - tall, top)
            ax.axhspan(-panels.LIMIT, panels.LIMIT, color=PALE, lw=0)
            color = BLUE if i == len(self.run.models) - 1 else ORANGE
            ax.plot(*self.run.averaged(i), "-", color=color, lw=1.8)
            ax.margins(x=0.0, y=0.12)
            ax.locator_params(axis="both", nbins=4)
            words = "+ " * (not m.get("takes_out")) + steps.term_name(m["added"] or "")
            words = words if i else "first model"
            ax.set_title(panels.folded(words, 34, 2), fontsize=16, pad=6)
            if c == 0:
                ax.set_ylabel("std. errors")
            if r == rows - 1 and cols < 3:
                ax.set_xlabel(self.run.axis())
        if cols >= 3:
            steps.common_label(fig, 0.53, self.run.axis())
        every = self.run.models
        per = [m["chi_square"] / max(m["degrees_of_freedom"], 1) for m in every]
        some = f" The first six of {len(every)} models are shown." if len(every) > 6 else ""
        removed = any(m.get("takes_out") for m in models)
        what = "its change of" if removed else "the term that was added to"
        self.slides.add(
            fig,
            title,
            f"Averaged residuals of each model, titled with {what} the model before. The reduced "
            f"$\\chi^2$ changes from {rounded(per[0], 3)} to {rounded(per[-1], 3)}.{some}",
        )

    def convergence(self) -> None:
        if len(self.run.models) < 2:
            return
        last = self.run.models[-1]
        names = list(last["values"])[:7]
        title = "Parameters in each iteration"
        fig = self.new(title)
        many = len(names) + 1
        cols = many if many <= 3 else min(4, math.ceil(many / 2))
        rows = math.ceil(many / cols)
        wide, tall = 1.0 / cols, (0.94 - 0.27 * (rows - 1)) / rows
        known = {n: v["known"] for n, v in ((last.get("known") or {}).get("values") or {}).items()}
        path = self.run.path["path"]
        chi = [
            p.get("chi_square_with_the_last_noise", p["chi_square"])
            / max(p["degrees_of_freedom"], 1)
            for p in path
        ]
        for i in range(many):
            r, c = divmod(i, cols)
            top = 0.94 - r * (tall + 0.27)
            ax = panel(fig, c * wide + 0.065, (c + 1) * wide - 0.01, top - tall, top)
            if i == 0:
                ax.plot(range(len(chi)), chi, "o-", color=ORANGE, ms=8, lw=1.8)
                ax.axhline(1.0, color=INK, lw=1.2, ls=(0, (4, 3)))
                ax.set_yscale("log")
                ax.margins(y=0.2)
                panels.scale_of_decades(ax, "y")
                label = r"reduced $\chi^2$"
            else:
                n = names[i - 1]
                got = [
                    (q, *m["values"][n]) for q, m in enumerate(self.run.models) if n in m["values"]
                ]
                x, y, sd = (np.array([g[q] or 0.0 for g in got], dtype=float) for q in range(3))
                (y, sd, back), label = panels.scaled(y, sd, steps.term_name(n))
                if n in known:
                    middle, half = known[n]
                    ax.axhspan(back(middle - half), back(middle + half), color="#BFE6D9", lw=0)
                ax.errorbar(x, y, sd, fmt="o-", color=BLUE, ms=8, lw=1.8)
                ax.margins(y=0.2)
                ax.locator_params(axis="y", nbins=4)
            ax.set_title(panels.folded(label, 28, 2), fontsize=16, pad=6)
            ax.set_xlim(-0.4, len(self.run.models) - 0.6)
            ax.set_xticks(range(0, len(self.run.models), panels.one_in(len(self.run.models), 8)))
            if r == rows - 1:
                ax.set_xlabel("model")
        self.slides.add(
            fig,
            title,
            r"Reduced $\chi^2$ in each model, with the noise of the last one, and the shared parameters of "
            "the last model with their standard errors."
            + (" Green: the independently known value." if known else "")
            + steps.part_of(len(names), len(last["values"]), "parameters"),
        )

    def relevance(self) -> None:
        """How far the parameters move when each term is left out."""
        from .matters import ALLOWED, SMALL, farthest

        out = self.run.matters
        if not out or not out.get("terms"):
            return
        asked = out.get("targets")
        # the parameters that the model names as its result are read alone
        what = "a shared parameter"
        if asked:
            named = " or ".join(steps.term_name(n) for n in asked)
            what = (
                named
                if len(asked) < 3
                else f"the {steps.counted(len(asked))} parameters of the result"
            )
        far = lambda r: farthest(r, asked) or ("", 0.0)  # noqa: E731
        rows = sorted(out["terms"], key=lambda r: -abs(far(r)[1]))[:MOST]
        if not any(far(r)[1] for r in rows):
            return
        title = "Relevance of each term"
        fig = self.new(title)
        ax = panel(fig, 0.33, 0.72)
        least, top = 0.004, max([abs(far(r)[1]) for r in rows] + [3.0])
        ax.axvspan(least, SMALL, color=PALE, lw=0)
        for j, r in enumerate(rows):
            n, v = far(r)
            v = max(abs(v), 1.3 * least)
            # a term in the gray range can still show in the residuals
            color = GRAY if r["verdict"] == "negligible" else BLUE
            sure = r["verdict"] != "unresolved"
            ax.plot([least, v], [j, j], "-", color=color, lw=2.5, alpha=0.4)
            ax.plot([v], [j], "o", ms=12, color=color if sure else "white", mec=color, mew=2)
            seen = {
                "visible": "visible in the residuals",
                "needed": "needed",  # no other parameter to compare: the residuals alone decide
                "local": f"changes {'' if asked else 'only '}parameters\nof single curves",
            }
            if n and v > SMALL:
                steps.beside(ax, j, panels.folded(steps.term_name(n), 30, 2))
            elif r["verdict"] in seen:
                steps.beside(ax, j, seen[r["verdict"]])
        ax.set_xscale("log")
        ax.set_xlim(least, 2.5 * top)
        panels.scale_of_decades(ax)
        panels.rows_of(ax, [r["term"] for r in rows], 32)
        ax.set_xlabel("largest change (std. errors)")
        both, more = out.get("together"), ""
        gray, every = (sum(r["verdict"] == "negligible" for r in of) for of in (rows, out["terms"]))
        if gray:
            of = "these" if asked else "the shared"
            more = f" Gray circles: terms negligible for {of} parameters."
        if both and both.get("ended"):
            v = (farthest(both, asked) or ("", 0.0))[1]
            who = "Together these" if gray == every else "The negligible terms together"
            more += f" {who} change them by at most {rounded(abs(v))} standard errors."
        # the change is that of the size at which a term was tested, which is not always the fitted one
        sizes = {r["weighed_at"]["from"] == ALLOWED for r in rows if r.get("weighed_at")}
        if sizes:
            at = {
                (True,): " are tested at the largest allowed size",
                (False,): " are tested at their expected size",
                (False, True): ": at their expected or largest allowed size",
            }[tuple(sorted(sizes))]
            more += f" Terms consistent with zero{at}."
        if any(r["verdict"] == "unresolved" for r in rows):
            more += " Open circles: undecided."
        self.slides.add(
            fig,
            title,
            f"Largest change of {what} without each term, and its name. Gray range: under one third.{more}"
            + steps.part_of(len(rows), len(out["terms"]), "terms"),
        )

    def not_tested(self) -> None:
        """The effects that the notes name, that these curves could show, and that no candidate and
        no parameter stands for."""
        rows = [r for r in self.run.effects if r["state"] in self.run.open]
        if not rows:
            return
        shown = rows[:8]
        title = "Effects that were not tested"
        fig = self.new(title)
        ax = panel(fig, 0.36, 0.72)
        for j, r in enumerate(shown):
            if r["up_to"]:
                ax.barh(j, r["up_to"], 0.5, color=ORANGE)
            if r["size"] is not None:
                steps.beside(ax, j, size_said(r["size"], r["unit"]))
        ax.axvline(1.0, color=INK, lw=1.4, ls=(0, (4, 3)))
        ax.set_xscale("log")
        ax.set_xlim(0.1, 3 * max([r["up_to"] or 0.0 for r in shown] + [10.0]))
        panels.scale_of_decades(ax)
        panels.rows_of(ax, [r["name"] for r in shown], 36)
        ax.set_xlabel("largest deviation (std. errors)")
        rest = len(rows) - len(shown)
        self.slides.add(
            fig,
            title,
            "Effects of the notes that no candidate tested, with their expected size. Beyond the dashed line an "
            "effect could be seen in these curves."
            + (f" Further effects: {steps.counted(rest)}." if rest else ""),
        )

    def open_questions(self) -> None:
        """The causes that the curves cannot tell apart, by the last turn that says so, and the
        measurement that would decide."""
        turn = next((k for k in range(self.run.last, 0, -1) if self.run.note(k).get("open")), None)
        rows = self.run.note(turn)["open"][:4] if turn else []
        if not rows:
            return
        title = "Open questions"
        fig = self.new(title)
        step = (TOP - BOTTOM + 0.04) / max(len(rows), 2)
        for i, r in enumerate(rows):
            y = low = TOP - 0.01 - step * i
            for n in [str(n) for n in r.get("between", [])][:3]:
                low = write(fig, LEFT, low, upper(n), 0.33, 17.5, 2, fontweight="bold", color=BLUE)
                low -= 0.008
            arrow = dict(fontsize=26, color=ORANGE, ha="center", va="center")
            fig.text(0.415, 0.5 * (y + low), r"$\rightarrow$", **arrow)
            write(fig, 0.45, y, sentence(r.get("decides", "")), RIGHT - 0.45, 17.5)
        self.slides.add(
            fig,
            title,
            "Causes that these curves do not distinguish, and the measurement that would distinguish them."
            + steps.part_of(len(rows), len(self.run.note(turn)["open"]), "questions"),
        )


@own_look
def draw(folder) -> str:
    """The log of a folder, as a PDF, as pictures and as a page. Returns what was written, or why it
    was refused."""
    from .turns import unreviewed

    folder = Path(folder)
    if not (folder / "turns" / "path.json").is_file():
        return f"REFUSED: {folder} holds no turns: python -m twinfit turn DIR first"
    run = Run(folder)
    book, turns = Book(run), range(1, max(run.last, 1) + 1)
    book.glance()
    for turn in turns:
        book.statistics(turn)
        book.effects(turn)
        book.sizes(turn)
        book.side_by_side(turn)
        book.together(turn)
        book.beside(turn)
        book.choice(turn)
        book.model(turn)
        book.review(turn)
        book.fit(turn)
        book.improved(turn)
        book.experiment(turn)
    book.convergence()
    book.relevance()
    book.not_tested()
    book.last_review()
    book.open_questions()
    home = folder / "turns"
    made = book.slides.save(home / "log", home / "log.pdf", home / "log.md")
    parts = ("effects", "choice", "model", "red_team", "result", "experiment")
    lacks = [f"turn {t}: {w}" for t in turns for w in parts if not run.note(t).get(w)]
    lacks += [
        f"turn {t}: the {k} review"
        for t in turns
        if run.note(t).get("red_team")
        for k in unreviewed(folder, t)
    ]
    if not any(run.note(t).get("open") for t in turns):
        lacks.append(f"turn {max(run.last, 1)}: open")
    never = [r["name"] for r in run.effects if r["state"] in run.open]
    return (
        f"{len(made)} slides in {home / 'log.pdf'}, their pictures in {home / 'log'}"
        + (". Missing in the notes: " + ", ".join(lacks) if lacks else "")
        + (". Not tested: " + ", ".join(never) if never else "")
    )
