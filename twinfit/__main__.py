"""Fits one model jointly to several curves, shows where it deviates and tests new terms.

usage: python -m twinfit COMMAND ...        DIR is the folder of a project

Projects
  python -m twinfit example NAME DIR [--noise L] [--kind K]
                              write a simulated project: nmr, chromatography, an example of
                              `guide examples`, or rubidium, the experiment of `guide rubidium`.
                              For an example of `guide examples`, L multiplies the noise, and K,
                              white or correlated, changes its kind
  python -m twinfit init DIR [--agent]
                              write the files of a new project, with comments. --agent also writes
                              the instructions for an AI agent

Analysis
  python -m twinfit loop DIR [--n N] [--sets S] [--max-seconds T] [--workers W] [--dictionary]
                              fit the first model and each term of DIR/terms, and write the result to
                              DIR/loop/report.md. N is the largest number of terms (10), S the number
                              of simulated data sets (30), T a time limit and W the number of
                              processor cores. --dictionary also tests a list of generic terms
  python -m twinfit turn DIR [--sets S] [--alone]
                              compare the candidate terms of DIR/candidates one by one and in
                              combination, and write DIR/turns/page.md. --alone omits the expected
                              sizes and the two independent checks, which an AI agent has to provide
  python -m twinfit try DIR FILE[+FILE] ... [--alone]
                              fit the model with one term file, or with several together. --alone
                              omits the expected sizes
  python -m twinfit scan DIR TERM X ...
                              fit a term, such as "second(x)", at several values X of its position,
                              width or period
  python -m twinfit matrix DIR
                              show which statistics respond to which kind of noise
  python -m twinfit traces DIR NAME=ERROR ...
                              the number of repetitions of each curve that gives the parameter NAME
                              the standard error ERROR

Noise
  python -m twinfit counts DIR [--floor F]
                              write a copy of the project with the noise of a photon counter
  python -m twinfit thin DIR N
                              write copies that keep one sample in every N, for a noise that is
                              correlated over N samples

Output and help
  python -m twinfit log DIR   draw the visual log of the last run of `loop`
  python -m twinfit turnlog DIR
                              draw the visual log of the iterations of `turn`
  python -m twinfit terms     list the terms of the package
  python -m twinfit card      explain how a term file is written
  python -m twinfit guide PAGE
                              print a page: tutorial, readme (the manual), examples, continuing
                              (maintenance), or an application to recorded data, `guide rubidium`.
                              Without PAGE it prints the instructions for an AI agent, which turns,
                              agent-tutorial and manual continue
  python -m twinfit literature DIR
                              print the instructions of a literature search for an AI agent
  python -m twinfit wait DIR [--timeout S]
                              wait up to S seconds (540) for the end of a run of `loop`
  python -m twinfit walk [HIDDEN] [DIR]
                              one step of an older procedure on simulated data
  python -m twinfit --version print the version
"""

from __future__ import annotations

import json
import os
import re
import sys
from pathlib import Path

from .details import span_of as _span  # noqa: F401

HERE = Path(__file__).resolve().parent
# held by the loop command from its start to the end of its process, the drawing of its visual log
# included, which `wait` reads beside the loop's own lock
COMMAND_LOCK = ".twinfit.command"
START = 10.0  # the seconds that `wait` gives a loop started a moment before to take its lock
_HELD: list = []  # the open lock of the loop command, released by the end of the process
# in the three starting files: the place of the package, which `init` writes in
MARK = "{{WHERE_THE_PACKAGE_IS}}"
# in the rules and the skill of an agent: the Python that ran `init`, which has numpy and scipy,
# where the plain python of a machine may not
PYTHON = "{{THE_PYTHON}}"


NEXT_TO_NONE = 1e-3  # a correlation under this is written as none in a copy of `thin`


def stated_correlation(description: str) -> float | None:
    """The correlation of neighboring samples that a description states as a number."""
    import tomllib

    given = tomllib.loads(description).get("noise", {}).get("correlated")
    return None if given is None or isinstance(given, bool) else float(given)


def thin(folder: Path, every: int) -> list:
    """Up to three copies of a folder beside it, `DIR_thin_N_S`, each keeping one sample in every
    `every` of each curve from the first sample S, for S at nought, a third and two thirds of
    `every`, fewer where two of those coincide (N under 3), made without `loop/`, `loop.before/` and
    `agent/`. Where the report leads with a noise correlated over N samples, the samples so kept are
    nearly apart, and a term that one copy keeps and another refuses is not to be believed. Returns
    the copies made."""
    import shutil
    import tomllib
    from .loop import THIN_KEPT as KEPT

    folder, every = Path(folder), int(every)
    if every < 2:
        raise ValueError(
            f"thin keeps one sample in every N, with N of 2 or more: {every} was asked"
        )
    if not (folder / "description.toml").is_file():
        raise ValueError(f"{folder} holds no description.toml")
    files = [
        t["file"] for t in tomllib.loads((folder / "description.toml").read_text()).get("trace", [])
    ]
    shortest = min(
        (
            len((folder / name).read_text().splitlines()) - 1
            for name in files
            if (folder / name).is_file()
        ),
        default=0,
    )
    # thin 400 on curves of 201 samples wrote copies of one sample each, with no word
    if shortest and shortest // every < KEPT:
        raise ValueError(
            f"thin {every} keeps {shortest // every} of the {shortest} samples of the "
            f"shortest curve, under {KEPT}, too few to fit: the largest N that keeps "
            f"{KEPT} is {max(shortest // KEPT, 1)}"
        )
    sources = [Path(name) if Path(name).is_absolute() else folder / name for name in files]
    missing = [str(s) for s in sources if not s.is_file()]
    if missing:  # refused before any copy is made, so a refused thin leaves nothing behind
        raise ValueError(f"{missing[0]} is no file: thin reads the traces the description names")
    made = []
    for first in sorted({0, every // 3, (2 * every) // 3}):
        copy = folder.parent / f"{folder.name}_thin_{every}_{first}"
        if copy.exists():
            raise ValueError(f"{copy} is there already: thin writes new copies only")
        shutil.copytree(
            folder,
            copy,
            ignore=shutil.ignore_patterns(
                "loop", "loop.before", "agent", "__pycache__", ".twinfit.lock", COMMAND_LOCK
            ),
        )
        (copy / "agent").mkdir()
        text = (copy / "description.toml").read_text()
        # the neighbors of a copy lie `every` samples apart, so a correlation that is stated for the
        # neighbors of the full data is smaller there
        phi = stated_correlation(text)
        if phi is not None:
            left = phi**every
            said = f"{left:.4g}" if left >= NEXT_TO_NONE else "false"
            for m in re.finditer(r"(correlated\s*=\s*)[0-9][0-9.eE+-]*", text):
                other = text[: m.start()] + m.group(1) + said + text[m.end() :]
                # a comment can hold the same words before the entry itself
                if stated_correlation(other) != phi:
                    text = other
                    break
        # a thinned curve is written inside the copy only: a description that names its traces by
        # absolute paths had `copy / name` as the source itself, and three copies rewrote the
        # recorded traces in place
        for k, name in enumerate(files):
            source = sources[k]
            # numbered: two traces of one name from two folders went into one file
            inside = (
                Path(name)
                if not Path(name).is_absolute()
                and (copy / name).resolve().is_relative_to(copy.resolve())
                else Path("thinned") / f"{k + 1:02d}_{Path(name).name}"
            )
            (copy / inside).parent.mkdir(parents=True, exist_ok=True)
            lines = source.read_text().splitlines()
            (copy / inside).write_text("\n".join([lines[0]] + lines[1:][first::every]) + "\n")
            if str(inside) != name:
                # whatever the quotes and the spacing of the TOML
                text = re.sub(
                    r'(file\s*=\s*)(["\'])' + re.escape(name) + r"\2",
                    lambda m: m.group(1) + '"' + inside.as_posix() + '"',
                    text,
                )
        (copy / "description.toml").write_text(text)
        made.append(copy)
    return made


def counts(folder: Path, floor: float = 1.0) -> Path:
    """A copy of a folder of counted records, `DIR_counts`, whose curves carry a column `sd`, the
    noise of each sample as a counter gives it, the root of the fitted value of the best model of
    the last run of the loop, never under the root of `floor`, and whose description reads the noise
    from that column. The root of the counts of the records themselves gives the lowest counts too
    small a noise and moves the values, as section 9 of the tutorial says. Made without `loop/`,
    `loop.before/` and `agent/`. Refused with no run of the loop, or where a sample of a curve has
    no fitted value."""
    import csv
    import math

    import numpy as np
    import shutil
    import tomllib

    folder = Path(folder)
    if not (folder / "loop" / "best.json").is_file():
        raise ValueError(
            f"{folder} holds no run of the loop: `python -m twinfit loop {folder}` "
            "first, with a model whose chi square is near 1 for each degree of freedom"
        )
    best = json.loads((folder / "loop" / "best.json").read_text())["best"]
    table = folder / "loop" / f"residuals_{str(best).split()[-1]}.csv"
    if not table.is_file():
        raise ValueError(
            f"{table} is not there: the loop writes the residuals of each model it fits"
        )
    data = tomllib.loads((folder / "description.toml").read_text())
    offset = float(data.get("problem", {}).get("abscissa_offset", 0.0))
    from .description import ROUNDING

    by_curve = {}
    with table.open() as fh:
        for row in csv.DictReader(fh):
            by_curve.setdefault(row["curve"], []).append(
                (float(row["abscissa"]) + offset, float(row["fitted"]))
            )
    by_curve = {
        c: (np.array([a for a, _ in v]), np.array([f for _, f in v])) for c, v in by_curve.items()
    }

    def fitted_at(curve: str, x: float):
        """The fitted value at the sample of a file nearest x, within the part of a step by which
        the reader may have put a rounded abscissa on its equal steps, description.ROUNDING: matched
        at nine decimals, a file rounded to a millionth found no fitted value."""
        if curve not in by_curve:
            return None
        xs, fs = by_curve[curve]
        j = int(np.argmin(np.abs(xs - x)))
        step = float(np.median(np.diff(np.sort(xs)))) if xs.size > 1 else 0.0
        return (
            float(fs[j])
            if abs(xs[j] - x) <= max(ROUNDING * step, 1e-9 * max(1.0, abs(x)))
            else None
        )

    copy = folder.parent / f"{folder.name}_counts"
    if copy.exists():
        raise ValueError(f"{copy} is there already: counts writes a new copy only")
    shutil.copytree(
        folder,
        copy,
        ignore=shutil.ignore_patterns(
            "loop", "loop.before", "agent", "__pycache__", ".twinfit.lock", COMMAND_LOCK
        ),
    )
    (copy / "agent").mkdir()
    for trace in data.get("trace", []):
        name, (xcol, _) = trace["file"], trace["columns"][:2]
        with (copy / name).open() as fh:
            rows = list(csv.DictReader(fh))
        for row in rows:
            value = fitted_at(trace.get("name", name), float(row[xcol]))
            value = value if value is not None else fitted_at(name, float(row[xcol]))
            if value is None:
                shutil.rmtree(copy)
                raise ValueError(
                    f"the sample at {row[xcol]} of {name} has no fitted value in {table.name}: "
                    "the run of the loop read other curves than these"
                )
            row["sd"] = f"{math.sqrt(max(value, floor)):.6g}"
        with (copy / name).open("w", newline="") as fh:
            out = csv.DictWriter(fh, fieldnames=[k for k in rows[0] if k != "sd"] + ["sd"])
            out.writeheader()
            out.writerows(rows)
    text = (copy / "description.toml").read_text()
    noise = '[noise]\nfrom = "column"\ncolumn = "sd"\n'
    import re as _re

    text = (
        _re.sub(r"(?ms)^\[noise\].*?(?=^\[|\Z)", noise + "\n", text)
        if _re.search(r"(?m)^\[noise\]", text)
        else text.rstrip("\n") + "\n\n" + noise
    )
    (copy / "description.toml").write_text(text)
    return copy


# in the rules and the skill of an agent: what a copy of the package, which no Python has installed,
# asks
FROM_A_COPY = "{{FROM_A_COPY}}"


def copy_said(where: str) -> str:
    """What the rules of a project say of where the package is: nothing where a Python has it
    installed, and where it is a copy, its folder and the PYTHONPATH that each command takes. The
    page named the Python and the folder of the machine that made it, which did not exist on the
    machine that read it."""
    if {"site-packages", "dist-packages"} & set(Path(where).parts):
        return ""
    return (
        " The package is a copy that no Python has installed, the folder "
        f"`{where}/twinfit`: each command takes `PYTHONPATH={where}` in front of it, "
        "or runs from that folder."
    )


# the twin of the recorded traces of RUBIDIUM.md
TWIN = Path(__file__).resolve().parent / "examples" / "rubidium_twin"  # of `guide rubidium`


def the_twin(folder: Path) -> list:
    """Writes the twin of the recorded traces of RUBIDIUM.md into `folder`: its eight synthetic
    traces in traces/, their description, the first model, model.py, and an empty terms/. Their
    truth stays in the package, beside the project, as the truth of a project of the gallery stays
    out of its folder. A file that is already there is refused, so that no work is written over."""
    folder = Path(folder)
    plan = [
        (TWIN / "description.toml", folder / "description.toml"),
        (TWIN / "model.txt", folder / "model.py"),
    ] + [(f, folder / "traces" / f.name) for f in sorted((TWIN / "traces").glob("*.csv"))]
    there = [str(dst) for _, dst in plan if dst.exists()]
    if there:
        raise ValueError(
            f"{', '.join(there[:3])} {'is' if len(there) == 1 else 'are'} already there: "
            "write the twin into a folder of its own"
        )
    (folder / "traces").mkdir(parents=True, exist_ok=True)
    (folder / "terms").mkdir(exist_ok=True)
    for src, dst in plan:
        dst.write_text(src.read_text())
    return [dst for _, dst in plan]


def init(folder: Path, agent: bool = False) -> list:
    """Writes the starting files of a project, a folder that `loop` reads once it is filled: the
    description of the data collection, the first model, a folder for the curves and one for the
    terms. With `agent`, also the rules of the folder and the skill of an AI agent, and a folder for
    its notes. A file that is already there is left as it is and is said to be."""
    folder.mkdir(parents=True, exist_ok=True)
    # agent/: the record of an agent's iterations, which the guide names
    for name in ("traces", "terms", *(["agent"] if agent else [])):
        (folder / name).mkdir(exist_ok=True)
    plan = [
        (HERE / "agent" / "description_template.toml", folder / "description.toml"),
        (HERE / "agent" / "model_template.py", folder / "model.py"),
        (HERE / "agent" / "list_of_terms_template.py", folder / "list_of_terms.py"),
    ]
    if agent:
        skill = folder / ".claude" / "skills" / "twinfit" / "SKILL.md"
        plan += [
            (HERE / "agent" / "CLAUDE_template.md", folder / "CLAUDE.md"),
            (HERE / "agent" / "skill" / "SKILL.md", skill),
        ]
    out = []
    where = str(HERE.parent)  # the folder that holds the package: its path goes into each file
    held = folder / "description.toml"
    # a description that names no model starts from the generic one: a template written beside it
    # made the loop refuse that start
    if held.exists() and not re.search(r"^\s*model\s*=", held.read_text(), re.M):
        # the template beside, under its own name: with none an agent had nothing to start from, and
        # as model.py it made the loop refuse the generic start
        plan = [
            (src, folder / "model_template.py" if dst.name == "model.py" else dst)
            for src, dst in plan
        ]
        out.append(
            f"not written: {folder / 'model.py'}, since the description names no first "
            "model and the loop then starts from the generic one of the package. For a model of "
            f"your own, write model.py from {folder / 'model_template.py'} and add model = "
            '"model.py" under [addenda]'
        )
    for src, dst in plan:
        if dst.exists():
            out.append(f"kept as it is: {dst}")
            continue
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_text(
            src.read_text()
            .replace(FROM_A_COPY, copy_said(where))
            .replace(MARK, where)
            .replace(PYTHON, sys.executable)
        )
        out.append(f"written: {dst}")
    # "Fill description.toml" said of a project whose files were all filled
    ready = all(line.startswith(("kept as it is", "not written")) for line in out)
    out.append(
        "folders: traces/ for the curves, terms/ for the term files"
        + (", agent/ for the notes of an AI agent" if agent else "")
    )
    out.append(
        f"Every starting file was there already and is kept. Next step: python -m twinfit loop {folder}"
        if ready
        else "Next steps: Fill description.toml and model.py, put the curves into traces/ and run "
        f"python -m twinfit loop {folder}\n"
        f"The package is in {where}, and {sys.executable} has numpy and scipy."
    )
    return out


TERM_FILE = """A term file is DIR/terms/01.py, then 02.py and so on, with one term each:

    from twinfit import mechanisms
    term = mechanisms.along("width", "concentration")
    why = "the width of the line grows with the concentration of the sample"

`why` gives the physical reason in at least six words. The loop fits the term files in the order of
their numbers. It retains a term if the fit converges inside its bounds, if the Bayesian information
criterion decreases by more than {TIED}, and if fits of simulated data return the parameters of the
extended model. The criterion is chi square plus the number of parameters times the logarithm of the
number of samples. It is not applied to a term with the line `keep = True`.

An effect that is known from theory and too small to be seen is added with its size and the
uncertainty of this size, as mechanisms.pedestal(4.0, theory=(0.05, 0.01)), and with the line
`hold = True`. It is then not fitted, and its uncertainty is propagated to the other parameters."""


CARD = """A term file, DIR/terms/01.py, then 02.py and so on:

    from twinfit import mechanisms
    term = mechanisms.second(1.5)
    why = "the physical reason for this term, in at least six words"

`python -m twinfit terms` lists the terms of the package.

A term of your own:

    import numpy as np
    from twinfit.mechanisms import Mechanism

    def wrap(model, problem, n):
        # shared[n] is the parameter of the term, and shared[:n] are those of the model before it
        def new(x, shared, own, design):
            shoulder = np.exp(-(((x - own[1]) / 3.0) ** 2))
            return model(x, shared[:n], own, design) + shared[n] * shoulder
        return new

    term = Mechanism("a broad shoulder", "shoulder", "size of the shoulder", 0.0, wrap,
                     formula=r"$f(x) + a\\,e^{-(x - x_0)^2/9}$")
    why = "the physics of the line gives it a broad shoulder"

The arguments are Mechanism(name, family, parameter, start, wrap, lower=-inf, upper=inf, ground="",
theory=None, formula=""). `family` is a free word. `formula` is the term in LaTeX for the figures,
where f is the model before it and a its parameter. `new` may add to the model, multiply it or replace
it by another curve with its background.

An effect with a known size, which is not fitted:

    term = mechanisms.pedestal(4.0, theory=(0.05, 0.01))      # the size and its uncertainty
    hold = True
    why = "the spectrum of the probe has a pedestal of known size"

A term that is retained without the information criterion:

    term = mechanisms.pedestal(4.0)
    keep = True
    why = "the spectrum of the probe has a pedestal under every line"
"""


NAMED = (
    ("widened(0.5)", (lambda design: 0.5,)),
    ("displaced(0.5)", (lambda design: 0.5,)),
    ("pedestal(8)", (8,)),
    ("bent()", ()),
    ("second(1.5)", (1.5,)),
    # each term by the name that the reports print
    ("tail(2, 'upper')", (2, "upper")),
    ("level(1)", (1,)),
    ("periodic(3.0)", (3.0,)),
    ("periodic(3.0, 'sine')", (3.0, "sine")),
    ("along('width', 'concentration')", ("width", "concentration")),
    ("gaussian_width()", ()),
    ("lorentzian_width()", ()),
    ("exponential_width()", ()),
)


def terms() -> str:
    """The terms that a term file can name, read from the docstring of mechanisms.py, and the form
    of a term file."""
    from . import mechanisms

    blocks = mechanisms.__doc__.split("\n\n")
    table = next(b for b in blocks if "along(parameter, key" in b)
    at = next(k for k, b in enumerate(blocks) if b.startswith("The parameter a of pedestal"))
    from .best import TIED

    named = "The names of the terms in the reports:\n\n" + "\n".join(
        f"    {getattr(mechanisms, call.split('(')[0])(*args).name:<46}{call}"
        for call, args in NAMED
    )
    return "\n\n".join(
        ["The terms of the package. Each adds one parameter a to the model:", table]
        + blocks[at : at + 1]
        + [named, TERM_FILE.replace("{TIED}", f"{TIED:g}")]
    )


# the pages that `guide` prints
GUIDES = {
    "": ("agent", "AGENT.md"),
    "manual": ("agent", "MANUAL.md"),
    "agent-tutorial": ("agent", "TUTORIAL.md"),
    "turns": ("agent", "TURNS.md"),
    "examples": ("EXAMPLES.md",),
    "tutorial": ("TUTORIAL.md",),
    "readme": ("README.md",),
    "rubidium": ("RUBIDIUM.md",),
    "continuing": ("CONTINUING.md",),
}


def guide_page(args: list) -> Path | None:
    """The page that `python -m twinfit guide` prints for its arguments, or None for a topic it does
    not hold: an unknown topic, as `tutorial`, once printed the protocol of an agent."""
    topic = " ".join(args)
    return HERE.joinpath(*GUIDES[topic]) if topic in GUIDES else None


def wait(args: list) -> int:
    """`python -m twinfit wait DIR [--timeout S]`: waits, up to S seconds, 540 by default, under the
    ten minutes that the shell of an agent gives a command, for the loop that runs in DIR to end,
    then prints its last page for an agent. Exit 0 when no loop runs there, 2 when one still runs at
    the timeout, with the step that it is in. A loop started a moment before, in the background, is
    given `START` seconds to take its lock."""
    import fcntl
    import json
    import time

    if (
        not args
        or args[0].startswith("--")
        or len(args) not in (1, 3)
        or (len(args) == 3 and args[1] != "--timeout")
    ):
        print("REFUSED: python -m twinfit wait DIR [--timeout S]")
        return 1
    folder, timeout = Path(args[0]), float(args[2]) if len(args) == 3 else 540.0
    if not folder.is_dir():  # a path that is no folder waited ten seconds and said that no loop ran
        print(f"REFUSED: {folder} is no folder")
        return 1
    began = time.time()

    def held(name: str) -> bool:
        lock = folder / name
        if not lock.is_file():
            return False
        with lock.open("a+") as fh:
            try:
                fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                return True
            fcntl.flock(fh, fcntl.LOCK_UN)
            return False

    # the loop's own lock, or that of the command, held to the end of its process, its visual log
    # included
    def running() -> bool:
        return held(".twinfit.lock") or held(COMMAND_LOCK)

    # a loop started a moment before, in the background, has not yet taken its lock
    while not running() and not log_pending(folder) and time.time() - began < min(START, timeout):
        time.sleep(0.5)
    if not running() and not log_pending(folder):
        print(f"no loop runs in {folder}.")
        # a first run refused or stopped leaves no page and no REFUSED.md
        if not (folder / "loop" / "best.md").is_file():
            print(
                "It holds no page of a run: a run started here and refused or stopped "
                "before it wrote one says why in its own output, where it was written."
            )
    else:
        while running() and time.time() - began < timeout:
            time.sleep(5.0)
        if running():
            status = folder / "loop" / "STATUS.json"
            step = json.loads(status.read_text()).get("step", "") if status.is_file() else ""
            print(
                f"the loop still runs in {folder} after {time.time() - began:.0f} seconds"
                + (f", at: {step}" if step else "")
                + ". Run wait again."
            )
            return 2
        while log_pending(folder) and time.time() - began < timeout:
            time.sleep(2.0)
        if log_pending(folder):
            print(
                f"the loop in {folder} ended, and its visual log is still being drawn after "
                f"{time.time() - began:.0f} seconds. Run wait again."
            )
            return 2
        print(
            f"the loop in {folder} ended after {time.time() - began:.0f} seconds of "
            "waiting: " + ended(folder)
        )
    refused = folder / "loop" / "REFUSED.md"
    briefs = (
        sorted((folder / "loop").glob("brief_*.md"), key=lambda p: int(p.stem.split("_")[1]))
        if (folder / "loop").is_dir()
        else []
    )
    # a refused run puts back the pages of the run before it: they are said to be so, not shown as
    # its result
    if refused.is_file():
        print(
            "\n"
            + refused.read_text()
            + ("\nThe brief below is that of the run before it." if briefs else "")
        )
    if briefs:
        print("\n" + briefs[-1].read_text())
    return 0


def command_lock(folder: Path) -> bool:
    """Takes the lock of the loop command on `folder` until its process ends, so that `wait` reads
    the run as running between the release of the loop's own lock and the end of the drawing of its
    visual log. A folder that does not exist is refused by the loop
    itself."""
    import fcntl

    try:
        fh = (Path(folder) / COMMAND_LOCK).open("a+")
    except OSError:
        return False
    try:
        fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        # another command holds it, and the loop's own lock refuses the second run
        fh.close()
        return False
    _HELD.append(fh)
    return True


def ended(folder: Path) -> str:
    """What the end of a run left in `folder`, read on the disk and never assumed: best.md and the
    visual log were said written where a refused run, matplotlib missing or an output for agents
    alone left neither."""
    loop_dir = Path(folder) / "loop"
    if (loop_dir / "REFUSED.md").is_file():
        return "it was refused, and loop/REFUSED.md says why."
    if not (loop_dir / "best.md").is_file():
        return "it wrote no best.md, and its own output, where it was written, says why."
    if (loop_dir / "log.pdf").is_file():
        return "best.md and the visual log, loop/log.pdf, are written."
    return (
        "best.md is written, and no visual log: the description asks the output for "
        "agents alone, matplotlib is not installed, or its drawing failed, as the "
        "loop's own output says."
    )


def literature(args: list) -> int:
    """`python -m twinfit literature DIR`: the brief of the search of the literature that
    `[literature]` of the description asks, for an agent of its model and effort to run, which
    writes DIR/literature.md. The package runs no agent: the data say what the records ask, and the
    papers what the physics may give them."""
    from .description import read

    if len(args) != 1:
        print("REFUSED: python -m twinfit literature DIR")
        return 1
    try:
        d = read(Path(args[0]) / "description.toml")
    except ValueError as why:
        print(f"REFUSED: {why}")
        return 1
    lit = d.literature
    if lit["search"] == "none":
        print(
            'no search of the literature is set: write [literature] search = "local", '
            '"online" or "both" in the description to have one'
        )
        return 0
    where = {
        "local": f"the papers held in {Path(args[0]) / lit['folder']}",
        "online": "online, the journals and the archives of preprints",
        "both": f"the papers held in {Path(args[0]) / lit['folder']}, then online",
    }[lit["search"]]
    agent = "".join(
        f" {words} {lit[key]}"
        for key, words in (("model", "on the model"), ("effort", "at the effort"))
        if lit.get(key)
    )
    print(
        f"A search of the literature, for one agent{agent}.\n\nProblem: {d.name}. {d.what}\nAbscissa: "
        f"{d.abscissa[0]}, in {d.abscissa[1] or 'no unit'}. Value: {d.value[0]}, in "
        f"{str(d.value[1] or 'no unit').rstrip('.')}. Covariates: "
        f"{', '.join(d.covariates) or 'none'}.\n"
        + (f"Words of the researcher: {lit['words']}\n" if lit.get("words") else "")
        + f"\nSearch {where}, for the terms that the physics of this problem gives its "
        "curves: each with its formula, the size that the paper gives with its "
        "uncertainty, how it changes along each covariate, and the paper with its "
        "page. A term that no paper held gives is not written as one. Write them to "
        + str(Path(args[0]) / "literature.md")
        + ", one heading a term, and nothing else: the loop names that file in "
        "best.md, and the terms are written as term files by whoever reads it."
    )
    return 0


def log_pending(folder: Path) -> bool:
    """Whether the loop command still draws the visual log of `folder` after its lock was released:
    the marker loop/LOG_PENDING, written before the drawing and removed after it, with the process
    that draws. A loop killed while it drew left the marker, and `wait` waited its nine minutes on
    every call: the marker counts only while its process lives."""
    marker = Path(folder) / "loop" / "LOG_PENDING"
    if not marker.is_file():
        return False
    try:
        pid = int(marker.read_text().split()[0])
    except (ValueError, IndexError, OSError):  # a marker with no process in it
        return True
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False  # its process is gone
    except PermissionError:
        return True
    return True


def visual_log(folder: Path, quiet: bool = False) -> str:
    """Draws the visual log of the last run in `folder` and says where it is, or why it was not
    drawn: matplotlib absent, or no run. `quiet`, after the loop: matplotlib absent is said in one
    line and is no refusal, since the loop ran."""
    try:
        import matplotlib  # noqa: F401
    except ImportError:
        return (
            (
                "The visual log is not drawn: matplotlib is not installed where this ran. "
                f"`pip install matplotlib`, then python -m twinfit log {folder}"
            )
            if quiet
            else "REFUSED: the visual log needs matplotlib: pip install matplotlib"
        )
    from .log import log

    try:
        made = log(folder)
    except ValueError as why:
        return f"REFUSED: {why}"
    models = len(list((folder / "loop").glob("model_*.json")))
    return (
        f"Visual log: {folder / 'loop' / 'log.pdf'}, {len(made)} slides for {models} "
        f"model{'s' * (models != 1)}. The figures are in {folder / 'loop' / 'log'}."
    )


def main(argv: list) -> int:
    """Each command, or a sentence where it asks for a module that Windows does not have."""
    try:
        return _main(argv)
    except ImportError as err:
        if err.name not in ("fcntl", "resource"):
            raise
        print(
            "REFUSED: Twinfit runs on Linux and macOS. On Windows install it in the Windows Subsystem "
            "for Linux"
        )
        return 1


def _main(argv: list) -> int:
    if argv in (["--version"], ["-V"]):  # printed the usage and ended 1
        from .version import __version__

        print(__version__)
        return 0
    # asked for help: the usage, and no command run on a folder named --help
    if set(argv) & {"--help", "-h", "help"} or not argv:
        print(__doc__)
        return 0
    if argv == ["terms"]:
        print(terms())
        return 0
    if argv[:1] == ["counts"]:
        floor = 1.0
        if len(argv) == 4 and argv[2] == "--floor":
            floor = float(argv[3])
        elif len(argv) != 2:
            print(
                "REFUSED: counts takes the folder, as `python -m twinfit counts DIR`, and "
                "with `--floor F` the least count whose root is a noise"
            )
            return 1
        try:
            made = counts(Path(argv[1]), floor)
        except ValueError as why:
            print(f"REFUSED: {why}")
            return 1
        print(
            f"Written: {made}\n"
            "The column sd of each curve holds the square root of the fitted number of counts, and the "
            f"description uses it as the noise.\nNext step: python -m twinfit loop {made}"
        )
        return 0
    if argv[:1] == ["thin"]:
        if len(argv) != 3 or not argv[2].isdigit():
            print(
                "REFUSED: thin takes the folder and N, as `python -m twinfit thin DIR 10`, "
                "and keeps one sample in every N"
            )
            return 1
        try:
            made = thin(Path(argv[1]), int(argv[2]))
        except ValueError as why:
            print(f"REFUSED: {why}")
            return 1
        print("\n".join(f"Written: {m}" for m in made))
        import tomllib

        text = (Path(argv[1]) / "description.toml").read_text()
        phi = stated_correlation(text)
        if phi is not None:
            left = phi ** int(argv[2])
            grows = (
                "Its standard errors are larger, since it has fewer samples. Its description "
                + (
                    f"states the correlation of its own neighbors, {left:.2g}."
                    if left >= NEXT_TO_NONE
                    else "takes its samples as independent."
                )
            )
        elif tomllib.loads(text).get("noise", {}).get("correlated"):
            grows = "Its standard errors are larger, since it has fewer samples."
        else:
            grows = (
                f"Its standard errors are larger by about the square root of {argv[2]}, since the "
                "correlated samples of the full data gave too small ones."
            )
        print(
            f"Each copy contains one sample in {argv[2]}. {grows}\n"
            "Next step: run the loop on each copy. Retain a term only if all copies retain it, and give "
            "half the range of the copies beside the standard error of a value."
        )
        return 0
    # what every family of statistics reads, and which sees which systematic
    if argv[:1] == ["matrix"]:
        if len(argv) != 2 or argv[1].startswith("--"):
            print(
                "REFUSED: matrix takes the folder alone, as `python -m twinfit matrix DIR`: "
                "it reads the model that the term files of DIR give, as scan does, and runs "
                "no twin"
            )
            return 1
        import warnings
        from .loop import matrix, matrix_page

        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                out = matrix(Path(argv[1]))
        except ValueError as why:
            print(f"REFUSED: {why}")
            return 1
        print(matrix_page(out), end="")
        return 0
    if argv[:1] == ["traces"]:  # the number of traces for a target bar
        targets = dict(a.split("=", 1) for a in argv[2:] if "=" in a)
        if len(argv) < 3 or len(targets) != len(argv[2:]) or argv[1].startswith("--"):
            print(
                "REFUSED: traces takes the folder and one target for the standard error of each "
                "shared parameter, as `python -m twinfit traces DIR width=0.002`"
            )
            return 1
        import warnings
        from .loop import model_of
        from .traces import page, traces_for

        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                problem, result, _, used, _, _ = model_of(Path(argv[1]))
                out = traces_for(problem, result, {k: float(v) for k, v in targets.items()})
        except ValueError as why:
            # a parameter that the model has not, a bar that is no number, a folder that is no
            # project
            print(f"REFUSED: {why}")
            return 1
        print(page(out, len(problem.records), used), end="")
        return 0
    # a scan with no values printed the whole usage
    if argv[:1] == ["scan"] and len(argv) in (2, 3):
        print(
            "REFUSED: scan takes the folder, the term with x in the place of the number "
            'scanned, and the values of x, as `python -m twinfit scan DIR "second(x)" '
            "1 1.5 2`"
        )
        return 1
    if argv[:1] == ["scan"] and len(argv) >= 4:
        import warnings
        from .loop import scan

        options = [v for v in argv[3:] if v.startswith("--")]
        if options:  # REFUSED: could not convert string to float: '--sets'
            print(
                "REFUSED: scan takes the folder, the term and its values alone, and no "
                f"option: {', '.join(options)}. It runs no twin, so it reads no sets"
            )
            return 1
        try:
            # a fit that cannot give a bar printed a warning of numpy into the table
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                out = scan(Path(argv[1]), argv[2], [float(v) for v in argv[3:]])
        except ValueError as why:
            print(f"REFUSED: {why}")
            return 1
        except TypeError as why:  # a term written with too few numbers ended in a traceback
            print(
                f"REFUSED: {argv[2]} is not a term of the package with x in the place of one "
                f"of its numbers: {why}. `python -m twinfit terms` lists each term with its "
                'numbers, as along("width", "concentration", x), whose x is the power'
            )
            return 1
        from .details import scan_said

        print(scan_said(out, argv[1]))
        return 0
    if argv[:1] == ["guide"]:
        page = guide_page(argv[1:])
        if page is None:
            print(
                f"REFUSED: no guide {' '.join(argv[1:])!r}: `python -m twinfit guide` takes "
                f"nothing, or one of {', '.join(t for t in GUIDES if t)}",
                file=sys.stderr,
            )
            return 2
        print(page.read_text())
        if argv[1:] in (["tutorial"], ["readme"], ["examples"], ["rubidium"], ["agent-tutorial"]):
            # where an installed package keeps it
            print(f"This page is the file {page}.")
        if argv[1:] == ["rubidium"]:
            # what the page and the README promise
            print(
                "Its figures are the files of the folder "
                f"{page.parent / 'examples' / page.stem.lower()}."
            )
        return 0
    if argv[:1] == ["walk"]:
        from .examples.walkthrough import walk

        try:
            walk(
                argv[1] if len(argv) > 1 else "one block wider", argv[2] if len(argv) > 2 else None
            )
        except KeyError as why:
            # KeyError: 'nonsense', the only trace of the code in 25 mistakes of a newcomer
            from .examples.two_scales import HIDDEN

            print(
                f"REFUSED: walk hides no term {why}: it hides one of "
                f"{', '.join(repr(h) for h in HIDDEN)}"
            )
            return 1
        return 0
    # how to write a term, in one page: an agent read the source of the package to learn it
    if argv == ["card"]:
        print(CARD)
        return 0
    # a command that waits for a running loop: an agent spent a quarter of its tokens on steps that
    # only waited
    if argv[:1] == ["wait"]:
        return wait(argv[1:])
    if argv[:1] == ["literature"]:  # the brief of the search of the literature
        return literature(argv[1:])
    if argv[:1] == ["log"]:  # the visual log of a run
        if len(argv) != 2 or argv[1].startswith("--"):
            print("REFUSED: python -m twinfit log DIR, the folder of a project whose loop has run")
            return 1
        said = visual_log(Path(argv[1]))
        print(said)
        return 0 if not said.startswith("REFUSED") else 1
    if argv[:1] == ["turnlog"] and len(argv) == 2:  # the visual log of the turns, ten slides each
        from .turnlog import draw

        said = draw(Path(argv[1]))
        print(said)
        return 0 if not said.startswith("REFUSED") else 1
    # one turn, for the choice of the next term
    if argv[:1] == ["turn"] and len(argv) >= 2 and not argv[1].startswith("--"):
        alone = "--alone" in argv[2:]  # a researcher with no helper to ask
        rest = [a for a in argv[2:] if a != "--alone"]
        opts = dict(zip(rest[::2], rest[1::2]))
        if len(rest) % 2 or set(opts) - {"--sets"}:
            print("REFUSED: python -m twinfit turn DIR [--sets S] [--alone]")
            return 1
        import warnings
        from .turns import run as one_turn

        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                sets = int(opts.get("--sets", 30))
                one_turn(Path(argv[1]), sets=sets, reviews=not alone, sizes=not alone)
        except (
            ValueError,
            FileNotFoundError,
            ArithmeticError,
            RuntimeError,
            __import__("numpy").linalg.LinAlgError,
        ) as why:
            print(f"REFUSED: {why}")
            return 1
        print((Path(argv[1]) / "turns" / "page.md").read_text())
        return 0
    if argv[:1] == ["try"]:  # quick fits outside a turn, each kept for the log
        alone = "--alone" in argv[2:]
        files = [a for a in argv[2:] if a != "--alone"]
        if not files or any(a.startswith("--") for a in [argv[1], *files]):
            print(
                "REFUSED: python -m twinfit try DIR FILE[+FILE] ... [--alone], each FILE a term "
                "file, two joined by + fitted together"
            )
            return 1
        import warnings
        from .turns import attempt, said_of

        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                print(
                    said_of(
                        attempt(
                            Path(argv[1]),
                            [[f for f in a.split("+") if f] for a in files],
                            sizes=not alone,
                        )
                    )
                )
        except (
            ValueError,
            FileNotFoundError,
            ArithmeticError,
            RuntimeError,
            __import__("numpy").linalg.LinAlgError,
        ) as why:
            print(f"REFUSED: {why}")
            return 1
        return 0
    if argv[:1] == ["loop"] and len(argv) >= 2 and argv[1].startswith("--"):
        print(
            "REFUSED: the folder comes first, then the options: python -m twinfit loop "
            f"DIR {' '.join(argv[1:])}"
        )
        return 1
    if argv[:1] == ["loop"] and len(argv) >= 2:
        # first, before the imports of the loop, which a ten seconds' grace of `wait` must not wait
        # out
        command_lock(Path(argv[1]))
        from . import loop as the_loop
        from .loop import run

        # each step as it starts, on the error stream, so that the output stays the summary
        the_loop.TALK = lambda text: print(text, file=sys.stderr, flush=True)
        # the package's own list, read only where the researcher asks it
        dictionary = "--dictionary" in argv[2:]
        argv = argv[:2] + [a for a in argv[2:] if a != "--dictionary"]
        opts = dict(zip(argv[2::2], argv[3::2]))
        if len(argv[2:]) % 2 or set(opts) - {"--n", "--sets", "--max-seconds", "--workers"}:
            print(__doc__)
            return 1
        import warnings

        try:
            # a start that a search leaves printed a warning of numpy before the refusal in words
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                # a budget of seconds
                out = run(
                    Path(argv[1]),
                    n=int(opts.get("--n", 10)),
                    sets=int(opts.get("--sets", 30)),
                    max_seconds=float(opts["--max-seconds"]) if "--max-seconds" in opts else None,
                    # the twins of the proposals side by side
                    dictionary=dictionary,
                    **({"workers": int(opts["--workers"])} if "--workers" in opts else {}),
                )
        except KeyError as why:
            # REFUSED: 'pressure', where a term of the researcher read a setting that the curves do
            # not carry
            print(
                f"REFUSED: the model or a term reads {why} where it is not, most often from "
                "`design`, the settings of a curve: the settings are those that the "
                "description gives each trace"
            )
            return 1
        except (
            ValueError,
            FileNotFoundError,
            ArithmeticError,
            RuntimeError,
            __import__("numpy").linalg.LinAlgError,
        ) as why:
            # a refusal is said in its words, with no trace of the code, and a fault that the model
            # raises too
            print(f"REFUSED: {why}")
            return 1
        from .details import run_said

        print(run_said(out, Path(argv[1])))
        from .description import read as described

        try:
            people = "people" in described(Path(argv[1]) / "description.toml").output
        except (OSError, ValueError):
            # a run that a program stands in for, with no description to read
            people = True
        if people:  # the visual log for people
            # drawn after the lock of the loop is released: `wait` waits for it
            pending = Path(argv[1]) / "loop" / "LOG_PENDING"
            # a run of --n 0 on a folder with no loop yet has no loop/ to hold the marker
            pending.parent.mkdir(parents=True, exist_ok=True)
            # its process, so that a loop killed while it draws leaves no marker that `wait` waits
            # on
            pending.write_text(f"{os.getpid()} the visual log is being drawn\n")
            try:
                print(visual_log(Path(argv[1]), quiet=True))
            finally:
                pending.unlink(missing_ok=True)
        else:
            print(
                f"For an agent: {Path(argv[1]) / 'loop'}/brief_K.md, one page for each model. No visual "
                "log is drawn, since the description asks for the output for agents only."
            )
        if out.get("misnamed"):
            print(
                f"Not used: {', '.join('terms/' + n for n in out['misnamed'])}. The name of a term file "
                "is a number of two digits, for example terms/02.py."
            )
        if out.get("not_read_past_n"):
            print(
                f"Not used: {', '.join('terms/' + n for n in out['not_read_past_n'])}, because of the "
                f"option --n {out['n']}."
            )
        if out.get("not_read"):
            print(
                f"Not used: {', '.join(out['not_read'])}, since {Path(out['write_next']).name} is "
                "missing and the term files are used in the order of their numbers."
            )
        return 0
    # the twin of the recorded traces of RUBIDIUM.md
    if argv[:1] == ["example"] and argv[1:2] == ["rubidium"] and len(argv) == 3:
        try:
            written = the_twin(Path(argv[2]))
        except ValueError as why:
            print(f"REFUSED: {why}")
            return 1
        curves = sum(1 for p in written if p.parent.name == "traces")
        print(
            f"Written to {argv[2]}: description.toml, model.py, terms/ and {curves} simulated curves "
            f"in traces/, with the settings and the noise of the recorded curves of RUBIDIUM.md. The "
            f"simulated values are in {TWIN / 'truth.json'}.\nNext step: python -m twinfit loop {argv[2]}"
        )
        return 0
    if argv[:1] == ["example"] and len(argv) in (3, 5, 7):
        from .examples import fields, gallery

        options = dict(zip(argv[3::2], argv[4::2]))  # --noise L and --kind K
        if set(options) - {"--noise", "--kind"} or (options and argv[1] not in gallery.EXAMPLES):
            print(
                "REFUSED: an example of the gallery takes --noise, a multiple of its own "
                "noise, 0 for none, and --kind, white or correlated: python "
                "-m twinfit example clock DIR --noise 3 --kind correlated"
            )
            return 1
        if argv[1] in gallery.EXAMPLES:  # an example of the gallery
            try:
                level = float(options.get("--noise", 1.0))
                gallery.write(argv[1], Path(argv[2]), level, options.get("--kind"))
            except ValueError as why:
                print(f"REFUSED: {why}")
                return 1
            kind = options.get("--kind") or gallery.kinds_of(argv[1])[0]
            noise = (
                "without noise"
                if level == 0
                else {
                    "white": "with white noise",
                    "correlated": "with a noise that is correlated over neighboring samples",
                    "counts": "with the noise of a photon counter",
                }[kind]
                + ("" if level == 1 else f", {level:g} times as large as in the example")
            )
            print(
                f"Written to {argv[2]}, {noise}: description.toml, model.py, terms/ and the curves in "
                "traces/. twinfit/EXAMPLES.md gives the simulated values and the result.\n"
                f"Next step: python -m twinfit loop {argv[2]}"
            )
            return 0
        # the refusal named the two examples of fields.py and not the nine of the gallery
        if argv[1] not in fields.FIELDS:
            print(
                f"REFUSED: there is no example {argv[1]!r}. The examples are "
                f"{', '.join(list(fields.FIELDS) + list(gallery.EXAMPLES))}, and `python -m "
                "twinfit guide examples` describes them"
            )
            return 1
        try:
            written = fields.write(argv[1], Path(argv[2]))
        except ValueError as why:
            print(f"REFUSED: {why}")
            return 1
        curves = sum(1 for p in written if p.parent.name == "traces")
        print(
            f"Written to {argv[2]}: description.toml, model.py, terms/ and {curves} curves in traces/.\n"
            f"Next step: python -m twinfit loop {argv[2]}"
        )
        return 0
    if argv[:1] == ["init"] and len([a for a in argv if a != "--agent"]) == 2:
        folder = next(a for a in argv[1:] if a != "--agent")
        print("\n".join(init(Path(folder), agent="--agent" in argv)))
        return 0
    print(__doc__)
    return 1


def entry() -> None:
    """The command `twinfit` of an installed package, the same as `python -m twinfit`."""
    sys.exit(main(sys.argv[1:]))  # the words after the command


if __name__ == "__main__":
    entry()
