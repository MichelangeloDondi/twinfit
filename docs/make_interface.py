"""Writes INTERFACE.md, the functions and classes that version 1 keeps, from their documentation.

python docs/make_interface.py             writes the page
python docs/make_interface.py --check     ends without error if the page is what the code gives
"""

import ast
import importlib
import inspect
import json
import re
import sys
import textwrap
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAGE = HERE / "INTERFACE.md"
NAMES = HERE.parent / "tests" / "interface.json"
SECTIONS = ("Parameters", "Returns", "Raises", "Notes")
COMMON = ("ground", "theory")  # described once, at the class `Mechanism`
LINE = 100  # the length of a line in pyproject.toml
HEAD = """# Python interface

This page lists the functions and classes that every version 1 keeps, with their parameters. It is written from the documentation in the code by [`make_interface.py`](make_interface.py). The [manual](../twinfit/README.md#python-interface) shows how to use them, and `help(twinfit.fit)` prints the same text in Python.
"""
CHAPTERS = {
    "Curves, model and fit": lambda name: name.count(".") == 1,
    "Runs and projects": lambda name: name.count(".") > 1 and ".mechanisms." not in name,
    "Terms": lambda name: ".mechanisms." in name,
}
INTRO = {
    "Terms": "![The effect of twelve terms on one line](figures/terms.png)\n\n"
    "**Figure 1.** *Effect of each term on a calculated Lorentzian line of width 1, before (dashed) "
    "and after (blue). The sizes are chosen large to be visible. For `bent` the line stands away from "
    "the middle of the abscissa. For `along` the line is shown at the lowest (light) and at the "
    "highest (dark) of three settings.*\n\n"
    "A file in `terms/` assigns one of these terms to `term`. The functions return a `Mechanism`. "
    "Their parameters `ground` and `theory` are those of `Mechanism` and are not repeated below."
}


def call(name: str, of) -> str:
    """The call of a function with the names and the default values of its parameters, in the
    style of `ruff format`, which also formats the programs inside a page."""
    if inspect.isclass(of):
        words = [
            p.name if p.default is p.empty else f"{p.name}={value(p.default)}"
            for p in inspect.signature(of).parameters.values()
        ]
    else:
        args = ast.parse(textwrap.dedent(inspect.getsource(of))).body[0].args
        plain = args.posonlyargs + args.args
        given = [None] * (len(plain) - len(args.defaults)) + args.defaults
        named = list(zip(plain, given)) + list(zip(args.kwonlyargs, args.kw_defaults))
        words = [a.arg if d is None else f"{a.arg}={written(d)}" for a, d in named]
    inside = ", ".join(words)
    if len(name) + len(inside) + 2 <= LINE:
        return f"{name}({inside})"
    if len(inside) + 4 <= LINE:
        return f"{name}(\n    {inside}\n)"
    return f"{name}(\n" + "".join(f"    {word},\n" for word in words) + ")"


def written(default: ast.expr) -> str:
    """A default value as it is written in the code, with double quotes."""
    if isinstance(default, ast.Constant) and isinstance(default.value, str):
        return json.dumps(default.value, ensure_ascii=False)
    return ast.unparse(default)


def value(default) -> str:
    """A default value of a dataclass as it is written in a call."""
    if isinstance(default, str):
        return json.dumps(default, ensure_ascii=False)
    return "{}" if repr(default) == "<factory>" else repr(default)


def parts(text: str) -> dict:
    """{a section of a documentation string: its lines}, with "" for the text before the first."""
    out, now, lines = {"": []}, "", text.split("\n")
    for k, line in enumerate(lines):
        if line in SECTIONS and k + 1 < len(lines) and set(lines[k + 1]) == {"-"}:
            now = line
            out[now] = []
        elif not (line and set(line) == {"-"}):
            out[now].append(line)
    return out


def entries(lines: list) -> list:
    """[(a name with its type, its explanation)] of a section with indented explanations."""
    out = []
    for line in lines:
        if line and not line.startswith(" "):
            out.append((line, []))
        elif line.strip():
            out[-1][1].append(line.strip())
    return [(name, " ".join(words)) for name, words in out]


def paragraphs(lines: list) -> str:
    """Wrapped lines as paragraphs of one line each. Indented lines stay as they are."""
    blocks = re.split(r"\n\s*\n", "\n".join(lines).strip("\n"))
    return "\n\n".join(
        b if b.startswith("    ") else " ".join(b.split()) for b in blocks if b.strip()
    )


def entry(name: str) -> str:
    """The part of the page on one function or class."""
    module, _, last = name.rpartition(".")
    of = getattr(importlib.import_module(module), last)
    text = parts(inspect.getdoc(of) or "")
    out = [f"### `{name}`", "```python\n" + call(name, of) + "\n```", paragraphs(text[""])]
    if "Parameters" in text:
        rows = []
        for names, words in entries(text["Parameters"]):
            names, _, kind = names.partition(" : ")
            if names in COMMON and ".mechanisms." in name and not inspect.isclass(of):
                continue
            listed = ", ".join(f"`{n.strip()}`" for n in names.split(","))
            rows.append(f"- {listed}" + (f" ({kind})" if kind else "") + f": {words}")
        out += ["Parameters:\n\n" + "\n".join(rows)] if rows else []
    if "Returns" in text:
        out += [f"Returns ({kind}): {words}" for kind, words in entries(text["Returns"])]
    if "Raises" in text:
        out += [f"Raises `{kind}`: {words}" for kind, words in entries(text["Raises"])]
    if "Notes" in text:
        out.append(paragraphs(text["Notes"]))
    return "\n\n".join(out)


def page() -> str:
    """The whole page."""
    names = json.loads(NAMES.read_text(encoding="utf-8"))["python"]
    out = [HEAD.strip()]
    for chapter, inside in CHAPTERS.items():
        out.append(f"## {chapter}")
        out += [INTRO[chapter]] if chapter in INTRO else []
        out += [entry(name) for name in names if inside(name)]
    return "\n\n".join(out) + "\n"


if __name__ == "__main__":
    if sys.argv[1:] == ["--check"]:
        same = PAGE.is_file() and PAGE.read_text(encoding="utf-8") == page()
        print(f"{PAGE.name} is {'' if same else 'NOT '}what the code gives")
        sys.exit(0 if same else 1)
    PAGE.write_text(page(), encoding="utf-8")
    print(f"written: {PAGE.name}")
