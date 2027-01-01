"""Names kept in version 1: the names, the commands and the files of `interface.json` stay, and a later
version 1.x can only add to them. A name that goes away, or a parameter that changes its place,
fails here and asks for version 2."""

import importlib
import inspect
import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import twinfit

KEPT = json.loads((Path(__file__).parent / "interface.json").read_text())


@pytest.mark.parametrize("name", sorted(KEPT["python"]))
def test_a_name_is_there_and_takes_what_it_took(name):
    module, _, attribute = name.rpartition(".")
    found = getattr(importlib.import_module(module), attribute)
    now, kept = list(inspect.signature(found).parameters), KEPT["python"][name]
    assert [p for p in now if p in kept] == kept, f"{name} took {kept} and takes {now}"
    needed = [
        p.name
        for p in inspect.signature(found).parameters.values()
        if p.default is p.empty and p.kind not in (p.VAR_POSITIONAL, p.VAR_KEYWORD)
    ]
    assert not set(needed) - set(kept), (
        f"{name} needs {sorted(set(needed) - set(kept))}, which a program of version "
        "1.0 does not give"
    )


@pytest.mark.parametrize("name", sorted(KEPT["python"]))
def test_the_docstring_describes_every_argument(name):
    """As the manual says."""
    module, _, attribute = name.rpartition(".")
    found = getattr(importlib.import_module(module), attribute)
    listed = inspect.getdoc(found).split("Parameters\n----------\n")[1].split("\n\n")[0]
    named = [
        word.strip()
        for line in listed.splitlines()
        if not line.startswith(" ")
        for word in line.split(" : ")[0].split(",")
    ]
    assert sorted(named) == sorted(inspect.signature(found).parameters)


@pytest.mark.parametrize("command", sorted(KEPT["commands"]))
def test_a_command_is_there_with_its_options(command):
    from twinfit import __main__ as line

    said = line.__doc__
    assert f"python -m twinfit {command}" in said
    for option in KEPT["commands"][command]:
        assert option in said, f"{command} had the option {option}"


def test_a_description_may_hold_what_it_could_hold():
    from twinfit.description import KEYS, NOISE

    for table, keys in KEPT["description"].items():
        assert set(keys) <= set(KEYS[table]), table
    assert set(KEPT["noise"]) <= set(NOISE)


def test_a_project_of_version_1_is_read_with_either_spelling(tmp_path):
    """The files of a project as 1.0 reads them, and the same with the other spelling of center and
    neighbors."""
    from twinfit import loop

    x, got = np.linspace(-5.0, 5.0, 101), []
    for spelled in (("CENTRE", "centre", "neighbours"), ("CENTER", "center", "neighbors")):
        folder = tmp_path / spelled[0]
        (folder / "traces").mkdir(parents=True)
        for k, field in enumerate((1.0, 2.0, 3.0)):
            y = 1.0 / (1.0 + x**2) + 0.01 * np.random.default_rng(k).standard_normal(x.size)
            (folder / "traces" / f"{k}.csv").write_text(
                "x,y\n" + "\n".join(f"{a:.6f},{b:.6f}" for a, b in zip(x, y)) + "\n"
            )
        (folder / "description.toml").write_text(
            """[problem]
name = "a line"
what = "one line at three fields"
abscissa = "detuning"
abscissa_unit = "MHz"
value = "signal"
value_unit = "V"

[covariates.field]
unit = "G"

"""
            + "".join(
                f"""[[trace]]
file = "traces/{k}.csv"
columns = ["x", "y"]
field = {field}

"""
                for k, field in enumerate((1.0, 2.0, 3.0))
            )
            + f"""[noise]
from = "{spelled[2]}"

[addenda]
model = "model.py"
"""
        )
        (folder / "model.py").write_text(f"""SHARED = ("width",)
OWN = ("height", "place", "level")
START_SHARED = [1.5]
BOUNDS_SHARED = ([0.1], [5.0])
HELD = {{}}
NAME = "one line"
{spelled[0]} = "place"


def model(x, shared, own, design):
    return own[0] / (1.0 + ((x - own[1]) / shared[0]) ** 2) + own[2]


def start_own(record):
    return [1.0, 0.1, 0.0]


def {spelled[1]}(shared, own, design):
    return own[1]
""")
        _, problem, places = loop.initial(folder)
        assert places == "place" and problem.centre([1.0], [1.0, 0.25, 0.0], {}) == 0.25
        got.append(twinfit.fit(problem))
    assert got[0].converged and abs(got[0].shared[0] - 1.0) < 5.0 * got[0].sd[0]
    assert not [name for name in KEPT["what a fit gives"] if not hasattr(got[0], name)]
    assert np.array_equal(got[0].shared, got[1].shared) and np.array_equal(got[0].sd, got[1].sd)


def test_the_results_keep_their_fields(tmp_path):
    """The five-minute example, with the fields that a program may read."""
    from twinfit import loop
    from twinfit.examples import gallery

    gallery.write("clock", tmp_path / "clock")
    loop.run(tmp_path / "clock", n=0, sets=30, workers=1)
    for name, fields in KEPT["results"].items():
        got = json.loads((tmp_path / "clock" / "loop" / name).read_text())
        for field in fields:
            at = got
            for key in field.split("."):
                at = next(iter(at.values())) if key == "*" else at[key]


def test_the_first_page_quotes_the_first_run(tmp_path):
    """The two commands of the first page, and the result that the page quotes from them."""
    from twinfit import loop
    from twinfit.__main__ import main

    page = (Path(__file__).resolve().parents[1] / "README.md").read_text(encoding="utf-8")
    quoted = page.split("For this example it concludes:\n\n> ")[1].split("\n")[0]
    main(["example", "nmr", str(tmp_path / "my_nmr")])
    loop.run(tmp_path / "my_nmr")
    assert quoted in (tmp_path / "my_nmr" / "loop" / "report.md").read_text(encoding="utf-8")


def test_the_docstring_of_the_package_names_every_module():
    home = Path(twinfit.__file__).parent
    modules = [p.name for p in sorted(home.glob("*.py")) if p.name != "__init__.py"]
    assert [m for m in modules if f"    {m} " not in twinfit.__doc__] == []


def test_every_picture_of_the_package_is_shown_by_one_of_its_pages():
    """A picture that no page shows any longer is only weight in the wheel."""
    home = Path(twinfit.__file__).parent
    pages = "".join(p.read_text(encoding="utf-8") for p in home.rglob("*.md"))
    assert [p.name for p in sorted(home.rglob("*.png")) if p.name not in pages] == []


def test_the_number_of_the_version_is_the_one_that_this_file_keeps():
    assert twinfit.__version__.split(".")[0] == KEPT["version"].split(".")[0], (
        "a new major version writes interface.json again"
    )


def in_the_first_curve(folder, line: int | None, text: str = ""):
    """Another text in one line of the first curve, or only so many lines of it."""
    path = sorted((folder / "traces").glob("*.csv"))[0]
    rows = path.read_text(encoding="utf-8").splitlines()
    if line is None:
        rows = rows[:2]
    else:
        rows[line - 1] = rows[line - 1].split(",")[0] + text
    path.write_text("\n".join(rows) + "\n", encoding="utf-8")


def in_the_description(folder, old: str, new: str):
    path = folder / "description.toml"
    page = path.read_text(encoding="utf-8")
    assert old in page
    path.write_text(page.replace(old, new, 1), encoding="utf-8")


def with_a_model(folder, code: str):
    path = folder / "model.py"
    path.write_text(path.read_text(encoding="utf-8") + "\n\n" + code, encoding="utf-8")


@pytest.mark.parametrize(
    "change, asked, said",
    [
        (in_the_first_curve, (52, ","), r"line 52: no value of intensity"),
        (
            in_the_first_curve,
            (52, ",over"),
            r"line 52: the intensity is 'over', which is not a num",
        ),
        (in_the_first_curve, (52, ",0,5"), r"line 52: more values than the 2 columns"),
        (in_the_first_curve, (None,), r"temperature_290\.csv holds one line of values"),
        (
            in_the_description,
            ("temperature = 290\n", 'temperature = "290 K"\n'),
            r"temperature = '290 K' is a text",
        ),
        (
            with_a_model,
            ("whole = model\n\n\ndef model(*given):\n    return whole(*given)[:-1]\n",),
            r"for the 401 samples of traces/temperature_290\.csv the model gives 400 values",
        ),
    ],
)
def test_a_broken_project_is_refused_with_its_file_and_line(tmp_path, change, asked, said):
    from twinfit import loop
    from twinfit.examples import fields

    fields.write("nmr", tmp_path / "nmr")
    change(tmp_path / "nmr", *asked)
    with pytest.raises(ValueError, match=said):
        loop.initial(tmp_path / "nmr")


def test_a_file_of_a_spreadsheet_with_a_byte_order_mark_is_read(tmp_path):
    from twinfit import loop
    from twinfit.examples import fields

    fields.write("nmr", tmp_path / "nmr")
    path = sorted((tmp_path / "nmr" / "traces").glob("*.csv"))[0]
    path.write_text(path.read_text(encoding="utf-8"), encoding="utf-8-sig")
    assert loop.initial(tmp_path / "nmr")[1].records[0].x.size == 401


def test_a_system_without_fcntl_gets_a_sentence():
    """Windows has no such module, and every command that locks a file ended in a traceback."""
    ran = subprocess.run(
        [
            sys.executable,
            "-c",
            "import sys; sys.modules['fcntl'] = None; from twinfit.__main__ import main; "
            "sys.exit(main(['loop', '.']))",
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert ran.returncode == 1 and "Windows Subsystem for Linux" in ran.stdout, ran.stderr[-300:]


def test_the_page_of_the_interface_is_what_the_code_gives():
    program = Path(__file__).resolve().parents[1] / "docs" / "make_interface.py"
    if not program.is_file():
        pytest.skip("the page is in the public repository")
    done = subprocess.run(
        [sys.executable, str(program), "--check"], capture_output=True, text=True, timeout=120
    )
    assert done.returncode == 0, done.stdout + done.stderr
    page = (program.parent / "INTERFACE.md").read_text(encoding="utf-8")
    assert all(page.count(f"\n### `{name}`\n") == 1 for name in KEPT["python"])


def test_the_page_of_a_version_links_to_the_files_of_this_version():
    """The page that PyPI keeps for a version shows the figures and the pages of its own tag, and
    not those of a later one."""
    page = (Path(twinfit.__file__).parent / "PAGE.md").read_text(encoding="utf-8")
    at = re.findall(r"MichelangeloDondi/twinfit/(?:blob/|tree/)?(main|v\d[\w.]*)/", page)
    assert len(at) > 20 and set(at) == {f"v{twinfit.__version__}"}
    assert f"version {twinfit.__version__} (" in page
