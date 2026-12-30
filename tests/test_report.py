"""The report of a run on one page, `loop/report.md`: what it says, its length, its figure and its words."""

import re
import subprocess
import sys

import numpy as np
import pytest

from twinfit import Problem, Record, figures, fit, log, loop, report, slides, summary, turnlog
from twinfit.examples import fields, gallery
from twinfit.summary import terms_said

# words of the program that a reader of the literature does not know, and turns of phrase that have no
# place in a report
NOT_THERE = (
    r"\btwin\b|\bbars?\b|\bscatters?\b|\brecords ask\b|\bin short\b|\brather than\b|\binstead of\b"
    r"|, not [a-z]|;|\u2014|\bbeyond the\b|\bmisfit\b|\bcosts?\b"
)
NMR_TERM = """from twinfit import mechanisms

term = mechanisms.along("width", "temperature")
why = "the proton exchanges with the solvent faster as the sample warms, which widens the line"
"""


def report_of(home, **asked) -> str:
    loop.run(home, sets=30, **asked)
    return (home / "loop" / "report.md").read_text(encoding="utf-8")


def prose(page: str) -> str:
    """The sentences of the page without its picture, its caption and its files."""
    kept = [p for p in page.split("\n\n") if not p.startswith(("#", "![", "**Figure"))]
    return re.sub(r"`[^`]*`", "", "\n".join(kept))


@pytest.fixture(scope="module")
def nmr(tmp_path_factory):
    """The example of the README: its first model, and the same with the term that it lacks."""
    home = tmp_path_factory.mktemp("nmr") / "my_nmr"
    fields.write("nmr", home)
    first = report_of(home)
    (home / "terms").mkdir(exist_ok=True)
    (home / "terms" / "01.py").write_text(NMR_TERM, encoding="utf-8")
    return first, report_of(home), home


def test_the_report_says_where_the_model_fails_and_names_no_cause(nmr):
    first, _, home = nmr
    assert "The four curves were jointly fitted" in first
    assert "lies 6 standard deviations above one, so the model is incomplete" in first
    assert re.search(
        r"curves change with temperature, with excesses of [\d.]+ and [\d.]+ \(Fig\. 1b\)", first
    )
    assert "What is missing from the model therefore changes" in first
    assert "Its physical origin is to be proposed by the researcher." in first
    assert "The result is provisional, since the model is incomplete." in first
    assert "| " not in first  # one parameter needs no table
    assert "](report.png)" in first
    assert (home / "loop" / "report.pdf").read_bytes()[:4] == b"%PDF"


def test_the_report_of_a_complete_model_gives_its_values(nmr):
    _, second, _ = nmr
    assert "is consistent with one" in second and "give no evidence for a further term" in second
    assert "provisional" not in second and "incomplete" not in second
    assert re.search(
        r"width = 2\.\d{4} ± 0\.00\d\d and width along temperature = 0\.0\d+ ± 0\.00\d+", second
    )
    assert "by 328.2" in second or "Bayesian information criterion by" in second


def test_the_report_is_short_and_in_the_words_of_the_literature(nmr):
    for page in nmr[:2]:
        text = prose(page)
        assert len(text.split()) < 330
        assert not re.search(NOT_THERE, text, re.IGNORECASE), re.search(NOT_THERE, text, re.I)
        assert max(len(s.split()) for s in re.split(r"(?<=[.])\s|\n", text)) <= 45


def test_the_detailed_pages_use_the_same_language(nmr):
    """`model_K.md` and `best.md` hold the numbers of a run in figures with captions and in a few
    sentences, and no table."""
    _, _, home = nmr
    for name, asked in (
        (
            "model_0.md",
            (
                "χ² = 1923.0 for 1591 degrees of freedom",
                "- change with a setting: flanks, with temperature, 37.0",
            ),
        ),
        (
            "model_1.md",
            ("return every parameter within the [limits]", "agree with 1 within three standard"),
        ),
        (
            "best.md",
            ("- width = 2.1", "## Checks of the fit", "Hausman", "no evidence for a further"),
        ),
    ):
        page = (home / "loop" / name).read_text(encoding="utf-8")
        text = prose("\n\n".join(p for p in page.split("\n\n") if not p.startswith("|")))
        assert not re.search(NOT_THERE, text, re.IGNORECASE), re.search(NOT_THERE, text, re.I)
        assert len(page.split()) < 1300 and "](report.md)" in page
        assert "|---" not in page
        shown = re.findall(r"!\[[^\]]+\]\((figures/[^)]+\.png)\)\n\n\*[^\n]+\*\n", page)
        assert shown and all((home / "loop" / q).stat().st_size > 5000 for q in shown), name
        for said in asked:
            assert said in page, (name, said)


def test_the_other_commands_use_the_same_language(tmp_path, capsys):
    """What `terms`, `card`, `scan`, `traces`, `thin` and `matrix` print."""
    from twinfit.__main__ import main

    lines, cells = tmp_path / "lines", tmp_path / "cells"
    fields.write("nmr", lines)
    gallery.write("satellite", cells)
    for command, asked in (
        (["terms"], ("Each adds one parameter a to the model", "a second component 1.5 away")),
        (["card"], ("term = Mechanism(", "hold = True", "keep = True")),
        (["scan", lines, "periodic(x, 'cosine')", "3", "5"], ("| 3 | 6.6 |", "do not require")),
        (
            ["scan", cells, "second(x)", "10", "12", "14"],
            ("between 10 and 14 with smaller steps", "| converged |"),
        ),
        (
            ["scan", cells, "second(x)", "11.96", "11.98", "12", "12.02", "12.04"],
            ("smallest at x = 12.015, the minimum of a parabola", "from 12.000 to 12.031"),
        ),
        (
            ["scan", cells, "second(x)", "0.5", "12.014", "12.016", "12.018", "14"],
            ("between 0.5 and 14 with smaller steps",),
        ),
        (["traces", lines, "width=0.004"], ("With 2 recordings of each curve, 8 in total",)),
        (["thin", lines, "4"], ("Retain a term only if all copies retain it",)),
        (["matrix", lines], ("## Response to the noise", "| moments of fractional order |")),
    ):
        assert main([str(part) for part in command]) == 0
        said = capsys.readouterr().out
        found = re.search(NOT_THERE, re.sub(r"`[^`]*`", "", said), re.IGNORECASE)
        assert not found, (command[0], found)
        for words in asked:
            assert words in said, (command[0], words)


def test_the_uncertainty_of_a_fixed_value_is_in_the_report():
    """In the clock example the calibration of the power is the largest uncertainty of the shift."""
    from twinfit.summary import further_parts

    cell = lambda sd, **more: (
        {  # noqa: E731
            "bar_of_the_fit": sd,
            "bar_of_theory": {"of_each": {}, "together": 0.0},
            "spread_over_the_models": 0.0,
        }
        | more
    )
    shift = cell(5.8e-5, bar_of_theory={"of_each": {"power scale": 5e-4}, "together": 5e-4})
    assert further_parts({"width": cell(0.001), "light shift": shift}) == [
        "The uncertainty of the fixed value of power scale contributes a further ± 0.00050 to light "
        "shift."
    ]
    assert further_parts({"width": cell(0.001)}) == []
    assert further_parts({"width": cell(0.001, spread_over_the_models=0.002)}) == [
        "Models that the data do not distinguish differ by up to ± 0.0020 for width."
    ]


def test_an_alternative_to_a_retained_term_is_no_step_of_the_report():
    """`best.json` also holds the model in which a rejected term takes the place of the retained one.
    The report said of it that the rejected term reduces chi square from 1587 to 1922."""
    best = {
        "iterations": [
            {"model": "model 0", "added": "a line", "chi_square": 1923.0, "criterion": 2100.0},
            {
                "model": "model 1",
                "added": "a wider line",
                "chi_square": 1587.4,
                "criterion": 1771.8,
                "refused": [{"term": "a ripple"}],
            },
            {
                "model": "model 1 with 02.py in the place of 01.py",
                "added": "a ripple",
                "chi_square": 1922.2,
                "criterion": 2106.6,
                "aside": True,
            },
        ]
    }
    said = terms_said(best)
    assert said.count("reduces χ²") == 1 and "from 1923.0 to 1587.4" in said
    assert "criterion by 328.2" in said and "1922.2" not in said
    assert 'The term "a ripple" was tested and rejected' in said


def test_the_terminal_names_the_report_and_the_next_step(nmr):
    from twinfit.details import run_said

    _, _, home = nmr
    out = loop.run(home, sets=30)
    said = run_said(out, home).splitlines()
    assert said[0].startswith(
        'Final model: model 1, "one Lorentzian line of one width" with "width'
    )
    assert f"Result: {home / 'loop' / 'report.md'}" in said and said[-1].startswith("Next step: ")
    assert not re.search(NOT_THERE, " ".join(said), re.IGNORECASE)


def test_a_noise_that_leads_is_corrected_first(tmp_path):
    gallery.write("counts", tmp_path / "counts")
    page = report_of(tmp_path / "counts")
    assert "The noise increases with the signal more than stated" in page
    assert "The model of the noise has to be" in page and "What is missing" not in page
    assert not re.search(NOT_THERE, prose(page), re.IGNORECASE)
    # and the visual log says the same in its titles
    log.log(tmp_path / "counts")
    slides_of = (tmp_path / "counts" / "loop" / "log.md").read_text(encoding="utf-8")
    assert "![The noise has to be corrected first]" in slides_of
    assert "![Deviation: noise rising with signal]" in slides_of
    assert "A further term is needed" not in slides_of
    assert "The values are provisional, since the noise has to be corrected." in slides_of


def test_a_setting_with_two_values_is_tested_and_one_with_names_is_said(tmp_path):
    """Two temperatures are the most common experiment. The report said that nothing was missing, or
    that the curves deviate in the same way at every setting."""
    home = tmp_path / "two"
    fields.write("nmr", home)
    described = home / "description.toml"
    page = described.read_text(encoding="utf-8")
    page = page.replace("\ntemperature = 300", "\ntemperature = 290")
    page = page.replace("\ntemperature = 310", "\ntemperature = 320")
    page = page.replace(
        "[covariates.temperature]", '[covariates.cell]\nunit = "none"\n\n[covariates.temperature]'
    )
    for k in range(4):
        page = page.replace("[[trace]]\nfile", f'[[trace]]\ncell = "{"AABB"[k]}"\nfile', 1)
    described.write_text(page, encoding="utf-8")
    said = report_of(home, n=0)
    assert re.search(r"curves change with temperature, with excesses? of [\d.]+", said)
    assert "A change was not tested for cell, whose values are not numbers." in said
    assert "in the same way at every setting" not in said and "no evidence" not in said


def test_a_slide_of_the_log_is_a_figure_with_a_short_caption(nmr, monkeypatch):
    """At most sixty words with the title, no letter under fifteen points, and no table."""
    from matplotlib.text import Text

    drawn, save = [], slides.Book.save

    def look_at(self, *args, **kw):
        for fig, title, caption in self.slides:
            letters = [q for q in fig.findobj(Text) if q.get_visible() and q.get_text().strip()]
            drawn.append((title, caption, min(q.get_fontsize() for q in letters), len(fig.axes)))
        return save(self, *args, **kw)

    monkeypatch.setattr(slides.Book, "save", look_at)
    _, _, home = nmr
    log.log(home)
    assert len(drawn) > 12
    for title, caption, smallest, panels in drawn:
        words = [w for w in f"{title} {slides.plain(caption)}".split() if re.search(r"\w", w)]
        assert 5 < len(words) <= slides.WORDS and caption.endswith("."), (len(words), caption)
        assert smallest >= 15.0 and panels, title
        assert not re.search(NOT_THERE, caption, re.IGNORECASE), caption
    page = (home / "loop" / "log.md").read_text(encoding="utf-8")
    assert "provisional" not in page  # the final model of these spectra is complete
    assert page.count("![") == page.count("**Figure ") == len(drawn) and "|---" not in page
    assert len(list((home / "loop" / "log").glob("*.png"))) == len(drawn)


def test_a_caption_in_the_page_of_the_log_has_no_formula_code():
    """The page beside the pictures showed "8.94 \\times 10^{6}"."""
    said = slides.plain(
        rf"$\chi^2$ falls from {slides.rounded(8.94e6, 3)} to {slides.rounded(3e-7)}"
    )
    assert said == "χ² falls from 8.94 × 10⁶ to 3.0 × 10⁻⁷"
    assert slides.plain(r"$B = \chi^2 + m(\ln N + 2)$") == "B = χ² + m(ln N + 2)"


def test_a_page_has_no_number_with_an_exponent():
    """A width of 4000 nm stood in a report as 4e+03 nm."""
    from twinfit.uncertainty import no_exponent

    page = "a width of 4e+03 nm, 6.7e-06 or -1.2e+07, the term `a = 4e+03`\n```\nb = 1e-05\n```\nx1e+03"
    assert no_exponent(page) == (
        "a width of 4,000 nm, 6.7 × 10⁻⁶ or -1.2 × 10⁷, the term `a = 4e+03`\n```\nb = 1e-05\n```\nx1e+03"
    )
    assert no_exponent("χ² = 3798724.2, p = 0.03") == "χ² = 3798724.2, p = 0.03"


def page_of(tmp_path, noise, answers: list) -> str:
    """The report of a straight line that is fitted to a line with a weak bump and the given noise,
    beside the answers of the statistics of its residuals as (question, answer, excess)."""
    x = np.linspace(-1.0, 1.0, noise.size)
    problem = Problem(
        [Record(x, 1.0 + 0.5 * x + noise, 0.01)],
        lambda x, shared, own, design: own[0] + shared[0] * x,
        ("slope",),
        ("level",),
        [0.4],
        lambda record: [1.0],
    )
    result = fit(problem)
    rows = [
        {"question": q, "answer": a, "excess": e, "beyond_the_twin": e > 3.0} for q, a, e in answers
    ]
    table = {"where": {"answers": rows, "largest_excess_on_the_twin": 3.0, "sets": 30}}
    cell = {"value": result.shared[0], "bar_of_the_fit": result.sd[0]}
    best = {"best": "model 0", "terms": ["a straight line"], "parameters": {"slope": cell}}
    best |= {"noise": {"right": True, "bands": []}, "sets_of_the_twin": 30}
    page = summary.write(tmp_path, problem, result, table, best, {}).read_text(encoding="utf-8")
    return page, (result.chi2 / result.dof - 1.0) / np.sqrt(2.0 / result.dof)


def test_a_missing_term_does_not_widen_the_spread_of_chi_square(tmp_path):
    """Residuals that follow a missing term correlate over many samples. With the spread of a noise
    that correlates so far a reduced chi square of 1.97 was called consistent with one."""
    x, rng = np.linspace(-1.0, 1.0, 801), np.random.default_rng(9001)
    white = 0.01 * rng.normal(size=x.size)
    bump = 0.03 * np.exp(-0.5 * ((x - 0.2) / 0.3) ** 2)
    page, far = page_of(tmp_path, white + bump, [("where", "the core", 40.0)])
    assert far > 10.0 and f"lies {far:.0f} standard deviations above one" in page
    assert "consistent with one" not in page
    # the same residuals beside a statistic of the noise that is smaller than that of the curve
    answers = [("where", "the core", 40.0), ("what", "a noise correlated between neighbours", 30.0)]
    page, far = page_of(tmp_path, white + bump, answers)
    assert f"lies {far:.0f} standard deviations above one" in page


def test_a_whole_run_gives_the_distance_of_chi_square_from_one(tmp_path):
    """The dip of a uniform star leaves its core in the residuals, which then correlate."""
    gallery.write("transit", tmp_path / "transit")
    page = report_of(tmp_path / "transit", n=0)
    chi2, dof = re.search(r"χ² = ([\d.]+) for (\d+) degrees of freedom", page).groups()
    far = (float(chi2) / int(dof) - 1.0) / np.sqrt(2.0 / int(dof))
    assert 50.0 < far < 100.0 and f"lies {far:.0f} standard deviations above one" in page


def test_a_correlated_noise_widens_the_spread_of_chi_square(tmp_path):
    """The complete model under a correlated noise that no curve declares."""
    close = []
    for seed in range(20):
        noise = np.random.default_rng(seed).normal(size=2000)
        for i in range(1, noise.size):
            noise[i] = 0.9 * noise[i - 1] + np.sqrt(1.0 - 0.9**2) * noise[i]
        answers = [("what", "a noise correlated between neighbours", 90.0)]
        page, far = page_of(tmp_path, 0.01 * noise, answers)
        close.append("is consistent with one" in page)
        assert "for a noise with this correlation" in page or "standard deviations" in page
    assert sum(close) >= 18


def test_the_report_separates_deviations_that_can_have_two_causes():
    """One term can leave a common deviation and a change of the same parts with a setting."""
    said = summary.missing_said
    core, wings = ["core"], ["wings", "flanks"]
    one = "What is missing from the model therefore changes the "
    assert said([("power", core)], "").startswith(one + "core of the curves with power. ")
    assert said([(None, core), ("power", ["core", "wings"])], "a ripple").startswith(
        one + "core and wings of the curves with power, in the form of a ripple. "
    )
    assert said([(None, wings)], "a ripple").startswith(
        one + "wings and flanks of the curves, in the form of a ripple. "
    )
    assert "has the form of a ripple. " in said([], "a ripple")
    several = "At least one term is therefore missing from the model. "
    apart = " can have separate causes. Their physical origin is to be proposed by the researcher."
    for deviate, shape, words in (
        (
            [(None, core), ("power", wings)],
            "",
            "The deviation of the core and the change of the wings and flanks with power",
        ),
        (
            [("power", core)],
            "a slow trend",
            "The deviation in the form of a slow trend and the change of the core with power",
        ),
        (
            [("power", core), ("density", core)],
            "",
            "The change of the core with power and the change of the core with density",
        ),
    ):
        assert said(deviate, shape) == several + words + apart


def test_the_report_names_the_parameter_that_simulations_do_not_confirm():
    """One size at its bound made the uncertainty of every parameter invalid."""
    cells = {"width": {"passes_on_the_twin": True}, "slope": {"passes_on_the_twin": True}}
    cells["tail"] = {"passes_on_the_twin": False, "at_a_bound_on_the_twin": 0.3}
    assert summary.not_recovered({"parameters": cells}, 30) == (
        "Fits of 30 simulated data sets recover the parameters except tail, whose uncertainty is not "
        "valid. In 30% of these fits tail lies at its bound."
    )
    none = {name: {"passes_on_the_twin": False} for name in cells}
    assert "so the uncertainties are not valid" in summary.not_recovered({"parameters": none}, 30)
    # one fit of thirty that does not converge is no comparison of values
    untold = {"parameters": {"width": {"passes_on_the_twin": None}}, "searches_that_ended": 29}
    assert summary.not_recovered(dict(untold, sets_of_the_twin=30), 30).startswith(
        "Only 29 of 30 fits of simulated data converged, so the uncertainties were not tested."
    )
    told = {"parameters": {"width": {"passes_on_the_twin": True}}, "searches_that_ended": 97}
    assert summary.not_recovered(dict(told, sets_of_the_twin=100), 100) == (
        "Only 97 of 100 fits of simulated data converged, where 98% are required. The uncertainties "
        "are confirmed for the fits that converged."
    )


def test_a_term_that_the_data_no_longer_need_is_named_with_its_file():
    from twinfit.details import next_lines

    small = [{"term": "a tail", "file": "03.py", "size": [0.0046, 0.0088]}]
    said = terms_said({"consistent_with_zero": small})
    assert 'The size of the term "a tail" is consistent with zero, 0.0046 ± 0.0088' in said
    assert "Repeat the run without `terms/03.py`." in said
    step = " ".join(next_lines({"consistent_with_zero": small}, "terms/05.py", True, 30))
    assert "Repeat the run without `terms/03.py`, whose size is consistent with zero." in step
    step = " ".join(next_lines({"consistent_with_zero": small}, "terms/05.py", False, 30))
    assert "Write the next term as `terms/05.py`" in step


def test_a_rejected_term_that_fits_better_is_exchanged_for_the_retained_one():
    """A wrong term that was added first goes to its bound beside the right one, which was then
    rejected. The page advised a further term."""
    from twinfit.details import next_lines

    better = {"better_set_aside": ["model 3 with 04.py in the place of 03.py"]}
    advice = "Repeat the run in a copy of the project without `terms/03.py`"
    assert "With `terms/04.py` in the place of `terms/03.py`" in terms_said(better)
    assert advice in terms_said(better)
    step = " ".join(next_lines(better, "terms/05.py", False, 30))
    assert advice in step and "since `terms/04.py` describes the curves better" in step


def test_a_deviation_without_a_place_is_no_missing_evidence(tmp_path):
    """Two samples whose lines have different widths, with no setting that says which is which. The
    page found no evidence for a further term beside an excess of 65.9 in its own JSON file."""
    from twinfit.details import next_lines
    from twinfit.where import LEFT_OUT

    white = 0.01 * np.random.default_rng(5).normal(size=400)
    page, _ = page_of(tmp_path, white, [("where", "the core", 1.0), ("seen by", LEFT_OUT, 65.9)])
    assert (
        "The prediction of each curve by the fit of the others does, with an excess of 65.9."
        in page
    )
    assert "differ from each other, and no linear change with a tested setting" in page
    assert "no evidence" not in page and "The result is provisional" in page
    assert "names no center" not in page  # no part of the curve is named
    page, _ = page_of(tmp_path, white, [("where", "the core", 40.0)])
    assert (
        "`model.py` names no center, so the parts of the curves are counted from the middle" in page
    )
    page, _ = page_of(tmp_path, white, [("seen by", "moments: powers 0 to 4", 20.0)])
    assert "Other statistics do, the largest with an excess of 20.0." in page
    assert "no evidence" not in page
    page, _ = page_of(tmp_path, white, [("seen by", "moments: powers 0 to 4", 3.5)])
    assert "give no evidence for a further term" in page and "slightly above this value" in page
    for differ, words in ((65.9, "Give a condition that changed"), (None, "Check the noise")):
        other = {"slight": False, "curves_differ": differ}
        step = " ".join(next_lines({"without_a_place": other}, "terms/01.py", True, 30))
        assert words in step and "no evidence" not in step


def test_the_result_of_an_incomplete_model_is_called_provisional_first(nmr):
    """A value that is wrong by 46 standard errors stood beside a sentence on the coverage that
    seemed to confirm it."""
    first, second, _ = nmr
    bias = "The standard error does not contain the bias that a missing term causes."
    assert first.index("The result is provisional") < first.index(bias) < first.index("Fits of 30")
    assert bias not in second and "at half of the height above the median of the curve" in first


def test_a_fixed_value_is_contradicted_only_by_a_complete_model():
    """A pedestal at its true size increased chi square, since an absorption beside the line was still
    missing."""
    step = {"model": "model 0", "added": "a line", "chi_square": 10199.0, "criterion": 10300.0}
    held = {"model": "model 1", "added": "a pedestal", "chi_square": 11122.9, "criterion": 11223.9}
    best = {"iterations": [dict(step, fitted_parameters=12), dict(held, fitted_parameters=12)]}
    assert "The curves contradict this value." in terms_said(best)
    said = terms_said(best, "model")
    assert "contradict this value" not in said
    assert "While another effect is missing, this does not contradict the value." in said


def test_too_few_converged_fits_confirm_nothing(nmr):
    """With 29 of 30 fits converged the page said that they do not return every parameter."""
    import json
    from types import SimpleNamespace

    from twinfit.details import fit_lines

    _, _, home = nmr
    table = json.loads((home / "loop" / "model_1.json").read_text(encoding="utf-8"))

    # a problem as far as `fit_lines` reads it
    records = [Record(np.arange(3.0), np.zeros(3), 1.0)]
    bare = SimpleNamespace(records=records, shared=("width",), centre=None)
    values = [("width", "2.1 ± 0.1")]
    few = dict(table, admitted_on_the_twin=False)
    few["simulations"] = dict(table["simulations"], converged=0.97)
    page = " ".join(fit_lines(few, bare, None, values))
    assert "require 98%, so these fits do not confirm the standard errors" in page
    assert "do not return every parameter" not in page
    few["simulations"] = dict(table["simulations"], converged=1.0)
    page = " ".join(fit_lines(few, bare, None, values))
    assert "They do not return every parameter within the" in page


def test_a_run_leaves_matplotlib_as_it_was(nmr):
    """The figures that a user draws after a run keep their own settings and their backend."""
    import matplotlib

    chosen = matplotlib.get_backend()
    matplotlib.use("svg")
    before = dict(matplotlib.rcParams)
    try:
        loop.run(nmr[2], sets=30)
        assert dict(matplotlib.rcParams) == before
        assert matplotlib.get_backend() == "svg"
    finally:
        matplotlib.use(chosen)
    # in a session that has drawn nothing, pyplot is not even imported
    code = (
        "import sys; from twinfit import log, loop; "
        f"loop.run({str(nmr[2])!r}, sets=30); log.log({str(nmr[2])!r}); "
        "assert 'matplotlib.pyplot' not in sys.modules"
    )
    subprocess.run([sys.executable, "-c", code], check=True, capture_output=True)
    of_a_page = [getattr(figures, name) for name in dir(figures) if name.startswith("of_the_")]
    for drawing in (*of_a_page, log.log, report.write, summary.draw, turnlog.draw):
        assert hasattr(drawing, "__wrapped__"), drawing.__name__
