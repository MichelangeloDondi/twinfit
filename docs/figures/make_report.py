"""Figure 2 of the rubidium page: what the report of Twinfit finds on the eight recorded spectra,
from recorded_report.json beside this file. The spectra are private, and neither file holds a sample
of them.

python docs/figures/make_report.py                  writes
                                                    twinfit/examples/rubidium/2_where_to_search.png
python docs/figures/make_report.py NUMBERS OUT.png  the same from another file of numbers, into
                                                    another place
"""

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ROOT = next(p for p in HERE.parents if (p / "twinfit" / "examples").is_dir())
OUT = ROOT / "twinfit" / "examples" / "rubidium" / "2_where_to_search.png"
SETTING = {"P": "power", "T": "temperature"}
# the questions of the report, and how many of the first answers of each are drawn
QUESTIONS = (("changes along", 4), ("where", 4), ("seen by", 1))


def named(question: str, answer: str) -> str:
    """An answer of the report in the words of the page."""
    if question == "changes along":
        place, _, key = answer.rpartition(" along ")
        return f"{place.removeprefix('the ')}, along {SETTING.get(key, key)}"
    return (
        answer.removeprefix("the ")
        if question == "where"
        else answer.replace(
            "each curve predicted by the fit of the others",
            "each curve predicted\nby the other curves",
        )
    )


def drawn(report: dict):
    fig, axes = plt.subplots(
        1, 2, figsize=(style.WIDE, 4.5), sharey=True, gridspec_kw={"wspace": 0.12}
    )
    rows, y = [], 0.0
    for question, most in QUESTIONS:
        ranked = [a["answer"] for a in report["recorded"]["answers"] if a["question"] == question][
            :most
        ]
        rows += [(question, answer, y + i) for i, answer in enumerate(ranked)]
        y += len(ranked) + 0.7
    top = max(a["excess"] for a in report["recorded"]["answers"])
    for ax, kind, title in zip(
        axes,
        ("recorded", "synthetic"),
        ("the eight recorded spectra", "simulated spectra of the same model"),
    ):
        held, line = (
            {(a["question"], a["answer"]): a["excess"] for a in report[kind]["answers"]},
            report[kind]["critical value"],
        )
        for question, answer, at in rows:
            value = held.get((question, answer), 0.0)
            ax.barh(
                at, max(value, 0.0), height=0.66, color=style.ORANGE if value > line else style.SOFT
            )
            ax.text(
                max(value, 0.0) + 0.012 * top,
                at,
                f"{round(value, 1) + 0.0:.1f}".replace("-", "\u2212"),
                va="center",
                fontsize=12.5,
                color=style.INK if value > line else style.GRAY,
                bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.8},
                zorder=4,
            )
        ax.axvline(line, color=style.INK, lw=1.2, ls=(0, (5, 3)))
        ax.text(
            line + 0.012 * top, y - 0.55, f"critical value {line:.1f}", fontsize=12.5, va="center"
        )
        ax.set(xlim=(0, 1.16 * top), xlabel="excess over the simulations", ylim=(y - 0.15, -0.6))
        ax.tick_params(axis="y", length=0)
        style.letter(ax, "ab"[kind == "synthetic"])
    axes[0].set(yticks=[at for *_, at in rows], yticklabels=[named(q, a) for q, a, _ in rows])
    return fig


if __name__ == "__main__":
    numbers, out = (
        (Path(a) for a in sys.argv[1:])
        if len(sys.argv) == 3
        else (HERE / "recorded_report.json", OUT)
    )
    style.save(drawn(json.loads(numbers.read_text())), out, dpi=130)
    print(out)
