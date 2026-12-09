# The bus test

The bus test asks whether another researcher can continue this work from what PyPI distributes and this repository alone, without contacting the author. Its eight runs were made on versions 0.1.0 and 0.1.1rc1, and none on a 0.2 version.

## Protocol

The researcher, a person or an AI agent, writes a report in six steps. Each step records what was found, the file and section where it was found, the minutes it took, and a mark out of 10.

1. What the package is for, and the role of the author's rubidium line.
2. What was measured, and which results stand, each with its uncertainty and conditions.
3. What is validated, how, and what is not.
4. What is left open: questions, decisions and planned next steps.
5. Reproduce at least one validation rate and one realization of a Monte Carlo study with the documented commands, and compare.
6. Take the first planned next step as far as possible, and say what is needed to go further.

A mark of 10 means the step was completed from the documentation alone, without guessing. Each obstacle is listed with its rating, BLOCKS (the work cannot continue without the author), MISLEADS (a statement that is wrong or contradicts another), SLOWS (time lost) or POLISH, and with the exact words that caused it. `python tools/bus_score.py REPORT.md` reads the marks and the obstacles. A run passes at 60 of 60 with no block, no mislead and a positive verdict. The criterion is deliberately strict.

A person needs Python 3.14 for the checks of step 5, which compare syntax trees that differ between Python versions. The package itself runs on Python 3.12 or later. An agent receives the text of [`BUS_TEST_BRIEF.md`](BUS_TEST_BRIEF.md) as its only instruction, in a folder holding the wheel, the source distribution, the PyPI page and this repository.

## Results

Eight runs, seven on version 0.1.0 and the eighth on 0.1.1rc1, each by a fresh Claude Sonnet 5.5 agent in a sandbox, scored by `tools/bus_score.py`:

| run | marks of 60 | blocks | misleads | slows | polish | minutes |
|---|---|---|---|---|---|---|
| 1 | 0 | 2 | 1 | 2 | 9 | 16 |
| 2 | 52 | 0 | 2 | 3 | 11 | 29 |
| 3 | 47 | 1 | 3 | 3 | 10 | 40 |
| 4 | 53 | 0 | 0 | 7 | 9 | 29 |
| 5 | 47 | 0 | 1 | 5 | 8 | 34 |
| 6 | 46 | 0 | 3 | 8 | 8 | 37 |
| 7 | 46 | 1 | 2 | 7 | 6 | 62 |
| 8 | 43 | 1 | 6 | 4 | 7 | 27 |

No run passed. The first run wrote no marks, and the others scored 43 to 53 of 60, the last run the lowest. The pages were revised after each run, and the blocks of runs 1, 3, 7 and 8 were repaired in the versions that followed. The brief was reworded after these runs, so a new run is not directly comparable with them.

## Limits

- No run has been made on a 0.2 version, whose pages differ from those the runs read.
- All runs were made by agents of one model family, the one used to develop the package. No run by a person is on record.
- The study behind C6 and C7, two criteria of [`VALIDATION.md`](VALIDATION.md), also runs on the author's recorded traces, so a successor cannot run it again at a new version ([`ROADMAP.md`](ROADMAP.md)).
