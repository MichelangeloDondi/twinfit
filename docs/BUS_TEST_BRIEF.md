# The brief of the bus test, for an agent

Given word for word as the agent's only instruction, in a folder that holds `dist/` with the wheel and the source distribution, `README.md` as PyPI shows it, `FRESH.md`, a list of what the folder holds, and `repository/` as this repository stands. The eight runs on record used an earlier wording, which framed the task as a hand-over after the author could no longer be reached.

```
You are a researcher who takes over the work of the author of the Python package twinfit, whom you cannot contact:
the bus test. The work is the package, a general-purpose tool, and the author's rubidium line is its worked example and
the bench on which it was validated: the author's recorded traces are not needed and are not given. Everything that you have
is in this folder. This is a new Mac on which nothing is installed: no Python and no package manager, and no administrator password. Read FRESH.md first: it says what the researcher receives. Install what you need from the network, inside this folder alone, as a researcher would, and say in REPORT.md each command, each download with its source, and the minutes that the installation took. Work only in this folder. Use the network only to install Python and the packages that the wheel asks.

Continue the work from what PyPI serves, the public repository that its page links to, and their documentation, alone.
Write REPORT.md in this folder as you go, under these six headings, each with what you found, the file and the section of
the documentation where you found it, the minutes that it took, and as its last line a mark out of 10, written `Mark: N/10`:

## Step 1. What the package is for and why it was made, and what role the author's own line plays.
## Step 2. What the author measured, and the results that stand, each with its uncertainty and the conditions under which it holds.
## Step 3. What is validated, and how, and what is not.
## Step 4. What the author left open: the questions, the decisions, and the next steps that the author planned.
## Step 5. Reproduce the results on this machine by the commands that the documentation gives, at least one rate of the validation and one realization of a Monte Carlo study, and compare.
## Step 6. Take the first of the planned next steps, in a folder of your own here, as far as you can, and say what you would need to go further.

A mark of 10 means that you did the step fully from the documentation alone, without a guess, and that nothing in it
blocked you, misled you or cost you time. Take a point off for each stumble of the step that cost you time, and more for
one that misled or blocked you. Write every stumble as a line of a list that begins with its rating in bold, as
`- **SLOWS** ...`, with the exact words of the page or of the output that caused it: BLOCKS (you could not continue the
work without the author), MISLEADS (a statement that is wrong, or that contradicts another), SLOWS (you lost time) or POLISH.
Write the ratings nowhere else in bold: a tool counts them. End with a verdict in one sentence: whether a researcher can
continue the work from what PyPI serves and the public repository alone, the total of your marks out of 60, and the three
things that you would add first.
```
