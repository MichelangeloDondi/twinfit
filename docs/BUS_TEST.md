# Bus test

The bus test asks whether a person can continue Twinfit without its author, with only the package from PyPI and this repository. The page on [maintenance](../twinfit/CONTINUING.md) is written for this person.

## Procedure

The tester works through six steps and gives each a mark from 0 to 10, where 10 means that the documentation was sufficient without a guess.

1. State the purpose of the package and the role of the rubidium line.
2. State the measured results with their uncertainties and conditions.
3. State what is validated, how, and what is not.
4. Find the open questions and the planned next steps.
5. Reproduce one rate of the validation and one simulated realization.
6. Carry out the first planned step as far as possible.

Every obstacle is recorded with the passage that caused it. The test is passed with 60 of 60 points, no obstacle that stops or misleads the tester, and a positive verdict.

## Results

![The marks and the obstacles of ten runs of the bus test](figures/bus_test.png)

**Figure 1.** *Ten runs of the bus test by AI agents, runs 1 to 7 with version 0.1.0, run 8 with version 0.1.1rc1 and runs 9 and 10 with candidates of version 1.0.0. (a) Sum of the six marks. (b) Number of obstacles, by their effect on the work.*

No person has taken the test yet. Ten AI agents took it, and none passed (Fig. 1). Eight of them had versions 0.1.0 and 0.1.1rc1. The last two had candidates of version 1.0.0 with the present documentation, and Python was installed for them. Run 10 reached 51 of 60 points. No obstacle stopped it, and it concluded that a researcher can continue the work from the public files alone.

In run 9 one obstacle stopped the work and one misled the tester. The next version was to repeat a study that needs the private spectra, and a command that should repeat a study printed its stored result. Both were removed before the release. In run 10 four statements misled the tester. A report gave the value of an incomplete model without its reservation first, a command asked for a file that only the pages for an agent describe, and two sentences on the validation could be misread. All four were corrected before the release. This tester had worked on another project of mine, so it was not a fully independent reader. One obstacle remains for every tester. The study behind the criteria C6 and C7 also uses the recorded spectra, which are private, and only its simulated part can be repeated.

## Taking the test

Step 5 needs Python 3.14. An AI agent receives the text of [`BUS_TEST_BRIEF.md`](BUS_TEST_BRIEF.md) as its only instruction, in a folder with the distribution from PyPI and this repository. `python validation/tools/bus_score.py REPORT.md` adds the marks and the obstacles of a report. Reports of a person or of an agent are welcome in the [issues](https://github.com/MichelangeloDondi/twinfit/issues).
