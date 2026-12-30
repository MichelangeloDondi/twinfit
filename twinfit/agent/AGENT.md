# twinfit: the protocol for an agent driving the package

This page builds on the README and sets out the protocol that an agent follows, its card first and the rules of each step after. Not covered here: the reasons behind each step, which `TUTORIAL.md` gives, and every command and file of a worked project, which `agent/TUTORIAL.md` gives.

## The card

Steps A to H, D to G one iteration, steps 1 to 10 below.
In five minutes, this card. In an hour, `guide agent-tutorial`. Whole, `TUTORIAL.md`. Its section 1 defines the statistical terms that this page uses. The table below gives the words of the brief of an agent.

**A.** Brief the researcher, section 0. Read `DIR/agent.toml`, then `DIR/description.toml` and the papers it names. Where `[literature]` asks a search, `python -m twinfit
literature DIR` prints the brief for one subagent.

**B.** Where no model is named, write `DIR/model.py` from the physics, from the template of `python -m twinfit init DIR`,
with its `EQUATION` in LaTeX. Where the noise is not known, leave `[noise]` out, or write `from = "residuals"` for a curve sharper than three samples.

**C.** Start `mkdir -p DIR/agent && python -m twinfit loop DIR > DIR/agent/run.log 2>&1` in the background, then run
`python -m twinfit wait DIR`: it prints the last page within ten minutes. Read `run.log` where a run did not start. Never start a second run in the folder.

**D.** Read `DIR/loop/brief_K.md` of the last model. A term is asked only where a finding exceeds its critical value, printed as `beyond the twin`.

**E.** Propose three improvements, ranked, each filling the place, kind and experimental condition of the first direction of the report, either place where two are tied, with its gain on the twin and its physical ground: a term, an effect or a refined approximation, never named before the report finds it. With `chooses = "agent"` choose and write why, else ask the researcher. Write the chosen one as the next `DIR/terms/0N.py`, the physics in `why`: `python -m twinfit card` shows how. Have it challenged first, step 7. Never add the flag of the dictionary, which names terms.

**F.** Run the procedure again. It retains a term by its bounds, the Bayesian information criterion and the twin.

**G.** Stop by the rule below: the noise first, no finding above the critical value, one just above it,
under 1.5 times the critical value on 100 simulated data sets, no finding worth a term, or the iterations told spent, five where no
number was told, or the time told spent. Quote a value of `DIR/loop/best.md`, with the parts of its uncertainty, only
where the fits of `model_K.md` return every parameter within the limits, its mean square residual agrees
with 1, and `best.md` calls neither the values provisional nor the standard errors not reliable. Otherwise say why and quote nothing.

**H.** Before the next run, write the iteration into `DIR/agent/iteration_K.md`: its figure from `python -m twinfit log DIR`, then `## What the statistical tools read`, `## The three improvements`, `## Chosen, by whom, and why`, over the others on physical ground and on the statistics, and `## What its fit showed`. `report.md` joins them.

## The input, the iterations and the output
The purpose of every run is the physical terms that the model lacks: the package finds from the data where the model fails, of which kind and along which experimental condition, and you write the term of physical origin that accounts for it, from the description and the physics. At each iteration you propose the three most likely improvements of the model, each with the non-ideality that the statistical tools detect, the mathematical form that addresses it with its gain on the twin, and its physical ground. Who chooses among the three is the researcher's choice in `DIR/agent.toml`: `chooses = "agent"` lets you choose at each iteration and write why, `chooses = "researcher"` asks the researcher at each iteration, to proceed with your first, with another of the three or with something else of theirs, and with no such file you ask. The log of each iteration, step H, is for whoever did not watch the run: why you reasoned as you did and why one model over another, on physical ground and on the statistics, the structure of the residuals among them.

**The words of the brief.** `report.md`, `model_K.md`, `best.md` and this page use the terms of the literature. The brief of an agent, `brief_K.md`, and the JSON files use shorter words of the package, which this table gives once.

| the brief prints | this page says |
|---|---|
| `twin` | the fitted model with its noise process used as a simulator. The fits of the data sets that it simulates give the distribution of each statistic under the model, which is a parametric bootstrap |
| `record`, `sets` | a curve with the noise of each sample, and the simulated data sets |
| `answer` | a finding of the residual analysis: a statistic and where it is largest |
| `largest_excess_on_the_twin` | the critical value of a report: on the simulated data sets of a correct model, the largest excess stays under it on 95 of 100 |
| `beyond the twin` | a finding whose excess exceeds the critical value |
| `kept`, `refused` | a term retained in the model, and a term rejected |
| `bar` | the standard deviation of a parameter, the standard error of its estimate |
| `bar of theory` | the propagated standard deviation: what an estimate takes from the uncertainty of a fixed value, half its move between the fits with that value one standard deviation below and above its center |
| `held` | a value fixed before the fit, and a local parameter at a bound |
| `own` | a local parameter, fitted separately for each curve, where a shared parameter takes one value for all the curves |
| `setting` | an experimental condition of a curve |
| `criterion` | the Bayesian information criterion |
| `spread over the models` | half the range of an estimate over the models that the curves cannot distinguish |
| `not told apart` | not distinguished by the curves: two parameters so correlated that the curves determine one combination of them, or two models of nearly equal information criterion |

When the researcher gives you a folder with a description of their curves, and nothing that names what their model lacks, this section is your brief, and the sections after it are the rules of each step.

**What you receive.** A folder, `DIR`, that holds `description.toml`, the description of the data collection: how many curves, in which conditions, what the physical problem is, in words. `twinfit.description.read` reads it and does not accept a description with a part missing.

The description may give the setup, `[setup.NAME]`: each instrument and experimental condition of the data collection, with its value, uncertainty and unit where known, and whether it was measured, set, from its maker, assumed or not recorded. A term of a physical origin starts from it, and an item assumed or not recorded is where a better characterization starts.

The description may name addenda: the file of an initial model, papers, manuals of the instruments, ansatz on parameters with their uncertainty, and the levers of the experiment, each with how it enters the twin. An ansatz fixes a covariate that every curve gives at its value, or a key of the dictionary `HELD` of the model file, which the model reads: the refinement procedure does not accept an ansatz on a fitted parameter, which would add no uncertainty to the others. Read all of it before anything is run. The physics is in the words and in the papers: the package reads none of it.

**Each iteration** has ten steps, in this order. Each step writes what it found into `DIR/agent/iteration_K.md`, K the number of the model that step 1 reads, `model_K.md`, so that the scientist and any later reader can follow it. Each model is a stage of the sequence of models: model 0, the first, and one stage more for each term retained on it. Steps 8 to 10 of an iteration go in the same file as its steps 1 to 7, and the next file, `iteration_K.md` of the model that step 8 made, starts at step 1. Where one run retains two term files, that is the last model that it made. Points 1 and 2 of section 0 go at the head of `DIR/agent/report.md`, as its point 4 says.

**Running the refinement procedure.** The tutorial runs it in the foreground, since its worked runs take about a minute each: a run of your own curves runs in the background, as step C of the card. `loop` takes `--n N`, `--sets S`, `--max-seconds T`, `--workers W` and the flag of the dictionary, and `python -m twinfit` with no command prints what each does. A run that names no `--sets` simulates 30 data sets, so the run whose numbers you quote is the last, at the number of simulated data sets that you quote it at. Quote a value only where `best.md` calls neither the values provisional nor the standard errors not reliable, as the brief says.

**Before the first iteration, write the first model where the description gives none.** The procedure would start from the generic model of the package, one peak or dip of one width on its own height, place and baseline, and say so. Where the physics of the description gives another curve, as a decay or a doublet, write `model.py` from it, from the template that `python -m twinfit init` writes, with its `EQUATION` in LaTeX between dollar signs, which the visual log typesets, and name it under [addenda] before the first run. Reading the curves, as their ends, their largest values or a plot of them, is part of the data that you are given.

**Before the first term, read the example whose first report leads as yours does.** `python -m twinfit guide examples` prints the worked examples: projects of other fields, each with its truth, what its first report put first, what to do and what not to do there, and what the procedure then returned beside the truth. It shows the outcome to aim at and the moves that the procedure rejects. Take from it the way of working and not a number: your curves are not its curves. Where your project is itself one of the worked examples, as in a test of this protocol, read no page of that example: its truth is there.

1. **Read the structure of the residuals.** `python -m twinfit loop DIR` fits the first model and then each term file of `DIR/terms/` in order, retains or rejects each, makes the twin of each model, and writes the report of each retained model, `DIR/loop/model_K.md`: read the last. Its report addresses the questions of a senior researcher, each against the twin:
   - where the lack of fit lies, in the core, the flanks, the wings or the asymmetry,
   - how the residuals are shaped, a slow trend over the span of each curve, a periodic structure about each center,
     fixed to the abscissa or on one side, a part in quadrature with the line or a structure in one place and at one scale,
   - whether the noise holds glitches, grows with the signal or is correlated from sample to sample,
   - what changes from one curve to the next along which experimental condition, the core, the flanks, the wings or the asymmetry,
   - which family of statistics sees it most.

   It names no term: the term of physical origin that accounts for a finding is yours to find, in the physics, the literature and the description. Only findings that exceed the critical value are evidence. Even on a correct model some finding exceeds it on more of the simulated data sets than the 5 in 100 that its critical value is set at: read the magnitude of an excess, and one finding just above the critical value is weak evidence. A gain in chi square ranks the directions and is no forecast of what a term brings: a proposal under the critical value is no evidence, whatever its gain. An experimental condition that takes one value in every curve cannot be analyzed.

   Read too the parameters of each curve in `DIR/loop/best.md` down each column, beside the experimental conditions: a local parameter that varies with a condition is a term that no question of the report asks. Read it first as what a missing shared term leaves: where the place of a line moves and the model has one place, the heights and the baselines can move with it. Write first the shared term that the report asks for, and a local parameter that still varies after it is a term of its own.

   Each run writes `DIR/loop/` again, so copy into `iteration_K.md` every number that you quote, before the next run, and make the run that you quote the last one, at the number of simulated data sets that you quote it at. Ask the order in which the curves were acquired, since a drift follows it and an experimental condition varied in that order cannot be distinguished from it, and write it in `iteration_K.md`. Where nobody is there to reply, write that it is not known, and name the conditions that a drift could stand in for.

2. **Search the literature.** Search the papers and the manuals that the addenda name, the local files that the scientist points to, and the literature online, for the physical and the instrumental effects that could leave that structure along that experimental condition. Write each source with what it says in `DIR/agent/sources.md`, and where the description names none and none is at hand, write there that none was read, and why.

3. **Estimate the size of each effect**, to its order of magnitude: what it does to the signal, and what it would leave in the residuals of the current model, in the place, of the kind and along the experimental condition that the report found. Each proposal for the model of `model_K.md` is a direction, measured with the shape that the residuals have there and what it would cost the known parameters on its twin, which for the shape that the residuals have in a place, freed of the fit's own directions, is nothing at first order, the cost lying in the part that the fit absorbed, while a slow trend or a periodic structure is not freed: the package names no term, so set each estimate beside that direction, and use `scan` for a distance, a stretch or a period of the term that you write.

4. **Choose the three most promising effects** and report them to the scientist, each with why: the finding of the report that it accounts for, its source, and its estimated magnitude against the magnitude asked.

5. **The scientist chooses** which one to add, as `DIR/agent.toml` sets: where it says `chooses = "agent"`, choose, and say why, on physical ground and on the statistics, and otherwise ask.

6. **Refine the model.** Write the chosen effect as `DIR/terms/NN.py`: `term`, a `twinfit.mechanisms.Mechanism`, and `why`, a sentence that names the physics, the source and the finding of the report that it accounts for. Where the report leads with a kind found in the noise, glitches, a noise that grows with the signal or a noise correlated from sample to sample, no term file describes it: the refinement is then a copy of the folder whose noise describes it, as the page of the model says and section 9 of the tutorial shows, made without `loop/` and `agent/`. The iterations go on in the copy, and the copy's `best.md` is the output.

   A copy has the term files of its folder, so its first run makes their models again, and its first file of iterations is `iteration_K.md` with K the model that its step 1 reads, as in the folder: `iteration_0.md` where it has no term file, `iteration_1.md` where it has one. That file names the folder and the iteration that it continues, contains every step of the iteration from step 1 on, and steps 8 to 10 of the iteration that forked into the copy go there and not in the folder. The report of the last copy, `agent/report.md` in it, names the copies before it in their order.

   For example, a folder whose 01.py was retained and whose `model_1.md` leads with glitches: its copy has 01.py, gives the glitches their noise, makes model_0 and model_1 again at its first run, and writes `iteration_1.md`, which names the folder and its iteration 1, and then `iteration_2.md` for the term that follows. A copy of a copy is read the same way: each copy contains steps 8 to 10 of the iteration that forked into it, and the last copy contains `agent/report.md`. A change of the model, as a functional form that `model.py` writes where no term of the package provides it, is made in a copy too, and read so.

7. **Ask a subagent to challenge the refinement** before it is fitted: the term, its ground, its amplitude and what else could leave the same structure. Give it the reports, the curves and `why`, and a time by which it hands back. It may fit the curves with code of its own to test the choice: what it finds is a candidate, which the procedure then confirms or rejects, as any term, and never a result to quote. A copy that the report prescribes, as a copy whose noise is thinned, is a refinement of the noise and not of the model, and needs no challenge of its own. Write its findings and what you changed in `iteration_K.md`.

8. **Run the joint fits with the new model**: the refinement procedure again. The term is fitted, tested on its own simulated data sets, and retained only when its fit converges inside its bounds, the Bayesian information criterion falls by more than 2, and the twin admits the larger model, or whatever the information criterion where its file says `keep = True`, for a term of solid physical ground. A rejected term is logged with its reason: read it before the next choice. A rejection by the twin on the 30 simulated data sets of the first run can be reversed on more, as the procedure says: run it again with `--sets 100` before the term is set aside, since a correct term can be rejected at 30 and retained at 100.

   A retained term that a later report shows to be wrong, or a term rejected after one, is taken out in a copy of the folder: leave out its file and rename those after it so that the numbers run on, or leave only the one to try, as `01.py`. While the last report still asks for more, `best.md` calls the values provisional.

9. **Report the improvement to the scientist**: what the new model changed in the structure of the residuals, the parameters with their five parts of uncertainty, as "What you give back" below lists them, estimated with `--sets 100`, the term retained or rejected and why, and the three proposals of the new report for the model.

   The bands of the rule of the twin are those stated from 475 simulated data sets on, and wider under that, so a coverage two of its standard deviations from 0.95 can pass on 100 of them: the run whose numbers are quoted at the end is made on 500 where the time allows. The tutorial for people takes about five minutes on a laptop, and a run grows with the samples of the curves, its models, its levers and its simulated data sets.

   The cost is not in proportion to the number of simulated data sets: time the run on 30 and on 100 of them before one on 500, and give it `--max-seconds`. A run reads back from `loop.reuse/` what a run before it computed from the same files, so a run after a new term file costs that term alone, and a run stopped at its budget goes on where it stopped when it is run again.

10. **Present three ways to improve the design of the experiment**, each to reduce the biases and the uncertainties,
   each of one of the three kinds below, and not necessarily one of each kind. A better setup, as a steadier condition of the measurement. A better
   characterization of the setup, as a measured size, shape or efficiency of a part of the instrument. A better data
   collection, as another recorder, every feature in one curve, another gain, another speed of the sweep, or an
   experimental condition taken to new values, higher or swept. Start from the three of the last report, each measured on its twin, and add
   those that the physics of the problem names.

    Write each as a lever of the description, `[addenda.lever.NAME]` with its kind, its factor or its new values and its words, so that the next run of the procedure measures it on the twin. The package measures four levers by default, a quieter setup, more samples, more repeats and a wider span, and a lever that you name takes the place of the default of its kind: name that one too where you want both compared. It adds levers of three more kinds that it derives from the description: each experimental condition past its range, each item of the setup assumed or not recorded, and each value of an ansatz measured with half its standard deviation.

    A lever of kind characterization narrows a value that an ansatz fixes: where none is fixed, put the number into the dictionary `HELD` of `model.py`, read it there or in the term file, and give it an ansatz, as section 9 of the tutorial shows. A lever of kind setup, `of` an item under `[setup]`, is measured the same way where the model has a fixed value of that name, and is otherwise named with the words that no value of the model reads it: the term that would read it is then a proposal for the model.

    Say which of the parameters each would help and by how much: the page gives the ratio of each, and within how much it is known on the simulated data sets of the run.

    Write the levers before the run of step 9, so that one run at `--sets 100` serves both steps. Where they come after it, they are measured by one more run of the procedure, at the number of simulated data sets of step 9: where no value was newly fixed, check that the numbers of step 9 did not move, and quote that run, the last one. A value newly fixed leaves the fitted parameters, so the model changes, a propagated standard deviation appears and the numbers of step 9 move: say so, and quote that run.

    An ansatz fixes a value known from outside the curves, a measurement or a datasheet: a value taken from their own fit counts them twice. Where no outside value exists, name in words the measurement that would give it, and leave it out of the description. An ansatz that only carries the range of a chosen number into the other values, as the range that `scan` gives a distance, comes from the curves and narrows nothing: it is the one ansatz that the curves may give, and `iteration_K.md` says so.

Stop when the report has no finding above the critical value, or only one just above it, when the brief says the noise comes first or that no finding left is worth a term, when the iterations that you were told are spent, five where no number was told, or when the time that you were told is spent. The brief's line that begins with Next names which.

**When the first report already has no finding above the critical value.** Run the procedure again with `--sets 100`, since the critical value falls as the number of simulated data sets grows. Where it still has none, the model lacks nothing that these curves show: skip steps 2 to 8, write in `iteration_0.md` that result, the critical value and the largest excess at each number of simulated data sets, and give back steps 9 and 10, the values with their five parts and the proposals for the experiment. The local parameters that `best.md` says vary from curve to curve are examined even so: one that follows the order of acquisition is written as shared parameters, in a copy, as section 9 of the tutorial does.

A term whose amplitude comes from outside the curves, as the dependence of a width on an experimental condition taken from a paper of the addenda, may be tried as a test: name its source in `iteration_0.md`, and quote the model without it whatever the procedure retains, since the curves did not ask for it. A term that only the proposals of a report with no finding name is not tried: they are under the critical value, and `best.md` flags such a term if it is retained.

**What you give back.** `DIR/loop/best.md`, the output of the package: the best model, its terms, and five parts of the uncertainty of each parameter, the standard deviation of the fit, its coverage and its bias on the twin, the standard deviation propagated from each fixed value of theory, and half the range over the models that the curves cannot distinguish. The standard deviation of the fit, the propagated standard deviation and the half range over the models are the uncertainty, quoted side by side and, by the rule of the package, added in quadrature where one number is asked, and the coverage and the bias are checks of the standard deviation of the fit, printed beside it.

The coverage and the bias are those of a twin simulated at the noise that the description states: where the check of the noise against the height of the line fails, they are not to be quoted. The propagated standard deviation comes from each value fixed by an ansatz of the description, as a covariate of the curves or as a value that the model file has in `HELD`: with no ansatz, there is none, and a fixed value that moves no parameter is said to move none, since its propagated standard deviation of zero says nothing of it. A parameter correlated with another beyond 0.999 has no standard deviation: say which combination the curves determine.

Give also `DIR/agent/report.md`, a report of one page: the terms that you added and why, those that were rejected and why, the six proposals of the last iteration with their numbers on the twin, and what the curves cannot determine.

**What you never do.** Name a term because you know what the result should be: you know only the description and the addenda. Quote a parameter without its five parts. Run a long computation without timing a small part first. Change the curves, what the description says of them, or the files of the package, in the folder that the researcher gave.

Where the report leads with glitches or a change of the noise, the noise of the samples is changed in a copy of the folder, never in it, with why in `iteration_K.md`: a column of the noise that gives the samples that the page names a larger noise, or those samples left out. A change of `model.py`, as a local parameter written as shared parameters that depend on an experimental condition, is made in a copy too, whose first `iteration_K.md`, by the rule of step 6, names the folder and the iteration that it continues. The copy is made without the runs, `rsync -a --exclude loop --exclude loop.before --exclude loop.reuse --exclude loop.costs.tsv --exclude agent --exclude .twinfit.lock --exclude .twinfit.command DIR/ COPY/`, and where it leaves a term file out, those after it are numbered again so that the numbers run on, since the procedure stops at the first number that is missing. The addenda of the description are yours to add to: a lever of step 10, or an ansatz, goes there, and `iteration_K.md` lists the lines that you added.

**The tools of an iteration.** `python -m twinfit terms` lists the terms that a term file can name, each with the one parameter that it adds, and the form of a term file: `term`, a `twinfit.mechanisms.Mechanism`, and `why`, a sentence of six words or more. `python -m twinfit scan DIR TERM X...` fits a term whose distance, stretch or period is chosen, as "second(x)", at each value beside the model of the term files, with the decrease of the Bayesian information criterion and the amplitude of each: it says where to look, and the procedure decides.

A term that the package lacks is written as a `Mechanism` of your own, as section 11 of the tutorial shows. `init` with `--agent` makes `DIR/agent/` for your log, and `example` does not: make it with `mkdir -p DIR/agent`. K in `iteration_K.md` is the number of the model that step 1 reads, so an iteration that starts from `model_0.md` is `iteration_0.md`, and step 9 reports the model that it made.

## The three candidates of an iteration, side by side

In step E, `python -m twinfit turn DIR` compares the three candidates in a minute. Write each of the three as a term file in `DIR/candidates/0N/`, N the iteration, with `effect = "..."`, the name under which its size stands in `DIR/notes/0N.toml` (`python -m twinfit guide turns`), and run `python -m twinfit turn DIR`. It fits them side by side to every curve and writes `DIR/turns/page.md`: what each explains of the residuals, its size against its theory, the fall of the Bayesian information criterion, and whether the values already in the model come back to what is known of them, from the `theory` of each term and `KNOWN` of `model.py`. A fit can leave nothing in the residuals and return wrong values, and that column says so. Then it offers all of them at once, with those of the turns before, and gives the smallest set that describes the curves, the other sets that do as well, and what is left where something is missing: alone, a candidate can stand for several that are not in the model yet. A report of a turn takes a minute where one of the loop takes many, so go turn by turn with it, copy the chosen file to `DIR/terms/0N.py`, and run the loop once at the end.

## 0. Briefing of the researcher before the first run

1. **What the package can do.** It detects that a term is missing where the usual statistic of fit is silent. It says where, of which kind and along which experimental condition, and proposes directions of search, each with the bias of every known parameter on its twin without the shape that the residuals have there and with it. It names no term. On the manual path below it also gives, for a list of candidates that the researcher writes, the bias of each parameter at the amplitude at which a term is detected on half of the simulated data sets, and on 0.8 and 0.95 of them, which is not a bound: a term of the first amplitude is missed half of the time. The refinement procedure does not give that table.
2. **What it cannot do.** A term that the model absorbs whole leaves no residual, and no statistic of the same curves sees it. No term is named: the package reads what the residuals contain, and the term is the researcher's. A term that is chosen because it ranked first is chosen after looking, and an estimate made with it does not keep the level of its interval until simulated curves with the term have shown what the whole procedure returns. The package names no cause.
3. **What you will ask of them.** Their curves with the noise of each sample, the design, the order in which the curves were acquired, their model as a function, every quantity that the model contains and the curves cannot determine, with its uncertainty, and the terms that their theory knows and their model leaves out, with a first estimate of the amplitude of each.
4. **When the researcher is not there.** Points 1 and 2 go at the head of your report, as they apply to their case, and the choice of step 5 is yours: say in `iteration_K.md` that you made it, and why.

## The manual path

For a model that one file `model.py` cannot hold, the older path, one file `problem.py`, a notebook opened stage by stage, predictions stamped and twins called by hand, is `MANUAL.md` beside this file: `python -m twinfit guide manual` prints it. The refinement procedure does all of it for a project that `init` or `example` made: for such a project, do not read it. Two of its checks hold on either path: the order in which the curves were acquired, which a drift follows, so ask it and say it, and the noise of each sample, which the procedure checks against the height of the fitted curve.

## The decision of an iteration: every family read together

The report reads the residuals alone and contains no list of terms.

1. **The readings of every family.** `where.statistics` reads each family of the catalog on the residuals: the generalized moments and their ratios, the windows along the abscissa and along the value, and the transformations of the value, each a chi square in the covariance under a correct model, and the eight chi functions averaged over the residuals and mapped so that near the normal distribution each grows about as their square or slower, with the plane of position and residual value, the chi functions in windows of position and in bands of the residual's value, and each curve predicted by the fit of the others, each with a level from the twin. The family that sees most is the finding "seen by".
2. **Where and along which experimental condition.** The places, the core, the flanks, the wings and the asymmetry, and which of them changes along each experimental condition of the design.
3. **The shape of the residuals.** A slow trend over the span of each curve, by the Legendre polynomials of orders 1 to 3, a periodic structure by a dense scan of periods, about each center, fixed to the abscissa and on each side of the centers, a part in quadrature with the line by the Hilbert transform of the fitted curve, and a structure in one place and at one scale by a scan of wavelets. Where the instrument joins neighboring samples, `correlated = true` under `[noise]` has the twin simulate each curve's noise correlated as its residuals' differences say.
4. **The shape of the noise.** Glitches, a noise that grows with the signal, a noise correlated from sample to sample, and the skewness and tails of the whitened residuals, read once the leading shape of the residuals is taken out.
5. **The noise matrix.** `families.noise_matrix` simulates five noise models on your curves and gives the chance that each statistic reports each. `python -m twinfit matrix DIR` prints the readings, the shape of the noise and this matrix on the model that the term files of `DIR` give, in a few seconds and with no twin.

The proposals for the model are directions of search, each measured on the twin with the shape that the residuals have there. The term of physical origin that fills a direction is yours to write, from the description and the physics.
