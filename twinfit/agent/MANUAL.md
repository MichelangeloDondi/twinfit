# twinfit: the manual path beyond one `model.py`

The protocol of an agent is `AGENT.md` beside this file, and the automated refinement procedure that it runs needs none of this page. The sections below are the older path: one file `problem.py`, a notebook opened stage by stage, predictions stamped and twins called by hand. Read them only for a model that one file `model.py` cannot hold. Section 0, what to tell the researcher before anything is run, is in `AGENT.md`. Not covered here: the protocol of the refinement procedure itself, which `AGENT.md` gives.

**The terms of this page.** A curve is one measured data set with a standard deviation for each sample, an object of the class `Record`. A shared parameter takes one value for all the curves, and a local parameter is fitted separately for each curve. The twin of a fit is the fitted model with its noise process used as a simulator: the fits of the data sets that it simulates give the distribution of a statistic under the model, which is a parametric bootstrap. A stage is one model of the sequence of models, from the simplest to the one that holds every retained term. The notebook stamps a prediction when it writes it with its time before the run that tests it.

## 1. Intake

Write one file, `problem.py`, from `agent/problem_template.py`: the curves, the model, the names and the starting values of the shared and of the local parameters, the center of a curve when it has one. Then check, and report each check:

- Every curve has a positive standard deviation for every sample. If the researcher has none, estimate the noise from a part of each curve that holds no signal, say that you did, and say what it leaves out.
- The fit that the researcher brings is a point where the fit of this package stops, to within a tenth of a standard deviation of each parameter. If it is not, say so before anything else.
- The order of acquisition is known from the time stamps of the curves and not from the order of a list. A design axis that rises or falls with the order of acquisition cannot be distinguished from a slow change of the conditions of recording: say which axes are in that case.

No call of the package makes these three checks. They are yours: write the result of each into the table of the intake. In the first trial of the package the one axis of the design rose with the order of acquisition in every curve, and only the agent's own check said so.

**An abscissa read from a file is rounded.** Its steps then differ in their last digit, and the terms that apply a kernel reject it. Build each curve with `twinfit.even(x)`, which returns the same span in equal steps and rejects a difference larger than rounding.

**The abscissa of a curve rises.** `Record` rejects an abscissa that does not rise strictly from its first value to its last: the widths, the periods and the bounds of a center are counted from its ends and its steps. Reverse a curve that was taken from high to low, with its values and their standard deviations, before it is read.

**The package holds no list of terms.** The candidates that `propose` ranks are yours, each a `Candidate` or made from a term of `mechanisms.py` by `from_mechanism`, written from the theory of the problem.

**The covariates.** Every key of the design whose value is a number that is not the same in all the curves is read as a covariate: the number of a repeat and the place in the order of acquisition too. `covariates_of(problem)` names them. Leave an index out with `covariates_of(problem, covariates=[...])`, and say in the report which keys were read.

## 2. The sequence of models

Ask the researcher which model is the simple case that they understand in every part. That is the first stage. Write beside it the terms that their theory knows, in the order in which they would add them, one term a stage. A stage is opened by the researcher, and their words go into the notebook: `book.open_rung(name, by="their sentence")`. The notebook rejects a stage that nobody opened.

**Who opens a stage, said once.** While the researcher replies to you, they open each stage: propose it and wait. When they are not there, because they said to go on without them or because nobody can reply, the first stage is opened with the words that they left and each later one by default: `book.open_by_default(name, after=rung)`.

The call takes nothing from you. It reads the term and what the choice rests on from the report of the stage before, so enter that report in the notebook with the choice as `decide` gives it, under `default_choice`. The notebook flags such a stage as opened by default, and `book.opened_by_default()` lists them: the researcher sees on coming back which stages they opened and which the rule did, and can stop or go back at any report.

A choice of theirs at a report, where it is not the default, is written in their words with `book.choose(rung, term, how, by)`, and `book.chosen(rung)` returns the choice in force with who made it. The stage after such a choice is theirs to open: the notebook does not open it by default. A stage that goes back restates the model of an earlier stage, and the stage that was left stays in the notebook with what rejected it.

A stage takes one report. If something changes after a prediction is stamped and before its result, such as a run that will not be made, write it beneath the stamp with `book.note(name, text)`: it becomes an entry of the notebook.

## 3. The cycle of a stage

Each step is a call, a line in the notebook and a short account to the researcher. The notebook rejects a step while the one before it is not in the notebook, a step with no table, and a step that simulates noise with no prediction stamped for its stage before it. It writes every rejection into the folder. What it cannot check is that a table is true, since it stores the table that you give it: that stays your word, which the folder lets a person audit.

Every step is entered with its table: `book.step(step, rung, table)`. A prediction belongs to a stage: `book.stamp(name, text, rung)`. The two steps that simulate noise name their prediction: `book.step("twin", rung, {"admission": table, "readings": {...}}, stamp=name)`, where `table` is what `admission` returned and `readings` holds, for every other reading that you will use on the measured curves, whether the twin admits it, at which level and on how many simulated data sets.

A reading is then opened for the measured curves by `book.admit(reading, rung, level)`, which takes no table from you: it reads the twin step that the folder holds, at that level, and rejects the call when there is none. Then `book.read_records(reading, rung, level)`. A term is opened for the model by `book.add_term(name, rung)`, which rejects a name that no step "candidate on the twin" holds.

| step | call | what it gives | what you say |
|---|---|---|---|
| intake | `fit(problem)` | whether the search converged, the statistic of fit | the checks of section 1 |
| identify | `identify(Linear(problem, result), block=...)` | the first order bound of each parameter, the weakest, the block that each rests on | what the design cannot determine, before any residual is read |
| twin | `noiseless(problem, result)` first, then `book.stamp(...)`, then `admission(problem, result, sets=..., level=...)` at each level of noise, then `planted(problem, result, [[None] * len(problem.records)], [0.0], candidates=...)`, then `book.admit(...)` | whether the fit returns the truth, and how often the table of candidates gives a false alarm | the prediction, then its grade |
| fit | `book.read_records("the fit", rung)`, then `book.step("fit", rung, table)` | the estimates, admitted | values with their standard deviations |
| read | `slices(lin)`, your own candidates | the candidates to be ranked | which terms of the theory you wrote as candidates |
| propose | `propose(lin, candidates)`, `lines(table, show=[names of the terms of the theory])` | the leading set, the range of the bias, what cannot be excluded | section 4 |
| candidate on the twin | `book.stamp(...)`, then `planted(problem, result, columns, amplitude, name=..., candidates=...)`, entered with `stamp=` | what the procedure returns when the term is really there | whether the readings of the measured curves are those of simulated curves with the term |
| report | `book.step("report", rung, {"what_it_does_not_show": ...})` | the stage, closed | section 5 |

**Several workers.** `admission`, `planted`, `null_gains` and `on_the_twin` take `workers=`: the simulated data sets are fitted in that many processes and the tables are the same. Where one fit takes ten seconds, 200 simulated data sets with one worker are half an hour. Set `VECLIB_MAXIMUM_THREADS=1` before the run, so that each process uses one core.

A worker can be lost: on some platforms a forked process cannot use the threads of the library of linear algebra and stops at its first large matrix. The package asks each worker for one thread where it can. If a worker is lost all the same, the call closes its pool, computes the missing rows in the calling process and warns (`RuntimeWarning: twinfit.pool`). The tables are the same and the time is that of one worker: say so in the report of the stage.

A job that raises in a worker is run again in the calling process, so that its exception comes out as it is. If it does not raise there, the fault was the worker's alone, and the call warns as for a lost worker. The interpreter may warn at each fork that a process with several threads can deadlock in its child: it names the same hazard, and the package does not hide the warning.

**A search with bounds that stops is tried once more with the bounds as walls.** The second search fixes no shared parameter at a bound, shortens no step at one, and rejects a step that would cross one without calling the model, so the model is never called outside its bounds. If it converges at a chi square that is not above that of the first search, to the last digits that the arithmetic sets, its point is the fit, the result holds `finished_without_bounds`, and the report of the stage says so. It finishes some stalls and explains none: say in the report when it happened.

**A search that did not converge.** The limit is 80 steps, and at the noise of the measured curves a model with curves that hold almost no signal can need more. On the simulated data sets where this was looked at, what still moved was the center of a curve whose peak is under its noise, after the shared estimates had settled. Ask for more, `fit(problem, max_iter=400)`, and the same `max_iter` in `admission` and `planted`. Say how many steps it took, and say so when a search still has not converged: its shared estimates may be right and its report must not be read as if it had.

A search can also stall before its limit, when no step lowers the chi square any more though the step that first order asks is not yet small. It has not converged either: `develop_one` says which of the two it was under `why_not`. More steps do not help a stalled search. Report the term as not fitted, with that sentence.

**A parameter at a bound.** It has no standard deviation. `admission` does not admit a fit in which a parameter is at a bound on more than one simulated data set in twenty, and its table says why under `why_not`: move the bound away from the estimate, or report that parameter as one that the bound sets. Under that share the cell says on how many simulated data sets it was at a bound.

**A term that bends the abscissa, with a kernel in the model.** It can be added outside the kernel: the kernel is then evaluated on equal steps that do not move with the bend, and taken back to the bent points by a cubic. The first repair made the curve correct and left a kink in the chi square at each point of its grid, where a search along the bend stopped.

**The prediction comes first.** Before any replicate is simulated, compute what first order gives, write the prediction with its range through `book.stamp`, and say for each clause whether it could miss, repeats a number already seen, or holds by construction. Grade it afterwards with `book.grade`. A miss is written beside the stamp and is a result.

**The sequence of noise levels.** Run the twin with no noise first, `noiseless(problem, result)`: started at the starting values of the problem, the fit must converge and return what was put in to many digits, and with `planted=` it gives what a term does by itself. It cannot show an error of the model function, which the measured curves and the fit share.

Then run `admission` at a tenth, a third, one, three and ten times the measured noise. Its searches start at the starting values of the problem too, as the researcher's fit does. Say which starting values you used: whether a fit with several minima is admitted depends on them. A reading is used on the measured curves only at a level at which the twin admitted it: `book.read_records` rejects the call otherwise.

**How the sequence is entered in the notebook.** One twin step for each level of noise, all under the one prediction, which is graded after the last. `book.admit(reading, rung, level)` reads the last twin step of the stage at that level, and its line in the notebook says how many verdicts the level had and how many of them were rejections.

**The bands of the rule, and a level that was not admitted.** A fit is admitted when its searches converge, its bias is under 0.25 of the standard deviation of its estimates over the simulated data sets, that standard deviation is 0.85 to 1.15 of the bound and its interval contains the truth on 0.92 to 0.98 of the simulated data sets. With few simulated data sets a band is made as wide as three standard errors of its statistic, and the table says so: the three bands apply as stated from 475 simulated data sets on. Use 500 or more where the fit is fast.

A level that the twin did not admit is run again once, on at least three times as many simulated data sets, under a new prediction that gives the arithmetic of the first rejection. Report both verdicts. A third run is a search for a pass.

**The list that the twin reads.** `candidates=` is a function of the linearized fit of a replicate that returns the list of candidates that you read on the measured curves: the slices and the terms of the theory. A rate of false alarms holds for the list that it was counted on. An injected term whose name the list does not hold is rejected, and so is a twin with no list: the package holds none.

**Nuisances.** A quantity that the measured curves cannot determine and that is known with an uncertainty is sampled from its distribution in every replicate and fixed at its central value in the fit: pass `nuisances=` to the twin. Say whether one value is sampled for each curve or one for the whole data set: the first averages over the curves and the second does not.

## 4. Guessing the next term from residuals and theory

1. **Describe before you name.** From the table: is something seen at all. Is it even or odd about the center. Where along the abscissa does it sit. Along which axis of the design does it grow. Does it sit in one block.
2. **Read the leading set as a set.** Report every member with the bias that it would mean, and the range of that bias for each parameter. The members can give biases of opposite sign. Never report the first member alone.
3. **Bring the theory.** For each mechanism that the theory of the problem knows and the model leaves out, write what it adds to the mean of a curve as a function, with its expected amplitude, and add it to your list as a `Candidate`. Rank again. A mechanism whose candidate is absorbed whole cannot be tested by these curves: say so.

   **A term with a solid ground in the theory of the problem is added to the model whatever a ranking or an information criterion says of it.** An information criterion weighs a gain of fit against a count of parameters and knows nothing of the system. Ask the researcher which mechanisms stand on such ground and take those first, one at a time: each still goes into simulated curves before it goes into the model, as point 4 says, each in a stage of its own, opened as section 2 says, and each with one free multiplier of the amplitude that the theory gives. Report what the measured curves make of that multiplier and what the term costs the other parameters in precision.

4. **Try it on the twin before the model.** Inject the candidate into simulated curves at the amplitude that the residuals ask for. Compare what comes back with the measured curves: the score, the leading set, the readings by slices, the estimates. A candidate that reproduces the readings is not excluded. That is all that can be said of it.
5. **Propose, and wait if the researcher is there** (section 2 says who opens a stage). Give them the candidate or the set, the evidence, the range of the bias, what the curves cannot distinguish, and what the next stage would cost each parameter in precision. The same proposal goes into the report in every case. `book.add_term` rejects a term that was not tried on the twin.

## 5. The report of a stage

Short, in plain words, the conclusion first. Three columns in every comparison: the canonical method at its strongest, the readings of this package, and the two together. Say where the readings add nothing. Give each parameter with two uncertainties: the one that the noise and the nuisances give, from the twin, and the one that the model may hide, from the range over the leading set and from the line of what cannot be excluded. End with what the stage does not show and with what is the researcher's to decide.

## 6. Rules for every step, each from a past fault

- **"Is not excluded" and "fits" are two statements.** Write the second only when a computation tested it, and name the file.
- **Nothing is chosen after looking and then reported as found.** A curve or a block that stands apart was chosen by its distance: say so, and give the statistic over all of them.
- **Each case with its sign and its amplitude.** "Cannot be distinguished" is written with what each case would mean.
- **Two methods are compared on the same samples**, and the canonical one at its best configuration.
- **A number is stated with its condition and names its file.** An uncertainty has two significant digits.
- **One change at a time**, with no noise first.
- **A rejection is code and has a test that tries the careless way around it.** A sentence that asks is not a rejection. A rejection that reads a label and not the thing is not one either: that fault was made three times here.
- **A correction is made where the sentence stands.**
- **When the researcher restricts the analysis to models that are symmetric about the center**, call `propose(..., symmetric_only=True)`: the odd candidates are alarms and none is proposed as a term.
- **A table that sees nothing has excluded nothing.** On simulated curves, two hidden terms of five were seen on one simulated data set in ten or fewer, and one of them moved an estimate by 4.7 standard deviations. Report, for the term that the model absorbs most, the bias at the amplitude at which it would be seen on half of the simulated data sets and on 95 per cent of them, and say that it is no bound and holds for that list alone. That amplitude depends on how many candidates the list holds, since the threshold of the family does: in the first trial one term had 10.5 standard deviations in a list of 77 and 6.1 tested alone. Name the list with the number.
- **The range of bias over the leading set is not an interval.** On simulated curves, for the three hidden terms that were seen on most simulated data sets, it contained the true bias on 22 to 100 per cent of the detections. Report it as a disagreement between candidates, never as an uncertainty.
- **The first of the table is not the cause.** For the three hidden terms that were seen on most simulated data sets, a candidate of the hidden kind was first on 43 to 73 per cent of them. Every candidate goes into simulated curves before it is added to the model.
- **A verdict names its yardstick.** On one dataset the departure of a block had a level of 0.095 against its own scatter, 0.013 against a pooled scatter, 0.4 for the paired step from the block before, 0.0000016 against the noise alone, and 0.004 once the member chosen as the farthest was dropped, which is a selection. The first three are fair and the last two are not. Give each with its name.
- **No cause is named, and no claim of novelty is made.**
- **The notebook is the log of the analysis.** A person must be able to audit the analysis from its folder with no chat.

## 7. Files and their contents

| file | what it holds |
|---|---|
| `problem.py` | curves, model, parameters |
| `description.py` | the description of a problem in one file, its addenda and the levers of its experiment, each read with the checks that reject it |
| `where.py` | where to search a new term: the place, the class, the covariate and the family of statistics, each against a twin of the fit |
| `best.py` | the output: the best model after the iterations, its terms, and five parts of the uncertainty of each parameter |
| `proposals.py` | three proposals for the model and three for the experiment, each measured on the twin |
| `loop.py` | the refinement procedure without an agent, `python -m twinfit loop DIR`, whose term files you write |
| `fit.py` | the canonical fit of every curve at once. A problem may give bounds (`bounds_shared`, `bounds_own`): give them whenever some curves hold almost no signal, an area that is not negative and a center inside the abscissa. Without them the local parameters of such a curve wander. Read three numbers of every fit before its estimates: `held`, the local parameters at a bound, `undetermined`, the local parameters that their curve does not determine, and `at_bound`, the shared parameters at a bound, whose standard deviations are not valid. A shared parameter that the local parameters of the curves compensate has no standard deviation either, with its reason in `no_bar` and those parameters in `interchangeable`, `sd_released` gives each standard deviation once more with every parameter at a bound free, and `correlated` says that a curve declares a correlated noise, which the standard deviations contain. `unresolved` names the shared parameters whose standard deviation is withheld, because a combination that the curves do not determine holds a share of them, and `sd_released` is infinite for a parameter that is not determined once the parameters at a bound are free |
| `shapes.py` | a curve from its characteristic function: for a model that is a convolution of several kernels, or a mixture of such convolutions, and has no formula |
| `linear.py`, `ledger.py` | first order at a fit: the absorbed and the visible part of any discrepancy |
| `identify.py` | what the design can determine |
| `families.py` | families of statistics of a curve, each as a rule of weights: generalized moments, windows along the abscissa and along the value, the two sides of a curve, the abscissa against the value, a transformation of the value. For a family at a fit: what it determines by itself (`bounds`), what it reads in the residuals (`reading`), its bias under a missing term (`shift`), its own estimate (`estimate`), how much of each local parameter it sees (`seen`), and its estimate set against the fit's (`contrast`, with `draws` for a level that can be trusted). Every family of the catalog at a fit: `table`, and `planted_table` with each named term put into curves of no noise. A combination of estimates in which the first order bias of named terms cancels: `free_of`. One weighted by the covariance of the estimates on simulated curves of the fit, with its standard deviation estimated on further simulated data sets: `together`. Which of the cells of objects and techniques exist: `cells`. What the module rejects, each with its reason in the error: a fit that did not converge, a local parameter fixed while the family sees it at over 0.05 of its column, an estimate from a family that leaves a direction of the shared parameters free or that is at 100 times the bound of the fit, and a contrast whose search did not converge. A first order level of a contrast comes with `first_order_verified`, which is False outside the range where that approximation was found to hold: read the level with `draws` there. A local parameter that a family sees by rounding alone is not estimated by it, and `blind` names it. The choice is made curve by curve: `free_at` says where each is estimated |
| `losses.py` | chi functions: the fit under a cost of the residual that is not its square (`chi_fit`): a power of the residual, Huber's cost, a logarithmic cost, the likelihood of a Student distribution. Each with the factor of its first order standard deviation over the one that the weighted fit prints, and `converged`: a search that did not converge has no standard deviation. A power under 1.5 or over 3 is rejected. The residuals of a fit counted on the plane of position and value, as a test of independence (`grid`), and that reading under each cost (`crossed`) |
| `standard.py` | the checks of residuals that an analyst runs with no method of this package, to stand beside its readings in a table: the correlation of neighboring residuals (`serial`), the runs test (`runs`), the chi square of binned residuals (`binned`), and the score test against a named term (`against`), which at first order is the likelihood ratio of the model with that term added |
| `matched.py` | statistics that are formed on the noisy values of a curve, the crossings of levels, the counts in bands of value and the logarithm, each matched to its mean on simulated curves of the model (`match`) |
| `candidates.py`, `readings.py` | the form of a candidate, and the pairs of slices |
| `propose.py` | the table: scores, the leading set, the bias of each member, what cannot be excluded |
| `twin.py` | replicates, admission, an injected term |
| `mechanisms.py` | a guessed term as the working model with one parameter more (`extend`), or fixed at the amplitude that theory gives (`hold`): a kernel with exponential wings, a displacement of linear density, a parameter that changes along a covariate, a pedestal, a bent abscissa |
| `refine.py` | the candidates of a stage fitted (`develop`), the gains of the same candidates when nothing is missing (`null_gains`), the default choice (`decide`), a chosen candidate put into simulated curves (`on_the_twin`), a term on theory fixed with its standard deviation propagated (`carried`) and tested on simulated curves that sample its amplitude (`held_on_the_twin`) |
| `criteria.py` | AIC, AICc, BIC with both counts, Hannan and Quinn, the level of a gain in the family of candidates, and the rule that a term on theory is chosen whatever they say |
| `report.py` | the report of a stage in five parts: results, structure of the residuals, the fitted candidates, the default choice, what the stage does not show |
| `noise.py` | the weights from a noise model when the researcher has no noise for each sample (`flat`, `settle`), and whether the residuals agree with that model (`check`, `fitted_law`) |
| `notebook.py` | the steps, the stamps, the rejections |
| `examples/walkthrough.py` | one stage walked on simulated curves with a hidden term: run it first |

The five files from `mechanisms.py` to `noise.py` are new, and sections 2 to 4 of this page do not walk them yet: until they do, a stage ends as section 4 says, and these files are tools that you may call and must report as such.

**What the default choice of a stage does, so that you can say it to the researcher.**

- **A term on theory carries the range that its theory allows.** A term that can only add to the curve is written with its bound, as in `pedestal(8.0, ground="...", lower=0.0)`. Left free, a fit can give it the opposite sign, and it would be added on a ground that forbids that sign. A term whose coefficient is at its bound after the fit has no gain and is not added on its ground alone.
- **A term on theory comes first.** Give it its ground, `ground="..."`, in the words of the researcher, and the amplitude that the theory gives, `theory=(center, bar)`. If it can be fitted it is chosen whatever its gain. Of several, one is added in a stage and the report names the others as the next. If its coefficient cannot be fitted on the measured curves, it is added fixed at the center of the theory: pass the problem and its fit to `decide`, and report the systematic standard deviation that each estimate gains beside the standard deviation of the fit. With no amplitude given it is named, not fixed.

  Before a fixed term enters, test it on the twin as you would a fitted one: `held_on_the_twin(problem, result, choice["held"], table_of=...)`. Each simulated data set contains the term at an amplitude sampled from the distribution of the theory, and is fitted with the term fixed at the center. The scatter of each estimate over those data sets combines the noise and the standard deviation of the theory: where it is larger than the standard deviation of the fit, it is the one to quote. It cannot show that the center of the theory is right.

- **A guess needs the null distribution of the gains.** `null_gains` fits the same candidates on data sets simulated from the working model. The guess with the largest gain is chosen when the best candidate gained as much on at most 5 per cent of those data sets, counted as (count + 1) / (sets + 1). That count cannot be under 0.05 with fewer than 19 data sets: ask for 30 at least, and for 200 or more where a fit is fast, since a level of 0.05 is known to 0.015 from 211 data sets.

  With fewer than 39 data sets a guess is chosen only when its gain exceeds the gain on every one of them, so the rule is stricter than 0.05 and misses more terms that are there. Counted where nothing is missing, on the worked example with three candidates, a term was added on 19 of 320 simulated data sets, where 1 in 25 to 1 in 31 was expected. Say that rate. With no null distribution, or too few data sets, no guess is chosen and the stage ends: say so, and say that the researcher may still choose.

- **A null distribution holds for its list.** `decide` rejects a list of candidates other than the one that the distribution was simulated for. Report how many simulated data sets were asked, how many converged and how many were dropped.
- **A parameter at its bound** is a term that the measured curves put at zero, or as large as the code lets it be. Report it as such, with no standard deviation.
- **The chi square, when the weights come from a noise model.** The parameters of the noise model have standard deviations, and one standard deviation of one of them can move the mean of the chi square by more than a missing term does. Give `noise.allowance` the noise model with each of its numbers raised by one standard deviation and pass what it returns to the report: it says how far the chi square may sit from its mean for no other reason. Inside that, the chi square says nothing of the model: read the structure of the residuals.
- **The table of the residuals by position** gives each sum over its standard deviation after the fit, so 2 is a fair limit for one number. With twelve numbers one beyond 2 is no surprise, and a table with none does not show that nothing is missing.

This path by hand is the older one. Its table is first order, its fit is least squares, and its twin simulates normal noise of the stated standard deviation. The refinement procedure of the card reads by windows and by moments, with the modules of the table above, and reads the shape of the noise too. The other losses of `losses.py` are this path's: the refinement procedure fits with none of them.
