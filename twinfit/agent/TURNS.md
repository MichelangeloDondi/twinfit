# Turns: the refinement of a model, one term at a time

For the agent, or the researcher, who refines the model of a set of curves. This page and `python -m twinfit card` hold what you need: do not read the source of the package. `DIR` is the folder of the project. Nothing of the package names a cause: it says where the model fails, of which shape and by how much, and the physics is yours.

## Before the first turn

1. `python -m twinfit init DIR --agent` writes the templates and the rules for the agent. Fill `description.toml` with the problem in words, the curves in `traces/`, their settings, and their noise. For the noise, `from = "residuals"` reads it from the scatter of neighboring samples about the model, again under each new model. The page of the turn says where a noise does not hold.
2. Write `model.py`: the simplest model that you can defend from what is certain. What you cannot name yet may be a free parameter from the start. `KNOWN = {"parameter": (value, uncertainty)}` gives the shared parameters that are known from outside these curves. A number that you fix has an uncertainty too, and can move a value further than the noise does while every curve fits. Where it could matter, write it as a term with `theory=(value, uncertainty)` and `hold = True`: the page says what it adds to the uncertainty of each value.
3. Compute the model more exactly than the noise of the samples, and check it: halve a step, double a number of nodes. Make it fast too: a turn calls the model some ten thousand times, so a curve should take a few milliseconds. A Fourier transform, or a table computed once, does it. Read a table by a smooth curve: between points joined by straight lines the slope jumps, and a fit stands still there.

## A turn

Turn N works on the model of the turns before it. Its words go into `DIR/notes/0N.toml`, in short and plain sentences, for whoever did not watch. The commands take minutes where the model is slow. Let each run in the foreground, with the longest time limit that your tool allows, and go on when it ends: a sleep of a fixed length outlasts it.

1. **The statistics.** `python -m twinfit turn DIR` fits every curve at once and writes `DIR/turns/page.md`: the place of the misfit, its shape, the noise, each against synthetic curves of your model, and the values against what is known of them. Read it before you think of a cause. One right model of twenty passes the line, and one of a hundred passes it by one and a half: over several turns an answer just above it comes by chance, so look whether it stays before you give it a term.
2. **The effects.** List every effect of the experiment that could leave this, from the physics and, where you may search, from the literature. Keep those that you reject. Where a parameter of the model holds one already, say which: `in_the_model`. The page lists the effects of the notes for which no candidate stands: begin with them.
3. **Their size.** Estimate each to an order of magnitude from the conditions of the experiment, in the unit of the abscissa or of the value, before any fit. A candidate is refused while its effect has no size, and the log keeps the size that stood before the first fit.
4. **Three candidates.** Write the three most promising as term files, `DIR/candidates/0N/a.py`, `b.py`, `c.py` (`python -m twinfit card`), each with its `why` and with `effect = "..."`, the name of its table in the notes, or a list of names where one term stands for several. Start its parameter at the value that gives the size that you estimated: the page says where a candidate starts far from it, or moves no curve. Give `theory=(value, uncertainty)` where the physics gives the value: the search starts from there too. A term has one parameter. Where an effect needs two, write the second as a number, say in `why` where it comes from, and free it with a term of its own at a later turn. Fewer where there are not three. Run the turn again: it fits them side by side, each alone, and then all at once with those of the turns before that you did not take. Out goes each one that the curves do not need beside the others.

   To look first, `python -m twinfit try DIR candidates/0N/a.py candidates/0N/a.py+candidates/0N/b.py` fits terms alone or together in seconds, without a report, and keeps each fit for the log. A fit that you make with a program of your own goes into the notes, `[[outside]]`, and so does a number that you read from the residuals by eye: the search that led to a choice is a part of its ground.
5. **The choice.** One of them, or none. Begin with those that the page says are needed when all are offered at once. One that takes the most alone and is not needed beside the others stood for them. Where the page warns of a noise that neighboring samples share, begin with those that pass its higher limit. This holds for the causes that you offered: where the page says that something is left even with all of them, look for what is missing first. When none is needed any more the page says which value depends on an effect that the curves do not require. Where the physics asks for that effect, take it in with `keep = True` in its file: the uncertainty with it is the one to quote. A term of solid physical ground whose fitted size agrees with its theory comes before one that only lowers the criterion. Where the page does not tell two apart, say so. The page gives the part of the misfit that each takes. With little noise every fall of chi square is large, that of a wrong cause too: where a term leaves more than it takes, something larger is missing and the term can stand for a part of it. Then go back to 2 in the same turn and look for the larger one, before you put the small one in. A term that needs a size far above the one that you calculated is not that effect, however much it takes. The page says by how many times and puts it after the others. The curves ask for its shape, so look for what else has it. Only the experiment can show that your calculation was wrong.
6. **The model.** Copy the chosen file to `DIR/terms/0N.py`. Where the page says that a term of the model is not needed any more, and no physics asks for it, take it out: a turn of its own whose `DIR/terms/0N.py` holds only `takes_out = "02.py"`, the file of that term, and `why`.
7. **Two readers.** Two helpers that you start side by side, each a subagent. The next turn is refused until both have read, and until each effect that they named stands among the effects, with its size.
   - **The blind one** gets the problem in words and `DIR/turns/blind_K.md`, what the model before your term leaves, `K` its number, and nothing else: no candidate, no choice, no notes, and no word of what you think. Ask which effects could leave this, how large each would be, and which it would test first. Write all that it names in `names`, those that you had too.
   - **The informed one** gets your notes, the candidates, the page and your choice with its reasons. Ask what speaks against it: another cause, an approximation, a mistake of the code, an effect of your list that was never fitted, a fit outside the turns that made the choice before the statistics did.

   Answer each point of both with what you did or calculated, or change the term.
8. **The fit.** Run the turn again: the new model is fitted and reported.
9. **What improved.** What the residuals lost, which values moved, and whether they came closer to what is known of them. The page then leaves out each term of the model in its turn and says how far the values move: every shared one, or those that `model.py` names in `TARGETS = ("...",)`. It is called needed after a search near the whole model and one further away. One fit that does as well without it refutes the word, and a fit that did not end says nothing. A term that moves none of them by a third of its uncertainty, and that the residuals do not ask for, is negligible for these values: say so with its number and with the values that it holds for. A term that the residuals do not show can still move a value. Its physics asks for it, and it stays. The uncertainty of its size is a second uncertainty of that value: quote both. Two values that trade beyond a correlation of 0.999 get none of their own, which does not say that either is absent. Where the model leaves more than a term takes, the page says that it cannot be judged: look at it again when the curves are described. A term is left out by the size at which it does nothing. The page finds it where that is zero or very large. Otherwise the file of the term says it, `none = VALUE`.
10. **The experiment.** Three changes that would help most: a better setup, a better knowledge of it, a better collection of the data. Then what stays open: the causes that these curves cannot tell apart, and the measurement that would decide between them.

```toml
# DIR/notes/0N.toml
[[effects]]                  # one table for each effect considered, the rejected ones too
name = "..."
physics = "..."              # one sentence
source = "..."               # the paper, the book or the law it rests on
size = 0.0                   # what it would do here, before any fit
unit = "..."                 # that of the abscissa or of the value, where you can
estimate = "..."             # how that size was found
in_the_model = "..."         # only where a parameter of the model holds it already: the name of that parameter, which the page and the log repeat
by = "blind"                 # only where a helper named it: "blind" or "informed"

[[outside]]                  # one table for each fit that a program of your own made for this turn, the failed ones too, and for each number read by eye
what = "..."                 # the terms, alone or together
gave = "..."                 # chi square before and after, the values
led_to = "..."               # what you did with it

[choice]
chosen = "a.py"              # or "none"
why = "..."                  # over the others, on the physics and on the statistics
against = "..."

[model]
equation = "$...$"           # the whole model with the new term
says = "..."                 # what the term does to the curve

[[red_team]]                 # one table for each point, of both helpers
by = "blind"                 # or "informed"
names = ["...", "..."]       # the effects that the helper named, each in a table of its own above, or [] where it named none
found = "..."
answer = "..."               # what you did or calculated. "Agreed" is no answer

[result]
says = "..."

[experiment]
ways = ["...", "...", "..."]

[[open]]                     # what these curves cannot tell apart after this turn
between = ["...", "..."]     # the causes that would leave the same
decides = "..."              # the measurement, and what each cause would show there
```

`python -m twinfit turnlog DIR` draws the visual log from these notes and from what the turns wrote: the whole run, the steps of each turn in figures with captions, the values turn after turn, and what stays open. `DIR/turns/log.md` holds the same figures with their captions. Look at a few of its pictures in `DIR/turns/log/` and repair what cannot be read.

## When to stop

Stop when the page gives no significant statistic, lists no effect of the notes without a candidate, and the values agree with what is known of them, when no candidate that you can defend lowers the criterion by more than 2, or when your time is spent. The last turn has its notes too, with `chosen = "none"`.

## The answer

`DIR/answer.toml`, one table for each effect that you considered in any turn. Write it at the end of each turn, as it stands then: a run that is ended early has an answer.

```toml
[[effect]]
name = "..."
verdict = "established"      # established: these curves ask for it. possible: they neither ask for it nor exclude it. excluded: they refuse it at the size expected
same_as = []                 # the other effects that would change these curves in the same way, so that they cannot tell them apart
value = 0.0                  # its parameter in the last model, or leave the three lines out
uncertainty = 0.0
unit = "..."
says = "..."                 # one sentence: on what the verdict rests
```

The same two helpers read it before you hand it over: the blind one the last model and what it leaves, the informed one `answer.toml` and your notes. Their points and your answers go into `DIR/notes/last.toml`, as `[[red_team]]` tables, and the log shows them.

An effect that the physics requires and that these curves cannot show is `possible`, with what would show it. A change that the curves ask for is established, and its cause is not yet: name in `same_as` every other effect that would do the same, and among the changes of the experiment the one that would tell them apart.
