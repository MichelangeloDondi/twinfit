# Analysis of this project with twinfit

The rules below hold in this folder. They are short by design: the order of the work and its reasons are in the
protocol of the package, which `python -m twinfit guide` prints. Read it at the start of every session. `python` here
is a Python in which the package imports, with numpy and scipy: `python -c "import twinfit"` says whether it does.{{FROM_A_COPY}}

1. **Small models first.** The analysis starts from `model.py`, the small model that the researcher understands in every
   part, and `python -m twinfit loop .` adds one term a stage, each written in `terms/` with the reason for it.
2. **The notebook is the log.** The refinement procedure writes every step to `loop/notebook` through `twinfit.notebook.Notebook`, the
   report of each model to `loop/model_N.md` and the output to `loop/best.md`. A step that the notebook rejects is not
   done another way.
3. **The procedure runs the twin.** The twin is the fitted model used as a simulator. The procedure tries each term on its own simulated data sets, with a prediction stamped before, and
   retains it only when the twin admits it. Do not stamp or call the twin by hand for a project that the procedure runs.
4. **Read the tutorial and the tools first.** `TUTORIAL.md` of the package runs the procedure from nothing.
   `python -m twinfit terms` lists the terms and the form of a term file, and `python -m twinfit scan` fits a term whose
   distance, stretch or period is chosen at several values.
5. **A term is a file with its reason.** `terms/NN.py` holds `term` and `why`, a sentence of six words or more that
   names the physics, its source and the finding of the report that it accounts for.
6. **Report a set of candidates as a set**, each with the bias that it would mean, and say what cannot be distinguished.
7. **Say what a result does not show.** A cause is named only as a candidate in a term's `why`, which the procedure and its twin confirm or reject, and never as found. Claim nothing new.
