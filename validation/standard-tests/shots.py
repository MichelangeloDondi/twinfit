"""A twin of counts, not part of the package: where a description says its values are shares of
counts of `shots` shots, the twin draws counts of the binomial law of the fitted model, and not
Gaussian noise of that law's variance. It changes no file of the package: for the run inside it,
`twinfit.twin.replicas` and `twinfit.where.replicas` are set to the form below, and restored on
leaving. The other modules of the package that use the twin keep theirs."""

from contextlib import contextmanager

import numpy as np


@contextmanager
def reading(shots: int):
    """For the run inside it, the twin's records are counts of `shots` shots over `shots`, drawn
    binomially at the fitted mean, at the level that multiplies the deviation of a sample, taken as
    shots over its square. Restored on leaving."""
    from twinfit import twin as T
    import twinfit.where as W
    from twinfit.problem import Record
    from twinfit.pool import Lazy
    from twinfit.seeds import seed_of

    own = {T: T.replicas, W: W.replicas}

    def replicas(
        problem,
        result,
        sets: int,
        level: float = 1.0,
        seed=None,
        planted=None,
        nuisances=None,
        model_of=None,
    ):
        seed = seed_of(problem, 1) if seed is None else seed

        def one(rep: int):
            rng = np.random.default_rng([seed, int(round(1000 * level)), rep])
            model = problem.model if model_of is None else model_of(rng)
            recs = []
            for k, rec in enumerate(problem.records):
                design = rec.design if nuisances is None else nuisances(rng, rec)
                mean = np.asarray(model(rec.x, result.shared, result.own[k], design), dtype=float)
                if planted is not None and planted[k] is not None:
                    mean = mean + planted[k]
                n = max(1, int(round(shots / level**2)))
                y = rng.binomial(n, np.clip(mean, 0.0, 1.0)) / n
                recs.append(Record(rec.x, y, level * rec.sd, rec.design, rec.name, rec.correlation))
            return problem.with_records(recs)

        return Lazy(one, sets)

    for mod in own:
        mod.replicas = replicas
    try:
        yield
    finally:
        for mod, f in own.items():
            mod.replicas = f
