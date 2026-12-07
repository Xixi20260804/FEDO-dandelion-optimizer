"""CMA-ES baseline: thin ask/tell wrapper around pycma (``cma`` 4.5.0).

Reference algorithm
    N. Hansen, A. Ostermeier, "Completely derandomized self-adaptation in
    evolution strategies", Evolutionary Computation 9(2), 159-195, 2001.
    doi:10.1162/106365601750190398

pycma 4.5.0 implements the current (rank-one + rank-mu, active) CMA-ES with its
own default strategy parameters; only the settings below are changed.  See
specs/cmaes.md for the full list and the deviations from the 2001 paper.

Settings
  * lambda = 4 + floor(3 ln D) (pycma default rule, passed explicitly; the
    ``pop_size`` argument of the common API is ignored), mu = floor(lambda/2)
    with pycma's default positive/negative recombination weights;
  * x0 ~ U[lb, ub] drawn from ``rng``; sigma0 = 0.3 (ub - lb)  (per-coordinate
    ranges, if they differ, via ``CMA_stds``);
  * bounds through pycma's default ``BoundTransform`` (``ask`` returns
    feasible phenotypes); a final ``np.clip`` is a no-op safety net;
  * all N(0, I) samples come from ``rng`` via the ``randn`` option, the pycma
    ``seed`` option is set to NaN ("do nothing"), so the global NumPy RNG is
    neither seeded nor used and runs are reproducible from ``rng`` alone;
  * no logging to disk, no console output; ``maxiter``/``maxfevals`` disabled
    so that the experiment's FE budget is the only budget criterion;
  * pycma never sees the objective: every candidate is evaluated by ``ev``.
    When pycma's own termination criteria fire (tolfun, tolx, stagnation,
    condition number, ...), a fresh instance is started from a new random x0
    with the same lambda and sigma0 ("IPOP-free" restart: no population
    increase) until the FE budget is used.  In the last generation only the
    remaining FEs are spent (Evaluator truncation) and pycma is not told.
"""
from __future__ import annotations

import math
import warnings

import cma  # pycma 4.5.0; imported at module load so run timings exclude the import
import numpy as np

from fedo.core import init_uniform


def optimise(ev, pop_size, rng, sigma0_frac=0.3, **params):
    D = ev.dim
    lb = np.asarray(ev.lb, dtype=float)
    ub = np.asarray(ev.ub, dtype=float)
    lam = 4 + int(math.floor(3.0 * math.log(D)))
    rngs = ub - lb
    rmax = float(rngs.max())
    sigma0 = sigma0_frac * rmax

    def randn(*shape):
        return rng.standard_normal(size=shape)

    opts = {
        "bounds": [lb.tolist(), ub.tolist()],
        "popsize": lam,
        "randn": randn,
        "seed": np.nan,           # do not touch numpy's global RNG
        "verbose": -9,
        "verb_disp": 0,
        "verb_log": 0,
        "maxiter": np.inf,
        "maxfevals": np.inf,
    }
    if not np.allclose(rngs, rmax):
        opts["CMA_stds"] = (rngs / rmax).tolist()

    restarts = 0
    with warnings.catch_warnings():
        # pycma's informational UserWarnings (e.g. flat fitness) would flood the
        # experiment logs; they do not change the algorithm.
        warnings.filterwarnings("ignore", category=UserWarning, module=r"cma(\..*)?")
        while not ev.exhausted:
            x0 = init_uniform(rng, 1, lb, ub)[0]
            es = cma.CMAEvolutionStrategy(x0, sigma0, dict(opts))
            while not ev.exhausted and not es.stop():
                sols = es.ask()
                X = np.clip(np.asarray(sols, dtype=float), lb, ub)  # no-op under BoundTransform
                f = ev(X)
                ev.log_population(X)
                if ev.exhausted:
                    break
                es.tell(sols, f.tolist())
            restarts += 1
    optimise.last_restarts = restarts - 1  # diagnostic only: number of restarts
