"""Why does CMA-ES lose accuracy on the co-translated ellipsoid at r = 500? Record pycma's stop reasons
for the 20 seeds of E2b (ellipsoid, ki = 1) at r = 0 and r = 500, mimicking fedo.algorithms.cmaes."""
import math
import os
import sys
import warnings
from collections import Counter

import cma
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import revprob  # noqa: E402
from fedo.core import Evaluator, init_uniform  # noqa: E402

warnings.filterwarnings("ignore")
NOBOUNDS = len(sys.argv) > 1 and sys.argv[1] == "nobounds"
for r in (0, 500):
    reasons = Counter()
    errs = []
    for run in range(1, 21):
        prob = revprob.make(("cotrans", "ellipsoid", 30, r))
        ev = Evaluator(prob, 30000)
        rng = np.random.default_rng(600100 + run)
        lb, ub = ev.lb, ev.ub
        lam = 4 + int(math.floor(3.0 * math.log(30)))
        opts = {"bounds": [lb.tolist(), ub.tolist()], "popsize": lam,
                "randn": lambda *s: rng.standard_normal(size=s), "seed": np.nan, "verbose": -9,
                "verb_disp": 0, "verb_log": 0, "maxiter": np.inf, "maxfevals": np.inf}
        if NOBOUNDS:
            del opts["bounds"]
        first = True
        while not ev.exhausted:
            x0 = init_uniform(rng, 1, lb, ub)[0]
            es = cma.CMAEvolutionStrategy(x0, 0.3 * 200, dict(opts))
            while not ev.exhausted and not es.stop():
                sols = es.ask()
                f = ev(np.clip(np.asarray(sols), lb, ub))
                if ev.exhausted:
                    break
                es.tell(sols, f.tolist())
            if first and es.stop():
                reasons.update(es.stop().keys())
                first = False
        errs.append(ev.best_f - prob.f_opt)
    print(f"r={r}: median error {np.median(errs):.3e}; first-restart stop reasons {dict(reasons)}")
