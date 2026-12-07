"""Check the greedy fallback plan of DPSMilp: feasible (seat limits) and scored by the model."""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import revprob  # noqa: E402
import blocks as BL  # noqa: E402
from exact_dps import DPSMilp, K_ACT  # noqa: E402

for nm in ("DPS-1", "DPS-4"):
    n, s = BL.DPS_NAMED[nm]
    inst = revprob.make(BL.dps_def(nm, n, s)).meta["instance"]
    for which in ("menu", "full"):
        m = DPSMilp(inst, which)
        A = m.greedy_plan()
        use = np.array([[np.sum(A[:, t] == k) for k in range(K_ACT)] for t in range(inst.T)])
        ok = all(use[t, k] <= inst.cap[k] for t in range(inst.T) for k in range(1, K_ACT))
        print(nm, which, "P", m.P, "feasible", ok, m.greedy_source, "J", round(m.evaluate(A), 6))
