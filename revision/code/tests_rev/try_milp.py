import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import revprob  # noqa
from blocks import dps_def  # noqa
from exact_dps import DPSMilp  # noqa

name, n, s, which, tl = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], float(sys.argv[5])
prob = revprob.make(dps_def(name, n, s))
inst = prob.meta["instance"]
t = time.perf_counter()
m = DPSMilp(inst, which)
print(name, which, "P =", m.P, "vars", m.nvar, "rows", m.A.shape[0], "build s", round(time.perf_counter() - t, 2), flush=True)
r = m.solve(time_limit=tl, per_milp=min(300, tl), log=print)
print({k: v for k, v in r.items() if k != "plan"}, flush=True)
