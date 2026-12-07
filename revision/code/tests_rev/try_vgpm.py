import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import revprob  # noqa
from blocks import vgpm_def  # noqa
import vgpm_exact as VE  # noqa
from fedo.problems import baselines as B  # noqa

name, n, Q, s, tl = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
inst = revprob.make(vgpm_def(name, n, Q, s)).meta["instance"]
print(name, "N", inst.N, "M", inst.M, "Q", inst.Q)
hp_ref = B.hardship_premium(inst)
for restricted in (False, True):
    r = VE.rules(inst, restricted)
    print("rules restricted" if restricted else "rules", {k: (round(v["J"], 6), v["outside_lists"], round(v["seconds"], 3)) for k, v in r.items()})
print("check batch_J vs baselines:", hp_ref["J"], VE.batch_J(inst, hp_ref["x"][None])[0])
ls = VE.local_search(inst, hp_ref["x"])
print("LS from HP:", round(ls["J"], 6), "sweeps", ls["sweeps"], "s", round(ls["seconds"], 2))
print("simple UB:", VE.upper_bound_simple(inst))
for restrict in (True, False):
    t = time.perf_counter()
    m = VE.VGPMMilp(inst, restrict=restrict)
    print("MILP restrict" if restrict else "MILP full", "vars", m.A.shape[1], "rows", m.A.shape[0], "build", round(time.perf_counter() - t, 1), flush=True)
    res = m.solve(time_limit=tl, per_milp=min(tl, 600), incumbent=ls["x"] if not restrict else None, log=print)
    print({k: v for k, v in res.items() if k != "x"}, flush=True)
