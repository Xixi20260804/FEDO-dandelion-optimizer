import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import blocks as BL  # noqa: E402
import link_rev as LR  # noqa: E402

name, n, s = BL.link_cohorts()[0]
goal, plans = LR.plans_for(0, name, n, s)
print(len(plans), "plans;", sorted({p["source"] for p in plans}))
for idx in (0, len(plans) - 1):
    t = time.perf_counter()
    r = LR.match_job((0, name, goal, idx, plans[idx]))
    print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()}, f"{time.perf_counter() - t:.1f} s")
