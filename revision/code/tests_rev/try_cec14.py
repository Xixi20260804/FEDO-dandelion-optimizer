"""Smoke test of the E12 jobs: one run per configuration on two functions, with timings."""
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import blocks as BL  # noqa: E402
import revrun  # noqa: E402

jobs = [j for j in BL.E12() if j[4] == 1 and j[2] in ("C14F1_D30", "C14F23_D100")]
print(len(jobs), "jobs")
for j in jobs:
    t = time.perf_counter()
    out = revrun.job(j)
    print(f"{j[1]:<45s} {j[2]:<12s} err {out[5]:.4e}  {time.perf_counter() - t:.1f} s", flush=True)
