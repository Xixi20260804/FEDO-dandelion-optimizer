"""E8x linked assessment extension: SBOA and CPO scheduling plans.

Same cohorts, matching instances and matching procedure as link_rev.py (hardship-premium rule, local search from
it, one FEDO run of 30,000 FEs). Plan indices start at 1000 so the FEDO matching seeds
(9_300_000 + 10_000 * cohort + index) differ from every seed of link_rev.py; the existing link_records.json is not
touched. Output: rev1/results/E8_link/link_records_x.json.
usage: python link_rev_x.py [--workers 5]
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from multiprocessing import Pool

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import revprob  # noqa: E402
import blocks as BL  # noqa: E402
import link_rev as LR  # noqa: E402

RV = os.path.normpath(os.path.join(HERE, "..", "results"))
OUT = os.path.join(RV, "E8_link")
OFFSET = 1000


def plans_x(name, n, s):
    inst = revprob.make(BL.dps_def(name, n, s)).meta["instance"]
    out = []
    for a in BL.LINK_X:
        d = np.load(os.path.join(RV, "E8x", LR.tag(a), f"{name}.npz"))
        o = np.argsort(d["runs"])
        for run, err, bx in zip(d["runs"][o], d["errors"][o], d["best_x"][o]):
            c = inst.components(bx[None])
            assert abs(float(c["J"][0]) + float(err)) < 1e-9, (name, a, run)
            out.append(dict(source=a, run=int(run), J_sched=float(c["J"][0]), comp=c["a"][0]))
    return inst.goal, out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=5)
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    jobs = []
    for ci, (name, n, s) in enumerate(BL.link_cohorts()):
        goal, plans = plans_x(name, n, s)
        for k, rec in enumerate(plans):
            jobs.append((ci, name, goal, OFFSET + k, rec))
    print(len(jobs), "plans", flush=True)
    res = []
    t0 = time.time()
    with Pool(a.workers) as pool:
        for k, r in enumerate(pool.imap_unordered(LR.match_job, jobs, chunksize=1), start=1):
            res.append(r)
            if k % 50 == 0:
                print(f"{k}/{len(jobs)} ({(time.time() - t0) / 60:.1f} min)", flush=True)
    res.sort(key=lambda r: (r["ci"], r["idx"]))
    json.dump(res, open(os.path.join(OUT, "link_records_x.json"), "w"), indent=0)
    print("finished", flush=True)


if __name__ == "__main__":
    main()
