"""E8 linked assessment: scheduling plans -> graduate competences -> matching.

Cohorts: DPS-3 and five new DPS-3-size instances (blocks.link_cohorts). Scheduling plans: the 30 runs of FEDO,
L-SHADE, jSO and CMA-ES (E8 records, best_x of each run), the four reference rules and the MILP plans (menu,
and all 900 pathways where available). Each plan gives the competences at graduation; the matching instance
has 80 graduates and 12 regions (as in the submission's linked experiment: VGPM seed 303 for DPS-3; seeds
3301-3305 for the five new cohorts). Every plan is matched by the hardship-premium rule (mu grid 0-0.5), the
move/swap local search started from it, and one FEDO run (30,000 FEs).
Output: rev1/results/E8_link/link_records.json (one record per plan) and summary in analyse (section 'link').
usage: python link_rev.py [--workers 5]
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

RV = os.path.normpath(os.path.join(HERE, "..", "results"))
OUT = os.path.join(RV, "E8_link")
RULES = ["coordinated_greedy", "menu_first_come", "self_selected", "uniform_curriculum"]


def tag(spec):
    return spec.replace(":", "_").replace("=", "-")


def vgpm_seed(ci):
    return 303 if ci == 0 else 3300 + ci


def plans_for(ci, name, n, s):
    from fedo.problems import baselines as B
    inst = revprob.make(BL.dps_def(name, n, s)).meta["instance"]
    out = []
    for a in BL.LINK_ALGS:
        d = np.load(os.path.join(RV, "E8", tag(a), f"{name}.npz"))
        o = np.argsort(d["runs"])
        for run, err, bx in zip(d["runs"][o], d["errors"][o], d["best_x"][o]):
            c = inst.components(bx[None])
            assert abs(float(c["J"][0]) + float(err)) < 1e-9, (name, a, run)
            out.append(dict(source=a, run=int(run), J_sched=float(c["J"][0]), comp=c["a"][0]))
    for k in RULES:
        rr = getattr(B, k)(inst)
        out.append(dict(source=k, run=0, J_sched=float(rr["J"]), comp=inst.simulate(rr["A"][None])[0][0]))
    sub = "named" if name == "DPS-3" else "random"
    path = os.path.join(RV, "exact", sub, name + ".json")
    if os.path.exists(path):
        ex = json.load(open(path))
        for w in ("menu", "full"):
            m = ex.get("milp_" + w)
            if m and m.get("linear_status") != 2:  # status 2: pathway set infeasible, plan is only a fallback
                A = np.array(m["plan"], int)
                out.append(dict(source="milp_" + w, run=0, J_sched=float(m["lb"]),
                                comp=inst.simulate(A[None])[0][0]))
    return inst.goal, out


def match_job(a):
    ci, name, goal, idx, rec = a
    import vgpm_exact as VE
    import fedo.algorithms.fedo_final as FEDO
    from fedo.core import Evaluator
    from fedo.problems.vgpm import VGPMInstance
    vi = VGPMInstance(80, 12, vgpm_seed(ci), competences=np.clip(rec["comp"], 0.0, 1.0), goal=goal)
    t0 = time.perf_counter()
    hp = VE.rules(vi, restricted=False)["hardship_premium"]
    t_hp = time.perf_counter() - t0
    ls = VE.local_search(vi, hp["x"])
    prob = vi.problem(f"LINK-{name}-{idx}")
    ev = Evaluator(prob, 30000)
    t0 = time.perf_counter()
    FEDO.optimise(ev, 30, np.random.default_rng(9_300_000 + 10_000 * ci + idx))
    t_f = time.perf_counter() - t0
    return dict(cohort=name, ci=ci, idx=idx, source=rec["source"], run=rec["run"], J_sched=rec["J_sched"],
                comp_mean=float(np.clip(rec["comp"], 0, 1).mean()), fit_mean=float(vi.F.max(axis=1).mean()),
                J_hp=float(hp["J"]), mu_hp=float(hp["mu"]), s_hp=t_hp, J_ls=float(ls["J"]), s_ls=float(ls["seconds"]),
                J_fedo=float(-(ev.best_f - prob.f_opt)), s_fedo=t_f)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=5)
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    jobs = []
    for ci, (name, n, s) in enumerate(BL.link_cohorts()):
        goal, plans = plans_for(ci, name, n, s)
        for idx, rec in enumerate(plans):
            jobs.append((ci, name, goal, idx, rec))
    print(len(jobs), "plans", flush=True)
    res = []
    t0 = time.time()
    with Pool(a.workers) as pool:
        for k, r in enumerate(pool.imap_unordered(match_job, jobs, chunksize=1), start=1):
            res.append(r)
            if k % 50 == 0:
                print(f"{k}/{len(jobs)} ({(time.time() - t0) / 60:.1f} min)", flush=True)
    res.sort(key=lambda r: (r["ci"], r["idx"]))
    json.dump(res, open(os.path.join(OUT, "link_records.json"), "w"), indent=0)
    print("finished", flush=True)


if __name__ == "__main__":
    main()
