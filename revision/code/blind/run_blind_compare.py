"""Runs for the blind-reading comparison of mDO and RWDO.

usage (from the project root, PYTHONPATH=_work/code, OMP_NUM_THREADS=1):
  python rev1/code/blind/run_blind_compare.py --group main   [--workers 3]
  python rev1/code/blind/run_blind_compare.py --group sens
  python rev1/code/blind/run_blind_compare.py --group paper
  python rev1/code/blind/run_blind_compare.py --group rwsoft

Groups
  main   : DO, existing mDO/RWDO, blind mDO/RWDO; CEC2017 F1 F4 F5 F10 F13 F22,
           D = 10 and 30, 30,000 FEs, N = 30, runs 1..15,
           seed = 100000*D + 1000*f + run (same seeds as _work/results/cec2017).
  sens   : alternative readings on the same grid and seeds.
  paper  : mDO paper protocol (Table 1): D = 30, N = 30, 1000 iterations, runs 1..30.
           DO: 1000 iterations = 30,000 FEs (DO.m convention); mDO: 2N FEs per
           iteration -> 30 + 1000*60 = 60,030 FEs.
  rwsoft : RWDO paper protocol on CEC2017 F1 only (500 iterations = 15,000 FEs,
           D = 30, runs 1..30). Approximate: the paper used CEC2020 F1.
  full   : selected readings on all 29 CEC2017 functions, D = 10, 30, 50, 100,
           30,000 FEs, runs 1..15 (same seeds as the stored campaign).

Each cell is saved as rev1/results/blind/<group>/<config>/F<f>_D<D>.npz with
runs, seeds, errors, curves, seconds, fes. Existing cells are skipped.
"""
from __future__ import annotations

import argparse
import importlib
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))  # project root
OUT = os.path.join(ROOT, "revision", "results", "blind")

# name -> (module, params)
CONFIGS = {
    "do": ("fedo.algorithms.do", {}),
    "mdo_exist": ("fedo.algorithms.mdo", {}),
    "mdo_blind": ("mdo_blind", {}),
    "rwdo_exist": ("fedo.algorithms.rwdo", {}),
    "rwdo_blind": ("rwdo_blind", {}),
    # alternative readings
    "mdo_blind_landing": ("mdo_blind", {"landing": True}),
    "mdo_blind_crtext": ("mdo_blind", {"cr_text_range": True}),
    "mdo_blind_phiagent": ("mdo_blind", {"phi_per_agent": True}),
    "mdo_exist_C": ("fedo.algorithms.mdo", {"reading": "C"}),
    "rwdo_blind_betalin": ("rwdo_blind", {"beta_linear": True}),
    "rwdo_exist_typeset": ("fedo.algorithms.rwdo", {"typeset_literal": True}),
    "rwdo_blind_levy001": ("rwdo_blind", {"levy_scale": 0.01}),
    "rwdo_blind_after": ("rwdo_blind", {"rw_after_use": True}),
    "rwdo_exist_typeset_levy001": ("fedo.algorithms.rwdo", {"typeset_literal": True, "levy_scale": 0.01}),
}
FIDS_ALL = [1] + list(range(3, 31))

FIDS6 = [1, 4, 5, 10, 13, 22]
GROUPS = {
    "main": dict(configs=["do", "mdo_exist", "mdo_blind", "rwdo_exist", "rwdo_blind"],
                 fids=FIDS6, dims=[10, 30], runs=15, fes=lambda cfg: 30000),
    "sens": dict(configs=["mdo_blind_landing", "mdo_blind_crtext", "mdo_blind_phiagent", "mdo_exist_C",
                          "rwdo_blind_betalin", "rwdo_exist_typeset", "rwdo_blind_levy001", "rwdo_blind_after"],
                 fids=FIDS6, dims=[10, 30], runs=15, fes=lambda cfg: 30000),
    "paper": dict(configs=["do", "mdo_exist", "mdo_blind", "mdo_blind_landing"],
                  fids=FIDS6, dims=[30], runs=30,
                  fes=lambda cfg: 30000 if cfg == "do" else 30 + 1000 * 60),
    "rwsoft": dict(configs=["do", "rwdo_exist", "rwdo_blind_betalin", "rwdo_exist_typeset",
                            "rwdo_blind_levy001", "rwdo_exist_typeset_levy001"],
                   fids=[1], dims=[30], runs=30, fes=lambda cfg: 15000),
    # added in phase 2: full CEC2017 suite for the readings, to test the pooled-rank claim
    "full": dict(configs=["mdo_blind", "mdo_blind_landing", "mdo_blind_crtext", "mdo_blind_phiagent",
                          "rwdo_exist_typeset", "rwdo_blind_levy001"],
                 fids=FIDS_ALL, dims=[10, 30, 50, 100], runs=15, fes=lambda cfg: 30000),
}


def cell_path(group, cfg, fid, dim):
    return os.path.join(OUT, group, cfg, f"F{fid}_D{dim}.npz")


_PROB = {}


def job(args):
    group, cfg, fid, dim, run_idx, fes, pop = args
    if HERE not in sys.path:
        sys.path.insert(0, HERE)
    from fedo.core import run
    from fedo.cec2017 import get_problem
    if (fid, dim) not in _PROB:
        _PROB[(fid, dim)] = get_problem(fid, dim)
    modname, params = CONFIGS[cfg]
    mod = importlib.import_module(modname)
    seed = 100000 * dim + 1000 * fid + run_idx
    r = run(mod.optimise, _PROB[(fid, dim)], fes, pop, seed, cfg, **params)
    return group, cfg, fid, dim, run_idx, seed, r.error, r.curve, r.seconds, r.fes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--group", required=True, choices=list(GROUPS))
    ap.add_argument("--workers", type=int, default=3)
    a = ap.parse_args()
    g = GROUPS[a.group]
    jobs = []
    for cfg in g["configs"]:
        for dim in g["dims"]:
            for fid in g["fids"]:
                if os.path.exists(cell_path(a.group, cfg, fid, dim)):
                    continue
                for r in range(1, g["runs"] + 1):
                    jobs.append((a.group, cfg, fid, dim, r, g["fes"](cfg), 30))
    print(f"{a.group}: {len(jobs)} runs to do", flush=True)
    if not jobs:
        return
    jobs.sort(key=lambda j: (-j[3], j[2] != 22))  # D=30 and F22 first
    buf, t0, done = {}, time.time(), 0
    with Pool(a.workers) as pool:
        for res in pool.imap_unordered(job, jobs, chunksize=1):
            group, cfg, fid, dim, r, seed, err, curve, secs, fes = res
            key = (cfg, fid, dim)
            buf.setdefault(key, []).append((r, seed, err, curve, secs, fes))
            done += 1
            if len(buf[key]) == g["runs"]:
                lst = sorted(buf.pop(key), key=lambda x: x[0])
                path = cell_path(group, cfg, fid, dim)
                os.makedirs(os.path.dirname(path), exist_ok=True)
                np.savez(path, runs=np.array([x[0] for x in lst]), seeds=np.array([x[1] for x in lst]),
                         errors=np.array([x[2] for x in lst]), curves=np.stack([x[3] for x in lst]),
                         seconds=np.array([x[4] for x in lst]), fes=np.array([x[5] for x in lst]))
            if done % 100 == 0:
                el = time.time() - t0
                print(f"{done}/{len(jobs)} runs, {el/60:.1f} min, eta {el/done*(len(jobs)-done)/60:.1f} min", flush=True)
    print(f"{a.group}: finished in {(time.time()-t0)/60:.1f} min", flush=True)


if __name__ == "__main__":
    main()
