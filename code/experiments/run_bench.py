"""Parallel benchmark runner with resumable per-cell result files.

usage:
  python experiments/run_bench.py --suite cec2017 --dims 10 30 --algs fedo do gwo \
      --runs 30 --fes 30000 --pop 30 --out ../results/cec2017 [--workers 10] [--tag name]
  An algorithm may carry parameters:  fedo:kernel=False:hubs=True   (saved under its tag)

Each (algorithm, function, dimension) cell is stored as an .npz file containing
errors (runs,), curves (runs, 100), seconds (runs,), seeds (runs,).
Seeds: seed = 100000*dim + 1000*fid + run (identical for every algorithm).
"""
from __future__ import annotations

import argparse
import importlib
import os
import sys
import time
import warnings
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
warnings.filterwarnings("ignore")


def parse_spec(spec):
    name, *kv = spec.split(":")
    params = {}
    for item in kv:
        k, v = item.split("=")
        if v in ("True", "False"):
            params[k] = v == "True"
        else:
            try:
                params[k] = int(v)
            except ValueError:
                try:
                    params[k] = float(v)
                except ValueError:
                    params[k] = v
    return name, params


def spec_tag(spec):
    return spec.replace(":", "_").replace("=", "-")


def get_problem(suite, fid, dim):
    if suite == "cec2017":
        from fedo.cec2017 import get_problem as gp
        return gp(fid, dim)
    if suite == "dps":
        from fedo.problems.dps import get_problem as gp
        return gp(fid)
    if suite == "vgpm":
        from fedo.problems.vgpm import get_problem as gp
        return gp(fid)
    if suite == "vgpm_seeded":
        from fedo.problems.vgpm import get_seeded_problem as gp
        return gp(fid)
    raise ValueError(suite)


def cell_path(out, spec, fid, dim):
    return os.path.join(out, spec_tag(spec), f"F{fid}_D{dim}.npz")


_PROB_CACHE = {}


def job(args):
    suite, spec, fid, dim, run_idx, fes, pop = args
    from fedo.core import run
    key = (suite, fid, dim)
    if key not in _PROB_CACHE:
        _PROB_CACHE[key] = get_problem(suite, fid, dim)
    prob = _PROB_CACHE[key]
    name, params = parse_spec(spec)
    mod = importlib.import_module("fedo.algorithms." + name)
    if isinstance(fid, int):
        seed = 100000 * dim + 1000 * fid + run_idx
    else:  # named application instance: stable (non-randomised) hash of the name
        import zlib
        seed = 7_000_000 + 1000 * (zlib.crc32(fid.encode()) % 1000) + run_idx
    seed_z = getattr(prob.meta.get("instance"), "seed_z", None) if suite == "vgpm_seeded" else None
    if seed_z is not None:  # warm start: the first individual of the initial population is the rule's placement
        orig = mod.init_uniform

        def seeded(rng_, n_, lb_, ub_, _o=orig, _z=seed_z):
            X_ = _o(rng_, n_, lb_, ub_)
            X_[0] = _z
            return X_
        mod.init_uniform = seeded
        try:
            r = run(mod.optimise, prob, fes, pop, seed, name, **params)
        finally:
            mod.init_uniform = orig
    else:
        r = run(mod.optimise, prob, fes, pop, seed, name, **params)
    return spec, fid, dim, run_idx, seed, r.error, r.curve, r.seconds


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--suite", default="cec2017")
    ap.add_argument("--dims", nargs="+", type=int, default=[30])
    ap.add_argument("--fids", nargs="+", default=None)
    ap.add_argument("--algs", nargs="+", required=True)
    ap.add_argument("--runs", type=int, default=30)
    ap.add_argument("--fes", type=int, default=30000)
    ap.add_argument("--fes_rule", default="fixed", help="fixed (use --fes) or standard (10000*D, CEC rule)")
    ap.add_argument("--pop", type=int, default=30)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=10)
    a = ap.parse_args()

    if a.fids is None:
        fids = [1] + list(range(3, 31)) if a.suite == "cec2017" else None
    else:
        fids = [int(f) if f.isdigit() else f for f in a.fids]
    jobs, cells = [], []
    for spec in a.algs:
        for dim in a.dims:
            for fid in fids:
                path = cell_path(a.out, spec, fid, dim)
                if os.path.exists(path):
                    continue
                cells.append((spec, fid, dim))
                fes = 10000 * dim if a.fes_rule == "standard" else a.fes
                for r in range(1, a.runs + 1):
                    jobs.append((a.suite, spec, fid, dim, r, fes, a.pop))
    print(f"{len(cells)} cells, {len(jobs)} runs to do", flush=True)
    if not jobs:
        return
    # longest jobs first (high dimension) for better load balance
    jobs.sort(key=lambda j: -(j[3] if isinstance(j[3], int) else 0))
    buf = {}
    t0 = time.time()
    done = 0
    with Pool(a.workers) as pool:
        for spec, fid, dim, r, seed, err, curve, secs in pool.imap_unordered(job, jobs, chunksize=1):
            buf.setdefault((spec, fid, dim), []).append((r, seed, err, curve, secs))
            done += 1
            lst = buf[(spec, fid, dim)]
            if len(lst) == a.runs:
                lst.sort()
                path = cell_path(a.out, spec, fid, dim)
                os.makedirs(os.path.dirname(path), exist_ok=True)
                np.savez(path, runs=np.array([x[0] for x in lst]), seeds=np.array([x[1] for x in lst]),
                         errors=np.array([x[2] for x in lst]), curves=np.stack([x[3] for x in lst]),
                         seconds=np.array([x[4] for x in lst]))
                del buf[(spec, fid, dim)]
            if done % 500 == 0:
                el = time.time() - t0
                print(f"{done}/{len(jobs)} runs, {el/60:.1f} min elapsed, eta {el/done*(len(jobs)-done)/60:.1f} min", flush=True)
    print("finished", flush=True)


if __name__ == "__main__":
    main()
