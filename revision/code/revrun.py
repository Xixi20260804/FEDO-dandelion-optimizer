"""Resumable parallel runner for the revision experiments.

usage: python revrun.py --blocks E1 E2a ... [--workers 6] [--low]   (--low: below-normal process priority)
Jobs come from blocks.py.  Each cell (block, algorithm spec, cell key) is written as
  rev1/results/<block>/<spec_tag>/<cell>.npz
with runs, seeds, errors (best f minus f_opt), curves (100 checkpoints), seconds and, for application
cells, best_x (runs, dim).  A cell file is written once all its runs are done; finished cells are skipped.
"""
from __future__ import annotations

import argparse
import importlib
import os
import sys
import time
import warnings
from multiprocessing import Pool

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import revprob  # noqa: E402,F401  (sets sys.path for the study package)

warnings.filterwarnings("ignore")
RES = os.path.normpath(os.path.join(HERE, "..", "results"))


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


def module_of(name):
    if name == "fedo_rev":
        return importlib.import_module("revalgs.fedo_rev")
    return importlib.import_module("fedo.algorithms." + name)


def cell_path(block, spec, cell):
    return os.path.join(RES, block, spec_tag(spec), f"{cell}.npz")


_CACHE = {}


def run_one(mod, prob, fes, pop, seed, params, warm_z=None):
    from fedo.core import Evaluator
    rng = np.random.default_rng(seed)
    ev = Evaluator(prob, fes)
    orig = mod.init_uniform
    if warm_z is not None:
        def seeded(rng_, n_, lb_, ub_, _o=orig, _z=warm_z):
            X_ = _o(rng_, n_, lb_, ub_)
            X_[0] = _z
            return X_
        mod.init_uniform = seeded
    try:
        t0 = time.perf_counter()
        mod.optimise(ev, pop, rng, **params)
        secs = time.perf_counter() - t0
    finally:
        mod.init_uniform = orig
    if not ev.exhausted:
        raise RuntimeError(f"budget not used: {ev.fes}/{ev.max_fes}")
    return ev.best_f - prob.f_opt, ev.error_curve(), secs, ev.best_x


def job(j):
    block, spec, cell, pdef, run_idx, seed, fes, pop = j
    key = repr(pdef)
    if key not in _CACHE:
        if len(_CACHE) > 40:
            _CACHE.clear()
        _CACHE[key] = revprob.make(pdef)
    prob = _CACHE[key]
    name, params = parse_spec(spec)
    mod = module_of(name)
    warm = None
    if pdef[0] == "vgpm_seeded":
        warm = prob.meta["instance"].seed_z
    err, curve, secs, bx = run_one(mod, prob, fes, pop, seed, params, warm)
    keep_x = pdef[0] in ("dps", "vgpm", "vgpm_seeded", "dps_e15", "vgpm_e15")
    return block, spec, cell, run_idx, seed, err, curve, secs, (bx if keep_x else None)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--blocks", nargs="+", required=True)
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--low", action="store_true")
    a = ap.parse_args()
    if a.low:
        try:  # Windows: BELOW_NORMAL_PRIORITY_CLASS, inherited by the pool's worker processes
            import ctypes
            from ctypes import wintypes
            k32 = ctypes.windll.kernel32
            k32.GetCurrentProcess.restype = wintypes.HANDLE
            k32.SetPriorityClass.argtypes = [wintypes.HANDLE, wintypes.DWORD]
            ok = k32.SetPriorityClass(k32.GetCurrentProcess(), 0x00004000)
            print("below-normal priority set:", bool(ok), flush=True)
        except Exception as e:  # pragma: no cover
            print("priority not set:", e, flush=True)
    import blocks
    jobs, need = [], {}
    for b in a.blocks:
        for j in getattr(blocks, b)():
            block, spec, cell = j[0], j[1], j[2]
            if os.path.exists(cell_path(block, spec, cell)):
                continue
            jobs.append(j)
            need[(block, spec, cell)] = need.get((block, spec, cell), 0) + 1
    print(f"{len(need)} cells, {len(jobs)} runs to do", flush=True)
    if not jobs:
        return
    buf = {}
    t0 = time.time()
    done = 0
    with Pool(a.workers) as pool:
        for block, spec, cell, r, seed, err, curve, secs, bx in pool.imap_unordered(job, jobs, chunksize=1):
            k = (block, spec, cell)
            buf.setdefault(k, []).append((r, seed, err, curve, secs, bx))
            done += 1
            if len(buf[k]) == need[k]:
                lst = sorted(buf.pop(k), key=lambda x: x[0])
                path = cell_path(*k)
                os.makedirs(os.path.dirname(path), exist_ok=True)
                d = dict(runs=np.array([x[0] for x in lst]), seeds=np.array([x[1] for x in lst]),
                         errors=np.array([x[2] for x in lst]), curves=np.stack([x[3] for x in lst]),
                         seconds=np.array([x[4] for x in lst]))
                if lst[0][5] is not None:
                    d["best_x"] = np.stack([x[5] for x in lst])
                np.savez(path, **d)
            if done % 200 == 0:
                el = time.time() - t0
                print(f"{done}/{len(jobs)} runs, {el/60:.1f} min, eta {el/done*(len(jobs)-done)/60:.1f} min", flush=True)
    print("finished", flush=True)


if __name__ == "__main__":
    main()
