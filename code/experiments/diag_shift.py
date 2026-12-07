"""Diagnosis D1: does an optimiser's error depend on where the optimum lies relative to
the coordinate origin?  Four rotated base functions are placed with their optimum at
o = r * s, s a fixed random sign vector, r in {0, 20, 40, 60, 80}; the box stays
[-100, 100]^D.  A translation-invariant optimiser shows a flat error profile in r
(up to boundary effects at large r); an origin-biased one degrades as r grows.

usage: python experiments/diag_shift.py --algs do fedo gwo ... --dim 30 --runs 20 --out ../results/diag_shift
"""
from __future__ import annotations

import argparse
import importlib
import os
import sys
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

RADII = [0, 20, 40, 60, 80]
FUNCS = ["sphere", "ellipsoid", "rastrigin", "ackley"]


def make_problem(kind, D, r):
    from fedo.core import Problem
    rng = np.random.default_rng(2024 + D)
    s = rng.choice([-1.0, 1.0], size=D)
    Q, _ = np.linalg.qr(rng.standard_normal((D, D)))
    o = r * s
    cond = 10.0 ** (6.0 * np.arange(D) / max(1, D - 1))

    def z(X):
        return (X - o) @ Q.T

    if kind == "sphere":
        f = lambda X: np.sum(z(X) ** 2, axis=1)
    elif kind == "ellipsoid":
        f = lambda X: np.sum(cond * z(X) ** 2, axis=1)
    elif kind == "rastrigin":
        def f(X):
            Z = 0.0512 * z(X)
            return np.sum(Z ** 2 - 10.0 * np.cos(2 * np.pi * Z) + 10.0, axis=1)
    elif kind == "ackley":
        def f(X):
            Z = 0.32768 * z(X)
            return (-20.0 * np.exp(-0.2 * np.sqrt(np.mean(Z ** 2, axis=1)))
                    - np.exp(np.mean(np.cos(2 * np.pi * Z), axis=1)) + 20.0 + np.e)
    else:
        raise ValueError(kind)
    return Problem(f"{kind}_r{r}", D, -100.0, 100.0, f, f_opt=0.0)


def job(a):
    alg, kind, D, r, run_idx, fes = a
    from fedo.core import run
    from experiments.run_bench import parse_spec
    name, params = parse_spec(alg)
    mod = importlib.import_module("fedo.algorithms." + name)
    p = make_problem(kind, D, r)
    res = run(mod.optimise, p, fes, 30, 500000 + 1000 * RADII.index(r) + 100 * FUNCS.index(kind) + run_idx, name, **params)
    return alg, kind, r, run_idx, max(res.error, 1e-8)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--algs", nargs="+", required=True)
    ap.add_argument("--dim", type=int, default=30)
    ap.add_argument("--runs", type=int, default=20)
    ap.add_argument("--fes", type=int, default=30000)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=10)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    jobs = [(alg, k, a.dim, r, i, a.fes) for alg in a.algs for k in FUNCS for r in RADII for i in range(1, a.runs + 1)
            if not os.path.exists(os.path.join(a.out, f"{alg.replace(':', '_').replace('=', '-')}_D{a.dim}.npz"))]
    res = {}
    with Pool(a.workers) as pool:
        for alg, k, r, i, e in pool.imap_unordered(job, jobs, chunksize=2):
            res.setdefault(alg, {}).setdefault((k, r), []).append(e)
    for alg, d in res.items():
        E = np.array([[sorted(d[(k, r)]) for r in RADII] for k in FUNCS])  # (func, radius, runs)
        np.savez(os.path.join(a.out, f"{alg.replace(':', '_').replace('=', '-')}_D{a.dim}.npz"),
                 errors=E, funcs=np.array(FUNCS), radii=np.array(RADII))
        med = np.median(E, axis=2)
        print(alg, " | ".join(f"{k}: " + " ".join(f"{m:.2e}" for m in med[i]) for i, k in enumerate(FUNCS)))


if __name__ == "__main__":
    main()
