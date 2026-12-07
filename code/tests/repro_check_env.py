"""Re-run a few stored cells in the current environment and compare with the stored errors.

usage: python tests/repro_check_env.py
Checks the migration of the code base to a new machine/environment: identical seeds must give
identical (or rounding-level) final errors for the algorithms used in the full-budget check.
"""
from __future__ import annotations

import importlib
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from fedo.cec2017 import get_problem  # noqa: E402
from fedo.core import run  # noqa: E402

RES = os.path.join(HERE, "..", "..", "results", "cec2017")
CASES = [("fedo_final", 5, 10), ("do", 5, 10), ("cmaes", 5, 10), ("cpo", 22, 30),
         ("sboa", 10, 30), ("rbmo", 1, 10), ("lshade", 12, 10), ("jso", 7, 10)]

for alg, fid, dim in CASES:
    stored = np.load(os.path.join(RES, alg, f"F{fid}_D{dim}.npz"))
    mod = importlib.import_module("fedo.algorithms." + alg)
    prob = get_problem(fid, dim)
    out = []
    for k in range(2):
        seed = int(stored["seeds"][k])
        r = run(mod.optimise, prob, 30000, 30, seed, alg)
        out.append((seed, r.error, float(stored["errors"][k])))
    rel = max(abs(a - b) / max(1.0, abs(b)) for _, a, b in out)
    print(f"{alg:10s} F{fid} D{dim}: " + "; ".join(f"seed {s}: new {a:.10g} stored {b:.10g}" for s, a, b in out)
          + f"  -> max rel diff {rel:.2e}", flush=True)
