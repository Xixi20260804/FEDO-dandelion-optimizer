"""Compare fedo.cec2017 (the vectorised NumPy suite used in every experiment) with the official
CEC2017 C code compiled into tests/cec17_official_build/cec17.dll (see BUILD.txt there).

For every function F1, F3-F30 and D = 10, 30, 50, 100 the two implementations are evaluated at
  * 200 points drawn uniformly in [-100, 100]^D,
  * 50 points drawn uniformly in a ball of radius 1 around the shift vector o (near-optimal region),
  * the shift vector o itself and 20 points on the faces of the box,
and the maximum relative difference |f_np - f_c| / max(1, |f_c|) is reported, together with
f_c(o) - f* (the official optimum check).

usage: python tests/validate_official_dll.py [--out ../results/cec2017_official_check.json]
"""
from __future__ import annotations

import argparse
import ctypes
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
BUILD = os.path.join(HERE, "cec17_official_build")

from fedo.cec2017 import get_problem, load_data  # noqa: E402

FIDS = [1] + list(range(3, 31))
DIMS = [10, 30, 50, 100]


def official():
    os.add_dll_directory(BUILD)
    lib = ctypes.CDLL(os.path.join(BUILD, "cec17.dll"))
    lib.cec17.argtypes = [ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
                          ctypes.c_int, ctypes.c_int, ctypes.c_int]
    lib.cec17.restype = None

    def f(X, fid):
        X = np.ascontiguousarray(X, dtype=np.float64)
        m, d = X.shape
        out = np.empty(m, dtype=np.float64)
        cwd = os.getcwd()
        os.chdir(BUILD)  # the C loader opens input_data/... relative to the working directory
        try:
            lib.cec17(X.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                      out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), d, m, fid)
        finally:
            os.chdir(cwd)
        return out
    return f


def shift_vector(fid, dim):
    data = load_data(fid, dim)
    o = data["o"] if isinstance(data, dict) else data[0]
    o = np.asarray(o, dtype=float)
    return o[0] if o.ndim == 2 else o[:dim]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(HERE, "..", "..", "results", "cec2017_official_check.json"))
    a = ap.parse_args()
    fc = official()
    report = {}
    worst = 0.0
    for dim in DIMS:
        rng = np.random.default_rng(20261014 + dim)
        for fid in FIDS:
            prob = get_problem(fid, dim)
            o = shift_vector(fid, dim)
            P = [rng.uniform(-100, 100, (200, dim))]
            u = rng.normal(size=(50, dim))
            u /= np.linalg.norm(u, axis=1, keepdims=True)
            P.append(np.clip(o + u * rng.random((50, 1)), -100, 100))
            P.append(o[None, :])
            B = rng.uniform(-100, 100, (20, dim))
            B[np.arange(20), rng.integers(0, dim, 20)] = rng.choice([-100.0, 100.0], 20)
            P.append(B)
            X = np.vstack(P)
            f_np = prob.f(X)
            f_c = fc(X, fid)
            rel = np.abs(f_np - f_c) / np.maximum(1.0, np.abs(f_c))
            r = float(np.max(rel))
            worst = max(worst, r)
            report[f"F{fid}_D{dim}"] = {
                "max_rel_diff": r,
                "median_rel_diff": float(np.median(rel)),
                "n_points": int(len(X)),
                "official_f_at_shift_minus_fstar": float(f_c[250] - 100.0 * fid),
                "numpy_f_at_shift_minus_fstar": float(f_np[250] - 100.0 * fid),
            }
            print(f"D={dim:3d} F{fid:2d}: max rel diff {r:.2e}  f_c(o)-f* = {f_c[250]-100*fid:.3e}", flush=True)
    report["_worst"] = worst
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=1)
    print(f"worst max relative difference over all {len(FIDS)*len(DIMS)} function-dimension pairs: {worst:.3e}")


if __name__ == "__main__":
    main()
