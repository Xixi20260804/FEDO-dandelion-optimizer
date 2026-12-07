"""Compare the CEC2014 implementation used in development (opfunu 1.0.1, cec_based.cec2014)
with the official C code of the organisers (built in ../cec14_official_build, see BUILD.txt).

For every function F1-F30 and D in {10, 20, 30, 50, 100}: 50 points uniform in [-100, 100]^D, 10 points
within 1 of the optimum, and the optimum itself. Reports the largest relative difference
|f_opfunu - f_C| / max(1, |f_C|) and the largest difference of errors (f - 100 f) per function and dimension.
Run with:  python -I validate_cec2014.py   (writes ../../results/cec2014_check/validate_cec2014.json and .md)
"""
import ctypes
import json
import os
import sys
import warnings

import numpy as np

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
BUILD = os.path.normpath(os.path.join(HERE, "..", "cec14_official_build"))
OUT = os.path.normpath(os.path.join(HERE, "..", "..", "results", "cec2014_check"))
os.makedirs(OUT, exist_ok=True)

import opfunu  # noqa: E402

os.chdir(BUILD)  # the DLL reads input_data/ relative to the working directory
lib = ctypes.CDLL(os.path.join(BUILD, "cec14.dll"))
lib.cec14.argtypes = [ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
                      ctypes.c_int, ctypes.c_int, ctypes.c_int]
lib.cec14.restype = None


def c_eval(X, fnum):
    X = np.ascontiguousarray(X, dtype=np.float64)
    m, n = X.shape
    f = np.zeros(m)
    lib.cec14(X.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), f.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
              n, m, fnum)
    return f


def main():
    rng = np.random.default_rng(20261206)
    rows = []
    for D in (10, 20, 30, 50, 100):
        for fnum in range(1, 31):
            prob = getattr(opfunu.cec_based.cec2014, f"F{fnum}2014")(ndim=D)
            xopt = np.asarray(prob.x_global, float)
            X = np.vstack([rng.uniform(-100, 100, (50, D)),
                           np.clip(xopt + rng.uniform(-1, 1, (10, D)), -100, 100),
                           xopt[None]])
            fc = c_eval(X, fnum)
            fo = np.array([prob.evaluate(x) for x in X])
            rel = np.abs(fo - fc) / np.maximum(1.0, np.abs(fc))
            err_c = fc - 100.0 * fnum
            err_o = fo - prob.f_global
            derr = np.abs(err_o - err_c) / np.maximum(1e-8, np.abs(err_c))
            rows.append(dict(D=D, f=fnum, max_rel=float(rel.max()), median_rel=float(np.median(rel)),
                             max_rel_err=float(derr[:-1].max()), f_global_opfunu=float(prob.f_global),
                             bias_C=100.0 * fnum, at_opt_C=float(fc[-1]), at_opt_opfunu=float(fo[-1])))
            print(f"D={D:3d} F{fnum:<2d} max rel diff {rel.max():.2e}  at optimum C={fc[-1]:.6g} opfunu={fo[-1]:.6g}",
                  flush=True)
    json.dump(rows, open(os.path.join(OUT, "validate_cec2014.json"), "w"), indent=1)
    lines = ["# CEC2014: opfunu 1.0.1 vs official C code", "",
             "Largest relative difference |f_opfunu - f_C| / max(1, |f_C|) over 61 points per cell.", "",
             "| F | " + " | ".join(f"D={D}" for D in (10, 20, 30, 50, 100)) + " |",
             "|---|" + "---|" * 5]
    for fnum in range(1, 31):
        cells = [next(r for r in rows if r["f"] == fnum and r["D"] == D)["max_rel"] for D in (10, 20, 30, 50, 100)]
        lines.append(f"| F{fnum} | " + " | ".join(f"{c:.1e}" for c in cells) + " |")
    open(os.path.join(OUT, "validate_cec2014.md"), "w", encoding="utf-8").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
