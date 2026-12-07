"""Diagnoses D2/D3 (and the origin share of D1) on CEC2017: instrument the DO flight
(FEDO code path with every strategy switched off, identical to DO.m) and FEDO.

Recorded per generation, as functions of the consumed budget:
  spread     mean distance of the landed seeds to their centroid / box diagonal
  radius     median distance of the landed seeds to the best-so-far site / box diagonal
  worse      share of landed seeds whose site is worse than the parent site
  origin     share of the landing displacement that depends on absolute coordinates,
             ||(1 - 2t/T) X2|| / (||E - X2|| + ||(1 - 2t/T) X2||)   (DO landing rule)
usage: python experiments/diag_instrument.py --fids 1 5 7 10 13 22 --dim 30 --runs 30 --out ../results/diag_instr
"""
from __future__ import annotations
import argparse, os, sys
from multiprocessing import Pool
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

VARIANTS = {"DO": dict(prk=False, htg=False, ids=False),
            "FEDO": dict()}
GRID = np.linspace(0, 1, 101)[1:]


def job(a):
    var, fid, dim, run_idx, fes, fedo_params = a
    from fedo.cec2017 import get_problem
    from fedo.core import run
    import fedo.algorithms.fedo_final as F
    p = get_problem(fid, dim)
    diag = np.sqrt(np.sum((p.ub - p.lb) ** 2))
    rec = []

    def mon(s):
        X3, E, X2 = s["X3"], s["best_x"], s["X2"]
        spread = np.mean(np.linalg.norm(X3 - X3.mean(0), axis=1)) / diag
        radius = np.median(np.linalg.norm(X3 - E, axis=1)) / diag
        worse = np.mean(s["f3"] > s["f_parent"])
        delta = 2.0 * s["t"] / s["T"]
        inv = np.linalg.norm(E - X2, axis=1); org = np.linalg.norm((1.0 - delta) * X2, axis=1)
        origin = np.mean(org / np.maximum(inv + org, 1e-300))
        now = s["f3"] < s["f_parent"]
        prev = s["succ_prev"]
        p_ss = now[prev].mean() if prev.any() else np.nan  # P(success | last landing succeeded)
        p_fs = now[~prev].mean() if (~prev).any() else np.nan  # P(success | last landing failed)
        clr = s["clear"]
        p_clear = now[clr].mean() if clr.any() else np.nan  # landing success of clear-weather seeds
        p_rain = now[~clr].mean() if (~clr).any() else np.nan  # landing success of rainy-weather seeds
        rec.append((s["fes"] / fes, spread, radius, worse, origin, p_ss, p_fs, np.mean(clr), p_clear, p_rain))

    params = dict(VARIANTS[var]); params.update(fedo_params if var == "FEDO" else {})
    run(F.optimise, p, fes, 30, 100000 * dim + 1000 * fid + run_idx, var, monitor=mon, **params)
    R = np.array(rec)
    # interpolate every series on a common budget grid
    out = []
    for j in range(1, R.shape[1]):
        ok = np.isfinite(R[:, j])
        out.append(np.interp(GRID, R[ok, 0], R[ok, j]) if ok.sum() > 1 else np.full(GRID.size, np.nan))
    out = np.stack(out)  # spread, radius, worse, origin, p_succ|succ, p_succ|fail, clear share, p_succ|clear, p_succ|rain
    raw = R  # keep the raw per-generation record as well (weather is generation-level in DO)
    return var, fid, run_idx, out, raw


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fids", nargs="+", type=int, default=[1, 5, 7, 10, 13, 22])
    ap.add_argument("--dim", type=int, default=30)
    ap.add_argument("--runs", type=int, default=30)
    ap.add_argument("--fes", type=int, default=30000)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=10)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    jobs = [(v, f, a.dim, r, a.fes, {}) for v in VARIANTS for f in a.fids for r in range(1, a.runs + 1)]
    res = {}
    with Pool(a.workers) as pool:
        raws = {}
        for var, fid, r, out, raw in pool.imap_unordered(job, jobs):
            res.setdefault((var, fid), []).append(out)
            raws.setdefault((var, fid), []).append(raw)
    for (var, fid), lst in res.items():
        np.save(os.path.join(a.out, f"{var}_F{fid}_D{a.dim}.npy"), np.stack(lst))  # (runs, 9, 100)
        np.savez_compressed(os.path.join(a.out, f"{var}_F{fid}_D{a.dim}_raw.npz"), *raws[(var, fid)])
    for (var, fid), lst in sorted(res.items()):
        A = np.nanmedian(np.stack(lst), axis=0)
        print(var, fid, "spread@10/50/90%", A[0, [9, 49, 89]].round(4), "radius", A[1, [9, 49, 89]].round(4),
              "worse", A[2, [9, 49, 89]].round(3), "origin", A[3, [9, 49, 89]].round(3),
              "P(s|s)", A[4, [9, 49, 89]].round(3), "P(s|f)", A[5, [9, 49, 89]].round(3), "clear", A[6, [9, 49, 89]].round(2))


if __name__ == "__main__":
    main()
