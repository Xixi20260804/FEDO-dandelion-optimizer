"""Mechanism-level reading of the full-budget re-run (Section 5.7).

For every algorithm of the full-budget set, function and dimension, the stagnant share of a run is the
fraction of the budget after the last checkpoint at which the best error still differed from its final
value in the fourth significant figure (relative difference >= 1e-4); errors are floored at 1e-8. It is
computed from the 100-point best-so-far curves stored for every run, at the full budget (10 runs) and at
30,000 FEs (the first 10 runs of the main experiment, same seeds), so the two are paired.
Writes results/summary/fb_stagnation.md (appended to the facts pack by facts.py).

usage: python experiments/fb_stagnation.py
"""
from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from experiments.run_bench import cell_path  # noqa: E402

R = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "results")
FIDS = [1] + list(range(3, 31))
ALGS = ["fedo_final", "do", "sboa", "rbmo", "cpo", "lshade", "jso", "cmaes"]
NAME = dict(fedo_final="FEDO", do="DO", sboa="SBOA", rbmo="RBMO", cpo="CPO", lshade="L-SHADE", jso="jSO", cmaes="CMA-ES")
FLOOR, TOL = 1e-8, 1e-4


def stagnant_share(curve):
    c = np.maximum(np.asarray(curve, float), FLOOR)
    final = c[-1]
    rel = np.abs(c - final) / max(abs(final), FLOOR)
    moving = np.nonzero(rel >= TOL)[0]
    last = moving[-1] + 1 if moving.size else 0  # checkpoints are at 1%, 2%, ..., 100% of the budget
    return 1.0 - last / len(c)


def shares(out, a, f, D, nruns=None):
    p = cell_path(os.path.join(R, out), a, f, D)
    if not os.path.exists(p):
        return None
    cur = np.load(p)["curves"]
    if nruns:
        cur = cur[:nruns]
    return np.array([stagnant_share(c) for c in cur])


def main():
    dims = [D for D in (10, 30, 50, 100) if all(os.path.exists(cell_path(os.path.join(R, "fullbudget"), a, f, D)) for a in ALGS for f in FIDS)]
    L = [f"# Stagnant share of the run (Section 5.7): fraction of the budget after the last change of the best error in its fourth significant figure; medians over runs and functions; D = {', '.join(map(str, dims))}", ""]
    for D in dims:
        row = []
        for a in ALGS:
            fb = np.concatenate([shares("fullbudget", a, f, D) for f in FIDS])
            st = np.concatenate([shares("cec2017", a, f, D, nruns=10) for f in FIDS])
            row.append(f"{NAME[a]} {np.median(st):.2f} -> {np.median(fb):.2f}")
        L.append(f"- D={D} (30,000 FEs -> 10,000 D FEs): " + "; ".join(row))
    for a in ("fedo_final", "do"):
        per_f = []
        for D in dims:
            for f in FIDS:
                per_f.append((D, f, np.median(shares("cec2017", a, f, D, nruns=10)), np.median(shares("fullbudget", a, f, D))))
        grew = sum(1 for _, _, s30, sfb in per_f if sfb > s30 + 0.05)
        L.append(f"- {NAME[a]}: function-dimension pairs whose median stagnant share grows by more than 0.05 at the full budget: {grew} of {len(per_f)}")
    out = os.path.join(R, "summary", "fb_stagnation.md")
    open(out, "w", encoding="utf-8").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
