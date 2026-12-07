"""Figure read-offs quoted in Section 5.4 (convergence curves, box plots, rank heatmaps), computed from the
stored runs so that they can be traced like every other number (written to results/summary/readoffs.md).

usage: python experiments/readoffs.py
"""
from __future__ import annotations

import os
import sys

import numpy as np
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from experiments.run_bench import cell_path  # noqa: E402
from experiments.stats import ERR_FLOOR  # noqa: E402

R = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "results")
MAIN = ["fedo_final", "do", "gwo", "woa", "hho", "coa", "sboa", "bka", "rbmo", "cpo"]
NAME = dict(fedo_final="FEDO", do="DO", gwo="GWO", woa="WOA", hho="HHO", coa="COA", sboa="SBOA", bka="BKA",
            rbmo="RBMO", cpo="CPO")


def load(a, f, D):
    d = np.load(cell_path(os.path.join(R, "cec2017"), a, f, D))
    return np.maximum(d["errors"], ERR_FLOOR), np.maximum(d["curves"], ERR_FLOOR)


L = ["# Section 5.4 figure read-offs (30 runs, 30,000 FEs; computed from results/cec2017)", ""]

# convergence: F1 and F3 (unimodal deficit), D = 30 and 100
for D in (30, 100):
    for f in (1, 3):
        mean_curves = {a: load(a, f, D)[1].mean(axis=0) for a in MAIN}
        above = int((mean_curves["fedo_final"] > mean_curves["do"]).sum())
        final = np.array([mean_curves[a][-1] for a in MAIN])
        rk = stats.rankdata(final)
        L.append(f"- conv D={D} F{f}: FEDO mean curve above DO's at {above}/100 checkpoints; final mean-error rank of FEDO "
                 f"{rk[0]:.0f} of 10 (DO {rk[1]:.0f})")
# convergence: ranks of FEDO at 20% and 50% of the budget, D = 100, F7, F10, F22
for f in (7, 10, 22):
    cur = np.array([load(a, f, 100)[1].mean(axis=0) for a in MAIN])  # (10, 100)
    r20 = stats.rankdata(cur[:, 19])[0]
    r50 = stats.rankdata(cur[:, 49])[0]
    L.append(f"- conv D=100 F{f}: FEDO mean-error rank {r20:.0f} of 10 at 20% of the budget, {r50:.0f} at 50%, "
             f"{stats.rankdata(cur[:, -1])[0]:.0f} at the end")
# box plots, D = 100
for f in (1, 5, 10, 12, 16, 22, 26, 30):
    E = {a: load(a, f, 100)[0] for a in MAIN}
    med = {a: np.median(E[a]) for a in MAIN}
    best = min(med, key=med.get)
    q = {a: np.percentile(E[a], [25, 75]) for a in MAIN}
    sep = q["fedo_final"][1] < q["do"][0]
    L.append(f"- box D=100 F{f}: lowest median {NAME[best]}; FEDO IQR [{q['fedo_final'][0]:.4g}, {q['fedo_final'][1]:.4g}], "
             f"DO IQR [{q['do'][0]:.4g}, {q['do'][1]:.4g}]; FEDO Q3 below DO Q1: {sep}" +
             (f"; SBOA IQR [{q['sboa'][0]:.4g}, {q['sboa'][1]:.4g}]" if f == 16 else ""))
# heatmaps: first places in the hybrid rows (F11-F20), D = 50 and 100
for D in (50, 100):
    winners = []
    for f in range(11, 21):
        means = np.array([load(a, f, D)[0].mean() for a in MAIN])
        winners.append(f"F{f} {NAME[MAIN[int(np.argmin(means))]]}")
    L.append(f"- heatmap D={D} hybrid first places (lowest mean error): " + ", ".join(winners))

out = os.path.join(R, "summary", "readoffs.md")
open(out, "w", encoding="utf-8").write("\n".join(L) + "\n")
print("\n".join(L))
