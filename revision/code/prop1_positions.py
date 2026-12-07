"""Proposition 1 check (E2b): with the box, the optimum and the initial population translated together by
c = r s, a translation-invariant algorithm visits the translated points. For FEDO and DO (contrast), D = 30, the
four functions of Section 3.1, 20 runs (seeds of E2b), r in {20, 80, 500} against r = 0, we record the population
after generations 1, 10 and 100 and at the end, and report max |X_r - c - X_0| / 200 (box width) over seeds and
members, plus the final errors.  Output: rev1/results/summary/prop1_positions.json and .md
"""
from __future__ import annotations

import json
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import revprob  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "results", "summary"))
GENS = (1, 10, 100)
FUNCS = ["sphere", "ellipsoid", "rastrigin", "ackley"]


def run(alg, kind, r, seed):
    import importlib
    from fedo.core import Evaluator
    mod = importlib.import_module("fedo.algorithms." + alg)
    prob = revprob.make(("cotrans", kind, 30, r))
    snaps = {}

    def mon(d):
        g = d["t"] - 1  # generation index (t = 1 is the initial population in DO.m's convention)
        if g in GENS:
            snaps[g] = np.array(d["X3"], copy=True)

    ev = Evaluator(prob, 30000)
    kw = dict(monitor=mon) if alg == "fedo_final" else {}
    mod.optimise(ev, 30, np.random.default_rng(seed), **kw)
    return snaps, ev.best_x.copy(), ev.best_f - prob.f_opt


def main():
    rows = {}
    for alg in ("fedo_final", "do"):
        for ki, kind in enumerate(FUNCS):
            base = {}
            for run_idx in range(1, 21):
                base[run_idx] = run(alg, kind, 0, 600000 + 100 * ki + run_idx)
            s = np.random.default_rng(2024 + 30).choice([-1.0, 1.0], size=30)  # as revprob._rot_funcs(D = 30)
            for r in (20, 80, 500):
                c = r * s
                dev = {g: [] for g in GENS}
                devb, same_err, rel = [], 0, []
                for run_idx in range(1, 21):
                    sn, bx, e = run(alg, kind, r, 600000 + 100 * ki + run_idx)
                    sn0, bx0, e0 = base[run_idx]
                    for g in GENS:
                        if g in sn and g in sn0:
                            dev[g].append(float(np.max(np.abs(sn[g] - c - sn0[g]))) / 200.0)
                    devb.append(float(np.max(np.abs(bx - c - bx0))) / 200.0)
                    same_err += int(e == e0)
                    rel.append(abs(e - e0) / max(abs(e0), 1e-300))
                summ = {}
                for g in GENS:
                    v = np.array(dev[g])
                    summ[str(g)] = (dict(runs_within_1e9=int((v <= 1e-9).sum()), median=float(np.median(v)),
                                         max=float(v.max())) if v.size else None)
                devb, rel = np.array(devb), np.array(rel)
                rows[f"{alg}|{kind}|{r}"] = dict(gens=summ, best_within_1e9=int((devb <= 1e-9).sum()),
                                                 best_median=float(np.median(devb)), best_max=float(devb.max()),
                                                 identical_final_error=same_err,
                                                 final_within_1e6=int((rel <= 1e-6).sum()),
                                                 median_rel_err_diff=float(np.median(rel)),
                                                 max_rel_err_diff=float(np.max(rel)))
                print(alg, kind, r, flush=True)
    json.dump(rows, open(os.path.join(OUT, "prop1_positions.json"), "w"), indent=1)
    lines = ["# Proposition 1: positions under co-translation (D = 30, 20 seeds)", "",
             "Per run: d = max over members of |X_r - c - X_0| / 200 (box width) after generations 1, 10, 100 (FEDO "
             "only; DO has no monitor hook) and for the best point at the end. Cells: runs with d <= 1e-9 out of 20 "
             "(median d). Final: runs whose final errors agree to 1e-6 relative; largest relative difference.", "",
             "| Algorithm | Function | r | gen 1 | gen 10 | gen 100 | best point at end | final errors |",
             "|---|---|---|---|---|---|---|---|"]

    def cell(s):
        return "n/a" if s is None else f"{s['runs_within_1e9']}/20 ({s['median']:.0e})"

    for k, v in rows.items():
        a, f, r = k.split("|")
        g = v["gens"]
        lines.append(f"| {a} | {f} | {r} | {cell(g['1'])} | {cell(g['10'])} | {cell(g['100'])} | "
                     f"{v['best_within_1e9']}/20 ({v['best_median']:.0e}) | {v['final_within_1e6']}/20 "
                     f"(max {v['max_rel_err_diff']:.1e}) |")
    open(os.path.join(OUT, "prop1_positions.md"), "w", encoding="utf-8").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
