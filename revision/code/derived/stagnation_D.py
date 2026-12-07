"""Group D helper (rev1, Section 5.7): stagnant share and budget gain with all 30 runs at both budgets,
plus consistency checks of statements read off report_rev_tables.md.

Stagnant share: as _work/code/experiments/fb_stagnation.py (fraction of the budget after the last of the
100 checkpoints at which the best error still differed from its final value by a relative 1e-4 or more;
errors floored at 1e-8), now over runs 1-30 at 30,000 FEs (stored campaign / ablation V3 for HTG-only)
and runs 1-30 at 10,000 D FEs (stored runs 1-10 + rev1/results/E5 runs 11-30, or E5 runs 1-30).
Budget gain: number of the 116 function-dimension pairs on which the mean error (30 runs, floored) at
10,000 D FEs is below 0.9 times the mean error at 30,000 FEs (as _work/code/experiments/facts.py).
Reads only; writes rev1/draft/tmp/stagnation_D.md.
"""
import json
import os

import numpy as np

ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
ST = os.path.join(ROOT, "results")
RV = os.path.join(ROOT, "revision", "results")
FIDS = [1] + list(range(3, 31))
DIMS = [10, 30, 50, 100]
FLOOR, TOL = 1e-8, 1e-4
HTG = "fedo_rev_rewrite-False_mask-False_htg-True_ids-False"
ALGS = ["fedo_final", "do", "sboa", "rbmo", "cpo", "lshade", "jso", "cmaes", HTG, "mdo", "rwdo"]
NAME = dict(fedo_final="FEDO", do="DO", sboa="SBOA", rbmo="RBMO", cpo="CPO", lshade="L-SHADE", jso="jSO",
            cmaes="CMA-ES", mdo="mDO", rwdo="RWDO")
NAME[HTG] = "HTG-only"


def load(path):
    d = np.load(path)
    return {k: d[k] for k in d.files}


def cell30(a, f, D):
    if a == HTG:
        p = os.path.join(ST, "ablation", "fedo_final_prk-False_htg-True_ids-False", f"F{f}_D{D}.npz")
    else:
        p = os.path.join(ST, "cec2017", a, f"F{f}_D{D}.npz")
    d = load(p)
    o = np.argsort(d["runs"])
    assert np.array_equal(d["runs"][o], np.arange(1, 31)), p
    return np.maximum(d["errors"][o], FLOOR), d["curves"][o]


def cellfb(a, f, D):
    parts = []
    p_old = os.path.join(ST, "fullbudget", a, f"F{f}_D{D}.npz")
    if os.path.exists(p_old):
        parts.append(load(p_old))
    parts.append(load(os.path.join(RV, "E5", a, f"F{f}_D{D}.npz")))
    r = np.concatenate([x["runs"] for x in parts])
    e = np.concatenate([x["errors"] for x in parts])
    c = np.concatenate([x["curves"] for x in parts])
    o = np.argsort(r)
    assert np.array_equal(r[o], np.arange(1, 31)), (a, f, D, r[o])
    return np.maximum(e[o], FLOOR), c[o]


def stagnant_share(curve):
    c = np.maximum(np.asarray(curve, float), FLOOR)
    final = c[-1]
    rel = np.abs(c - final) / max(abs(final), FLOOR)
    moving = np.nonzero(rel >= TOL)[0]
    last = moving[-1] + 1 if moving.size else 0
    return 1.0 - last / len(c)


L = ["# Group D helper read-out (rev1/draft/tmp/stagnation_D.py)", ""]
L.append("## Stagnant share, medians over 30 runs x 29 functions (30,000 FEs -> 10,000 D FEs)")
res = {}
for D in DIMS:
    row = []
    for a in ALGS:
        s30 = np.concatenate([[stagnant_share(c) for c in cell30(a, f, D)[1]] for f in FIDS])
        sfb = np.concatenate([[stagnant_share(c) for c in cellfb(a, f, D)[1]] for f in FIDS])
        res[(a, D)] = (float(np.median(s30)), float(np.median(sfb)))
        row.append(f"{NAME[a]} {np.median(s30):.2f} -> {np.median(sfb):.2f}")
    L.append(f"- D={D}: " + "; ".join(row))
L.append("")
L.append("## Pairs (of 116) whose 30-run mean error at 10,000 D FEs is below 0.9 x the 30-run mean at 30,000 FEs")
gain = {}
for a in ALGS:
    n = 0
    for D in DIMS:
        for f in FIDS:
            n += int(cellfb(a, f, D)[0].mean() < 0.9 * cell30(a, f, D)[0].mean())
    gain[NAME[a]] = n
L.append("- " + ", ".join(f"{k} {v}" for k, v in gain.items()))
L.append("")

# consistency checks of statements read off report_rev_tables.md / facts_rev_tables.json
F = json.load(open(os.path.join(RV, "summary", "facts_rev_tables.json"), encoding="utf-8"))
L.append("## Checks on facts_rev_tables.json")
for key in ("table6", "table9", "table_full"):
    t = F[key]
    specs = t["specs"]
    mx = 0
    for D in ("10", "30", "50", "100"):
        for r in t["dims"][D]["rows"]:
            rs, sr = r["wtl_ranksum"], r["wtl_signedrank"]
            if sr is None:
                continue
            mx = max(mx, max(abs(rs[k] - sr[k]) for k in "+=-"))
    L.append(f"- {key}: largest |rank-sum count - signed-rank count| in any W/T/L entry = {mx}")
t = F["table_full"]
specs = t["specs"]
for D in ("10", "30", "50", "100"):
    mr = t["dims"][D]["mean_ranks"]
    order = sorted(range(len(specs)), key=lambda j: mr[j])
    L.append(f"- full budget D={D}: order " + ", ".join(f"{specs[j]} {mr[j]:.2f}" for j in order)
             + f"; FEDO position {order.index(0) + 1} of {len(specs)}")
    gaps = {specs[j]: round(mr[0] - mr[j], 2) for j in range(len(specs)) if specs[j] in ("L-SHADE", "jSO", "CMA-ES")}
    L.append(f"  FEDO minus L-SHADE/jSO/CMA-ES mean rank: {gaps}")
pm = t["pooled_mean_ranks"]
order = sorted(range(len(specs)), key=lambda j: pm[j])
L.append("- full budget pooled order: " + ", ".join(f"{specs[j]} {pm[j]:.2f}" for j in order))
t9 = F["table9"]
for D in ("10", "30", "50", "100"):
    mr = t9["dims"][D]["mean_ranks"]
    order = sorted(range(len(t9["specs"])), key=lambda j: mr[j])
    L.append(f"- Table 9 set D={D}: order " + ", ".join(f"{t9['specs'][j]} {mr[j]:.2f}" for j in order))
open(os.path.join(RV, "summary", "derived", "stagnation_D.md"), "w", encoding="utf-8").write("\n".join(L) + "\n")
print("\n".join(L))
