"""Mean ranks of the 14 optimisers over the four named instances (rank by mean J, 1 = highest),
from rev1/results/summary/facts_rev_apps.json (cold start). Also warm-start bold check."""
import json
import numpy as np
from scipy.stats import rankdata
import os
d = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "results", "summary", "facts_rev_apps.json"), encoding="utf-8"))
cold = d["apps"]["cold"]
for prob in ("DPS", "VGPM"):
    insts = [f"{prob}-{k}" for k in range(1, 5)]
    algs = list(cold[insts[0]]["mean"].keys())
    R = []
    for i in insts:
        m = np.array([cold[i]["mean"][a] for a in algs])
        R.append(rankdata(-m, method="average"))
    R = np.array(R)
    mr = R.mean(axis=0)
    for a, r, col in sorted(zip(algs, mr, R.T), key=lambda z: z[1]):
        print(prob, a[:20], "%.2f" % r, col)
    print()
w = d["apps"]["warm"]
for i, v in w.items():
    rows = v["rows"]
    best = max(rows, key=lambda a: rows[a]["mean"])
    print(i, "best warm", best, "%.6f" % rows[best]["mean"], sorted(((round(rows[a]["mean"], 6), a) for a in rows), reverse=True)[:4])
    fr = sorted(rows, key=lambda a: -rows[a]["mean"]).index("FEDO") + 1
    print("  FEDO position", fr)
