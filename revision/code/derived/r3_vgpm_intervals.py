"""Number of initial fill-rate intervals of the VGPM MILP (vgpm_exact.VGPMMilp.solve,
width 0.02) on VGPM-1 to VGPM-4, to compare with n_milp in rev1/results/exact/named/VGPM-k.json.
Output: rev1/draft/tmp/r3_vgpm_intervals.txt"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REV = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REV, "code"))
import revprob  # noqa: E402
import blocks as BL  # noqa: E402

out = []
for nm, (n, Q, s) in BL.VGPM_NAMED.items():
    inst = revprob.make(BL.vgpm_def(nm, n, Q, s)).meta["instance"]
    act = np.flatnonzero(inst.active)
    phi_max = inst.N / inst.region_seats[act].min()
    edges = list(np.arange(0.0, min(phi_max, 1.0) + 1e-12, 0.02))
    if edges[-1] < 1.0:
        edges.append(1.0)
    rec = json.load(open(os.path.join(REV, "results", "exact", "named", nm + ".json")))["milp_unrestricted"]
    out.append(f"{nm}: phi_max {phi_max:.2f}; initial intervals {len(edges) - 1}; stored n_milp {rec['n_milp']}, "
               f"seconds {rec['seconds']:.1f}, ub {rec['ub']}, all_optimal {rec['all_optimal']}")
open(os.path.join(REV, "results", "summary", "derived", "r3_vgpm_intervals.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
print("\n".join(out))
