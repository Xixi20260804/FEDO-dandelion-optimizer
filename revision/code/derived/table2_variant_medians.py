# -*- coding: utf-8 -*-
"""Group B helper (read-only): fixed-box medians at r = 0 and r = 80 of the five FEDO variants
(E2a records), to three significant digits as in Table 2, and a check against report_rev_origin.md
(two significant digits there) and facts_rev_origin.json (fixed index).

Reads rev1/results/E2a/<tag>/<function>_r<r>_D30.npz ('errors'); errors below 1e-8 count as 1e-8,
as in analyse_rev.sec_origin. Writes nothing."""
import json
import os

import numpy as np

ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
RV = os.path.join(ROOT, "revision", "results")
FUNCS = ["sphere", "ellipsoid", "rastrigin", "ackley"]
RADII = [0, 20, 40, 60, 80]
VARS = {
    "DO+R": "fedo_rev_rewrite-True_mask-False_htg-False_ids-False",
    "DO+M": "fedo_rev_rewrite-False_mask-True_htg-False_ids-False",
    "FEDO w/o mask (R+H+I)": "fedo_rev_rewrite-True_mask-False_htg-True_ids-True",
    "FEDO w/o rewrite (M+H+I)": "fedo_rev_rewrite-False_mask-True_htg-True_ids-True",
    "HTG-only": "fedo_rev_rewrite-False_mask-False_htg-True_ids-False",
}
facts = {r["alg"]: r for r in json.load(open(os.path.join(RV, "summary", "facts_rev_origin.json"),
                                             encoding="utf-8"))["origin"]["rows"]}

for name, tg in VARS.items():
    med = np.array([[np.median(np.maximum(np.load(os.path.join(RV, "E2a", tg, f"{k}_r{r}_D30.npz"))["errors"],
                                          1e-8)) for r in RADII] for k in FUNCS])
    n = {np.load(os.path.join(RV, "E2a", tg, f"{k}_r{r}_D30.npz"))["errors"].size for k in FUNCS for r in RADII}
    idx = np.mean([np.log10(med[k, 1:].max()) - np.log10(med[k, 0]) for k in range(4)])
    cells = []
    for k in range(4):
        cells += [f"{med[k, 0]:.2e}", f"{med[k, 4]:.2e}"]
    print(f"{name}: runs/cell {sorted(n)}; index {idx:.4f} (facts {facts[name]['fixed']:.4f})")
    print("   r=0 / r=80 (3 s.f.):", " | ".join(cells))
    print("   2 s.f. check       :", " | ".join(f"{float(c):.1e}" for c in cells))
