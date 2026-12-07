"""Checks before the revision campaign:
1. fedo_rev with rewrite = mask = prk reproduces the stored runs of fedo_final and of the ablation variants
   bit for bit (same seeds);
2. the revision runner reproduces stored application runs (cold and warm start) and stored full-budget runs.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import revrun  # noqa: E402
import revprob  # noqa: E402

STORED = os.path.normpath(os.path.join(HERE, "..", "..", "..", "results"))


def stored(sub, tag, cell):
    return np.load(os.path.join(STORED, sub, tag, cell + ".npz"))


def check(label, spec, pdef, sub, tag, cell, fes=30000, k=2):
    d = stored(sub, tag, cell)
    name, params = revrun.parse_spec(spec)
    mod = revrun.module_of(name)
    prob = revprob.make(pdef)
    warm = prob.meta["instance"].seed_z if pdef[0] == "vgpm_seeded" else None
    worst = 0.0
    for i in range(k):
        e, _, _, _ = revrun.run_one(mod, prob, fes, 30, int(d["seeds"][i]), params, warm)
        worst = max(worst, abs(e - float(d["errors"][i])))
    print(f"{label:55s} max |new - stored| = {worst:.3g}", flush=True)
    return worst


bad = 0
cases = [
    ("FEDO (fedo_rev all on) F5 D10", "fedo_rev", ("cec", 5, 10), "cec2017", "fedo_final", "F5_D10"),
    ("FEDO (fedo_rev all on) F22 D30", "fedo_rev", ("cec", 22, 30), "cec2017", "fedo_final", "F22_D30"),
    ("V1 = DO (fedo_rev all off) F5 D10", "fedo_rev:prk=False:htg=False:ids=False", ("cec", 5, 10), "cec2017", "do", "F5_D10"),
    ("V3 HTG only F10 D30", "fedo_rev:prk=False:htg=True:ids=False", ("cec", 10, 30), "ablation",
     "fedo_final_prk-False_htg-True_ids-False", "F10_D30"),
    ("V6 PRK+IDS F7 D50", "fedo_rev:prk=True:htg=False:ids=True", ("cec", 7, 50), "ablation",
     "fedo_final_prk-True_htg-False_ids-True", "F7_D50"),
    ("V2 PRK only (rewrite+mask) F12 D10", "fedo_rev:rewrite=True:mask=True:htg=False:ids=False", ("cec", 12, 10),
     "ablation", "fedo_final_prk-True_htg-False_ids-False", "F12_D10"),
]
for c in cases:
    bad += check(*c) > 0
from blocks import dps_def, vgpm_def  # noqa: E402
bad += check("FEDO DPS-1 (runner)", "fedo_final", dps_def("DPS-1", 20, 101), "apps", "fedo_final", "FDPS-1_D0") > 0
bad += check("FEDO VGPM-2 (runner)", "fedo_final", vgpm_def("VGPM-2", 60, 9, 202), "apps", "fedo_final", "FVGPM-2_D0") > 0
bad += check("FEDO VGPM-1 warm (runner)", "fedo_final", vgpm_def("VGPM-1-seeded", 30, 6, 201, seeded=True),
             "apps_seeded", "fedo_final", "FVGPM-1_D0") > 0
bad += check("CPO VGPM-1 warm (runner)", "cpo", vgpm_def("VGPM-1-seeded", 30, 6, 201, seeded=True),
             "apps_seeded", "cpo", "FVGPM-1_D0", k=1) > 0
bad += check("DO full budget F5 D10", "do", ("cec", 5, 10), "fullbudget", "do", "F5_D10", fes=100000, k=1) > 0
bad += check("jSO full budget F3 D10", "jso", ("cec", 3, 10), "fullbudget", "jso", "F3_D10", fes=100000, k=1) > 0
print("FAILED CASES:", bad)
