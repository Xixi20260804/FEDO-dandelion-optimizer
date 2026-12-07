"""Remote seats filled and remote retention on VGPM-3 / VGPM-4 for the reference placements of
rev1/results/exact/named and the preference-first rule."""
import json, os, sys
import numpy as np

CODE = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "code"))
sys.path.insert(0, CODE)
import revprob  # noqa: E402
import blocks as BL  # noqa: E402
from fedo.problems.vgpm import sigmoid  # noqa: E402

RES = os.path.normpath(os.path.join(CODE, "..", "results", "exact", "named"))


def retention(inst, x):
    x = np.asarray(x, int)
    ii = np.arange(inst.N)
    q = inst.region[x]
    nq = np.bincount(q, minlength=inst.Q)
    peer = np.minimum(1.0, (nq[q] - 1) / 2.0)
    return sigmoid(inst.logit0[ii, x] + inst.p["b5"] * inst.G[x] * peer)


for nm in ("VGPM-3", "VGPM-4"):
    n, Q, s = BL.VGPM_NAMED[nm]
    inst = revprob.make(BL.vgpm_def(nm, n, Q, s)).meta["instance"]
    G = np.asarray(inst.G)
    remote_pos = G >= 1.0 - 1e-9
    d = json.load(open(os.path.join(RES, nm + ".json")))
    cands = {}
    for k, v in d["rules_unrestricted"].items():
        cands["rule " + k] = v["x"]
    cands["local search"] = d["ls_unrestricted"]["x"]
    if d["milp_unrestricted"].get("x") is not None:
        cands["MILP"] = d["milp_unrestricted"]["x"]
    from fedo.problems import baselines as B
    r = B.preference_first(inst)
    cands["preference first"] = r.get("x", r.get("assign"))
    print(nm, "remote seats", int(inst.cap[remote_pos].sum()))
    for k, x in cands.items():
        x = np.asarray(x, int)
        rho = retention(inst, x)
        rem = remote_pos[x]
        print(f"  {k}: remote filled {int(rem.sum())}, remote retention {rho[rem].mean():.3f}")
