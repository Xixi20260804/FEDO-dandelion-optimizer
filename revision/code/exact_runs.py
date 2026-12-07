"""Exact, bounding and problem-specific methods on the application instances (E4c, E4d, E6, E7).

usage: python exact_runs.py --set named|menus|random|weights [--workers 3] [--tl_full 900] [--tl_vgpm 1200]
One JSON per instance in rev1/results/exact/<set>/<instance>.json (skipped when it exists).
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from multiprocessing import Pool

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import revprob  # noqa: E402
import blocks as BL  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "results", "exact"))


def dps_job(name, pdef, tl_full, do_full=True):
    from exact_dps import DPSMilp
    from fedo.problems import baselines as B
    t0 = time.perf_counter()
    prob = revprob.make(pdef)
    inst = prob.meta["instance"]
    build = time.perf_counter() - t0  # instance generation + menu construction (preprocessing)
    out = dict(instance=name, n=inst.N, L=inst.L, menu_build_seconds=build, lam_v=inst.p["lam_v"], lam_g=inst.p["lam_g"])
    for k in ["coordinated_greedy", "menu_first_come", "self_selected", "uniform_curriculum"]:
        t = time.perf_counter()
        out[k] = dict(J=float(getattr(B, k)(inst)["J"]), seconds=time.perf_counter() - t)
    inc = None
    for which in (("menu", "full") if do_full else ("menu",)):
        m = DPSMilp(inst, which)
        # the menu plan is a feasible plan of the unrestricted model, so it seeds the full solve
        r = m.solve(time_limit=(tl_full if which == "full" else 600.0), per_milp=300.0, incumbent=inc)
        A = r.pop("plan")
        inc = A
        r["plan"] = A.tolist()
        out["milp_" + which] = r
    return name, out


def vgpm_job(name, pdef, tl):
    import vgpm_exact as VE
    t0 = time.perf_counter()
    prob = revprob.make(pdef)
    inst = prob.meta["instance"]
    build = time.perf_counter() - t0
    out = dict(instance=name, n=inst.N, M=inst.M, Q=inst.Q, L=inst.L, list_build_seconds=build,
               weights=[inst.p["w_v"], inst.p["w_u"], inst.p["w_e"]])
    for restricted in (False, True):
        tag = "restricted" if restricted else "unrestricted"
        rr = VE.rules(inst, restricted)
        out["rules_" + tag] = {k: dict(J=v["J"], seconds=v["seconds"], outside_lists=v["outside_lists"],
                                       mu=v.get("mu"), x=v["x"].tolist()) for k, v in rr.items()}
        allowed = VE.cand_mask(inst) if restricted else None
        ls = VE.local_search(inst, rr["hardship_premium"]["x"], allowed=allowed)
        out["ls_" + tag] = dict(J=ls["J"], seconds=ls["seconds"], sweeps=ls["sweeps"], x=ls["x"].tolist())
        m = VE.VGPMMilp(inst, restrict=restricted)
        r = m.solve(time_limit=tl, per_milp=min(600.0, tl), incumbent=ls["x"])
        x = r.pop("x")
        r["x"] = None if x is None else np.asarray(x).tolist()
        out["milp_" + tag] = r
    out["ub_simple"] = VE.upper_bound_simple(inst)
    return name, out


def job(a):
    kind, name, pdef, sub, tl_full, tl_vgpm, do_full = a
    path = os.path.join(OUT, sub, name + ".json")
    if os.path.exists(path):
        return name, "skip"
    try:
        if kind == "dps":
            _, out = dps_job(name, pdef, tl_full, do_full)
        else:
            _, out = vgpm_job(name, pdef, tl_vgpm)
    except Exception:  # one failing instance must not stop the others; it is retried on the next launch
        import traceback
        err = os.path.join(OUT, "errors", sub + "_" + name + ".txt")
        os.makedirs(os.path.dirname(err), exist_ok=True)
        open(err, "w").write(traceback.format_exc())
        return name, "ERROR (see errors/)"
    os.makedirs(os.path.dirname(path), exist_ok=True)
    json.dump(out, open(path, "w"), default=float)
    return name, "done"


def jobs_for(which, tl_full, tl_vgpm):
    J = []
    if which == "named":
        for nm, (n, s) in BL.DPS_NAMED.items():
            J.append(("dps", nm, BL.dps_def(nm, n, s), "named", tl_full, tl_vgpm, True))
        for nm, (n, Q, s) in BL.VGPM_NAMED.items():
            J.append(("vgpm", nm, BL.vgpm_def(nm, n, Q, s), "named", tl_full, tl_vgpm, True))
    elif which == "menus":
        for nm in ("DPS-2", "DPS-3"):
            n, s = BL.DPS_NAMED[nm]
            for L in (6, 12, 24, 48):
                J.append(("dps", f"{nm}_L{L}", BL.dps_def(f"{nm}_L{L}", n, s, L=L), "menus", tl_full, tl_vgpm, False))
        for nm in ("VGPM-2", "VGPM-3"):
            n, Q, s = BL.VGPM_NAMED[nm]
            for L in (5, 10, 20, 40):
                J.append(("vgpm", f"{nm}_L{L}", BL.vgpm_def(f"{nm}_L{L}", n, Q, s, L=L), "menus", tl_full, tl_vgpm, True))
    elif which == "random":
        for size in (1, 2, 3, 4):
            for k in range(1, 6):
                nm, n, s = BL.rand_dps(size, k)
                J.append(("dps", nm, BL.dps_def(nm, n, s), "random", tl_full, tl_vgpm, True))
                nm, n, Q, s = BL.rand_vgpm(size, k)
                J.append(("vgpm", nm, BL.vgpm_def(nm, n, Q, s), "random", tl_full, tl_vgpm, True))
    elif which == "weights":
        for k in (1, 2, 3):
            base, n, s = BL.rand_dps(3, k)
            for lv, lg in BL.DPS_W:
                cell = f"{base}_lv{lv:g}_lg{lg:g}"
                J.append(("dps", cell, BL.dps_def(cell, n, s, lam_v=lv, lam_g=lg), "weights", tl_full, tl_vgpm, False))
            base, n, Q, s = BL.rand_vgpm(3, k)
            for w in BL.VGPM_W:
                cell = f"{base}_{BL.wtag(w)}"
                J.append(("vgpm", cell, BL.vgpm_def(cell, n, Q, s, **w), "weights", tl_full, tl_vgpm, True))
    return J


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", nargs="+", required=True)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--tl_full", type=float, default=900.0)
    ap.add_argument("--tl_vgpm", type=float, default=1200.0)
    a = ap.parse_args()
    J = []
    for s in a.set:
        J += jobs_for(s, a.tl_full, a.tl_vgpm)
    # largest instances first
    J.sort(key=lambda j: -(j[2][2] if j[0] == "dps" else j[2][2]))
    print(len(J), "instances", flush=True)
    t0 = time.time()
    with Pool(a.workers) as pool:
        for name, st in pool.imap_unordered(job, J):
            print(f"{name}: {st} ({(time.time()-t0)/60:.1f} min)", flush=True)
    print("finished", flush=True)


if __name__ == "__main__":
    main()
