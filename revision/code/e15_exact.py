"""E15 references: on every E15 cell
  DPS:  the four rules of Section 6.1.2 (planning with the cell's coefficients, e15prob.dps_rules) and the MILP over
        the menus (exact_dps.DPSMilp, time limit 600 s and 300 s per MILP, as exact_runs.py for E7b);
  VGPM: the three rules without list restriction, the local search started from the hardship-premium placement
        (vgpm_exact.rules / local_search, as exact_runs.py) and the simple upper bound; no MILP.
usage: python e15_exact.py [--workers 6]
One JSON per cell in rev1/results/E15/reference/<cell>.json (skipped when it exists).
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

OUT = os.path.normpath(os.path.join(HERE, "..", "results", "E15", "reference"))


def dps_job(cell, pdef):
    import e15prob as E
    from exact_dps import DPSMilp
    t0 = time.perf_counter()
    inst = revprob.make(pdef).meta["instance"]
    build = time.perf_counter() - t0
    out = dict(instance=cell, n=inst.N, L=inst.L, menu_build_seconds=build, lam_v=inst.p["lam_v"],
               lam_g=inst.p["lam_g"], rho_rep=inst.p["rho_rep"], pk_min=inst.p["pk_min"], e15=inst.e15,
               cap=inst.cap.tolist())
    out.update(E.dps_rules(inst))
    m = DPSMilp(inst, "menu")
    r = m.solve(time_limit=600.0, per_milp=300.0, incumbent=None)
    A = r.pop("plan")
    r["plan"] = None if A is None else np.asarray(A).tolist()
    out["milp_menu"] = r
    return out


def vgpm_job(cell, pdef):
    import vgpm_exact as VE
    t0 = time.perf_counter()
    inst = revprob.make(pdef).meta["instance"]
    build = time.perf_counter() - t0
    out = dict(instance=cell, n=inst.N, M=inst.M, Q=inst.Q, L=inst.L, list_build_seconds=build,
               weights=[inst.p["w_v"], inst.p["w_u"], inst.p["w_e"]], b=[inst.p[f"b{i}"] for i in range(6)],
               e15=inst.e15, seats=int(inst.cap.sum()))
    rr = VE.rules(inst, False)
    out["rules_unrestricted"] = {k: dict(J=v["J"], seconds=v["seconds"], outside_lists=v["outside_lists"],
                                         mu=v.get("mu"), x=v["x"].tolist()) for k, v in rr.items()}
    ls = VE.local_search(inst, rr["hardship_premium"]["x"], allowed=None)
    out["ls_unrestricted"] = dict(J=ls["J"], seconds=ls["seconds"], sweeps=ls["sweeps"], x=ls["x"].tolist())
    out["ub_simple"] = VE.upper_bound_simple(inst)
    return out


def job(a):
    fam, cell, pdef = a
    path = os.path.join(OUT, cell + ".json")
    if os.path.exists(path):
        return cell, "skip", 0.0
    t = time.time()
    try:
        out = dps_job(cell, pdef) if fam == "DPS" else vgpm_job(cell, pdef)
    except Exception:  # one failing cell must not stop the others
        import traceback
        err = os.path.join(OUT, "errors", cell + ".txt")
        os.makedirs(os.path.dirname(err), exist_ok=True)
        open(err, "w").write(traceback.format_exc())
        return cell, "ERROR (see errors/)", time.time() - t
    os.makedirs(OUT, exist_ok=True)
    json.dump(out, open(path, "w"), default=float)
    return cell, "done", time.time() - t


def jobs():
    J = []
    for k in (1, 2, 3):
        base, n, s = BL.rand_dps(3, k)
        for par, val in BL.E15_DPS:
            cell = BL.e15_cell(base, par, val)
            J.append(("DPS", cell, BL.dps15_def(cell, n, s, **{par: val})))
        base, n, Q, s = BL.rand_vgpm(3, k)
        for par, val in BL.E15_VGPM:
            cell = BL.e15_cell(base, par, val)
            J.append(("VGPM", cell, BL.vgpm15_def(cell, n, Q, s, **{par: val})))
    J.sort(key=lambda j: j[0] != "DPS")  # DPS (menu MILP, the long ones) first
    return J


def rules_only(cell, note):
    """DPS cell whose menu MILP stops the process (HiGHS crash): rules only, the MILP recorded as not available."""
    import scipy
    import e15prob as E
    fam, _, pdef = [j for j in jobs() if j[1] == cell][0]
    assert fam == "DPS"
    t0 = time.perf_counter()
    inst = revprob.make(pdef).meta["instance"]
    out = dict(instance=cell, n=inst.N, L=inst.L, menu_build_seconds=time.perf_counter() - t0, lam_v=inst.p["lam_v"],
               lam_g=inst.p["lam_g"], rho_rep=inst.p["rho_rep"], pk_min=inst.p["pk_min"], e15=inst.e15,
               cap=inst.cap.tolist())
    out.update(E.dps_rules(inst))
    out["milp_menu"] = dict(crashed=True, note=note, scipy=scipy.__version__)
    os.makedirs(OUT, exist_ok=True)
    json.dump(out, open(os.path.join(OUT, cell + ".json"), "w"), default=float)
    print(cell, "rules only written", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--rules_only", nargs="*", default=[], help="DPS cells whose menu MILP crashes the solver")
    ap.add_argument("--note", default="")
    a = ap.parse_args()
    if a.rules_only:
        for c in a.rules_only:
            rules_only(c, a.note)
        return
    J = jobs()
    print(len(J), "cells", flush=True)
    t0 = time.time()
    with Pool(a.workers) as pool:
        for cell, st, sec in pool.imap_unordered(job, J):
            print(f"{cell}: {st} ({sec:.1f} s; {(time.time() - t0) / 60:.1f} min)", flush=True)
    print("finished", flush=True)


if __name__ == "__main__":
    main()
