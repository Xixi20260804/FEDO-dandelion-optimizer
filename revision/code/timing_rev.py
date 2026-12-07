"""E10: controlled run times in ONE process with nothing else running.

Part 1 (cec): every algorithm of Tables 6, 9 and 10 (plus HTG-only) on the 29 CEC2017 functions at
  D = 30 and 100, runs 1-3, 30,000 FEs, the campaign seeds (so the errors must equal the stored ones).
Part 2 (apps): the 14 optimisers on the eight named instances (cold start) and on VGPM-1..4 warm-started,
  runs 1-3, campaign seeds.
Part 3 (exact): preprocessing (instance + menus / candidate lists), rules, menu MILP and, where it closed
  in the campaign, the full MILP (DPS-1, DPS-2); VGPM: lists, rules, local search, and the MILP on VGPM-1.
Records: rev1/results/E10/times.jsonl (one line per item; resumable) and exact_named.json.
usage: python timing_rev.py [--parts cec apps exact]
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import revprob  # noqa: E402
import blocks as BL  # noqa: E402
import revrun as RR  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "results", "E10"))
CEC_ALGS = ["fedo_final", "do", "gwo", "woa", "hho", "coa", "sboa", "bka", "rbmo", "cpo",
            "mdo", "rwdo", "lshade", "jso", "cmaes", BL.HTG_ONLY]
APP_ALGS = ["fedo_final", "do", "gwo", "woa", "hho", "coa", "sboa", "bka", "rbmo", "cpo",
            "lshade", "jso", "cmaes", BL.HTG_ONLY]


def done_keys(path):
    keys = set()
    if os.path.exists(path):
        for line in open(path):
            try:
                keys.add(json.loads(line)["key"])
            except Exception:  # noqa: BLE001
                pass
    return keys


def one(spec, pdef, seed, warm=False):
    prob = revprob.make(pdef)
    name, params = RR.parse_spec(spec)
    mod = RR.module_of(name)
    wz = prob.meta["instance"].seed_z if warm else None
    err, curve, secs, bx = RR.run_one(mod, prob, BL.FES, BL.POP, seed, params, wz)
    return float(err), float(secs)


def part_cec(f_out, keys):
    for D in (30, 100):
        for f in BL.FIDS:
            for spec in CEC_ALGS:
                for r in (1, 2, 3):
                    key = f"cec|{spec}|F{f}_D{D}|{r}"
                    if key in keys:
                        continue
                    err, secs = one(spec, ("cec", f, D), BL.cec_seed(D, f, r))
                    f_out.write(json.dumps(dict(key=key, part="cec", spec=spec, f=f, D=D, run=r,
                                                error=err, seconds=secs)) + "\n")
                    f_out.flush()
        print(f"cec D={D} done", flush=True)


def part_apps(f_out, keys):
    cells = [(nm, BL.dps_def(nm, n, s), False) for nm, (n, s) in BL.DPS_NAMED.items()]
    cells += [(nm, BL.vgpm_def(nm, n, Q, s), False) for nm, (n, Q, s) in BL.VGPM_NAMED.items()]
    cells += [(nm + "-seeded", BL.vgpm_def(nm + "-seeded", n, Q, s, seeded=True), True)
              for nm, (n, Q, s) in BL.VGPM_NAMED.items()]
    for cell, pdef, warm in cells:
        base = cell.replace("-seeded", "")
        for spec in APP_ALGS:
            for r in (1, 2, 3):
                key = f"apps|{spec}|{cell}|{r}"
                if key in keys:
                    continue
                err, secs = one(spec, pdef, BL.app_seed(base, r), warm)
                f_out.write(json.dumps(dict(key=key, part="apps", spec=spec, cell=cell, run=r,
                                            J=-err, seconds=secs)) + "\n")
                f_out.flush()
        print(f"apps {cell} done", flush=True)


def part_exact():
    path = os.path.join(OUT, "exact_named.json")
    res = json.load(open(path)) if os.path.exists(path) else {}
    import exact_runs as ER
    import vgpm_exact as VE
    for nm, (n, s) in BL.DPS_NAMED.items():
        if nm in res:
            continue
        _, out = ER.dps_job(nm, BL.dps_def(nm, n, s), 1800.0, do_full=nm in ("DPS-1", "DPS-2"))
        for w in ("milp_menu", "milp_full"):
            if w in out:
                out[w].pop("plan", None)
        res[nm] = out
        json.dump(res, open(path, "w"), indent=1, default=float)
        print(nm, "done", flush=True)
    for nm, (n, Q, s) in BL.VGPM_NAMED.items():
        if nm in res:
            continue
        t0 = time.perf_counter()
        prob = revprob.make(BL.vgpm_def(nm, n, Q, s))
        inst = prob.meta["instance"]
        out = dict(list_build_seconds=time.perf_counter() - t0)
        rr = VE.rules(inst, False)
        out["rules"] = {k: dict(J=v["J"], seconds=v["seconds"]) for k, v in rr.items()}
        ls = VE.local_search(inst, rr["hardship_premium"]["x"])
        out["ls"] = dict(J=ls["J"], seconds=ls["seconds"])
        if nm == "VGPM-1":
            m = VE.VGPMMilp(inst, restrict=False)
            r = m.solve(time_limit=1800.0, per_milp=600.0, incumbent=ls["x"])
            r.pop("x", None)
            out["milp"] = r
        res[nm] = out
        json.dump(res, open(path, "w"), indent=1, default=float)
        print(nm, "done", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", nargs="+", default=["exact", "apps", "cec"])
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    tl = os.path.join(OUT, "times.jsonl")
    keys = done_keys(tl)
    with open(tl, "a") as f_out:
        for part in a.parts:
            if part == "cec":
                part_cec(f_out, keys)
            elif part == "apps":
                part_apps(f_out, keys)
            elif part == "exact":
                part_exact()
    open(os.path.join(OUT, "done.txt"), "w").write("done\n")
    print("finished", flush=True)


if __name__ == "__main__":
    main()
