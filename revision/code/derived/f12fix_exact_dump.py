"""Dump MILP solve records (seconds, n_milp, all_optimal, lb, ub) of rev1/results/exact/* for the time-limit check."""
import json, os, sys, glob, datetime

ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "results", "exact"))
for sub in ("named", "menus", "random", "weights"):
    print("=====", sub)
    for p in sorted(glob.glob(os.path.join(ROOT, sub, "*.json"))):
        d = json.load(open(p))
        mt = datetime.datetime.fromtimestamp(os.path.getmtime(p)).strftime("%m-%d %H:%M")
        parts = []
        for k in ("milp_menu", "milp_full", "milp_unrestricted", "milp_restricted"):
            if k in d and d[k] is not None:
                r = d[k]
                keys = sorted(set(r.keys()) - {"plan", "x"})
                parts.append(f"{k}: s={r.get('seconds', float('nan')):.0f} n={r.get('n_milp')} opt={r.get('all_optimal')} lb={r.get('lb')} ub={r.get('ub')}")
        print(os.path.basename(p), mt, " | ".join(parts))
    # print keys of one record
    fs = sorted(glob.glob(os.path.join(ROOT, sub, "*.json")))
    if fs:
        d = json.load(open(fs[0]))
        for k in d:
            if isinstance(d[k], dict):
                print("  keys", k, sorted(set(d[k].keys()) - {"plan", "x"}))
