"""E10 run times in Section 6. Reads only stored read-outs:
  rev1/results/summary/facts_rev_e10_time.json  (E10 single-process times: e10_apps, e10_exact)
  rev1/results/summary/facts_rev_apps.json      (E4 campaign: warm-start means, rule values, cold-start s/run)
and prints
  (1) gain in J per second of run time for the warm start (Table 15, S6-warm), recomputed as
      (mean J of the 30 campaign runs - rule J) / (mean single-process time of the 3 E10 runs, cell VGPM-k-seeded);
      the campaign value (same numerator, campaign s/run) is printed next to it;
  (2) FEDO's single-process time per run on DPS and VGPM, and the exact-method times;
  (3) ratios exact-method time / FEDO time per run on the same instance;
  (4) checks of the claims kept in the text.
Output: rev1/draft/tmp/r4_e10_compute.txt (written by the caller through redirection) and r4_e10_values.json."""
import json
import os
R = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")).replace("\\", "/") + "/"
e10 = json.load(open(R + "results/summary/facts_rev_e10_time.json", encoding="utf-8"))
apps = json.load(open(R + "results/summary/facts_rev_apps.json", encoding="utf-8"))["apps"]
T = e10["e10_apps"]
X = e10["e10_exact"]
ALGS = ["FEDO", "DO", "GWO", "WOA", "HHO", "COA", "SBOA", "BKA", "RBMO", "CPO", "L-SHADE", "jSO", "CMA-ES", "HTG-only"]
out = {"warm": {}, "cold_sec": {}, "warm_sec": {}}

print("(1) warm start: gain per second with E10 times")
for k in range(1, 5):
    inst = "VGPM-%d" % k
    w = apps["warm"][inst]
    rule = w["rule"]
    print(inst, "rule", rule)
    for a in ALGS:
        r = w["rows"][a]
        sec = T[a][inst + "-seeded"]
        gain = r["mean"] - rule
        gps = gain / sec
        out["warm"].setdefault(inst, {})[a] = dict(gain=gain, sec_e10=sec, gps_e10=gps, sec_campaign=r["sec"], gps_campaign=r["gain_per_s"], improved=r["improved"], p_holm=r.get("p_holm"))
        print("  %-9s gain %+.6f  s/run E10 %.3f (campaign %.3f)  gain/s E10 %+.3e (campaign %+.3e)" % (a, gain, sec, r["sec"], gps, r["gain_per_s"]))
    # claim: FEDO adds less per second than DO on every instance
    f = out["warm"][inst]["FEDO"]["gps_e10"]; d = out["warm"][inst]["DO"]["gps_e10"]
    print("  claim FEDO < DO per second:", f < d, "(%.3e vs %.3e)" % (f, d))
    order = sorted(ALGS, key=lambda a: -out["warm"][inst][a]["gps_e10"])
    print("  order by gain/s (E10):", order)

print()
print("(2) single-process times per run (E10, mean of 3 runs)")
for a in ["FEDO"]:
    print(a, {c: round(T[a][c], 2) for c in T[a]})
dps = [T["FEDO"]["DPS-%d" % k] for k in range(1, 5)]
vg = [T["FEDO"]["VGPM-%d" % k] for k in range(1, 5)]
print("FEDO DPS range %.2f to %.2f s; VGPM cold range %.2f to %.2f s" % (min(dps), max(dps), min(vg), max(vg)))
for c in ["DPS-1", "DPS-2", "DPS-3", "DPS-4", "VGPM-1", "VGPM-2", "VGPM-3", "VGPM-4"]:
    out["cold_sec"][c] = {a: T[a][c] for a in ALGS}
    out["warm_sec"][c] = {a: T[a][c + "-seeded"] for a in ALGS} if c.startswith("VGPM") else None
    print(c, "fastest %s %.2f, slowest %s %.2f" % (min(ALGS, key=lambda a: T[a][c]), min(T[a][c] for a in ALGS), max(ALGS, key=lambda a: T[a][c]), max(T[a][c] for a in ALGS)))

print()
print("(3) exact methods (E10) and ratios to one FEDO run on the same instance")
for k in range(1, 5):
    inst = "DPS-%d" % k
    f = T["FEDO"][inst]
    mm = X[inst]["milp_menu"]
    line = "%s FEDO %.2f s; menu MILP %.2f s (linear_status %s, lb %.6f, ub %.6f, ratio %.1f)" % (inst, f, mm["seconds"], mm.get("linear_status"), mm["lb"], mm["ub"], mm["seconds"] / f)
    if "milp_full" in X[inst]:
        mf = X[inst]["milp_full"]
        line += "; full MILP %.1f s (lb %.6f, ub %.6f, ratio %.1f)" % (mf["seconds"], mf["lb"], mf["ub"], mf["seconds"] / f)
    print(line)
    print("   rules:", {r: round(X[inst][r]["seconds"], 3) for r in ["coordinated_greedy", "menu_first_come", "self_selected", "uniform_curriculum"]}, "menus built %.3f s" % X[inst]["menu_build_seconds"])
for k in range(1, 5):
    inst = "VGPM-%d" % k
    f = T["FEDO"][inst]
    ls = X[inst]["ls"]
    line = "%s FEDO %.2f s; local search %.2f s (J %.4f, ratio %.2f)" % (inst, f, ls["seconds"], ls["J"], ls["seconds"] / f)
    if "milp" in X[inst]:
        m = X[inst]["milp"]
        line += "; MILP %.1f s (lb %.6f ub %.6f, ratio %.1f)" % (m["seconds"], m["lb"], m["ub"], m["seconds"] / f)
    print(line, "lists built %.4f s" % X[inst]["list_build_seconds"])

print()
print("(4) values equal to the campaign (objective):")
for k in range(1, 5):
    inst = "DPS-%d" % k
    c = apps["cold"][inst]["refs"]
    print(inst, "campaign refs keys", [kk for kk in c.keys()][:10])
json.dump(out, open(R + "results/summary/derived/r4_e10_values.json", "w", encoding="utf-8"), indent=1)
