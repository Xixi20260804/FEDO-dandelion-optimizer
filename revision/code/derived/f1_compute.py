"""Group F1: derived numbers for Section 6.3 from the E6/E7 read-out.
Input : rev1/results/summary/facts_rev_menus_random.json (E6, E7a, E7b)
        rev1/results/summary/facts_rev_apps.json (all-pathways MILP of DPS-2/DPS-3, for the menu rows)
Output: rev1/draft/tmp/f1_compute.txt (summary per experiment) and f1_sm_rows.json (rows of the S6 tables)
Rules : FEDO rank = 'fedo_rank' of the read-out (rank by mean J among the optimisers of that experiment);
        best reference = 'best_ref' of the read-out (E7) or, for E6, the largest J among the references run
        (all-pathways MILP for DPS; unrestricted/restricted rule, local search and MILP for VGPM);
        gap = 100 * (reference - FEDO mean) / reference.
"""
import json, math, os
R = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")).replace("\\", "/") + "/"
F = json.load(open(R + "results/summary/facts_rev_menus_random.json", encoding="utf-8"))
A = json.load(open(R + "results/summary/facts_rev_apps.json", encoding="utf-8"))
out = []


def find_full(name):
    # search facts_rev_apps for the DPS full MILP value of a named instance
    def walk(o, path=""):
        if isinstance(o, dict):
            for k, v in o.items():
                yield from walk(v, path + "/" + k)
        else:
            yield path, o
    hits = [(p, v) for p, v in walk(A) if name in p and "full" in p and (p.endswith("/lb") or p.endswith("/J"))]
    return hits


for nm in ("DPS-2", "DPS-3"):
    out.append(f"apps full MILP hits {nm}: {find_full(nm)[:6]}")

FULL = {"DPS-2": 0.950239, "DPS-3": 0.949738}  # report_rev_apps.md (MILP full J)


def opt_means(v):
    return v["means"]


def summarise(label, items):
    n = len(items)
    first = sum(1 for _, v, ref in items if v["fedo_rank"] == 1)
    mr = sum(v["fedo_rank"] for _, v, ref in items) / n
    above = sum(1 for _, v, ref in items if ref is not None and ref > max(v["means"].values()))
    gaps = [100 * (ref - v["means"]["FEDO"]) / ref for _, v, ref in items if ref is not None]
    best = {}
    for _, v, ref in items:
        b = max(v["means"], key=v["means"].get)
        best[b] = best.get(b, 0) + 1
    out.append(f"{label}: cases {n}, FEDO first {first}, FEDO mean rank {mr:.2f}, best ref above every optimiser {above}, "
               f"gap FEDO->ref min {min(gaps):.2f}% max {max(gaps):.2f}% ; best optimiser counts {best}")
    for k, v, ref in items:
        out.append(f"    {k}: FEDO {v['means']['FEDO']:.4f} rank {v['fedo_rank']} ref {ref if ref is None else round(ref, 4)} "
                   f"gap {100 * (ref - v['means']['FEDO']) / ref:.2f}% maxopt {max(v['means'].values()):.4f}")


# E6 DPS
items = []
for k, v in F["menus"].items():
    if k.startswith("DPS"):
        inst = k.split("_")[0]
        r = v["refs"]
        cands = [FULL[inst], r["best_rule"]]
        if not r["menu"]["infeasible"]:
            cands.append(r["menu"]["lb"])
        items.append((k, v, max(cands)))
summarise("E6 DPS menus", items)
# E6 VGPM
items = []
for k, v in F["menus"].items():
    if k.startswith("VGPM"):
        r = v["refs"]
        cands = [r["rules_unrestricted"]["hardship_premium"], r["rules_unrestricted"]["best_fit"],
                 r["ls_unrestricted"]["J"], r["milp_unrestricted"]["lb"], r["ls_restricted"]["J"]]
        if not r["milp_restricted"]["infeasible"]:
            cands.append(r["milp_restricted"]["lb"])
        items.append((k, v, max(cands)))
summarise("E6 VGPM lists", items)
for k, v in F["menus"].items():
    if k.startswith("VGPM"):
        r = v["refs"]
        out.append(f"    {k}: forced_out {r['forced_outside']} rule_restr {r['rules_restricted']['hardship_premium']:.4f} "
                   f"ls_restr {r['ls_restricted']['J']:.4f} milp_restr inf={r['milp_restricted']['infeasible']} lb={r['milp_restricted']['lb']:.4f} "
                   f"rule_unr {r['rules_unrestricted']['hardship_premium']:.4f} out_unr {r['outside_unrestricted']} ls_unr {r['ls_unrestricted']['J']:.4f} "
                   f"({r['ls_unrestricted']['seconds']:.2f} s) milp_unr {r['milp_unrestricted']['lb']:.4f} ub {r['milp_unrestricted']['ub']:.4f} "
                   f"opt {r['milp_unrestricted']['optimal']} {r['milp_unrestricted']['seconds']:.0f} s; build {r['list_build_seconds']:.4f}")
    else:
        r = v["refs"]
        out.append(f"    {k}: menu inf={r['menu']['infeasible']} lb={r['menu']['lb']:.4f} opt={r['menu']['optimal']} {r['menu']['seconds']:.1f} s; build {r['menu_build_seconds']:.3f}")

# E7a
for prob in ("DPS", "VGPM"):
    items = [(k, v, v["best_ref"][1]) for k, v in F["random"].items() if k.startswith(prob)]
    summarise(f"E7a random {prob}", items)
    for size in "1234":
        sub = [(k, v, ref) for k, v, ref in items if k.startswith(prob + "r" + size)]
        out.append(f"   size {size}: FEDO first {sum(1 for _, v, _ in sub if v['fedo_rank'] == 1)}; ranks {[v['fedo_rank'] for _, v, _ in sub]}")
# VGPM random reference details
for k, v in F["random"].items():
    r = v["refs"]
    if k.startswith("VGPM"):
        mu = r["milp_unrestricted"]
        out.append(f"    {k}: LS {r['ls_unrestricted']['J']:.4f} ({r['ls_unrestricted']['seconds']:.2f} s) MILP {mu['lb']:.4f} ub {mu['ub']:.4f} opt {mu['optimal']} "
                   f"{mu['seconds']:.0f} s; rule {r['rules_unrestricted']['hardship_premium']:.4f}; best-fit {r['rules_unrestricted']['best_fit']:.4f}; simple UB {r['ub_simple']:.4f}")
    else:
        out.append(f"    {k}: menu {r['menu']['lb']:.4f} opt {r['menu']['optimal']} {r['menu']['seconds']:.1f} s; full {r['full']['lb']:.4f} ub {r['full']['ub']:.4f} opt {r['full']['optimal']} {r['full']['seconds']:.0f} s; rule {r['best_rule_name']} {r['best_rule']:.4f}")

# E7b
for prob in ("DPS", "VGPM"):
    items = [(k, v, v["best_ref"][1]) for k, v in F["weights"].items() if k.startswith(prob)]
    summarise(f"E7b weights {prob}", items)
    if prob == "DPS":
        for grp in ("lv0.15", "lv0.3", "lv0.6"):
            sub = [(k, v, ref) for k, v, ref in items if "_" + grp + "_" in k]
            out.append(f"   {grp}: n {len(sub)} FEDO first {sum(1 for _, v, _ in sub if v['fedo_rank'] == 1)}; ref above all {sum(1 for _, v, ref in sub if ref > max(v['means'].values()))}; menu infeasible {sum(1 for _, v, _ in sub if v['refs']['menu']['infeasible'])}")

open(R + "results/summary/derived/f1_compute.txt", "w", encoding="utf-8").write("\n".join(out))
