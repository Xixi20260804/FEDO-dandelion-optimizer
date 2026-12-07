"""Group F1: rule-versus-optimiser counts on the random instances and weight settings (E7a/E7b).
Input: rev1/results/summary/facts_rev_menus_random.json; output printed and written to f1_compute2.txt."""
import json
import os
R = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")).replace("\\", "/") + "/"
F = json.load(open(R + "results/summary/facts_rev_menus_random.json", encoding="utf-8"))
out = []
for sec in ("random", "weights"):
    for prob in ("DPS", "VGPM"):
        it = {k: v for k, v in F[sec].items() if k.startswith(prob)}
        if prob == "DPS":
            rule = {k: v["refs"]["best_rule"] for k, v in it.items()}
            lab = "best practitioner rule"
        else:
            rule = {k: v["refs"]["rules_unrestricted"]["hardship_premium"] for k, v in it.items()}
            lab = "hardship premium (unrestricted)"
        above_fedo = [k for k in it if rule[k] > it[k]["means"]["FEDO"]]
        above_all = [k for k in it if rule[k] > max(it[k]["means"].values())]
        below_all = [k for k in it if rule[k] < min(it[k]["means"].values())]
        out.append(f"{sec} {prob}: {lab} above FEDO mean on {len(above_fedo)}/{len(it)}; above every optimiser mean on {len(above_all)}; below every optimiser mean on {len(below_all)}")
        out.append("   above FEDO: " + ", ".join(above_fedo))
        out.append("   above all : " + ", ".join(above_all))
        out.append("   not below all: " + ", ".join(k for k in it if k not in below_all))
        if prob == "VGPM":
            ls_above = sum(1 for k, v in it.items() if v["refs"]["ls_unrestricted"]["J"] > max(v["means"].values()))
            milp_opt = [k for k, v in it.items() if str(v["refs"]["milp_unrestricted"]["optimal"]) == "True"]
            out.append(f"   local search above every optimiser on {ls_above}; MILP optimal on {len(milp_opt)}: {milp_opt}")
            lst = [v["refs"]["ls_unrestricted"]["seconds"] for v in it.values()]
            out.append(f"   local search seconds max {max(lst):.1f}")
        else:
            mt = [v["refs"]["menu"]["seconds"] for v in it.values() if not v["refs"]["menu"]["infeasible"]]
            out.append(f"   menu MILP feasible {len(mt)}, max seconds {max(mt):.1f}; optimal {sum(1 for v in it.values() if v['refs']['menu']['optimal'] is True)}")
            if sec == "random":
                fo = [k for k, v in it.items() if v["refs"]["full"]["optimal"] is True]
                out.append(f"   full MILP optimal on {len(fo)}: {fo}")
                bs = [v["refs"]["menu_build_seconds"] for v in it.values()]
                out.append(f"   menu build seconds max {max(bs):.3f}")
open(R + "results/summary/derived/f1_compute2.txt", "w", encoding="utf-8").write("\n".join(out))
print("\n".join(out))
