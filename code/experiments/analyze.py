"""Statistical analysis of all CEC2017 experiments -> results/summary/*.json + digest.md"""
from __future__ import annotations

import json
import os
import sys

import numpy as np
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from experiments.stats import ERR_FLOOR, friedman, holm_vs_control, nemenyi_cd, wilcoxon_wtl  # noqa: E402
from experiments.run_bench import cell_path  # noqa: E402

R = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "results")
OUT = os.path.join(R, "summary")
os.makedirs(OUT, exist_ok=True)
FIDS = [1] + list(range(3, 31))
DIMS = [10, 30, 50, 100]
GROUPS = {"unimodal": [1, 3], "multimodal": list(range(4, 11)), "hybrid": list(range(11, 21)),
          "composition": list(range(21, 31))}
MAIN = ["fedo_final", "do", "gwo", "woa", "hho", "coa", "sboa", "bka", "rbmo", "cpo"]
EVO = ["fedo_final", "do", "mdo", "rwdo", "lshade", "jso", "cmaes"]


def err(out, spec, fid, dim):
    d = np.load(cell_path(out, spec, fid, dim))
    return np.maximum(d["errors"], ERR_FLOOR), d["seconds"]


def comparison(out_map, specs, dims=DIMS, fids=FIDS, control=0):
    """out_map: spec -> results dir. Returns dict with ranks, tests, W/T/L, mean/std tables."""
    res = {"specs": specs, "dims": {}, "pooled": {}}
    pooled_M = []
    for D in dims:
        E = {s: [err(out_map[s], s, f, D)[0] for f in fids] for s in specs}
        M = np.array([[E[s][i].mean() for s in specs] for i in range(len(fids))])
        S = np.array([[E[s][i].std(ddof=1) for s in specs] for i in range(len(fids))])
        fr = friedman(M)
        holm = holm_vs_control(fr["mean_ranks"], fr["N"], control=control)
        cd = nemenyi_cd(len(specs), fr["N"])
        wtl = {}
        for j, s in enumerate(specs):
            if j == control:
                continue
            marks = [wilcoxon_wtl(E[specs[control]][i], E[s][i])[0] for i in range(len(fids))]
            wtl[s] = {"W": marks.count("+"), "T": marks.count("="), "L": marks.count("-"), "marks": marks}
        grp = {}
        for g, fl in GROUPS.items():
            idx = [fids.index(f) for f in fl if f in fids]
            grp[g] = fr["ranks"][idx].mean(axis=0).tolist()
        res["dims"][D] = dict(mean=M.tolist(), std=S.tolist(), ranks=fr["ranks"].tolist(),
                              mean_ranks=fr["mean_ranks"].tolist(), chi2=fr["chi2"], p_chi2=fr["p_chi2"],
                              ff=fr["ff"], p_ff=fr["p_ff"], holm=holm, cd=cd, wtl=wtl, group_ranks=grp)
        pooled_M.append(M)
    PM = np.vstack(pooled_M)
    fr = friedman(PM)
    res["pooled"] = dict(mean_ranks=fr["mean_ranks"].tolist(), chi2=fr["chi2"], p_chi2=fr["p_chi2"],
                         ff=fr["ff"], p_ff=fr["p_ff"], N=fr["N"],
                         holm=holm_vs_control(fr["mean_ranks"], fr["N"], control=control),
                         cd=nemenyi_cd(len(specs), fr["N"]))
    return res


def runtime(out_map, specs):
    t = {}
    for s in specs:
        secs = [err(out_map[s], s, f, D)[1].mean() for D in DIMS for f in FIDS]
        t[s] = float(np.mean(secs))
    return t


def main():
    C = os.path.join(R, "cec2017")
    main_cmp = comparison({s: C for s in MAIN}, MAIN)
    main_cmp["runtime_s"] = runtime({s: C for s in MAIN}, MAIN)
    json.dump(main_cmp, open(os.path.join(OUT, "main.json"), "w"), indent=1, default=float)

    evo_cmp = comparison({s: C for s in EVO}, EVO)
    evo_cmp["runtime_s"] = runtime({s: C for s in EVO}, EVO)
    json.dump(evo_cmp, open(os.path.join(OUT, "evo.json"), "w"), indent=1, default=float)

    # factorial ablation: V1 = DO, V8 = FEDO
    A = os.path.join(R, "ablation")
    abl = {"V1": ("do", C), "V2": ("fedo_final:prk=True:htg=False:ids=False", A),
           "V3": ("fedo_final:prk=False:htg=True:ids=False", A), "V4": ("fedo_final:prk=False:htg=False:ids=True", A),
           "V5": ("fedo_final:prk=True:htg=True:ids=False", A), "V6": ("fedo_final:prk=True:htg=False:ids=True", A),
           "V7": ("fedo_final:prk=False:htg=True:ids=True", A), "V8": ("fedo_final", C)}
    flags = {"V1": (0, 0, 0), "V2": (1, 0, 0), "V3": (0, 1, 0), "V4": (0, 0, 1), "V5": (1, 1, 0), "V6": (1, 0, 1),
             "V7": (0, 1, 1), "V8": (1, 1, 1)}
    specs = [abl[v][0] for v in abl]
    ab = comparison({abl[v][0]: abl[v][1] for v in abl}, specs, control=7)
    # main effects / interactions on the overall (pooled) mean rank, rank units, negative = improvement
    for key in list(DIMS) + ["pooled"]:
        mr = np.array(ab["dims"][key]["mean_ranks"] if key != "pooled" else ab["pooled"]["mean_ranks"])
        F = np.array([flags[v] for v in abl])
        eff = {}
        for i, nm in enumerate(["PRK", "HTG", "IDS"]):
            eff[nm] = float(mr[F[:, i] == 1].mean() - mr[F[:, i] == 0].mean())
        for (i, a_), (j, b_) in [((0, "PRK"), (1, "HTG")), ((0, "PRK"), (2, "IDS")), ((1, "HTG"), (2, "IDS"))]:
            x = (2 * F[:, i] - 1) * (2 * F[:, j] - 1)
            eff[f"{a_}x{b_}"] = float(mr[x == 1].mean() - mr[x == -1].mean())
        ab.setdefault("effects", {})[str(key)] = eff
    ab["variants"] = {v: {"spec": abl[v][0], "flags": flags[v]} for v in abl}
    json.dump(ab, open(os.path.join(OUT, "ablation.json"), "w"), indent=1, default=float)

    # sensitivity (D = 30, 100): default from the main run
    S_ = os.path.join(R, "sensitivity")
    sens = {}
    for par, vals in [("p_hub", ["0.05", "0.1", "0.2", "0.3"]), ("share", ["0.2", "0.5", "0.9", "rand"])]:
        default = "0.1" if par == "p_hub" else "rand"
        specs = [("fedo_final" if v == default else f"fedo_final:{par}={v}") for v in vals]
        omap = {s: (C if s == "fedo_final" else S_) for s in specs}
        sens[par] = {"values": vals, "cmp": comparison(omap, specs, dims=[30, 100])}
    json.dump(sens, open(os.path.join(OUT, "sensitivity.json"), "w"), indent=1, default=float)

    # digest
    L = []
    def line(s=""):
        L.append(s)
    line("# Results digest\n")
    for title, cmp_, specs in [("Main comparison", main_cmp, MAIN), ("Evolutionary baselines and DO variants", evo_cmp, EVO),
                               ("Ablation (control V8)", ab, [f"V{i}" for i in range(1, 9)])]:
        line(f"## {title}")
        line("| alg | " + " | ".join(f"D={D}" for D in DIMS) + " | pooled |")
        line("|---" * (len(DIMS) + 2) + "|")
        for j, s in enumerate(specs):
            line(f"| {s} | " + " | ".join(f"{cmp_['dims'][D]['mean_ranks'][j]:.2f}" for D in DIMS)
                 + f" | {cmp_['pooled']['mean_ranks'][j]:.2f} |")
        for D in DIMS:
            d = cmp_["dims"][D]
            line(f"- D={D}: chi2={d['chi2']:.1f} p={d['p_chi2']:.2e}; FF={d['ff']:.1f} p={d['p_ff']:.2e}; CD={d['cd']:.2f}")
            if "wtl" in d:
                line("  W/T/L: " + ", ".join(f"{k}: {v['W']}/{v['T']}/{v['L']}" for k, v in d["wtl"].items()))
                line("  Holm p: " + ", ".join(f"{(specs if title != 'Ablation (control V8)' else list(abl))[h['alg']]}: {h['p_holm']:.3g}" for h in d["holm"]))
        line(f"- pooled: chi2={cmp_['pooled']['chi2']:.1f} N={cmp_['pooled']['N']} CD={cmp_['pooled']['cd']:.2f}")
        if "runtime_s" in cmp_:
            line("- runtime (s/run): " + ", ".join(f"{k}: {v:.2f}" for k, v in cmp_["runtime_s"].items()))
        line()
    line("## Ablation effects (rank units; negative = improvement)")
    for k, v in ab["effects"].items():
        line(f"- {k}: " + ", ".join(f"{a}: {b:+.2f}" for a, b in v.items()))
    line("\n## Sensitivity (mean ranks D=30 | D=100 | pooled)")
    for par, d in sens.items():
        for j, v in enumerate(d["values"]):
            c = d["cmp"]
            line(f"- {par}={v}: {c['dims'][30]['mean_ranks'][j]:.2f} | {c['dims'][100]['mean_ranks'][j]:.2f} | {c['pooled']['mean_ranks'][j]:.2f}")
    line("\n## Group ranks of FEDO and DO (main comparison)")
    for D in DIMS:
        g = main_cmp["dims"][D]["group_ranks"]
        line(f"- D={D}: " + "; ".join(f"{k}: FEDO {v[0]:.2f}, DO {v[1]:.2f}, best other {min(v[2:]):.2f}" for k, v in g.items()))
    open(os.path.join(OUT, "digest.md"), "w", encoding="utf-8").write("\n".join(L))
    print("\n".join(L))


if __name__ == "__main__":
    main()
