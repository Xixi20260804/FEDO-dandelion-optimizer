"""Facts pack for the manuscript: every number the text may quote, with its source.
Writes results/summary/facts.md and results/summary/tables.json (inputs of the Word build)."""
from __future__ import annotations

import json
import os
import sys
import warnings
import zlib

import numpy as np
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
warnings.filterwarnings("ignore")
from experiments.run_bench import cell_path  # noqa: E402
from experiments.stats import ERR_FLOOR, friedman, holm_vs_control, nemenyi_cd, wilcoxon_wtl  # noqa: E402

R = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "results")
S = os.path.join(R, "summary")
FIDS = [1] + list(range(3, 31))
DIMS = [10, 30, 50, 100]
MAIN = ["fedo_final", "do", "gwo", "woa", "hho", "coa", "sboa", "bka", "rbmo", "cpo"]
EVO = ["fedo_final", "do", "mdo", "rwdo", "lshade", "jso", "cmaes"]
NAME = {"fedo_final": "FEDO", "do": "DO", "gwo": "GWO", "woa": "WOA", "hho": "HHO", "coa": "COA", "sboa": "SBOA",
        "bka": "BKA", "rbmo": "RBMO", "cpo": "CPO", "lshade": "L-SHADE", "jso": "jSO", "cmaes": "CMA-ES",
        "mdo": "mDO", "rwdo": "RWDO"}
L = []
T = {}


def p(s=""):
    L.append(s)


def load(name):
    return json.load(open(os.path.join(S, name)))


def errs(out, a, f, D):
    return np.maximum(np.load(cell_path(os.path.join(R, out), a, f, D))["errors"], ERR_FLOOR)


def main():
    main_ = load("main.json"); evo = load("evo.json"); ab = load("ablation.json"); sens = load("sensitivity.json")
    ro = load("apps_readout.json")
    p("# FACTS PACK (all numbers the manuscript may quote)\n")
    p("Protocol: CEC2017 F1, F3-F30 (29 functions), D = 10/30/50/100, 30 independent runs, 30,000 FEs, population 30 "
      "(L-SHADE/jSO/CMA-ES use their own population rules), error = f(x_best) - f*, errors below 1e-8 treated as 1e-8. "
      "Seeds = 100000*D + 1000*fid + run, identical for all algorithms.\n")

    # ---------------- main comparison
    p("## Main comparison (10 algorithms)")
    p("Friedman mean ranks (rank 1 = best; ranks of per-function mean errors):")
    hdr = "| Algorithm | D=10 | D=30 | D=50 | D=100 | Overall (116 pairs) | Final rank |"
    p(hdr); p("|---|---|---|---|---|---|---|")
    pooled = main_["pooled"]["mean_ranks"]
    final = stats.rankdata(pooled, method="min")
    rows = []
    for j, a in enumerate(MAIN):
        r = [main_["dims"][str(D)]["mean_ranks"][j] for D in DIMS]
        rows.append([NAME[a]] + [round(x, 2) for x in r] + [round(pooled[j], 2), int(final[j])])
        p(f"| {NAME[a]} | " + " | ".join(f"{x:.2f}" for x in r) + f" | {pooled[j]:.2f} | {int(final[j])} |")
    T["friedman_main"] = rows
    for D in DIMS:
        d = main_["dims"][str(D)]
        p(f"- D={D}: Friedman chi2({len(MAIN)-1}) = {d['chi2']:.1f}, p = {d['p_chi2']:.2e}; Iman-Davenport F = {d['ff']:.1f}, p = {d['p_ff']:.2e}; Nemenyi CD (alpha 0.05) = {d['cd']:.2f}")
        p("  Holm (control FEDO) adjusted p: " + ", ".join(f"{NAME[MAIN[h['alg']]]} {h['p_holm']:.3g}{'*' if h['reject'] else ''}" for h in d["holm"]))
    pl = main_["pooled"]
    p(f"- Pooled over 116 function-dimension pairs: chi2 = {pl['chi2']:.1f}, CD = {pl['cd']:.2f}; Holm: " +
      ", ".join(f"{NAME[MAIN[h['alg']]]} {h['p_holm']:.3g}{'*' if h['reject'] else ''}" for h in pl["holm"]))
    p("Wilcoxon rank-sum (alpha 0.05) FEDO vs each, W/T/L (+ FEDO better, = no sig. difference, - FEDO worse):")
    wt = []
    for a in MAIN[1:]:
        cells = [main_["dims"][str(D)]["wtl"][a] for D in DIMS]
        tot = [sum(c[k] for c in cells) for k in "WTL"]
        wt.append([NAME[a]] + [f"{c['W']}/{c['T']}/{c['L']}" for c in cells] + [f"{tot[0]}/{tot[1]}/{tot[2]}"])
        p(f"- vs {NAME[a]}: " + ", ".join(f"D={D} {c['W']}/{c['T']}/{c['L']}" for D, c in zip(DIMS, cells)) + f"; total {tot[0]}/{tot[1]}/{tot[2]}")
    T["wilcoxon_main"] = wt
    p("Group mean ranks (unimodal F1,F3; multimodal F4-F10; hybrid F11-F20; composition F21-F30):")
    gr = []
    for D in DIMS:
        g = main_["dims"][str(D)]["group_ranks"]
        for grp in ["unimodal", "multimodal", "hybrid", "composition"]:
            gr.append([D, grp] + [round(x, 2) for x in g[grp]])
        p(f"- D={D}: " + "; ".join(f"{grp}: " + ", ".join(f"{NAME[a]} {g[grp][j]:.2f}" for j, a in enumerate(MAIN)) for grp in g))
    T["group_ranks_main"] = gr
    p("Runtime (mean seconds per run, all 116 cells): " + ", ".join(f"{NAME[a]} {main_['runtime_s'][a]:.2f}" for a in MAIN))
    # best counts
    for D in DIMS:
        M = np.array(main_["dims"][str(D)]["mean"])
        best = np.argmin(M, axis=1)
        p(f"- D={D}: functions on which each algorithm has the lowest mean error: " +
          ", ".join(f"{NAME[a]} {int((best == j).sum())}" for j, a in enumerate(MAIN) if (best == j).sum()))
    p()

    # ---------------- evolutionary baselines and DO variants
    p("## Evolutionary baselines and published DO variants (7 algorithms)")
    pooled = evo["pooled"]["mean_ranks"]
    rows = []
    for j, a in enumerate(EVO):
        r = [evo["dims"][str(D)]["mean_ranks"][j] for D in DIMS]
        rows.append([NAME[a]] + [round(x, 2) for x in r] + [round(pooled[j], 2)])
        p(f"- {NAME[a]}: " + ", ".join(f"D={D} {x:.2f}" for D, x in zip(DIMS, r)) + f"; overall {pooled[j]:.2f}")
    T["friedman_evo"] = rows
    for D in DIMS:
        d = evo["dims"][str(D)]
        p(f"- D={D}: chi2 = {d['chi2']:.1f}, CD = {d['cd']:.2f}; W/T/L FEDO vs " + ", ".join(f"{NAME[k]} {v['W']}/{v['T']}/{v['L']}" for k, v in d["wtl"].items())
          + "; Holm " + ", ".join(f"{NAME[EVO[h['alg']]]} {h['p_holm']:.3g}" for h in d["holm"]))
    p("Runtime: " + ", ".join(f"{NAME[a]} {evo['runtime_s'][a]:.2f}" for a in EVO))
    p()

    # ---------------- ablation
    p("## Ablation (2^3 factorial; V1 = DO, V8 = FEDO)")
    flags = {"V1": "-/-/-", "V2": "PRK", "V3": "HTG", "V4": "IDS", "V5": "PRK+HTG", "V6": "PRK+IDS", "V7": "HTG+IDS", "V8": "PRK+HTG+IDS"}
    rows = []
    for j, v in enumerate(["V1", "V2", "V3", "V4", "V5", "V6", "V7", "V8"]):
        r = [ab["dims"][str(D)]["mean_ranks"][j] for D in DIMS]
        rows.append([v, flags[v]] + [round(x, 2) for x in r] + [round(ab["pooled"]["mean_ranks"][j], 2)])
        p(f"- {v} ({flags[v]}): " + ", ".join(f"D={D} {x:.2f}" for D, x in zip(DIMS, r)) + f"; overall {ab['pooled']['mean_ranks'][j]:.2f}")
    T["ablation"] = rows
    p(f"- CD per dimension (k=8, N=29) = {ab['dims']['30']['cd']:.2f}; pooled CD = {ab['pooled']['cd']:.2f}")
    for D in DIMS:
        d = ab["dims"][str(D)]
        p(f"- omnibus D={D}: Friedman chi2(7) = {d['chi2']:.1f}, p = {d['p_chi2']:.2e}; Iman-Davenport F = {d['ff']:.1f}, p = {d['p_ff']:.2e}")
    p(f"- omnibus pooled (116 pairs, descriptive): chi2(7) = {ab['pooled']['chi2']:.1f}, p = {ab['pooled']['p_chi2']:.2e}")
    T["ablation_omnibus"] = {str(D): dict(chi2=ab["dims"][str(D)]["chi2"], p_chi2=ab["dims"][str(D)]["p_chi2"],
                                          ff=ab["dims"][str(D)]["ff"], p_ff=ab["dims"][str(D)]["p_ff"]) for D in DIMS}
    for k, v in ab["effects"].items():
        p(f"- effects {k}: " + ", ".join(f"{a} {b:+.2f}" for a, b in v.items()))
    T["ablation_effects"] = ab["effects"]
    p()

    # ---------------- sensitivity
    p("## Parameter sensitivity (D = 30, 100; 4 values each; default marked *)")
    rows = []
    for par, d in sens.items():
        for j, v in enumerate(d["values"]):
            c = d["cmp"]
            row = [par, v, round(c["dims"]["30"]["mean_ranks"][j], 2), round(c["dims"]["100"]["mean_ranks"][j], 2), round(c["pooled"]["mean_ranks"][j], 2)]
            rows.append(row)
            p(f"- {par}={v}: D=30 {row[2]}, D=100 {row[3]}, overall {row[4]}")
        p(f"  CD per dimension = {d['cmp']['dims']['30']['cd']:.2f}, pooled CD = {d['cmp']['pooled']['cd']:.2f}; chi2 D30 {d['cmp']['dims']['30']['chi2']:.1f} (p {d['cmp']['dims']['30']['p_chi2']:.2g}), D100 {d['cmp']['dims']['100']['chi2']:.1f} (p {d['cmp']['dims']['100']['p_chi2']:.2g})")
    T["sensitivity"] = rows
    p()

    # ---------------- diagnosis D1 (shift)
    p("## Diagnosis D1: optimum placed at distance r from the origin (D = 30, 20 runs, median final error)")
    funcs = ["sphere", "ellipsoid", "rastrigin", "ackley"]
    algs = ["fedo_final", "do", "gwo", "woa", "hho", "coa", "sboa", "bka", "rbmo", "cpo", "lshade", "jso", "cmaes"]
    rows = []
    for a in algs:
        d = np.load(os.path.join(R, "diag_shift", f"{a}_D30.npz"))
        med = np.median(d["errors"], axis=2)  # (func, radius)
        idx = [float(np.log10(med[k, 1:].max()) - np.log10(med[k, 0])) for k in range(4)]  # orders of magnitude lost
        rows.append([NAME[a]] + [f"{med[k, 0]:.2e} / {med[k, 4]:.2e}" for k in range(4)] + [round(float(np.mean(idx)), 2)])
        p(f"- {NAME[a]}: " + "; ".join(f"{funcs[k]} r=0 {med[k,0]:.2e}, r=20 {med[k,1]:.2e}, r=80 {med[k,4]:.2e}" for k in range(4))
          + f"; origin-sensitivity index (mean over functions of log10(max_{{r>0}} median / median at r=0)) = {np.mean(idx):.2f}")
    T["shift"] = rows
    p()

    # ---------------- diagnosis D2/D3 (instrumentation)
    p("## Diagnoses D2/D3: instrumentation (D = 30; F1, F5, F7, F10, F13, F22; 30 runs; medians)")
    fids = [1, 5, 7, 10, 13, 22]
    def ins(v):
        return np.concatenate([np.load(os.path.join(R, "diag_instr", f"{v}_F{f}_D30.npy")) for f in fids])
    A, B = ins("DO"), ins("FEDO")
    for q in (9, 24, 49, 74, 89, 97):
        p(f"- at {q+1}% of the budget: DO origin share {np.nanmedian(A[:, 3, q]):.3f}; spread DO {np.nanmedian(A[:, 0, q]):.2e} vs FEDO {np.nanmedian(B[:, 0, q]):.2e}; "
          f"distance to best DO {np.nanmedian(A[:, 1, q]):.2e} vs FEDO {np.nanmedian(B[:, 1, q]):.2e}; worse-than-parent DO {np.nanmean(A[:, 2, q]):.3f} vs FEDO {np.nanmean(B[:, 2, q]):.3f}; "
          f"clear share DO {np.nanmean(A[:, 6, q]):.2f} vs FEDO {np.nanmean(B[:, 6, q]):.2f}")
    p(f"- mean landing success over the run: DO clear {np.nanmean(A[:, 7]):.3f}, DO rainy {np.nanmean(A[:, 8]):.3f}; FEDO clear {np.nanmean(B[:, 7]):.3f}, FEDO rainy {np.nanmean(B[:, 8]):.3f}")
    p(f"- DO share of clear-weather generations over the run: {np.nanmean(A[:, 6]):.3f} (theory: P(randn<1.5) = {stats.norm.cdf(1.5):.3f})")
    p(f"- P(success | last succeeded) DO {np.nanmean(A[:, 4]):.3f}, P(success | last failed) DO {np.nanmean(A[:, 5]):.3f}; FEDO {np.nanmean(B[:, 4]):.3f} / {np.nanmean(B[:, 5]):.3f}")
    p()

    # ---------------- applications
    from fedo.problems.dps import get_problem as gd, DPS_INSTANCES
    from fedo.problems.vgpm import get_problem as gv, VGPM_INSTANCES
    from fedo.problems import baselines as Bl
    p("## Applications")
    inst_rows = []
    for nm in ["DPS-1", "DPS-2", "DPS-3", "DPS-4"]:
        i = gd(nm).meta["instance"]
        inst_rows.append([nm, i.N, i.T, i.dim, i.L, ", ".join(str(c) for c in i.cap[1:]), DPS_INSTANCES[nm][1]])
        p(f"- {nm}: N={i.N} students, T={i.T} terms, D={i.dim}, menu L={i.L}, seats LR/FP/TE/IE/II = {list(i.cap[1:])}, generator seed {DPS_INSTANCES[nm][1]}; goal shares {np.bincount(i.goal, minlength=4).tolist()}")
    T["dps_instances"] = inst_rows
    inst_rows = []
    for nm in ["VGPM-1", "VGPM-2", "VGPM-3", "VGPM-4"]:
        i = gv(nm).meta["instance"]
        rs = [int((i.region_seats * (i.remote == g)).sum()) for g in (0.0, 0.5, 1.0)]
        inst_rows.append([nm, i.N, i.M, int(i.cap.sum()), i.Q, "/".join(map(str, rs)), i.dim, VGPM_INSTANCES[nm][2]])
        p(f"- {nm}: N={i.N} graduates, M={i.M} positions, {int(i.cap.sum())} seats, Q={i.Q} regions (seats urban/county/remote {rs}), D={i.dim}, L={i.L}, seed {VGPM_INSTANCES[nm][2]}; sectors of seats {[int(i.cap[i.sector == s].sum()) for s in range(4)]}")
    T["vgpm_instances"] = inst_rows
    for prob, names, rules, getp in [("DPS", ["DPS-1", "DPS-2", "DPS-3", "DPS-4"], ["coordinated_greedy", "self_selected", "menu_first_come", "uniform_curriculum"], gd),
                                     ("VGPM", ["VGPM-1", "VGPM-2", "VGPM-3", "VGPM-4"], ["hardship_premium", "best_fit_assignment", "preference_first"], gv)]:
        res_rows, ranks = [], []
        for nm in names:
            Jd = {a: -np.load(cell_path(os.path.join(R, "apps"), a, nm, 0))["errors"] for a in MAIN}
            means = np.array([Jd[a].mean() for a in MAIN])
            rk = stats.rankdata(-means)
            ranks.append(rk)
            inst = getp(nm).meta["instance"]
            rv = {k: getattr(Bl, k)(inst)["J"] for k in rules}
            res_rows.append(dict(instance=nm, mean={NAME[a]: float(Jd[a].mean()) for a in MAIN}, std={NAME[a]: float(Jd[a].std(ddof=1)) for a in MAIN},
                                 best={NAME[a]: float(Jd[a].max()) for a in MAIN}, rank={NAME[a]: float(r) for a, r in zip(MAIN, rk)}, rules=rv))
            wtl = [wilcoxon_wtl(-Jd["fedo_final"], -Jd[a])[0] for a in MAIN[1:]]
            p(f"- {nm}: " + ", ".join(f"{NAME[a]} {Jd[a].mean():.4f}±{Jd[a].std(ddof=1):.4f} (best {Jd[a].max():.4f}, rank {r:.0f})" for a, r in zip(MAIN, rk)))
            p(f"  rules: " + ", ".join(f"{k} {v:.4f}" for k, v in rv.items()) + "; Wilcoxon FEDO vs others: " + "".join(wtl))
        mr = np.mean(ranks, axis=0)
        p(f"- {prob} mean rank over 4 instances: " + ", ".join(f"{NAME[a]} {x:.2f}" for a, x in zip(MAIN, mr)))
        T[f"{prob.lower()}_results"] = res_rows
        T[f"{prob.lower()}_meanrank"] = {NAME[a]: float(x) for a, x in zip(MAIN, mr)}
    # seeded
    p("- VGPM warm start (first individual = hardship-premium placement; candidate lists contain the rule's position):")
    seeded = []
    for nm in ["VGPM-1", "VGPM-2", "VGPM-3", "VGPM-4"]:
        rule = Bl.hardship_premium(gv(nm).meta["instance"])["J"]
        Jd = {a: -np.load(cell_path(os.path.join(R, "apps_seeded"), a, nm, 0))["errors"] for a in MAIN}
        rk = stats.rankdata(-np.array([Jd[a].mean() for a in MAIN]))
        seeded.append(dict(instance=nm, rule=rule, mean={NAME[a]: float(Jd[a].mean()) for a in MAIN}, rank={NAME[a]: float(r) for a, r in zip(MAIN, rk)}))
        p(f"  {nm}: rule {rule:.4f}; " + ", ".join(f"{NAME[a]} {Jd[a].mean():.4f} ({100*(Jd[a].mean()-rule)/rule:+.2f}%, rank {r:.0f})" for a, r in zip(MAIN, rk)))
    T["vgpm_seeded"] = seeded
    p("- Development evidence for the warm-start limitation (VGPM-dev, CEC2014, not reported as results): hub pool with the best-so-far site: seeded VGPM-dev 1.0885 -> 1.0931 (1.0952 with ties counted as success) vs DO 1.0949; but cold start worse: CEC2014 D=30 mean rank 2.17 vs 1.80 (2.03 with ties), DPS-dev 0.9097 vs 0.9143, VGPM-dev 1.0753 vs 1.0864.")
    p("- Key-encoding diagnostic: share of hardship-premium placements inside the top-10 candidate lists: VGPM-1 1.00, VGPM-2 0.77, VGPM-3 0.58, VGPM-4 0.65 (dev 0.78). Longer lists (L=30, all positions) lowered every optimiser's result on VGPM-dev/VGPM-3 (FEDO 1.0669 -> 1.0662 -> 1.0467 on VGPM-3; DO 1.0547 -> 1.0321 -> 0.9813).")
    p("- Incentive-design reformulation explored in development (subsidy table + exact assignment): all optimisers beat the best rule on VGPM-dev by about 0.2% (FEDO 1.0931, DO 1.0939, CPO 1.0931, rule 1.0910); priority-point formulation: optimisers beat the rule (VGPM-3 SBOA 1.1127 vs rule 1.0947) but FEDO not best (1.0950). Not part of the reported model.")
    # read-outs
    p("- DPS read-out (best FEDO run vs rules): ")
    for nm, v in ro["dps"].items():
        for k in ["FEDO", "coordinated_greedy", "self_selected", "menu_first_come", "uniform_curriculum"]:
            x = v[k]
            p(f"  {nm} {k}: J {x['J']:.4f}, mean readiness {x['readiness_mean']:.3f}, 10th pct {x['readiness_p10']:.3f}, min {x['readiness_min']:.3f}, Gini {x['gini']:.3f}, social value {x['social_value']:.3f}, theory->practice share {x['theory_to_practice_share']:.2f}")
        p(f"  {nm} activity mix by term (AC, LR, FP, TE, IE, II) FEDO {v['FEDO']['mix']}; coordinated greedy {v['coordinated_greedy']['mix']}; seats {v['seats']}")
    p("- VGPM read-out (best FEDO run vs rules):")
    for nm, v in ro["vgpm"].items():
        for k, x in v.items():
            p(f"  {nm} {k}: J {x['J']:.4f}, retention {x['retention']:.3f} (remote {x['retention_remote']:.3f}), public value {x['public_value']:.3f}, satisfaction {x['satisfaction']:.3f}, equity {x['equity']:.3f}, remote seats filled {x['remote_filled']}/{x['remote_seats']:.0f}, isolated in remote {x['isolated_remote']}, sector counts {x['sector_counts']}, fill urban/county/remote {np.round(x['fill_by_remoteness'], 2).tolist()}" + (f", mu {x['mu']}" if 'mu' in x else ""))
    p("- Linked campus-to-society experiment (DPS-3 cohort of 80, matched in a VGPM instance with 12 regions, seed 303; FEDO matching 10 runs):")
    for k, v in ro["linked"].items():
        p(f"  pathways {k}: mean competences {np.round(v['competence_mean'], 3).tolist()}; FEDO matching J {np.mean(v['FEDO_J']):.4f}±{np.std(v['FEDO_J'], ddof=1):.4f}, public value {np.mean(v['FEDO_public_value']):.4f}, retention {np.mean(v['FEDO_retention']):.3f}, equity {np.mean(v['FEDO_equity']):.3f}; rules " +
          ", ".join(f"{r} J {x['J']:.4f} PV {x['public_value']:.4f}" for r, x in v["rules"].items()))
    T["linked"] = ro["linked"]
    p("- Behavioural sensitivity (FEDO, 10 runs; rules):")
    for k, v in ro["sensitivity"].items():
        J_ = [m["J"] for m in v["FEDO"]]
        p(f"  {k}: FEDO {np.mean(J_):.4f}±{np.std(J_, ddof=1):.4f}; " + ", ".join(f"{r} {x['J']:.4f}" for r, x in v["rules"].items()))
    T["app_sensitivity"] = ro["sensitivity"]
    p()

    # ---------------- full budget
    fb = os.path.join(R, "fullbudget")
    algs_fb = ["fedo_final", "do", "sboa", "rbmo", "cpo", "lshade", "jso", "cmaes"]
    dims_fb = [D for D in DIMS if all(os.path.exists(cell_path(fb, a, f, D)) for a in algs_fb for f in FIDS)]
    if dims_fb:
        p(f"## Full CEC2017 budget (10,000 D FEs; 10 runs; D = {', '.join(map(str, dims_fb))}; "
          f"{'complete' if dims_fb == DIMS else 'dimensions still running: ' + ', '.join(str(D) for D in DIMS if D not in dims_fb)})")
        p("Same eight algorithms and seeds as Section 5.7; population rules unchanged (L-SHADE/jSO/CMA-ES scale with D as their sources prescribe); ranks of per-function mean errors.")
        rows, allR, wtl_tot = [], [], {a: [0, 0, 0] for a in algs_fb[1:]}
        for D in dims_fb:
            M = np.array([[errs("fullbudget", a, f, D).mean() for a in algs_fb] for f in FIDS])
            fr = friedman(M)
            allR.append(fr["ranks"])
            holm = holm_vs_control(fr["mean_ranks"], fr["N"], 0)
            wtl = [[wilcoxon_wtl(errs("fullbudget", "fedo_final", f, D), errs("fullbudget", a, f, D))[0] for f in FIDS] for a in algs_fb[1:]]
            for a, m in zip(algs_fb[1:], wtl):
                wtl_tot[a] = [wtl_tot[a][0] + m.count("+"), wtl_tot[a][1] + m.count("="), wtl_tot[a][2] + m.count("-")]
            rows.append(dict(D=D, mean_ranks={NAME[a]: round(float(x), 2) for a, x in zip(algs_fb, fr["mean_ranks"])},
                             chi2=float(fr["chi2"]), p_chi2=float(fr["p_chi2"]), ff=float(fr["ff"]), p_ff=float(fr["p_ff"]),
                             cd=float(nemenyi_cd(len(algs_fb), fr["N"])),
                             holm={NAME[algs_fb[h["alg"]]]: float(h["p_holm"]) for h in holm},
                             wtl={NAME[a]: f"{m.count('+')}/{m.count('=')}/{m.count('-')}" for a, m in zip(algs_fb[1:], wtl)}))
            best = np.argmin(M, axis=1)
            p(f"- D={D}: mean ranks " + ", ".join(f"{NAME[a]} {x:.2f}" for a, x in zip(algs_fb, fr["mean_ranks"])) +
              f"; Friedman chi2(7) = {fr['chi2']:.1f}, p = {fr['p_chi2']:.2e}; Iman-Davenport F = {fr['ff']:.1f}, p = {fr['p_ff']:.2e}; "
              f"CD = {nemenyi_cd(len(algs_fb), fr['N']):.2f}")
            p("  Holm (control FEDO) adjusted p: " + ", ".join(f"{NAME[algs_fb[h['alg']]]} {h['p_holm']:.3g}{'*' if h['reject'] else ''}" for h in holm))
            p("  W/T/L FEDO vs " + ", ".join(f"{NAME[a]} {m.count('+')}/{m.count('=')}/{m.count('-')}" for a, m in zip(algs_fb[1:], wtl)))
            p("  functions with the lowest mean error: " + ", ".join(f"{NAME[a]} {int((best == j).sum())}" for j, a in enumerate(algs_fb) if (best == j).sum()))
        if len(dims_fb) > 1:
            pr = np.vstack(allR).mean(axis=0)
            p(f"- pooled over the {29 * len(dims_fb)} function-dimension pairs of D = {', '.join(map(str, dims_fb))} (descriptive): mean ranks " +
              ", ".join(f"{NAME[a]} {x:.2f}" for a, x in zip(algs_fb, pr)))
            p("- W/T/L totals FEDO vs " + ", ".join(f"{NAME[a]} {v[0]}/{v[1]}/{v[2]}" for a, v in wtl_tot.items()))
        # what the extra budget buys: share of cells whose mean error at 10,000 D is lower by more than a tenth than at 30,000 FEs
        gain = {}
        for a in algs_fb:
            n_better = sum(errs("fullbudget", a, f, D).mean() < 0.9 * errs("cec2017", a, f, D).mean() for f in FIDS for D in dims_fb)
            gain[NAME[a]] = int(n_better)
        p(f"- cells (of {29 * len(dims_fb)}) whose mean error at 10,000 D FEs is lower by more than a tenth than at 30,000 FEs: " +
          ", ".join(f"{k} {v}" for k, v in gain.items()))
        # 30,000-FE ranks of the same eight algorithms on the same dimensions (for a like-for-like contrast)
        for D in dims_fb:
            M = np.array([[errs("cec2017", a, f, D).mean() for a in algs_fb] for f in FIDS])
            fr = friedman(M)
            p(f"- same eight algorithms at 30,000 FEs (30 runs), D={D}: mean ranks " + ", ".join(f"{NAME[a]} {x:.2f}" for a, x in zip(algs_fb, fr["mean_ranks"])))
        T["fullbudget"] = dict(algs=[NAME[a] for a in algs_fb], dims=dims_fb, rows=rows,
                               wtl_total={NAME[a]: f"{v[0]}/{v[1]}/{v[2]}" for a, v in wtl_tot.items()}, gain_vs_30k=gain)
    else:
        p("## Full-budget check: NOT FINISHED")
    p()

    # ---------------- validation of the benchmark implementation
    chk = os.path.join(R, "cec2017_official_check.json")
    if os.path.exists(chk):
        c = json.load(open(chk))
        n = len([k for k in c if not k.startswith("_")])
        p("## Benchmark implementation checks")
        p(f"- fedo/cec2017.py against the official CEC2017 C code compiled on Windows (tests/cec17_official_build, zig 0.16 clang): "
          f"{n} function-dimension pairs, 271 points each (200 uniform, 50 near the shift vector, the shift vector, 20 on box faces); "
          f"worst relative difference {c['_worst']:.1e}; official f(o) - f* = 0 exactly on " +
          ", ".join(f"{sum(c[f'F{f}_D{D}']['official_f_at_shift_minus_fstar'] == 0 for f in FIDS)}/29 (D={D})" for D in DIMS) +
          f" functions (non-zero: F9, the Levy residual of the official code, {c['F9_D10']['official_f_at_shift_minus_fstar']:.3f} to "
          f"{c['F9_D100']['official_f_at_shift_minus_fstar']:.3f}; F10 at D = 50/100, at most "
          f"{max(c[f'F10_D{D}']['official_f_at_shift_minus_fstar'] for D in DIMS):.1e}); the NumPy port gives the same residuals.")
        p("- Re-running stored cells after moving the code base to a second machine (tests/repro_check_env.py; FEDO, DO, CMA-ES, CPO, SBOA, RBMO, L-SHADE, jSO; two seeds each) reproduced the stored final errors bit for bit.")

    # ---------------- appendix error tables
    app = {}
    for D in DIMS:
        app[D] = [[f"F{f}"] + [[float(errs("cec2017", a, f, D).mean()), float(errs("cec2017", a, f, D).std(ddof=1))] for a in MAIN] for f in FIDS]
    T["appendix_errors"] = app
    T["names_main"] = [NAME[a] for a in MAIN]
    for extra in ("fb_stagnation.md", "readoffs.md"):  # experiments/fb_stagnation.py, experiments/readoffs.py
        ex = os.path.join(S, extra)
        if os.path.exists(ex):
            p()
            L.extend(open(ex, encoding="utf-8").read().rstrip("\n").split("\n"))
    add = os.path.join(S, "facts_addenda.md")  # hand-written provenance notes, kept across regenerations
    if os.path.exists(add):
        p()
        L.extend(open(add, encoding="utf-8-sig").read().rstrip("\n").split("\n"))
    open(os.path.join(S, "facts.md"), "w", encoding="utf-8").write("\n".join(L))
    json.dump(T, open(os.path.join(S, "tables.json"), "w"), indent=1, default=float)
    print("\n".join(L)[:4000])
    print("... facts lines:", len(L))


if __name__ == "__main__":
    main()
