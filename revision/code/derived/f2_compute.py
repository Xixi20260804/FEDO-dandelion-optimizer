"""Group F2: derived numbers for Section 6.4 (E8 linked assessment) from facts_rev_link.json.
usage: python f2_compute.py  -> prints and writes rev1/draft/tmp/f2_compute.txt"""
import json
import os
ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..")).replace("\\", "/")
L = json.load(open(ROOT + "/revision/results/summary/facts_rev_link.json", encoding="utf-8"))["link"]
C = list(L.keys())
OPT = ["FEDO", "L-SHADE", "jSO", "CMA-ES"]
RULES = ["coordinated_greedy", "menu_first_come", "self_selected", "uniform_curriculum"]
MILP = ["milp_menu", "milp_full"]
out = []
def pr(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

def holm(ps):
    k = len(ps); order = sorted(range(k), key=lambda i: ps[i]); adj = [0] * k; run = 0
    for r, i in enumerate(order):
        run = max(run, min(1.0, ps[i] * (k - r))); adj[i] = run
    return adj

M = {"hp": "J_hp", "ls": "J_ls", "fedo": "J_fedo"}
# 1. Holm within cohort and matching method over the three comparisons of FEDO plans
pr("## 1. rank-sum p (unadjusted -> Holm over 3 comparisons per cohort and matching method); direction = sign(FEDO mean - other mean)")
cnt = {m: {o: 0 for o in OPT[1:]} for m in M}
maxadj = {m: {o: 0 for o in OPT[1:]} for m in M}
minadj = {m: {o: 1 for o in OPT[1:]} for m in M}
holm_tab = {}
for c in C:
    T = L[c]["tests"]; S = L[c]["sources"]
    for m, key in M.items():
        ps = [T[f"{o}|J_{m}"] for o in OPT[1:]]
        adj = holm(ps)
        for o, p, a in zip(OPT[1:], ps, adj):
            diff = S["FEDO"][key + "_mean"] - S[o][key + "_mean"]
            holm_tab[(c, m, o)] = (p, a, diff)
            if a < 0.05 and diff > 0: cnt[m][o] += 1
            if a < 0.05 and diff < 0: pr("   !! significant against FEDO", c, m, o)
            maxadj[m][o] = max(maxadj[m][o], a); minadj[m][o] = min(minadj[m][o], a)
        pr(c, m, " ".join(f"{o}: p={p:.2g} pH={a:.2g} d={d:+.4f}" for o, (p, a, d) in
                             ((o, holm_tab[(c, m, o)]) for o in OPT[1:])))
pr("count of cohorts with FEDO plans significantly higher (Holm<0.05):", cnt)
pr("max Holm p:", {m: {o: round(v, 4) for o, v in d.items()} for m, d in maxadj.items()})
pr("min Holm p:", {m: {o: f"{v:.2g}" for o, v in d.items()} for m, d in minadj.items()})
# unadjusted ranges for ls
pr("ls unadjusted max p L-SHADE/jSO:", max(L[c]["tests"][f"{o}|J_ls"] for c in C for o in ("L-SHADE", "jSO")),
   " min p CMA-ES:", min(L[c]["tests"]["CMA-ES|J_ls"] for c in C))

# 2. mean ls higher than L-SHADE and jSO in all six?
pr("## 2. orders by mean J_sched and mean J_ls among the four optimisers")
for c in C:
    S = L[c]["sources"]
    o_s = sorted(OPT, key=lambda o: -S[o]["J_sched_mean"]); o_l = sorted(OPT, key=lambda o: -S[o]["J_ls_mean"])
    o_h = sorted(OPT, key=lambda o: -S[o]["J_hp_mean"]); o_f = sorted(OPT, key=lambda o: -S[o]["J_fedo_mean"])
    pr(c, "sched:", o_s, "ls:", o_l, "hp:", o_h, "fedo:", o_f)
# 3. spreads
pr("## 3. spreads under ls")
sp, unif, milpgap, uni_vs_min = [], [], [], []
for c in C:
    S = L[c]["sources"]
    ms = [S[o]["J_ls_mean"] for o in OPT]
    sp.append(max(ms) - min(ms))
    unif.append(max(ms) - S["uniform_curriculum"]["J_ls_mean"]); uni_vs_min.append(min(ms) - S["uniform_curriculum"]["J_ls_mean"])
    mb = max(S[k]["J_ls_mean"] for k in MILP)
    milpgap.append(mb - max(ms))
    pr(c, f"spread opt means {max(ms)-min(ms):.4f}; MILP best - best opt mean {mb-max(ms):+.4f}; best opt mean - uniform {max(ms)-S['uniform_curriculum']['J_ls_mean']:.4f}; lowest opt mean - uniform {min(ms)-S['uniform_curriculum']['J_ls_mean']:.4f}")
pr(f"range spread {min(sp):.4f}-{max(sp):.4f}; MILP above best opt mean {min(milpgap):.4f}-{max(milpgap):.4f}; uniform below lowest opt mean {min(uni_vs_min):.4f}-{max(uni_vs_min):.4f}; below highest {min(unif):.4f}-{max(unif):.4f}")
# scheduling-J spread
for c in C:
    S = L[c]["sources"]
    ms = [S[o]["J_sched_mean"] for o in OPT]
    pr(c, f"sched spread among opt means {max(ms)-min(ms):.4f}; SDs {[round(S[o]['J_sched_sd'],4) for o in OPT]}; ls SDs {[round(S[o]['J_ls_sd'],4) for o in OPT]}")
# 4. Spearman
pr("## 4. Spearman rho sched vs ls")
rhos = [L[c]["sources"][o]["rho_sched_ls"] for c in C for o in OPT]
pr(f"min {min(rhos):.2f} max {max(rhos):.2f}; n<0: {sum(r < 0 for r in rhos)} of {len(rhos)}")
# 5. MILP highest?
pr("## 5. highest matched J by source (means for optimisers, single plans otherwise)")
for m, key in M.items():
    for c in C:
        S = L[c]["sources"]
        vals = {s: S[s][key + "_mean"] for s in S}
        top = max(vals, key=vals.get)
        pr(m, c, "top:", top, f"{vals[top]:.4f}", " milp_menu", f"{vals['milp_menu']:.4f}", "milp_full", f"{vals['milp_full']:.4f}")
# 6. best-of-30 (equal effort)
pr("## 6. best-of-30 plans")
for m, key in M.items():
    k2 = key  # best dict keys J_hp etc.
    wins = {o: 0 for o in OPT}; milp_above = 0; below_mean = 0
    for c in C:
        S = L[c]["sources"]
        b = {o: S[o]["best"][k2] for o in OPT}
        top = max(b, key=b.get); wins[top] += 1
        mb = max(S[k]["best"][k2] for k in MILP)
        if mb > max(b.values()): milp_above += 1
        pr(m, c, " ".join(f"{o} {b[o]:.4f}" for o in OPT), "| top", top, "| MILP best", f"{mb:.4f}")
        if m == "ls":
            for o in OPT:
                if S[o]["best"][k2] < S[o][key + "_mean"]:
                    below_mean += 1
                    pr("    best-of-30 below own mean:", c, o, f"{S[o]['best'][k2]:.4f} < {S[o][key + '_mean']:.4f}")
    pr(m, "wins among optimisers' best plans:", wins, "; MILP plan above all four best plans in", milp_above, "of 6",
       ("; best plan below own mean in %d of 24" % below_mean) if m == "ls" else "")
# best sched J plan: is the best-of-30 plan also the best-scheduling plan overall among optimisers?
# 7. best rule by scheduling J
pr("## 7. best rule by scheduling J (among the four rules)")
for c in C:
    S = L[c]["sources"]
    br = max(RULES, key=lambda r: S[r]["J_sched_mean"])
    pr(c, br, f"Jsched {S[br]['J_sched_mean']:.4f} ls {S[br]['J_ls_mean']:.4f} hp {S[br]['J_hp_mean']:.4f}",
       " | all rules ls:", {r: round(S[r]["J_ls_mean"], 4) for r in RULES})
# 8. matching methods
pr("## 8. matching methods per source (means): ls highest? fedo vs hp")
ls_top_all = True; fedo_gt_hp = {s: 0 for s in L[C[0]]["sources"]}
for c in C:
    S = L[c]["sources"]
    for s in S:
        h, l_, f = S[s]["J_hp_mean"], S[s]["J_ls_mean"], S[s]["J_fedo_mean"]
        if not (l_ > h and l_ > f): ls_top_all = False; pr("   ls not top:", c, s)
        if f > h: fedo_gt_hp[s] += 1
    pr(c, "FEDO plans: hp %.4f ls %.4f fedo %.4f" % (S["FEDO"]["J_hp_mean"], S["FEDO"]["J_ls_mean"], S["FEDO"]["J_fedo_mean"]))
pr("ls highest for every source and cohort:", ls_top_all)
pr("cohorts where FEDO matching mean > hp:", fedo_gt_hp)
open(ROOT + "/revision/results/summary/derived/f2_compute.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
