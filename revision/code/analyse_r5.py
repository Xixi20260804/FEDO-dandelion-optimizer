"""Stored-data analyses of the last revision round (items a-m). No optimiser is run.

Reuses analyse_rev.py (record access, factorial ranking, exact-record readers) and revstats.py (tests, A12, Holm,
cluster bootstrap) with the statistics the paper already uses:
  - two-sided Wilcoxon signed-rank test over the 29 functions on log10 mean errors (revstats.over_functions);
  - Holm within the family stated in each section;
  - Vargha-Delaney A12 per function, averaged, with a bootstrap CI over functions (revstats.cluster_boot, seed 0);
  - median paired log10 error ratio of Table S15: per function-dimension cell the median over the 30 seed-matched
    runs of log10(error FEDO) - log10(error other) (errors floored at 1e-8), then the median over cells, CI by
    resampling functions (all dimensions of a function together; revstats.cluster_boot, B = 2000, seed 0).

Writes rev1/results/summary/report_rev_r5_stored.md and facts_rev_r5_stored.json.
usage: python analyse_r5.py
"""
from __future__ import annotations

import inspect
import json
import os
import re
import sys
import warnings

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyse_rev as A  # noqa: E402
import revstats as S  # noqa: E402
import blocks as BL  # noqa: E402
import revprob  # noqa: E402,F401  (puts _work/code on sys.path)

warnings.filterwarnings("ignore")
FIDS, DIMS = A.FIDS, A.DIMS
nm = A.nm
RMH = A.fr(True, True, True, False)   # FEDO without IDS
MH = A.fr(False, True, True, False)   # mask + HTG (post hoc pair)
A.NAME.update({RMH: "R+M+H (FEDO w/o IDS)", MH: "M+H"})

L = []
F = {}


def p(s=""):
    L.append(s)


def ci(t, fmt="{:+.3f}"):
    return f"{fmt.format(t[0])} [{fmt.format(t[1])}, {fmt.format(t[2])}]"


# ====================================================================== a, b, d: factorial pairs
PLANNED = [("fedo_final", A.RHI), ("fedo_final", A.MHI), ("fedo_final", A.HTG_ONLY), (A.DO_R, "do"), (A.DO_M, "do"),
           (A.RHI, A.HTG_ONLY), (A.MHI, A.HTG_ONLY)]


def pair_stats(a, b, ranks, specs, M):
    """Planned-pair statistics as in analyse_rev.sec_factorial, plus A12 and the Table S15 median ratio."""
    ia, ib = specs.index(A.fr(*A.spec_bits(a))), specs.index(A.fr(*A.spec_bits(b)))
    Ac, LR = np.zeros((29, 4)), np.zeros((29, 4))
    paired = True
    rec = dict(dims={})
    for di, D in enumerate(DIMS):
        pv, nb, nw, md = S.over_functions(np.log10(M[di, :, ia]), np.log10(M[di, :, ib]))
        w = {"+": 0, "=": 0, "-": 0}
        for fi, f in enumerate(FIDS):
            x, sx, _ = A.cec30(a, f, D)
            y, sy, _ = A.cec30(b, f, D)
            paired &= bool(np.array_equal(sx, sy))
            w[S.signedrank_sign(x, y)[0]] += 1
            Ac[fi, di] = S.a12(x, y)
            LR[fi, di] = np.median(np.log10(x) - np.log10(y))
        rec["dims"][D] = dict(p=pv, better=nb, worse=nw, wtl=w, a12=float(Ac[:, di].mean()),
                              med_ratio=S.cluster_boot(lambda ii, di=di: float(np.median(LR[ii, di])), 29),
                              mean_rank=[float(ranks[di, :, ia].mean()), float(ranks[di, :, ib].mean())])
    rec["paired"] = paired
    rec["rank_diff"] = S.cluster_boot(lambda ii: (ranks[:, ii, ia] - ranks[:, ii, ib]).mean(), 29)
    rec["a12_pooled"] = S.cluster_boot(lambda ii: Ac[ii].mean(), 29)
    rec["med_ratio_pooled"] = S.cluster_boot(lambda ii: float(np.median(LR[ii])), 29)
    pooled = ranks.reshape(-1, 16).mean(axis=0)
    rec["pooled_mean_ranks"] = [float(pooled[ia]), float(pooled[ib])]
    rec["holm_over_dims"] = S.holm([rec["dims"][D]["p"] for D in DIMS]).tolist()
    return rec


def sec_factorial_pairs():
    p("## a, b, d. Factorial ablation: planned pairs, FEDO against R+M+H, Holm families (CEC2017, 30,000 FEs, 30 runs)")
    p("Source: stored E1/ablation records via analyse_rev.cec30; ranking of the 16 variants and the planned pairs as in "
      "analyse_rev.sec_factorial (re-run here; Table 5, Table S14).")
    p("")
    ranks, specs = A.sec_factorial()   # fills A.F['factorial'] (Table S14 numbers), used below as a cross-check
    M = A.mean_mat(A.cec30, specs)
    pairs = PLANNED + [("fedo_final", RMH), ("fedo_final", MH)]
    out = {}
    for a, b in pairs:
        out[f"{nm(a)} vs {nm(b)}"] = pair_stats(a, b, ranks, specs, M)
    # cross-check against sec_factorial (Table S14)
    mism = []
    for (a, b) in PLANNED:
        k = f"{nm(a)} vs {nm(b)}"
        ref = A.F["factorial"]["pairs"][k]
        for D in DIMS:
            if abs(ref[D]["p"] - out[k]["dims"][D]["p"]) > 1e-12 or ref[D]["wtl"] != out[k]["dims"][D]["wtl"]:
                mism.append((k, D))
        if np.max(np.abs(np.array(ref["rank_diff"]) - np.array(out[k]["rank_diff"]))) > 1e-12:
            mism.append((k, "rank_diff"))
    p(f"Cross-check with analyse_rev.sec_factorial (p, W/T/L, rank difference of the seven planned pairs): "
      f"{'identical' if not mism else 'MISMATCH ' + str(mism)}.")
    p("")
    p("Per pair and dimension: unadjusted signed-rank p over functions (first:second lower mean error); Holm over the "
      "four dimensions of the pair; per-function signed-rank W/T/L; mean A12 (first better > 0.5); median paired "
      "log10 error ratio [95% CI over functions] (negative favours the first).")
    p("")
    p("| Pair | D | p | p Holm (4 dims) | better:worse | W/T/L | A12 | median log10 ratio [CI] | mean ranks (16 variants) |")
    p("|---|---|---|---|---|---|---|---|---|")
    for k, r in out.items():
        for j, D in enumerate(DIMS):
            d = r["dims"][D]
            p(f"| {k} | {D} | {S.fmt_p(d['p'])} | {S.fmt_p(r['holm_over_dims'][j])} | {d['better']}:{d['worse']} | "
              f"{d['wtl']['+']}/{d['wtl']['=']}/{d['wtl']['-']} | {d['a12']:.3f} | {ci(d['med_ratio'])} | "
              f"{d['mean_rank'][0]:.2f} vs {d['mean_rank'][1]:.2f} |")
        p(f"| {k} | pooled | | | | | {ci(r['a12_pooled'], '{:.3f}')} | {ci(r['med_ratio_pooled'])} | "
          f"{r['pooled_mean_ranks'][0]:.2f} vs {r['pooled_mean_ranks'][1]:.2f}; rank diff {ci(r['rank_diff'], '{:+.2f}')} |")
    p("")
    # Holm families at each dimension
    fam = {}
    p("Holm families per dimension (adjusted p of FEDO against HTG-only shown first, then all members):")
    p("")
    fams = {"7 planned pairs (Table S14)": PLANNED,
            "8 planned pairs (7 + FEDO vs R+M+H)": PLANNED + [("fedo_final", RMH)],
            "FEDO's 3 planned pairs (vs R+H+I, M+H+I, HTG-only)": PLANNED[:3],
            "FEDO's 4 planned pairs (3 + vs R+M+H)": PLANNED[:3] + [("fedo_final", RMH)]}
    for fname, members in fams.items():
        fam[fname] = {}
        for D in DIMS:
            keys = [f"{nm(a)} vs {nm(b)}" for a, b in members]
            raw = [out[k]["dims"][D]["p"] for k in keys]
            adj = S.holm(raw)
            fam[fname][D] = dict(zip(keys, [[float(x), float(y)] for x, y in zip(raw, adj)]))
        k_h = f"{nm('fedo_final')} vs {nm(A.HTG_ONLY)}"
        p(f"- {fname}: FEDO vs HTG-only p_Holm " + ", ".join(f"D={D} {S.fmt_p(fam[fname][D][k_h][1])}" for D in DIMS)
          + "; at D=100 all members: " + "; ".join(f"{k} {S.fmt_p(v[0])} -> {S.fmt_p(v[1])}"
                                                   for k, v in fam[fname][100].items()))
    p("")
    kh, km = f"{nm('fedo_final')} vs {nm(A.HTG_ONLY)}", f"{nm(A.DO_M)} vs {nm('do')}"
    p(f"Unrounded: FEDO vs HTG-only at D=100 p = {out[kh]['dims'][100]['p']:.5f} (Holm over its four dimensions "
      f"{out[kh]['holm_over_dims'][3]:.5f}; over the 7 planned pairs at D=100 "
      f"{fam['7 planned pairs (Table S14)'][100][kh][1]:.5f}; over FEDO's 3 planned pairs "
      f"{fam[list(fams)[2]][100][kh][1]:.5f}); DO+M vs DO at D=30 p = {out[km]['dims'][30]['p']:.5f} (Holm over "
      f"four dimensions {out[km]['holm_over_dims'][1]:.5f}).")
    p("")
    # d. checks
    mr100 = ranks[3].mean(axis=0)
    lab = ["".join("RMHI"[i] if c else "-" for i, c in enumerate(A.spec_bits(s))) for s in specs]
    o = np.argsort(mr100)
    tie = [lab[j] for j in o if abs(mr100[j] - mr100[o[0]]) < 1e-12]
    p(f"D=100 mean ranks, unrounded, three lowest: " + ", ".join(f"{lab[j]} {mr100[j]:.6f}" for j in o[:3])
      + f"; variants sharing the lowest: {', '.join(tie)} (rank sums {', '.join(str(ranks[3][:, j].sum()) for j in o[:2])}).")
    p("")
    F["factorial_pairs"] = out
    F["holm_families"] = fam
    F["d100_lowest"] = dict(variants=tie, mean_rank=float(mr100[o[0]]),
                            three_lowest={lab[j]: float(mr100[j]) for j in o[:3]})
    return out, fam


# ====================================================================== c: magnitude for the main comparisons
MAG_COMPS = ["do", "sboa", "rbmo", "cpo", "lshade", "jso", "cmaes", A.HTG_ONLY]


def magnitude(get, a, b):
    LR = np.zeros((29, 4))
    paired, ties = True, 0
    for fi, f in enumerate(FIDS):
        for di, D in enumerate(DIMS):
            x, sx, _ = get(a, f, D)
            y, sy, _ = get(b, f, D)
            paired &= bool(np.array_equal(sx, sy))
            LR[fi, di] = np.median(np.log10(x) - np.log10(y))
            ties += int(abs(LR[fi, di]) < 1e-12)
    per = {D: S.cluster_boot(lambda ii, di=di: float(np.median(LR[ii, di])), 29) for di, D in enumerate(DIMS)}
    pooled = S.cluster_boot(lambda ii: float(np.median(LR[ii])), 29)
    neg = int((LR < -1e-12).sum()); pos = int((LR > 1e-12).sum())
    return dict(per_dim=per, pooled=pooled, paired=paired, cells_zero=ties, cells_fedo_lower=neg, cells_fedo_higher=pos)


def sec_magnitude():
    p("## c. Magnitude: median paired log10 error ratio, FEDO against each main competitor (definition of Table S15)")
    p("Per cell: median over the 30 seed-matched runs of log10(FEDO error) - log10(competitor error), errors floored "
      "at 1e-8; per dimension: median over the 29 functions [95% CI, bootstrap over functions]; pooled: median over "
      "the 116 cells [CI, functions resampled with all four dimensions]. Negative = FEDO lower error; 10^x is the "
      "typical error ratio. Sources: _work/results/cec2017 (30,000 FEs), _work/results/fullbudget + rev1/results/E5 "
      "(10,000 D FEs, runs 1-30), via analyse_rev.cec30 / cecfb.")
    p("")
    out = {}
    for bud, get in (("30k", A.cec30), ("full", A.cecfb)):
        out[bud] = {}
        p(f"### {'30,000 FEs' if bud == '30k' else 'Full budget (10,000 D FEs)'}")
        p("| FEDO vs | D=10 | D=30 | D=50 | D=100 | Pooled [CI] | cells FEDO lower/zero/higher | ratio factor (pooled) |")
        p("|---|---|---|---|---|---|---|---|")
        for c in MAG_COMPS:
            r = magnitude(get, "fedo_final", c)
            out[bud][nm(c)] = r
            p(f"| {nm(c)} | " + " | ".join(ci(r["per_dim"][D]) for D in DIMS) + f" | {ci(r['pooled'])} | "
              f"{r['cells_fedo_lower']}/{r['cells_zero']}/{r['cells_fedo_higher']} | {10 ** r['pooled'][0]:.2f} |"
              + ("" if r["paired"] else " UNPAIRED"))
        p("")
    # cross-check with Table S15 (stored read-out)
    e3 = json.load(open(os.path.join(A.OUT, "facts_rev_fac_origin_e3.json")))["e3"]
    chk = {b: [e3[b]["median_log10_ratio"], out[b]["HTG-only"]["pooled"]] for b in ("30k", "full")}
    p("Check against Table S15 (facts_rev_fac_origin_e3.json, FEDO vs HTG-only pooled): " + "; ".join(
        f"{b}: stored {ci(v[0])}, here {ci(v[1])}" for b, v in chk.items()))
    p("")
    F["magnitude"] = out
    F["magnitude_check_S15"] = chk


# ====================================================================== e: significance changes since the submission
def parse_submission():
    path = os.path.join(A.ST, "summary", "facts.md")
    lines = open(path, encoding="utf-8").read().splitlines()
    sub = {"table6": {}, "table9": {}, "table_full": {}}
    ranks = {"table6": {}, "table9": {}, "table_full": {}}
    mode = None
    num = r"([0-9.]+(?:e[-+]?[0-9]+)?)"
    for i, s in enumerate(lines):
        if s.startswith("## Main comparison"):
            mode = "table6"
        elif s.startswith("## Evolutionary baselines"):
            mode = "table9"
        elif s.startswith("## Full CEC2017 budget"):
            mode = "table_full"
        elif s.startswith("#"):
            mode = None
        if mode is None:
            continue
        mD = re.match(r"- D=(\d+): ", s)
        if mode == "table6":
            mt = re.match(r"\| ([A-Za-z\-]+) \| ([0-9.]+) \| ([0-9.]+) \| ([0-9.]+) \| ([0-9.]+) \|", s)
            if mt and mt.group(1) not in ranks[mode]:  # first table of the section: Friedman mean ranks
                ranks[mode][mt.group(1)] = dict(zip(DIMS, map(float, mt.groups()[1:])))
            if mD and "Friedman chi2(9)" in s:
                h = lines[i + 1]
                assert "Holm (control FEDO) adjusted p:" in h, h
                sub[mode][int(mD.group(1))] = {k: float(v) for k, v in re.findall(r"([A-Za-z\-]+) " + num + r"\*?",
                                                                               h.split(":", 1)[1])}
        elif mode == "table9":
            mr = re.match(r"- ([A-Za-z\-]+): D=10 ([0-9.]+), D=30 ([0-9.]+), D=50 ([0-9.]+), D=100 ([0-9.]+)", s)
            if mr:
                ranks[mode][mr.group(1)] = dict(zip(DIMS, map(float, mr.groups()[1:])))
            if mD and "Holm " in s:
                sub[mode][int(mD.group(1))] = {k: float(v) for k, v in re.findall(r"([A-Za-z\-]+) " + num,
                                                                               s.split("Holm ", 1)[1])}
        else:
            if mD and "mean ranks" in s:
                D = int(mD.group(1))
                for k, v in re.findall(r"([A-Za-z\-]+) ([0-9.]+)", s.split("mean ranks", 1)[1].split(";")[0]):
                    ranks[mode].setdefault(k, {})[D] = float(v)
                h = lines[i + 1]
                assert "Holm (control FEDO) adjusted p:" in h, h
                sub[mode][D] = {k: float(v) for k, v in re.findall(r"([A-Za-z\-]+) " + num + r"\*?", h.split(":", 1)[1])}
    return sub, ranks, path


def signed_direction(la, lb):
    d = np.asarray(la) - np.asarray(lb)
    nz = np.abs(d) > 1e-12
    r = stats.rankdata(np.abs(d[nz]))
    return "FEDO" if r[d[nz] < 0].sum() > r[d[nz] > 0].sum() else "other"


def sec_changes():
    p("## e. Significance of FEDO's per-dimension comparisons: submission against revision")
    sub, sranks, src = parse_submission()
    p(f"Submission: Holm-adjusted p of the Friedman post hoc test with FEDO as control (Tables 8, 9, 10 of the "
      f"submission; {os.path.relpath(src, A.ROOT)}), direction from the mean ranks. Revision: signed-rank test over the "
      "29 functions on log10 mean errors, Holm within the table and dimension (recomputed here from the stored records "
      "and checked against facts_rev_tables.json), direction from the signed ranks. The full-budget family has 7 "
      "comparisons in the submission (10 runs) and 10 in the revision (30 runs). Significance at 0.05.")
    p("")
    stored = json.load(open(os.path.join(A.OUT, "facts_rev_tables.json")))
    sets = {"table6": (A.MAIN, A.cec30, "30,000 FEs, swarm set (submission Table 8, revision Table 7)"),
            "table9": (A.EVO, A.cec30, "30,000 FEs, evolutionary set (submission Table 9, revision Table 8)"),
            "table_full": (A.FB, A.cecfb, "full budget (submission Table 10, revision Table 9)")}
    bp = os.path.join(A.ROOT, "rev1", "notes", "body_plain.txt")  # plain text of the submitted manuscript (not included)
    body = open(bp, encoding="utf-8").read() if os.path.exists(bp) else None
    changes, same_sig, check_bad, allrows = [], 0, [], []
    for key, (specs, get, title) in sets.items():
        Mm = A.mean_mat(get, specs)
        for di, D in enumerate(DIMS):
            logm = np.log10(Mm[di])
            pv, dirs, bw = [], [], []
            for j in range(1, len(specs)):
                pval, nb, nw, _ = S.over_functions(logm[:, 0], logm[:, j])
                pv.append(pval); bw.append((nb, nw)); dirs.append(signed_direction(logm[:, 0], logm[:, j]))
            ph = S.holm(pv)
            st = {r_["comp"]: r_["p_holm"] for r_ in stored[key]["dims"][str(D)]["rows"]}
            for j, c in enumerate(specs[1:]):
                name = nm(c)
                if abs(st[name] - ph[j]) > 1e-9:
                    check_bad.append((key, D, name, st[name], float(ph[j])))
                ps = sub[key].get(D, {}).get(name)
                rec = dict(table=key, D=D, comp=name, p_rev=float(ph[j]), dir_rev=dirs[j], better_worse=bw[j], p_sub=ps)
                if ps is None:
                    rec["status"] = "new in revision"
                    allrows.append(rec)
                    continue
                rf, rc = sranks[key]["FEDO"][D], sranks[key][name][D]
                rec["dir_sub"] = "FEDO" if rf < rc else "other"
                rec["ranks_sub"] = [rf, rc]
                sig_s, sig_r = ps < 0.05, ph[j] < 0.05
                if sig_s != sig_r or (sig_s and rec["dir_sub"] != dirs[j]):
                    rec["status"] = ("gained" if sig_r else "lost")
                    changes.append(rec)
                else:
                    rec["status"] = "unchanged (" + ("sig" if sig_s else "n.s.") + ")"
                    same_sig += 1
                allrows.append(rec)
    p(f"Recomputed revision p_Holm against facts_rev_tables.json: "
      f"{'all identical (to 1e-9)' if not check_bad else 'DIFFERENCES ' + str(check_bad)}.")
    p("")
    p("Comparisons whose significance changed (favoured algorithm in brackets; 'other' = the competitor):")
    p("")
    p("| Set | D | FEDO vs | submission p_Holm [favoured] | revision p_Holm [favoured] (better:worse) | change |")
    p("|---|---|---|---|---|---|")
    for r_ in changes:
        p(f"| {sets[r_['table']][2].split(' (')[0]} | {r_['D']} | {r_['comp']} | {S.fmt_p(r_['p_sub'])} [{r_['dir_sub']}] | "
          f"{S.fmt_p(r_['p_rev'])} [{r_['dir_rev']}] ({r_['better_worse'][0]}:{r_['better_worse'][1]}) | "
          f"{'now significant' if r_['status'] == 'gained' else 'no longer significant'} |")
    p("")
    p(f"Unchanged: {same_sig} comparisons. New in the revision (not in the submission's families): "
      + ", ".join(sorted({f"{r_['comp']} ({r_['table']})" for r_ in allrows if r_['status'] == 'new in revision'})) + ".")
    p("")
    # specific submission values, located in the submission text
    probes = {"SBOA, full budget, D=100": ("0.0128", sub["table_full"][100]["SBOA"]),
              "RBMO, full budget, D=100": ("0.0476", sub["table_full"][100]["RBMO"]),
              "L-SHADE, 30,000 FEs, D=30": ("0.0595", sub["table9"][30]["L-SHADE"])}
    p("Quoted submission values, as found in body_plain.txt and facts.md: " + "; ".join(
        f"{k}: '{s}' in submission text {('yes' if s in body else 'NO') if body is not None else 'not checked (text not included)'}, facts.md {v}" for k, (s, v) in probes.items()))
    p("")
    F["significance_changes"] = dict(changes=changes, all=allrows, unchanged=same_sig, check=check_bad)


# ====================================================================== f: instance-level tests on E7a
def sec_instances():
    p("## f. Random instances as the unit (E7a, sizes 2-4, 15 instances per problem, 10 runs each)")
    p("Instance mean J over the 10 runs; FEDO against each other optimiser of E7a: two-sided signed-rank test over "
      "the 15 instances on the instance means, Holm within each problem (7 comparisons); better:worse = instances "
      "on which FEDO's mean is higher:lower; A12 = per-instance A12 on the 10 runs (FEDO better > 0.5) averaged over "
      "instances [95% CI, bootstrap over instances]; median paired difference of instance means. Source: "
      "rev1/results/E7a via analyse_rev.block_J.")
    p("")
    algs = BL.EIGHT
    out = {}
    for fam in ("DPS", "VGPM"):
        names = [(BL.rand_dps(sz, k)[0] if fam == "DPS" else BL.rand_vgpm(sz, k)[0]) for sz in (2, 3, 4) for k in range(1, 6)]
        Jm = {a: [] for a in algs}
        A12 = {a: [] for a in algs[1:]}
        for name in names:
            J = {a: A.block_J("E7a", a, name) for a in algs}
            for a in algs:
                Jm[a].append(float(J[a][0].mean()))
            for a in algs[1:]:
                A12[a].append(S.a12(10.0 - J["fedo_final"][0], 10.0 - J[a][0]))  # larger J is better
        x = np.array(Jm["fedo_final"])
        pv, rows = [], {}
        for j, a in enumerate(algs[1:]):
            y = np.array(Jm[a])
            pval = float(stats.wilcoxon(x, y).pvalue)
            pv.append(pval)
            Aa = np.array(A12[a])
            rows[nm(a)] = dict(p=pval, better=int((x > y).sum()), worse=int((x < y).sum()),
                               a12=S.cluster_boot(lambda ii, Aa=Aa: float(Aa[ii].mean()), 15, B=2000, seed=0),
                               median_diff=float(np.median(x - y)))
        for (k, r_), h in zip(rows.items(), S.holm(pv)):
            r_["p_holm"] = float(h)
        # first places by instance mean (as in the paper)
        firsts = {}
        for i in range(len(names)):
            top = max(algs, key=lambda a: Jm[a][i])
            firsts[nm(top)] = firsts.get(nm(top), 0) + 1
        out[fam] = dict(instances=names, rows=rows, firsts=firsts)
        p(f"### {fam} ({len(names)} instances; first places by instance mean: "
          + ", ".join(f"{k} {v}" for k, v in sorted(firsts.items(), key=lambda z: -z[1])) + ")")
        p("| FEDO vs | p | p_Holm (7) | better:worse | median diff of means | mean A12 [CI] |")
        p("|---|---|---|---|---|---|")
        for k, r_ in rows.items():
            p(f"| {k} | {S.fmt_p(r_['p'])} | {S.fmt_p(r_['p_holm'])} | {r_['better']}:{r_['worse']} | "
              f"{r_['median_diff']:+.4f} | {ci(r_['a12'], '{:.2f}')} |")
        p("")
    F["instances"] = out


# ====================================================================== g: plans across weight settings
def _dps_metrics(inst, Aplan):
    from fedo.problems import baselines as B
    from fedo.problems.dps import ACTS, gini_rows
    r = B.dps_evaluate(inst, np.asarray(Aplan, int))
    Am, R, V = r["A"], r["R"], r["V"]
    sh = np.bincount(Am.ravel(), minlength=6) / Am.size
    off_menu = int(sum(not (inst.menu[i] == Am[i][None]).all(axis=1).any() for i in range(inst.N)))
    te_full = bool(all((Am[:, t] == 3).sum() == inst.cap[3] for t in range(inst.T)))
    return dict(J=r["J"], shares={a: float(s) for a, s in zip(ACTS, sh)}, theory=float(sh[0] + sh[1]),
                practice=float(sh[2] + sh[3] + sh[5]), te_ie=float(sh[3] + sh[4]), readiness_mean=float(R.mean()),
                gini=float(gini_rows(R[None])[0]), weakest=float(R.min()), social=float(V.mean()),
                off_menu=off_menu, te_seats_full=te_full)


def _vgpm_metrics(inst, x):
    from experiments.app_readout import vgpm_metrics
    m = vgpm_metrics(inst, np.asarray(x, int))
    return dict(J=float(m["J"]), urban_fill=m["fill_by_remoteness"][0], county_fill=m["fill_by_remoteness"][1],
                remote_fill=m["fill_by_remoteness"][2], remote_filled=m["remote_filled"], remote_seats=m["remote_seats"],
                equity=m["equity"], retention=m["retention"], public_value=m["public_value"],
                satisfaction=m["satisfaction"])


def _best_run(block, cell):
    d = A.npz(os.path.join(A.RV, block, A.tag("fedo_final"), f"{cell}.npz"))
    i = int(np.argmin(d["errors"]))
    return d["best_x"][i], float(d["errors"][i]), int(d["runs"][i])


def sec_plans():
    p("## g. Plans across the weight settings (E7b; size-3 random instances; default weights from E7a)")
    p("FEDO: best of its 10 runs per cell (stored best_x, re-decoded and re-scored; J checked against the stored "
      "error). MILP: DPS, menu MILP plan (exact/weights, exact/random); VGPM, unrestricted MILP placement (started from "
      "the local search). Values: mean over the three instances of each setting. Sources: rev1/results/E7a, E7b, "
      "exact/random, exact/weights; metrics from fedo.problems.baselines.dps_evaluate and "
      "_work/code/experiments/app_readout.vgpm_metrics.")
    p("")
    out = {"DPS": {}, "VGPM": {}}
    bad = []
    # ---------------- DPS
    settings = [(0.3, 0.5)] + BL.DPS_W
    for lv, lg in settings:
        key = f"lv{lv:g}_lg{lg:g}"
        out["DPS"][key] = {"FEDO": [], "MILP": [], "MILP_status": []}
        for k in (1, 2, 3):
            base, n, s = BL.rand_dps(3, k)
            if (lv, lg) == (0.3, 0.5):
                cell, block, pdef, exf = base, "E7a", BL.dps_def(base, n, s), ("random", base)
            else:
                cell = f"{base}_lv{lv:g}_lg{lg:g}"
                block, pdef, exf = "E7b", BL.dps_def(cell, n, s, lam_v=lv, lam_g=lg), ("weights", cell)
            inst = revprob.make(pdef).meta["instance"]
            bx, err, run = _best_run(block, cell)
            c = inst.components(bx[None])
            if abs(float(c["J"][0]) + err) > 1e-9:
                bad.append((cell, "FEDO", float(c["J"][0]), -err))
            mf = _dps_metrics(inst, c["A"][0]); mf["instance"] = base; mf["run"] = run
            out["DPS"][key]["FEDO"].append(mf)
            ex = A.exact(*exf)
            refs = A.dps_refs(ex)
            menu = refs.get("menu")
            if menu is None or menu["infeasible"]:
                out["DPS"][key]["MILP_status"].append("infeasible" if menu else "missing")
                continue
            mm = _dps_metrics(inst, ex["milp_menu"]["plan"]); mm["instance"] = base
            if abs(mm["J"] - menu["lb"]) > 1e-9:
                bad.append((cell, "MILP", mm["J"], menu["lb"]))
            out["DPS"][key]["MILP"].append(mm)
            out["DPS"][key]["MILP_status"].append("optimal" if menu["optimal"] else f"bound gap {menu['gap']:.1e}")
    p("### DPS (lam_v = social-value weight, lam_g = Gini weight; default 0.3 / 0.5)")
    p("Shares are of student-terms: theory = AC+LR, practice = FP+TE+II, TE+IE = extension and innovation terms "
      "(the activities with social value 1.0 and 0.4; FP 0.5, LR 0.3).")
    p("")
    p("| lam_v | lam_g | Plan | J | AC | LR | FP | TE | IE | II | theory | practice | TE+IE | mean readiness | "
      "readiness Gini | weakest | social value | students off menu |")
    p("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for lv, lg in settings:
        key = f"lv{lv:g}_lg{lg:g}"
        for src in ("FEDO", "MILP"):
            rs = out["DPS"][key][src]
            if not rs:
                p(f"| {lv:g} | {lg:g} | {src} | menu MILP {', '.join(out['DPS'][key]['MILP_status'])} |" + " |" * 14)
                continue
            mean = lambda f: float(np.mean([f(r_) for r_ in rs]))  # noqa: E731
            tag_ = src + ("" if len(rs) == 3 else f" ({len(rs)} of 3)")
            p(f"| {lv:g} | {lg:g} | {tag_} | {mean(lambda r: r['J']):.4f} | "
              + " | ".join(f"{mean(lambda r, a=a: r['shares'][a]):.3f}" for a in ("AC", "LR", "FP", "TE", "IE", "II"))
              + f" | {mean(lambda r: r['theory']):.3f} | {mean(lambda r: r['practice']):.3f} | "
              f"{mean(lambda r: r['te_ie']):.3f} | {mean(lambda r: r['readiness_mean']):.3f} | "
              f"{mean(lambda r: r['gini']):.4f} | {mean(lambda r: r['weakest']):.3f} | {mean(lambda r: r['social']):.3f} | "
              f"{mean(lambda r: r['off_menu']):.1f} |")
    p("")
    allp = [r_ for v in out["DPS"].values() for src in ("FEDO", "MILP") for r_ in v[src]]
    p(f"TE seats (16 per term for 80 students, seat share 0.20) are full in every term in {sum(r_['te_seats_full'] for r_ in allp)}"
      f" of {len(allp)} plans. Students off menu: pathway not among the student's L menu pathways (full-seat terms "
      "turned into coursework by the decoder).")
    p("")
    # movement summary for FEDO plans: effect of lam_v at fixed lam_g, effect of lam_g at fixed lam_v
    def mv(src, metric, fix):
        res = {}
        for lv, lg in settings:
            rs = out["DPS"][f"lv{lv:g}_lg{lg:g}"][src]
            if len(rs) == 3:
                res[(lv, lg)] = float(np.mean([r_[metric] for r_ in rs]))
        return res
    for src in ("FEDO", "MILP"):
        for metric in ("te_ie", "readiness_mean", "gini", "weakest", "social", "off_menu"):
            v = mv(src, metric, None)
            fmt = "{:.4f}" if metric == "gini" else "{:.3f}"
            row_v = "; ".join(f"lam_g={lg:g}: " + " -> ".join(fmt.format(v[(lv, lg)]) if (lv, lg) in v else "n/a"
                                                               for lv in (0.15, 0.3, 0.6)) for lg in (0.25, 0.5, 1.0))
            row_g = "; ".join(f"lam_v={lv:g}: " + " -> ".join(fmt.format(v[(lv, lg)]) if (lv, lg) in v else "n/a"
                                                               for lg in (0.25, 0.5, 1.0)) for lv in (0.15, 0.3, 0.6))
            p(f"- {src} {metric}: rising lam_v (0.15 -> 0.3 -> 0.6) at {row_v} | rising lam_g (0.25 -> 0.5 -> 1.0) at {row_g}")
    p("")
    # ---------------- VGPM
    vset = [dict()] + BL.VGPM_W
    for w in vset:
        key = BL.wtag(w) if w else "default"
        out["VGPM"][key] = {"FEDO": [], "MILP": [], "MILP_status": []}
        for k in (1, 2, 3):
            base, n, Q, s = BL.rand_vgpm(3, k)
            if not w:
                cell, block, pdef, exf = base, "E7a", BL.vgpm_def(base, n, Q, s), ("random", base)
            else:
                cell = f"{base}_{BL.wtag(w)}"
                block, pdef, exf = "E7b", BL.vgpm_def(cell, n, Q, s, **w), ("weights", cell)
            inst = revprob.make(pdef).meta["instance"]
            bz, err, run = _best_run(block, cell)
            xf = inst.decode(bz[None])[0]
            mf = _vgpm_metrics(inst, xf); mf["instance"] = base; mf["run"] = run
            if abs(mf["J"] + err) > 1e-9:
                bad.append((cell, "FEDO", mf["J"], -err))
            out["VGPM"][key]["FEDO"].append(mf)
            ex = A.exact(*exf)
            mu = ex["milp_unrestricted"]
            xm = mu.get("x") or ex["ls_unrestricted"]["x"]
            mm = _vgpm_metrics(inst, xm); mm["instance"] = base
            if abs(mm["J"] - mu["lb"]) > 1e-9:
                bad.append((cell, "MILP", mm["J"], mu["lb"]))
            refs = A.vgpm_refs(ex)["milp_unrestricted"]
            mm["equals_local_search"] = abs(mu["lb"] - ex["ls_unrestricted"]["J"]) < 1e-12
            out["VGPM"][key]["MILP"].append(mm)
            out["VGPM"][key]["MILP_status"].append("optimal" if refs["optimal"] else f"UB gap {refs['gap']:.4f}")
    p("### VGPM (weights w_v public value, w_u satisfaction, w_e regional equity; default 0.5 each)")
    p("Fill = filled seats / seats in urban (remoteness 0), county (0.5) and remote (1) regions; equity = 1 - Gini of "
      "regional fill rates.")
    p("")
    p("| Setting | Plan | J | urban fill | county fill | remote fill | regional equity | retention | public value | "
      "satisfaction | MILP status |")
    p("|---|---|---|---|---|---|---|---|---|---|---|")
    for w in vset:
        key = BL.wtag(w) if w else "default"
        for src in ("FEDO", "MILP"):
            rs = out["VGPM"][key][src]
            mean = lambda f: float(np.mean([f(r_) for r_ in rs]))  # noqa: E731
            p(f"| {key} | {src} | {mean(lambda r: r['J']):.4f} | {mean(lambda r: r['urban_fill']):.3f} | "
              f"{mean(lambda r: r['county_fill']):.3f} | {mean(lambda r: r['remote_fill']):.3f} | "
              f"{mean(lambda r: r['equity']):.3f} | {mean(lambda r: r['retention']):.3f} | "
              f"{mean(lambda r: r['public_value']):.3f} | {mean(lambda r: r['satisfaction']):.3f} | "
              + (", ".join(out['VGPM'][key]['MILP_status']) if src == "MILP" else "") + " |")
    p("")
    p(f"Re-scoring check (plan J against stored J, 1e-9): {'all agree' if not bad else 'DIFFERENCES ' + str(bad)}.")
    p("")
    F["plans"] = out
    F["plans_check"] = bad


# ====================================================================== h: best-of-30 bootstrap, linked assessment
def sec_link_boot(B=10000, seed=2026):
    p("## h. Linked assessment: variability of the deployed (best-of-30) plan")
    path = os.path.join(A.RV, "E8_link", "link_records.json")
    recs = json.load(open(path))
    px = os.path.join(A.RV, "E8_link", "link_records_x.json")
    extra = os.path.exists(px)
    if extra:
        recs = recs + json.load(open(px))
    p(f"Source: {os.path.relpath(path, A.ROOT)}" + (" + link_records_x.json (SBOA, CPO)" if extra else
      " (link_records_x.json with SBOA and CPO not yet present)") + f". For each optimiser and cohort the 30 plans are "
      f"resampled with replacement ({B} bootstrap samples, independent between optimisers, seed {seed}); the deployed "
      "plan is the one with the highest scheduling J, and its matched J is taken. Reported: share of samples in which "
      "FEDO's deployed plan has the higher matched J than the other optimiser's [ties counted half], the 95% "
      "interval of the difference (FEDO minus other), the observed difference, and the share of samples in which "
      "FEDO's deployed plan is the highest of all optimisers.")
    p("")
    rng = np.random.default_rng(seed)
    cohorts = sorted({r["cohort"] for r in recs}, key=lambda c: min(r["ci"] for r in recs if r["cohort"] == c))
    opt = [s for s in ["fedo_final", "lshade", "jso", "cmaes", "sboa", "cpo"] if any(r["source"] == s for r in recs)]
    out = {}
    for k in ("J_ls", "J_hp", "J_fedo"):
        out[k] = {}
        p(f"### Matching: {dict(J_ls='local search', J_hp='hardship-premium rule', J_fedo='one FEDO run')[k]}")
        p("| Cohort | " + " | ".join(f"FEDO vs {nm(s)}: P(FEDO higher); diff [95% interval]; observed" for s in opt[1:])
          + " | P(FEDO highest) |")
        p("|---|" + "---|" * len(opt))
        top_ind = []
        for c in cohorts:
            dep = {}
            obs = {}
            for s in opt:
                rs = sorted([r for r in recs if r["cohort"] == c and r["source"] == s], key=lambda r: r["run"])
                js = np.array([r["J_sched"] for r in rs]); jm = np.array([r[k] for r in rs])
                idx = rng.integers(len(rs), size=(B, len(rs)))
                pick = idx[np.arange(B), np.argmax(js[idx], axis=1)]
                dep[s] = jm[pick]
                obs[s] = float(jm[int(np.argmax(js))])
            row = {}
            cells = []
            for s in opt[1:]:
                d = dep["fedo_final"] - dep[s]
                pr = float((d > 0).mean() + 0.5 * (d == 0).mean())
                row[nm(s)] = dict(p_fedo_higher=pr, diff_ci=[float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))],
                                  observed=obs["fedo_final"] - obs[s])
                cells.append(f"{pr:.2f}; [{row[nm(s)]['diff_ci'][0]:+.4f}, {row[nm(s)]['diff_ci'][1]:+.4f}]; "
                             f"{row[nm(s)]['observed']:+.4f}")
            others = np.max(np.vstack([dep[s] for s in opt[1:]]), axis=0)
            row["p_fedo_highest"] = float((dep["fedo_final"] > others).mean())
            row["observed_highest"] = bool(obs["fedo_final"] >= max(obs[s] for s in opt[1:]))
            top_ind.append(dep["fedo_final"] > others)
            out[k][c] = row
            p(f"| {c} | " + " | ".join(cells) + f" | {row['p_fedo_highest']:.2f} |")
        p("")
        cnt = np.sum(top_ind, axis=0)  # cohorts are independent, so sample b of every cohort forms one joint draw
        nobs = sum(out[k][c]["observed_highest"] for c in cohorts)
        out[k]["_count"] = dict(observed=int(nobs), expected=float(cnt.mean()),
                                interval=[float(np.percentile(cnt, 2.5)), float(np.percentile(cnt, 97.5))],
                                p_at_least_observed=float((cnt >= nobs).mean()),
                                dist={int(v): float((cnt == v).mean()) for v in range(len(cohorts) + 1)})
        cc = out[k]["_count"]
        p(f"Cohorts in which FEDO's deployed plan is the highest: observed {nobs} of {len(cohorts)}; bootstrap mean "
          f"{cc['expected']:.2f}, 95% interval [{cc['interval'][0]:.0f}, {cc['interval'][1]:.0f}], P(at least {nobs}) = "
          f"{cc['p_at_least_observed']:.2f}.")
        p("")
    F["link_boot"] = dict(optimisers=[nm(s) for s in opt], B=B, seed=seed, extra_records=extra, res=out)


# ====================================================================== i: within-pair correlation
def sec_pairing():
    p("## i. Within-pair correlation of seed-matched final errors, FEDO against DO (30,000 FEs, 30 runs)")
    p("Spearman rho over the 30 seed-matched runs per function and dimension (floored errors); a cell with constant "
      "errors in either algorithm has no rho. Source: _work/results/cec2017 via analyse_rev.cec30.")
    p("")
    out = {}
    p("| D | cells with rho | median rho | quartiles | min, max | cells rho > 0 at p < 0.05 | cells rho < 0 at p < 0.05 |")
    p("|---|---|---|---|---|---|---|")
    allr = []
    for D in DIMS:
        rh, sigp, sign = [], 0, 0
        for f in FIDS:
            x, sx, _ = A.cec30("fedo_final", f, D)
            y, sy, _ = A.cec30("do", f, D)
            assert np.array_equal(sx, sy)
            if np.ptp(x) == 0 or np.ptp(y) == 0:
                continue
            r_ = stats.spearmanr(x, y)
            rh.append(float(r_.statistic))
            sigp += int(r_.pvalue < 0.05 and r_.statistic > 0)
            sign += int(r_.pvalue < 0.05 and r_.statistic < 0)
        rh = np.array(rh)
        allr += rh.tolist()
        q = np.percentile(rh, [25, 50, 75])
        out[D] = dict(n=int(rh.size), median=float(q[1]), q25=float(q[0]), q75=float(q[2]), min=float(rh.min()),
                      max=float(rh.max()), sig_pos=sigp, sig_neg=sign)
        p(f"| {D} | {rh.size} | {q[1]:+.3f} | [{q[0]:+.3f}, {q[2]:+.3f}] | {rh.min():+.2f}, {rh.max():+.2f} | {sigp} | {sign} |")
    q = np.percentile(allr, [25, 50, 75])
    out["all"] = dict(n=len(allr), median=float(q[1]), q25=float(q[0]), q75=float(q[2]))
    p(f"| all | {len(allr)} | {q[1]:+.3f} | [{q[0]:+.3f}, {q[2]:+.3f}] | | | |")
    p("")
    F["pairing"] = out


# ====================================================================== j: run-time variability (E10)
def sec_time_var():
    p("## j. Run-time variability in the single-process timing (E10, 3 runs per cell)")
    path = os.path.join(A.RV, "E10", "times.jsonl")
    rows = [json.loads(x) for x in open(path)]
    p(f"Source: {os.path.relpath(path, A.ROOT)}. Coefficient of variation (SD/mean, ddof = 1) of the 3 runs of a cell "
      "(CEC2017: one function at one dimension; applications: one instance, the eight cold-start instances and the "
      "four warm-start VGPM instances); max and median over the cells of each algorithm and dimension (or instance set).")
    p("")
    out = {"cec": {}, "apps": {}}
    cec = [r for r in rows if r["part"] == "cec"]
    groups = {}
    for r in cec:
        groups.setdefault((r["spec"], r["D"], r["f"]), []).append(r["seconds"])
    specs = list(dict.fromkeys(r["spec"] for r in cec))
    p("| Algorithm | D | cells | max CV | median CV | max (max/min) |")
    p("|---|---|---|---|---|---|")
    for s in specs:
        for D in sorted({r["D"] for r in cec}):
            v = [np.array(t) for (s_, D_, f), t in groups.items() if s_ == s and D_ == D]
            if not v:
                continue
            cv = np.array([t.std(ddof=1) / t.mean() for t in v if t.size > 1])
            mm = np.array([t.max() / t.min() for t in v if t.size > 1])
            out["cec"][f"{nm(s)}|{D}"] = dict(n=int(cv.size), max_cv=float(cv.max()), median_cv=float(np.median(cv)),
                                             max_ratio=float(mm.max()), runs_per_cell=sorted({t.size for t in v}))
            p(f"| {nm(s)} | {D} | {cv.size} | {cv.max():.3f} | {np.median(cv):.3f} | {mm.max():.2f} |")
    p("")
    apps = [r for r in rows if r["part"] == "apps"]
    ga = {}
    for r in apps:
        ga.setdefault((r["spec"], r["cell"]), []).append(r["seconds"])
    p("| Algorithm (applications) | cells | max CV | median CV | cell with max CV |")
    p("|---|---|---|---|---|")
    for s in list(dict.fromkeys(r["spec"] for r in apps)):
        items = [(c, np.array(t)) for (s_, c), t in ga.items() if s_ == s and len(t) > 1]
        cv = np.array([t.std(ddof=1) / t.mean() for _, t in items])
        j = int(np.argmax(cv))
        out["apps"][nm(s)] = dict(n=int(cv.size), max_cv=float(cv.max()), median_cv=float(np.median(cv)),
                                  max_cell=items[j][0])
        p(f"| {nm(s)} | {cv.size} | {cv.max():.3f} | {np.median(cv):.3f} | {items[j][0]} |")
    p("")
    allcv = [v["max_cv"] for v in out["cec"].values()] + [v["max_cv"] for v in out["apps"].values()]
    medcv = [v["median_cv"] for v in out["cec"].values()] + [v["median_cv"] for v in out["apps"].values()]
    p(f"Over all algorithms: largest cell CV {max(allcv):.3f}; median cell CV between {min(medcv):.3f} and {max(medcv):.3f}.")
    p("")
    F["time_var"] = out


# ====================================================================== k: exact methods
def sec_exact():
    import exact_dps
    import vgpm_exact
    p("## k. Exact methods: which MILPs proved optimality, which ended with a bound")
    src_d = inspect.getsource(exact_dps.DPSMilp._solve)
    src_v = inspect.getsource(vgpm_exact.VGPMMilp.solve)
    g_d = re.search(r"mip_rel_gap=([0-9.e\-]+)", src_d).group(1)
    g_v = re.search(r"mip_rel_gap=([0-9.e\-]+)", src_v).group(1)
    tol_d = inspect.signature(exact_dps.DPSMilp.solve).parameters["tol"].default
    tol_v = inspect.signature(vgpm_exact.VGPMMilp.solve).parameters["tol"].default
    p(f"Settings read from the code: DPS (exact_dps.DPSMilp) - interval refinement on mean readiness, an interval is "
      f"split while its bound exceeds the best plan by more than tol = {tol_d:g} and it is wider than 2e-4; each "
      f"interval MILP is solved by HiGHS with mip_rel_gap = {g_d}. VGPM (vgpm_exact.VGPMMilp) - the same with tol = "
      f"{tol_v:g} and mip_rel_gap = {g_v}; the local-search placement is passed as incumbent (exact_runs.vgpm_job, "
      "incumbent=ls['x']); an interval is split only if HiGHS solved it to optimality. 'Optimal' below follows "
      "analyse_rev: every interval MILP optimal and none left (all_optimal), or a final gap <= 1e-5.")
    p("")
    out = {}
    for sub in ("named", "menus", "random", "weights"):
        files = sorted(os.listdir(os.path.join(A.RV, "exact", sub)))
        rows = []
        for fn in files:
            if not fn.endswith(".json"):
                continue
            name = fn[:-5]
            ex = A.exact(sub, name)
            if name.startswith("DPS"):
                refs = A.dps_refs(ex)
                for w in ("menu", "full"):
                    if w in refs:
                        r_ = refs[w]
                        st = "infeasible" if r_["infeasible"] else ("optimal" if r_["optimal"] else "bound")
                        rows.append(dict(inst=name, model=f"DPS {w}", status=st, lb=r_["lb"], ub=r_["ub"], gap=r_["gap"],
                                         seconds=r_["seconds"], first=r_.get("first")))
            else:
                refs = A.vgpm_refs(ex)
                for t in ("unrestricted", "restricted"):
                    r_ = refs["milp_" + t]
                    st = "infeasible" if r_["infeasible"] else ("optimal" if r_["optimal"] else "bound")
                    ls = ex["ls_" + t]["J"]
                    rows.append(dict(inst=name, model=f"VGPM {t}", status=st, lb=r_["lb"], ub=r_["ub"], gap=r_["gap"],
                                     seconds=r_["seconds"], milp_ub_finite=bool(np.isfinite(r_["ub_milp"])),
                                     equals_ls=bool(abs(r_["lb"] - ls) < 1e-12), improved_ls=float(r_["lb"] - ls)))
        out[sub] = rows
    for sub, rows in out.items():
        cnt = {}
        for r_ in rows:
            cnt.setdefault(r_["model"], {}).setdefault(r_["status"], 0)
            cnt[r_["model"]][r_["status"]] += 1
        p(f"- {sub}: " + "; ".join(f"{m}: " + ", ".join(f"{k} {v}" for k, v in sorted(c.items())) for m, c in cnt.items()))
        opt_gaps = [r_["gap"] for r_ in rows if r_["status"] == "optimal" and np.isfinite(r_["gap"])]
        bnd = [r_ for r_ in rows if r_["status"] == "bound"]
        if opt_gaps:
            p(f"  largest remaining gap among the optimal solves: {max(opt_gaps):.1e}")
        if bnd:
            gaps = [r_["gap"] for r_ in bnd]
            p(f"  bound only: {len(bnd)} solves, gap {min(gaps):.4f} to {max(gaps):.4f}")
        vg = [r_ for r_ in rows if r_["model"] == "VGPM unrestricted"]
        if vg:
            p(f"  VGPM unrestricted MILP value equal to its local-search incumbent: {sum(r_['equals_ls'] for r_ in vg)} of "
              f"{len(vg)}; MILP's own bound finite: {sum(r_['milp_ub_finite'] for r_ in vg)} of {len(vg)}")
    p("")
    p("Named instances in detail:")
    p("")
    p("| Instance | Model | Status | J (lb) | UB | gap | s | note |")
    p("|---|---|---|---|---|---|---|---|")
    for r_ in out["named"]:
        note = ""
        if r_["model"].startswith("VGPM unrestricted"):
            note = ("equals local search" if r_["equals_ls"] else f"local search improved by {r_['improved_ls']:.2e}") + \
                   ("; own MILP bound" if r_["milp_ub_finite"] else "; UB = simple bound")
        elif r_["model"].startswith("DPS"):
            note = f"first plan: {r_.get('first')}"
        p(f"| {r_['inst']} | {r_['model']} | {r_['status']} | {r_['lb']:.6f} | {r_['ub']:.6f} | {r_['gap']:.1e} | "
          f"{r_['seconds']:.0f} | {note} |")
    p("")
    F["exact"] = dict(settings=dict(dps_tol=tol_d, dps_mip_rel_gap=float(g_d), vgpm_tol=tol_v, vgpm_mip_rel_gap=float(g_v)),
                      rows=out)


# ====================================================================== l: L-SHADE / jSO in the applications
def lpsr_generations(n_init, n_min, max_fes):
    """Generations of linear population size reduction as coded in fedo.algorithms.lshade / jso."""
    fes, NP, g = n_init, n_init, 0
    while fes < max_fes:
        fes += min(NP, max_fes - fes)
        g += 1
        plan = int(np.floor((n_min - n_init) / max_fes * fes + n_init + 0.5))
        if NP > plan:
            NP = max(plan, n_min)
    return g, NP


def sec_populations():
    import math
    from fedo.algorithms import lshade, jso
    p("## l. L-SHADE and jSO on the application instances: initial population and generations within 30,000 FEs")
    pl = inspect.signature(lshade.optimise).parameters
    pj = inspect.signature(jso.optimise).parameters
    rl, nl = pl["r_ninit"].default, pl["n_min"].default
    rj, nj = pj["r_ninit"].default, pj["n_min"].default
    p(f"Rules read from the code: L-SHADE N_init = round({rl:g} D) (lshade.py, r_ninit), jSO N_init = round({rj:g} "
      f"sqrt(D) ln D) (jso.py), both reduced linearly with the FE count to N_min = {nl}/{nj}; the common pop_size "
      "argument is ignored. Generations: the reduction schedule of the code simulated for 30,000 FEs (no optimiser "
      "run). CMA-ES lambda = 4 + floor(3 ln D) for comparison (cmaes.py).")
    p("")
    p("| Instance | D | L-SHADE N_init | L-SHADE generations | jSO N_init | jSO generations | CMA-ES lambda | "
      "CMA-ES generations (30,000/lambda) |")
    p("|---|---|---|---|---|---|---|---|")
    inst = [(k, v[0]) for k, v in BL.DPS_NAMED.items()] + [(k, v[0]) for k, v in BL.VGPM_NAMED.items()] + \
        [("CEC2017 D=100 (for reference)", 100)]
    out = {}
    for name, D in inst:
        n_l = int(np.floor(D * rl + 0.5))
        n_j = int(np.floor(math.sqrt(D) * math.log(D) * rj + 0.5))
        g_l, _ = lpsr_generations(n_l, nl, BL.FES)
        g_j, _ = lpsr_generations(n_j, nj, BL.FES)
        lam = 4 + int(math.floor(3.0 * math.log(D)))
        out[name] = dict(D=D, lshade_ninit=n_l, lshade_gens=g_l, jso_ninit=n_j, jso_gens=g_j, cmaes_lambda=lam,
                         cmaes_gens=BL.FES // lam)
        p(f"| {name} | {D} | {n_l} | {g_l} | {n_j} | {g_j} | {lam} | {BL.FES // lam} |")
    p("")
    p("The random instances of E7 (sizes 1-4) and the linked cohorts (80 students) have the same dimensions as "
      "DPS-1..4 and VGPM-1..4.")
    p("")
    F["populations"] = out


# ====================================================================== m: VGPM-3 restricted rule; 36 of 36
def sec_vgpm3():
    p("## m. VGPM-3: restricted premium rule against FEDO's runs; meaning of '36 of 36'")
    x, _, _ = A.app_J("fedo_final", "VGPM-3")
    ex = A.exact("named", "VGPM-3")
    rr = ex["rules_restricted"]
    rule = max(v["J"] for v in rr.values())
    d = x - rule
    md = S.boot_mean_diff(x, np.full_like(x, rule), paired=True)
    w = stats.wilcoxon(d)
    out = dict(rule=rule, rule_name=max(rr, key=lambda k: rr[k]["J"]), ls_restricted=ex["ls_restricted"]["J"],
               fedo_mean=float(x.mean()), fedo_sd=float(x.std(ddof=1)), diff=float(d.mean()),
               diff_over_sd=float(d.mean() / x.std(ddof=1)), runs_above=int((d > 0).sum()), n=int(x.size),
               diff_ci=md, wilcoxon_p=float(w.pvalue), fedo_min=float(x.min()), fedo_max=float(x.max()))
    p(f"Source: _work/results/apps/fedo_final/FVGPM-3_D0.npz (30 runs) and rev1/results/exact/named/VGPM-3.json. "
      f"Restricted rules: " + ", ".join(f"{k} {v['J']:.6f}" for k, v in rr.items())
      + f"; restricted local search {out['ls_restricted']:.6f}. FEDO mean {out['fedo_mean']:.6f}, SD {out['fedo_sd']:.6f} "
      f"(min {out['fedo_min']:.4f}, max {out['fedo_max']:.4f}). FEDO mean minus rule {out['diff']:+.6f} "
      f"[95% bootstrap CI {md[1]:+.6f}, {md[2]:+.6f}] = {out['diff_over_sd']:.2f} SD; {out['runs_above']} of "
      f"{out['n']} runs above the rule; one-sample signed-rank p = {S.fmt_p(out['wilcoxon_p'])}.")
    p("")
    p("'36 of 36' (Section 5.6 and Table S4, RWDO row): rev1/code/blind/check_rwdo_identity.py runs the stored RWDO "
      "port and the second (blind) implementation with the initial population left unsorted on F1, F4, F5, F10, F13 "
      "and F22 at D = 10 and 30 with 3 seeds each (runs 1-3 of the campaign seeds), 36 pairs, and counts pairs with an "
      "identical final error and an identical 100-point convergence curve; its recorded result is "
      "36/36. It belongs to the second implementation of S1.3, not to the port check of S1.2 (DO, RBMO, CPO). Not "
      "re-run here (it would run the optimiser).")
    p("")
    F["vgpm3_rule"] = out


SECTIONS = [sec_factorial_pairs, sec_magnitude, sec_changes, sec_instances, sec_plans, sec_link_boot, sec_pairing,
            sec_time_var, sec_exact, sec_populations, sec_vgpm3]


def main():
    p("# FEDO revision 1: analyses of stored records (generated by rev1/code/analyse_r5.py)")
    p("")
    p("No optimiser was run. Statistics as in analyse_rev.py / revstats.py.")
    p("")
    for fn in SECTIONS:
        fn()
    open(os.path.join(A.OUT, "report_rev_r5_stored.md"), "w", encoding="utf-8").write("\n".join(L) + "\n")
    json.dump(F, open(os.path.join(A.OUT, "facts_rev_r5_stored.json"), "w"), indent=1, default=lambda o: (
        o.tolist() if isinstance(o, np.ndarray) else float(o) if isinstance(o, (np.floating,)) else int(o)
        if isinstance(o, np.integer) else bool(o) if isinstance(o, np.bool_) else str(o)))
    sys.stdout.reconfigure(encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
