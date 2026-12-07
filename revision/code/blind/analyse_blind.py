"""Analysis of the blind-reading comparison runs (see run_blind_compare.py).

usage: python rev1/code/blind/analyse_blind.py  > rev1/results/blind/summary.md
Reads rev1/results/blind/<group>/<config>/F<f>_D<D>.npz and, for context only,
the stored campaign cells _work/results/cec2017/<alg>/F<f>_D<D>.npz (read-only).
"""
from __future__ import annotations

import json
import os

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
OUT = os.path.join(ROOT, "revision", "results", "blind")
CAMP = os.path.join(ROOT, "results", "cec2017")
FIDS6 = [1, 4, 5, 10, 13, 22]
DIMS = [10, 30]
FLOOR = 1e-8  # project convention (experiments/stats.py): errors below are ties


def load(group, cfg, fid, dim):
    p = os.path.join(OUT, group, cfg, f"F{fid}_D{dim}.npz")
    if not os.path.exists(p):
        return None
    return np.load(p)


def camp(alg, fid, dim, nruns=None):
    p = os.path.join(CAMP, alg, f"F{fid}_D{dim}.npz")
    d = np.load(p)
    e, s = d["errors"], d["seeds"]
    if nruns is not None:
        e, s = e[:nruns], s[:nruns]
    return e, s


def q(e):
    e = np.maximum(e, FLOOR)
    return np.median(e), np.percentile(e, 25), np.percentile(e, 75)


def mwu(a, b):
    a, b = np.maximum(a, FLOOR), np.maximum(b, FLOOR)
    if np.all(a == b):
        return 1.0
    return float(stats.mannwhitneyu(a, b, alternative="two-sided").pvalue)


def fmt(x):
    return f"{x:.3g}" if (abs(x) >= 1e-3 or x == 0) else f"{x:.2e}"


def pair_table(group, A, B, title, out):
    out.append(f"\n### {title}: `{A}` vs `{B}` ({group})\n")
    out.append("| F | D | median A [Q1, Q3] | median B [Q1, Q3] | MWU p | identical per seed |")
    out.append("|---|---|---|---|---|---|")
    rows = []
    for dim in DIMS:
        for fid in FIDS6:
            a, b = load(group, A, fid, dim), load(group, B, fid, dim)
            if a is None or b is None:
                out.append(f"| {fid} | {dim} | missing | missing | | |")
                continue
            ea, eb = a["errors"], b["errors"]
            ma, la, ua = q(ea)
            mb, lb, ub = q(eb)
            p = mwu(ea, eb)
            same = bool(np.array_equal(ea, eb))
            rows.append(dict(fid=fid, dim=dim, medA=ma, medB=mb, p=p, same=same))
            out.append(f"| {fid} | {dim} | {fmt(ma)} [{fmt(la)}, {fmt(ua)}] | {fmt(mb)} [{fmt(lb)}, {fmt(ub)}] | "
                       f"{p:.3g} | {'yes' if same else 'no'} |")
    return rows


def vs_do(group, cfgs, out):
    out.append(f"\n### Each configuration against DO on the same seeds ({group}; 12 cells: 6 functions x D=10,30)\n")
    out.append("| configuration | cells with mean < DO mean | cells with median < DO median | "
               "cells MWU p<0.05 better / worse than DO | mean rank vs DO (2-way, 1 = better) |")
    out.append("|---|---|---|---|---|")
    res = {}
    for cfg in cfgs:
        nmean = nmed = nb = nw = 0
        ranks = []
        ncell = 0
        for dim in DIMS:
            for fid in FIDS6:
                a, d = load(group, cfg, fid, dim), load("main", "do", fid, dim)
                if a is None or d is None:
                    continue
                ncell += 1
                ea, ed = np.maximum(a["errors"], FLOOR), np.maximum(d["errors"], FLOOR)
                nmean += ea.mean() < ed.mean()
                nmed += np.median(ea) < np.median(ed)
                p = mwu(ea, ed)
                if p < 0.05:
                    if np.median(ea) < np.median(ed):
                        nb += 1
                    else:
                        nw += 1
                ranks.append(stats.rankdata([ea.mean(), ed.mean()])[0])
        mr = float(np.mean(ranks)) if ranks else float("nan")
        res[cfg] = dict(cells=ncell, mean_better=int(nmean), median_better=int(nmed), sig_better=nb, sig_worse=nw,
                        mean_rank_vs_do=mr)
        out.append(f"| {cfg} | {nmean}/{ncell} | {nmed}/{ncell} | {nb} / {nw} | {mr:.2f} |")
    return res


def campaign_substitution(cfgs, out):
    """Friedman mean ranks on the 12 cells with all stored campaign algorithms
    (first 15 runs = same seeds), adding each reading as an extra column."""
    algs = sorted(d for d in os.listdir(CAMP) if os.path.isdir(os.path.join(CAMP, d)))
    out.append("\n### Mean ranks among all stored campaign algorithms on the 12 cells "
               "(stored runs 1-15, i.e. the same seeds; each reading added as one extra column)\n")
    out.append(f"Stored algorithms: {', '.join(algs)}.\n")
    out.append("| added configuration | its mean rank | DO mean rank | stored mDO | stored RWDO | k |")
    out.append("|---|---|---|---|---|---|")
    res = {}
    for cfg in cfgs:
        group = "main" if cfg in ("mdo_blind", "rwdo_blind", "mdo_exist", "rwdo_exist", "do") else "sens"
        M = []
        for dim in DIMS:
            for fid in FIDS6:
                row = [np.maximum(camp(a, fid, dim, 15)[0], FLOOR).mean() for a in algs]
                c = load(group, cfg, fid, dim)
                row.append(np.maximum(c["errors"], FLOOR).mean())
                M.append(row)
        M = np.array(M)
        R = np.array([stats.rankdata(r) for r in M]).mean(axis=0)
        res[cfg] = dict(rank=float(R[-1]), do=float(R[algs.index("do")]), mdo=float(R[algs.index("mdo")]),
                        rwdo=float(R[algs.index("rwdo")]), k=len(algs) + 1)
        out.append(f"| {cfg} | {R[-1]:.2f} | {R[algs.index('do')]:.2f} | {R[algs.index('mdo')]:.2f} | "
                   f"{R[algs.index('rwdo')]:.2f} | {len(algs) + 1} |")
    return res


def campaign_pooled(out):
    """Context: pooled Friedman mean ranks over all stored cells (D=10,30,50,100; 29 functions)."""
    algs = sorted(d for d in os.listdir(CAMP) if os.path.isdir(os.path.join(CAMP, d)))
    fids = [1] + list(range(3, 31))
    M = []
    for dim in (10, 30, 50, 100):
        for fid in fids:
            M.append([np.maximum(camp(a, fid, dim)[0], FLOOR).mean() for a in algs])
    M = np.array(M)
    R = np.array([stats.rankdata(r) for r in M]).mean(axis=0)
    out.append("\n### Context: stored campaign, pooled mean ranks over all 116 cells, all stored algorithms "
               "(30 runs, ranks of per-cell mean errors)\n")
    order = np.argsort(R)
    out.append("| algorithm | pooled mean rank |")
    out.append("|---|---|")
    for j in order:
        out.append(f"| {algs[j]} | {R[j]:.2f} |")
    # pairwise vs DO
    j_do = algs.index("do")
    pw = {}
    for a in ("mdo", "rwdo"):
        j = algs.index(a)
        wins = int(np.sum(M[:, j] < M[:, j_do]))
        pw[a] = wins
        out.append(f"\n- stored {a}: cell mean below DO's in {wins}/{len(M)} cells")
    return dict(algs=algs, ranks=R.tolist(), wins_vs_do=pw)


def campaign_identity(out):
    out.append("\n### Re-runs of the existing code reproduce the stored campaign cells?\n")
    out.append("| algorithm | cells compared | cells identical (all 15 runs, same seeds) | max abs diff |")
    out.append("|---|---|---|---|")
    res = {}
    for cfg, alg in (("do", "do"), ("mdo_exist", "mdo"), ("rwdo_exist", "rwdo")):
        n = same = 0
        mx = 0.0
        for dim in DIMS:
            for fid in FIDS6:
                c = load("main", cfg, fid, dim)
                if c is None:
                    continue
                e, s = camp(alg, fid, dim, 15)
                assert np.array_equal(s, c["seeds"]), (alg, fid, dim)
                n += 1
                same += bool(np.array_equal(e, c["errors"]))
                mx = max(mx, float(np.max(np.abs(e - c["errors"]))))
        res[alg] = dict(n=n, same=same, maxdiff=mx)
        out.append(f"| {alg} | {n} | {same} | {mx:.3g} |")
    return res


PAPER_T1 = {  # mDO paper Table 1 (CEC2017, D=30): mean function value (error + 100 f), SD
    "mDO": {1: (3196.575, 3464.802), 4: (509.3801, 14.39899), 5: (537.7421, 9.918411), 10: (3288.274, 1570.947),
            13: (21247.74, 12718.16), 22: (2301.192, 1.57181)},
    "DO": {1: (83919.0, 82498.26), 4: (502.7892, 30.14239), 5: (668.4472, 34.41952), 10: (4901.368, 707.5547),
           13: (108441.3, 70148.42), 22: (5845.943, 1960.053)},
}


def paper_check(out):
    out.append("\n### mDO paper protocol (CEC2017 D=30, N=30, 1000 iterations, 30 runs): "
               "mean function value (error + 100 f)\n")
    cfgs = ["do", "mdo_exist", "mdo_blind", "mdo_blind_landing"]
    out.append("| F | paper mDO mean (SD) | paper DO mean (SD) | "
               + " | ".join(f"ours {c} mean (SD) [median]" for c in cfgs) + " |")
    out.append("|---|---|---|" + "---|" * len(cfgs))
    res = {}
    for fid in FIDS6:
        cells = []
        for c in cfgs:
            d = load("paper", c, fid, 30)
            if d is None:
                cells.append("missing")
                continue
            v = d["errors"] + 100 * fid
            cells.append(f"{fmt(v.mean())} ({fmt(v.std(ddof=1))}) [{fmt(np.median(v))}]")
            res.setdefault(c, {})[fid] = dict(mean=float(v.mean()), median=float(np.median(v)),
                                              sd=float(v.std(ddof=1)), fes=int(d["fes"][0]))
        pm, pd = PAPER_T1["mDO"][fid], PAPER_T1["DO"][fid]
        out.append(f"| {fid} | {fmt(pm[0])} ({fmt(pm[1])}) | {fmt(pd[0])} ({fmt(pd[1])}) | " + " | ".join(cells) + " |")
    # ordering mDO vs DO, paper vs ours
    out.append("")
    for c in ("mdo_exist", "mdo_blind", "mdo_blind_landing"):
        if c not in res or "do" not in res:
            continue
        agree = []
        for fid in FIDS6:
            paper_better = PAPER_T1["mDO"][fid][0] < PAPER_T1["DO"][fid][0]
            ours_better = res[c][fid]["mean"] < res["do"][fid]["mean"]
            agree.append(paper_better == ours_better)
        out.append(f"- {c}: sign of (mDO mean - DO mean) agrees with Table 1 in {sum(agree)}/6 functions")
    fes = {c: next(iter(v.values()))["fes"] for c, v in res.items()}
    out.append(f"- FEs used: {fes}")
    return res


def rwsoft(out):
    out.append("\n### RWDO protocol on CEC2017 F1 only (D=30, N=30, 500 iterations = 15,000 FEs, 30 runs); "
               "approximate stand-in for CEC2020 F1\n")
    out.append("| configuration | mean error | median [Q1, Q3] | MWU p vs DO |")
    out.append("|---|---|---|---|")
    d0 = load("rwsoft", "do", 1, 30)
    res = {}
    for c in ["do", "rwdo_exist", "rwdo_blind_betalin", "rwdo_exist_typeset", "rwdo_blind_levy001",
              "rwdo_exist_typeset_levy001"]:
        d = load("rwsoft", c, 1, 30)
        if d is None:
            continue
        e = d["errors"]
        m, l, u = q(e)
        p = mwu(e, d0["errors"]) if c != "do" else float("nan")
        res[c] = dict(mean=float(e.mean()), median=float(m))
        out.append(f"| {c} | {fmt(e.mean())} | {fmt(m)} [{fmt(l)}, {fmt(u)}] | {p:.3g} |")
    out.append("\nPaper Table 3 (CEC2020 F1, D=30): DO mean 8.8804E+05, RW-DO mean 4.7722E+04 (function values, "
               "optimum 100).")
    return res


FULL_CFGS = ["mdo_blind", "mdo_blind_landing", "mdo_blind_crtext", "mdo_blind_phiagent",
             "rwdo_exist_typeset", "rwdo_blind_levy001"]


def full_suite(out):
    """Pooled Friedman mean ranks over all 116 cells (29 functions x D=10,30,50,100),
    stored campaign runs 1-15 for the 15 stored algorithms, plus each reading as one
    extra column (same seeds)."""
    algs = sorted(d for d in os.listdir(CAMP) if os.path.isdir(os.path.join(CAMP, d)))
    fids = [1] + list(range(3, 31))
    dims = (10, 30, 50, 100)
    have = [c for c in FULL_CFGS if all(load("full", c, f, d) is not None for f in fids for d in dims)]
    if not have:
        return {}
    base = np.array([[np.maximum(camp(a, f, d, 15)[0], FLOOR).mean() for a in algs] for d in dims for f in fids])
    Rb = np.array([stats.rankdata(r) for r in base]).mean(axis=0)
    out.append("\n### Full CEC2017 suite (116 cells, D=10/30/50/100, 30,000 FEs, runs 1-15): pooled mean ranks\n")
    out.append("Stored algorithms alone (runs 1-15): " + ", ".join(
        f"{algs[j]} {Rb[j]:.2f}" for j in np.argsort(Rb)) + ".\n")
    out.append("| added reading | its pooled mean rank | DO | stored mDO | stored RWDO | position of the reading "
               "relative to DO | cells mean < DO mean (2-way) | per-dimension mean rank D10/D30/D50/D100 (reading; DO) |")
    out.append("|---|---|---|---|---|---|---|---|")
    jd, jm, jr = algs.index("do"), algs.index("mdo"), algs.index("rwdo")
    res = {"stored_only": {a: float(Rb[j]) for j, a in enumerate(algs)}}
    for c in have:
        col = np.array([np.maximum(load("full", c, f, d)["errors"], FLOOR).mean() for d in dims for f in fids])
        M = np.column_stack([base, col])
        R = np.array([stats.rankdata(r) for r in M])
        mr = R.mean(axis=0)
        wins = int(np.sum(col < base[:, jd]))
        per_dim = []
        for k, d in enumerate(dims):
            sl = slice(k * len(fids), (k + 1) * len(fids))
            per_dim.append((R[sl, -1].mean(), R[sl, jd].mean()))
        rel = "ahead of DO" if mr[-1] < mr[jd] else "behind DO"
        res[c] = dict(rank=float(mr[-1]), do=float(mr[jd]), mdo=float(mr[jm]), rwdo=float(mr[jr]),
                      wins_vs_do=wins, per_dim=[(float(a), float(b)) for a, b in per_dim])
        out.append(f"| {c} | {mr[-1]:.2f} | {mr[jd]:.2f} | {mr[jm]:.2f} | {mr[jr]:.2f} | {rel} | {wins}/116 | "
                   + " / ".join(f"{a:.2f}; {b:.2f}" for a, b in per_dim) + " |")
    # stored mDO / RWDO vs DO, 2-way, runs 1-15
    for a, j in (("mdo", jm), ("rwdo", jr)):
        out.append(f"\n- stored {a} (runs 1-15): cell mean below DO's in {int(np.sum(base[:, j] < base[:, jd]))}/116 cells")
    if "mdo_blind" in have:
        ps = []
        for d in dims:
            for f in fids:
                ps.append(mwu(load("full", "mdo_blind", f, d)["errors"], camp("mdo", f, d, 15)[0]))
        ps = np.array(ps)
        out.append(f"- blind mDO vs stored (existing) mDO, per-cell two-sided MWU over 116 cells: "
                   f"{int(np.sum(ps < 0.05))} cells with p<0.05 (about 5.8 expected by chance if identical), "
                   f"{int(np.sum(ps < 0.01))} with p<0.01, min p = {ps.min():.3g}")
        res["mdo_blind_vs_stored_p"] = ps.tolist()
    return res


def main():
    out = ["# Blind-comparison summary (generated by rev1/code/blind/analyse_blind.py)"]
    J = {}
    J["mdo_pair"] = pair_table("main", "mdo_exist", "mdo_blind", "mDO, existing vs blind", out)
    J["rwdo_pair"] = pair_table("main", "rwdo_exist", "rwdo_blind", "RWDO, existing vs blind", out)
    J["identity"] = campaign_identity(out)
    cfgs_all = ["mdo_exist", "mdo_blind", "mdo_blind_landing", "mdo_blind_crtext", "mdo_blind_phiagent",
                "mdo_exist_C", "rwdo_exist", "rwdo_blind", "rwdo_blind_betalin", "rwdo_exist_typeset",
                "rwdo_blind_levy001", "rwdo_blind_after"]
    have = [c for c in cfgs_all if load("main" if c in ("mdo_exist", "mdo_blind", "rwdo_exist", "rwdo_blind")
                                        else "sens", c, 1, 10) is not None]
    J["vs_do_main"] = vs_do("main", [c for c in have if c in ("mdo_exist", "mdo_blind", "rwdo_exist", "rwdo_blind")], out)
    sens = [c for c in have if c not in ("mdo_exist", "mdo_blind", "rwdo_exist", "rwdo_blind")]
    if sens:
        J["vs_do_sens"] = vs_do("sens", sens, out)
    for c in sens:
        base = "mdo_blind" if c.startswith("mdo_blind") else ("mdo_exist" if c.startswith("mdo_exist") else
                                                              ("rwdo_blind" if c.startswith("rwdo_blind") else "rwdo_exist"))
        out.append("")
        J[f"pair_{c}"] = pair_table_mixed(base, c, out)
    J["substitution"] = campaign_substitution(["do"] + have, out)
    J["pooled_context"] = campaign_pooled(out)
    if os.path.isdir(os.path.join(OUT, "paper")):
        J["paper"] = paper_check(out)
    if os.path.isdir(os.path.join(OUT, "rwsoft")):
        J["rwsoft"] = rwsoft(out)
    if os.path.isdir(os.path.join(OUT, "full")):
        J["full"] = full_suite(out)
    print("\n".join(out))
    with open(os.path.join(OUT, "summary.json"), "w", encoding="utf-8") as fh:
        json.dump(J, fh, indent=1, default=float)


def pair_table_mixed(base, alt, out):
    """Default reading (main group) against an alternative reading (sens group)."""
    out.append(f"### Reading effect: `{base}` (default) vs `{alt}`\n")
    out.append("| F | D | median default [Q1, Q3] | median alternative [Q1, Q3] | MWU p |")
    out.append("|---|---|---|---|---|")
    rows = []
    for dim in DIMS:
        for fid in FIDS6:
            a, b = load("main", base, fid, dim), load("sens", alt, fid, dim)
            if a is None or b is None:
                continue
            ma, la, ua = q(a["errors"])
            mb, lb, ub = q(b["errors"])
            p = mwu(a["errors"], b["errors"])
            rows.append(dict(fid=fid, dim=dim, med_default=ma, med_alt=mb, p=p))
            out.append(f"| {fid} | {dim} | {fmt(ma)} [{fmt(la)}, {fmt(ua)}] | {fmt(mb)} [{fmt(lb)}, {fmt(ub)}] | {p:.3g} |")
    return rows


if __name__ == "__main__":
    main()
