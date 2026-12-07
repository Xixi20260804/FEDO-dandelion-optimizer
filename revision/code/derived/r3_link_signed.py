"""Linked assessment E8, signed-rank test on seed-matched plans as the reported test.

Reads rev1/results/E8_link/link_records.json (written by rev1/code/link_rev.py) and the E8 scheduling runs
rev1/results/E8/<alg>/<cohort>.npz (seed check). For each cohort and matching method (hp = premium rule,
ls = local search, fedo = FEDO matching): FEDO's 30 plans against those of L-SHADE, jSO and CMA-ES,
Wilcoxon signed-rank test on run-matched pairs (scipy.stats.wilcoxon, defaults, as analyse_rev.py does for
seed-matched runs in Section 6), Holm over the three comparisons (revstats.holm); the rank-sum test of the
read-out (mannwhitneyu two-sided) with Holm as a check. Also: spread of the four optimiser means and the
margin of the lowest optimiser mean over the uniform curriculum, per cohort and matching method.
Output: rev1/draft/tmp/r3_link_signed.txt
"""
import json
import os
import sys

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
REV = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REV, "code"))
import revstats as S  # noqa: E402
import blocks as BL  # noqa: E402

out = []


def p(s=""):
    out.append(s)


recs = json.load(open(os.path.join(REV, "results", "E8_link", "link_records.json")))
ALGS = ["fedo_final", "lshade", "jso", "cmaes"]
NM = {"fedo_final": "FEDO", "lshade": "L-SHADE", "jso": "jSO", "cmaes": "CMA-ES"}
MS = [("J_hp", "premium rule"), ("J_ls", "local search"), ("J_fedo", "FEDO matching")]
by = {}
for r in recs:
    by.setdefault((r["cohort"], r["source"]), {})[r["run"]] = r
cohorts = [c[0] for c in BL.link_cohorts()]

# seed check: E8 scheduling runs of the four optimisers share run numbers and seeds app_seed(cohort, run)
p("## Seed check (E8 scheduling runs)")
for c in cohorts:
    line = []
    for a in ALGS:
        d = np.load(os.path.join(REV, "results", "E8", a, f"{c}.npz"))
        keys = sorted(d.files)
        runs = np.sort(d["runs"])
        seeds = np.sort(d["seeds"]) if "seeds" in d.files else None
        exp = np.array([BL.app_seed(c, int(r)) for r in runs])
        ok = seeds is not None and np.array_equal(seeds, exp)
        line.append(f"{NM[a]} runs {runs.min()}-{runs.max()} n={runs.size} seeds==app_seed: {ok}")
    p(f"{c}: " + "; ".join(line) + f" (npz keys {keys})")
p("")

p("## FEDO plans against each other optimiser's plans (run-matched); SR = signed-rank, RS = rank-sum")
p("cohort | matching | other | mean FEDO - other | SR p | SR pHolm | SR dir | RS p | RS pHolm")
summary = {}
for c in cohorts:
    f = by[(c, "fedo_final")]
    for m, mname in MS:
        sr, rs, rows = [], [], []
        for a in ALGS[1:]:
            o = by[(c, a)]
            runs = sorted(set(f) & set(o))
            assert len(runs) == 30, (c, a, len(runs))
            x = np.array([f[k][m] for k in runs])
            y = np.array([o[k][m] for k in runs])
            sr.append(float(stats.wilcoxon(x, y).pvalue))
            rs.append(float(stats.mannwhitneyu(x, y, alternative="two-sided").pvalue))
            d = x - y
            nz = d != 0
            rk = stats.rankdata(np.abs(d[nz]))
            wplus, wminus = rk[d[nz] > 0].sum(), rk[d[nz] < 0].sum()
            rows.append((a, float(x.mean() - y.mean()), "FEDO higher" if wplus > wminus else "FEDO lower"))
        hs, hr = S.holm(sr), S.holm(rs)
        for (a, md, dr), ps_, h_, pr_, hr_ in zip(rows, sr, hs, rs, hr):
            p(f"{c} | {mname} | {NM[a]} | {md:+.5f} | {S.fmt_p(ps_)} | {S.fmt_p(h_)} | {dr} | {S.fmt_p(pr_)} | {S.fmt_p(hr_)}")
            summary[(c, m, a)] = dict(md=md, sr=h_, rs=hr_, sr_raw=ps_, rs_raw=pr_, dir=dr)
p("")

p("## Counts of cohorts with a significant FEDO advantage (pHolm < 0.05 and FEDO higher)")
for m, mname in MS:
    for a in ALGS[1:]:
        nsr = sum(1 for c in cohorts if summary[(c, m, a)]["sr"] < 0.05 and summary[(c, m, a)]["md"] > 0)
        nrs = sum(1 for c in cohorts if summary[(c, m, a)]["rs"] < 0.05 and summary[(c, m, a)]["md"] > 0)
        nlow_sr = sum(1 for c in cohorts if summary[(c, m, a)]["sr"] < 0.05 and summary[(c, m, a)]["md"] < 0)
        which = [c for c in cohorts if summary[(c, m, a)]["sr"] < 0.05 and summary[(c, m, a)]["md"] > 0]
        p(f"{mname} vs {NM[a]}: SR {nsr} (FEDO significantly lower: {nlow_sr}); RS {nrs}; SR cohorts {which}")
p("")
for m, mname in MS:
    for a in ALGS[1:]:
        srs = [summary[(c, m, a)]["sr"] for c in cohorts]
        p(f"{mname} vs {NM[a]}: SR pHolm range {min(srs):.4g} to {max(srs):.4g}")
p("")

p("## Spread of the four optimiser means and margin over the uniform curriculum")
for m, mname in MS:
    spreads, margins = [], []
    for c in cohorts:
        means = {a: float(np.mean([r[m] for r in by[(c, a)].values()])) for a in ALGS}
        uni = by[(c, "uniform_curriculum")][0][m]
        sp_ = max(means.values()) - min(means.values())
        mg = min(means.values()) - uni
        spreads.append((sp_, c))
        margins.append((mg, c))
        p(f"{mname} {c}: means " + ", ".join(f"{NM[a]} {means[a]:.6f}" for a in ALGS)
          + f"; spread {sp_:.6f}; uniform {uni:.6f}; margin {mg:.6f}; lowest "
          + min(means, key=means.get))
    p(f"{mname}: max spread {max(spreads)[0]:.6f} ({max(spreads)[1]}); min margin {min(margins)[0]:.6f} ({min(margins)[1]})")
    p("")

open(os.path.join(REV, "results", "summary", "derived", "r3_link_signed.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
print("\n".join(out))
