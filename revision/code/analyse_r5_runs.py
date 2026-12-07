"""Read-outs of the last checks run by launch_r5.ps1.

  E13a-E13e  M+H (fedo_rev rewrite=False mask=True htg=True ids=False) through the protocols used for HTG-only:
             fixed-box and co-translated origin tests (Table 2, Tables S9-S11), the eight named application
             instances cold (Tables 12, 14, S16) and warm-started (Table 15), the full CEC2017 budget
             (Table 9, Table S15).
  E14        FEDO with the best site found so far admitted to the hub pool (fedo_final elite_hub=True), VGPM-1 to
             VGPM-4, warm and cold.
  E8x        SBOA and CPO in the linked assessment (Table 17, Tables S42-S44, Section 6.4).

The statistics are those of analyse_rev.py and revstats.py (imported, not modified) and of the seed-matched
linked-assessment test of Section 6.4 (rev1/draft/tmp/r3_link_signed.py: scipy.stats.wilcoxon on run-matched
plans, Holm within a cohort and matching method). Comparator records are read exactly as analyse_rev.py reads them.

Writes rev1/results/summary/report_rev_r5_runs.md and facts_rev_r5_runs.json.
usage: python analyse_r5_runs.py [section ...] [--out PREFIX] [--proxy-fb]
  sections: integrity origin apps fb e14 link (default: all)
  --out PREFIX  write PREFIX.md / PREFIX.json instead of the summary files (code tests)
  --proxy-fb    code test only: E13e cells not yet written are replaced by the HTG-only cells; never for a read-out
Missing records are reported as missing; nothing is imputed.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import warnings

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyse_rev as A  # noqa: E402
import revstats as S  # noqa: E402
import blocks as BL  # noqa: E402
import revprob  # noqa: E402

warnings.filterwarnings("ignore")
RV, ST, OUT = A.RV, A.ST, A.OUT
MH = BL.MH
EH = BL.ELITE_HUB
HTG = A.HTG_ONLY
A.NAME.update({MH: "M+H", EH: "FEDO+elite"})
nm, tag = A.nm, A.tag
FIDS, DIMS = A.FIDS, A.DIMS
ALGS14 = A.APP_OLD + A.APP_NEW            # the 14 optimisers of Tables 12, 14 and 15 (order of analyse_rev.py)
SWARM_OTHER = A.APP_OLD[1:]               # the nine other swarm algorithms
R5_BLOCKS = ["E13a", "E13b", "E13c", "E13d", "E14", "E8x", "E13e"]
PROXY_FB = False
LINK_X_PATH = None

L = []   # report lines
F = {}   # facts


def p(s=""):
    L.append(s)


def f4(x):
    return f"{x:.4f}"


def sci(x, d=2):
    """x in d+1 significant digits, 'a.bc x 10^e' as in Table 2 (ASCII)."""
    if x == 0 or not np.isfinite(x):
        return str(x)
    e = int(np.floor(np.log10(abs(x))))
    m = x / 10 ** e
    if round(m, d) >= 10:
        m /= 10
        e += 1
    return f"{m:.{d}f}e{e:+03d}"


def wilcoxon_p(x, y):
    """scipy.stats.wilcoxon with defaults, as analyse_rev.py; 1.0 (flagged) when every pair is equal."""
    if np.all(np.asarray(x) == np.asarray(y)):
        return 1.0, "all pairs equal"
    try:
        return float(stats.wilcoxon(x, y).pvalue), ""
    except ValueError as e:
        return 1.0, f"wilcoxon: {e}"


# ====================================================================== 6. integrity
def sec_integrity():
    p("## 6. Integrity of the records (all blocks of launch_r5.ps1)")
    p("Expected jobs from blocks.py; a cell file is written by revrun.py only when all its runs are done, and "
      "revrun.py raises if an optimiser returns before its budget is used. Checks per cell: run indices and seeds "
      "equal to blocks.py; errors finite; the last of the 100 curve checkpoints (taken at the full budget) finite "
      "and equal to the final error; application cells: stored best points re-evaluated on the problem give the "
      "stored errors.")
    p("")
    p("| Block | Spec | Cells done/expected | Runs done/expected | FEs per run | Seeds as blocks.py | Last checkpoint = final error | Best points re-evaluated (max abs diff) | Recorded s (sum) | Problems |")
    p("|---|---|---|---|---|---|---|---|---|---|")
    out = {}
    for b in R5_BLOCKS:
        jobs = getattr(BL, b)()
        cells = {}
        for j in jobs:
            cells.setdefault((j[1], j[2]), []).append(j)
        specs = sorted({k[0] for k in cells})
        for spec in specs:
            sc = {k: v for k, v in cells.items() if k[0] == spec}
            done_c = done_r = 0
            seeds_ok = curve_ok = 0
            reev_n, reev_max = 0, 0.0
            fes = sorted({j[6] for v in sc.values() for j in v})
            secs = 0.0
            probs = []
            for (sp, cell), js in sc.items():
                path = os.path.join(RV, b, tag(sp), f"{cell}.npz")
                if not os.path.exists(path):
                    continue
                d = A.npz(path)
                done_c += 1
                o = np.argsort(d["runs"])
                runs, seeds, err = d["runs"][o], d["seeds"][o], d["errors"][o]
                js = sorted(js, key=lambda j: j[4])
                done_r += len(runs)
                if not np.array_equal(runs, [j[4] for j in js]):
                    probs.append(f"{cell}: runs {runs.tolist()}")
                if np.array_equal(seeds, [j[5] for j in js]):
                    seeds_ok += 1
                else:
                    probs.append(f"{cell}: seeds differ from blocks.py")
                if not np.all(np.isfinite(err)):
                    probs.append(f"{cell}: non-finite errors")
                cv = d["curves"][o]
                if cv.shape == (len(js), 100) and np.all(np.isfinite(cv[:, -1])) and np.allclose(cv[:, -1], err, rtol=0, atol=0):
                    curve_ok += 1
                else:
                    probs.append(f"{cell}: last checkpoint missing or different from the final error")
                secs += float(d["seconds"].sum())
                if "best_x" in d:
                    prob = revprob.make(js[0][3])
                    fx = np.asarray(prob.f(np.atleast_2d(d["best_x"][o])), float) - prob.f_opt
                    reev_n += len(fx)
                    reev_max = max(reev_max, float(np.max(np.abs(fx - err))))
            ok = done_c == len(sc) and not probs
            rec = dict(cells_done=done_c, cells_expected=len(sc), runs_done=done_r,
                       runs_expected=sum(len(v) for v in sc.values()), fes=fes, seeds_ok=seeds_ok, curve_ok=curve_ok,
                       reevaluated=reev_n, reeval_max_abs_diff=reev_max, seconds_sum=secs, problems=probs, complete=ok)
            out[f"{b}|{nm(spec)}"] = rec
            p(f"| {b} | {nm(spec)} | {done_c}/{len(sc)} | {done_r}/{rec['runs_expected']} | "
              f"{', '.join(str(x) for x in fes)} | {seeds_ok}/{done_c} | {curve_ok}/{done_c} | "
              + (f"{reev_n} ({reev_max:.1e})" if reev_n else "n/a") + f" | {secs:.0f} | "
              + ("; ".join(probs[:5]) + (f" (+{len(probs) - 5} more)" if len(probs) > 5 else "") if probs else "none")
              + " |")
    p("")
    # reproduction: E8x SBOA/CPO on DPS-3 use the seeds of the stored DPS-3 application runs (E8 = E4a seeds)
    rep = {}
    for a in BL.LINK_X:
        path = os.path.join(RV, "E8x", tag(a), "DPS-3.npz")
        if not os.path.exists(path):
            continue
        e1, s1, _, _ = A._sorted(A.npz(path))
        e0, s0, _, _ = A._sorted(A.npz(os.path.join(ST, "apps", a, "FDPS-3_D0.npz")))
        rep[nm(a)] = dict(seeds_equal=bool(np.array_equal(s0, s1)), identical=int(np.sum(e0 == e1)), n=int(e1.size),
                          max_abs_diff=float(np.max(np.abs(e0 - e1))))
    if rep:
        p("Reproduction check: E8x scheduling runs on DPS-3 against the stored DPS-3 application runs of Table 12 "
          "(same seeds): " + "; ".join(f"{k}: seeds equal {v['seeds_equal']}, final errors identical in "
                                       f"{v['identical']}/{v['n']} runs (max abs diff {v['max_abs_diff']:.1e})"
                                       for k, v in rep.items()))
        p("")
    # logs
    logs = {}
    for fn in ("log_r5.txt", "log_r5_steps.txt", "log_link_x.txt"):
        path = os.path.join(RV, fn)
        if os.path.exists(path):
            raw = open(path, "rb").read()  # PowerShell 5.1 '*>' writes UTF-16 LE, Out-File -Encoding utf8 a BOM
            txt = raw.decode("utf-16") if raw[:2] in (b"\xff\xfe", b"\xfe\xff") else raw.decode("utf-8-sig", errors="replace")
            bad = [ln for ln in txt.splitlines() if any(w in ln.lower() for w in ("error", "traceback", "warning", "exception"))]
            logs[fn] = dict(lines=len(txt.splitlines()), flagged=bad[:10], last=txt.strip().splitlines()[-1] if txt.strip() else "")
        else:
            logs[fn] = None
    p("Logs: " + "; ".join(f"{k}: " + ("missing" if v is None else
                                        f"{v['lines']} lines, lines with error/traceback/warning/exception: "
                                        f"{len(v['flagged'])}, last line '{v['last']}'") for k, v in logs.items()))
    p(f"done_r5.txt present: {os.path.exists(os.path.join(RV, 'done_r5.txt'))}")
    p("")
    F["integrity"] = dict(blocks=out, reproduction_E8x_DPS3=rep, logs=logs,
                          done_r5=os.path.exists(os.path.join(RV, "done_r5.txt")))


# ====================================================================== 1. origin tests (E13a, E13b)
RADII = [0, 20, 40, 60, 80]
CT_R = [0, 20, 80, 500]
SF = A.SHIFT_FUNCS


def med_fixed(spec):
    if spec in A.SWARM13:
        d = A.npz(os.path.join(ST, "diag_shift", f"{spec}_D30.npz"))
        return np.median(np.maximum(d["errors"], S.FLOOR), axis=2)
    blk = "E13a" if spec == MH else "E2a"
    return np.array([[np.median(np.maximum(A.npz(os.path.join(RV, blk, tag(spec), f"{k}_r{r}_D30.npz"))["errors"],
                                           S.FLOOR)) for r in RADII] for k in SF])


def med_ct(spec):
    blk = "E13b" if spec == MH else "E2b"
    E = np.array([[A._sorted(A.npz(os.path.join(RV, blk, tag(spec), f"{k}_ct{r}_D30.npz")))[0] for r in CT_R]
                  for k in SF])
    return np.median(np.maximum(E, S.FLOOR), axis=2)


def idx_fixed(m):  # Table 2 index (analyse_rev.sec_origin)
    return float(np.mean([np.log10(m[k, 1:].max()) - np.log10(m[k, 0]) for k in range(4)]))


def idx_sym(m):
    return float(np.mean([np.max(np.abs(np.log10(m[k, 1:]) - np.log10(m[k, 0]))) for k in range(4)]))


def sec_origin():
    p("## 1. Origin tests: M+H (E13a fixed box, E13b co-translated; D = 30, 20 runs, 30,000 FEs)")
    p("Index definitions and code as in analyse_rev.sec_origin (Table 2, Table S9): fixed = mean over the four "
      "functions of log10(max median at r > 0 / median at r = 0); symmetric = largest |log10 change|; normalised = "
      "each term divided by log10(initial error / median at r = 0); co-translated = fixed formula on the "
      "co-translated medians (r = 0, 20, 80, 500); acc0 = mean log10 median error at r = 0. Errors below 1e-8 "
      "count as 1e-8. Seeds: E13a = E2a seeds, E13b = E2b seeds (same seeds as the HTG-only cells).")
    p("")
    e0 = np.array([A.init_error(k, 0) for k in SF])

    def idx_norm(m):
        return float(np.mean([(np.log10(m[k, 1:].max()) - np.log10(m[k, 0])) / (np.log10(e0[k]) - np.log10(m[k, 0]))
                              for k in range(4)]))

    specs = ["fedo_final", "do", HTG, A.DO_R, A.DO_M, A.RHI, A.MHI, MH]
    med, medc, rows = {}, {}, {}
    for s in specs:
        med[s] = med_fixed(s)
        medc[s] = med_ct(s)
        rows[s] = dict(alg=nm(s), fixed=idx_fixed(med[s]), sym=idx_sym(med[s]), norm=idx_norm(med[s]),
                       cotrans=idx_fixed(medc[s]), acc0=float(np.mean(np.log10(med[s][:, 0]))))
    # reproduction of the stored read-out for the existing rows
    rep = {}
    fp = os.path.join(OUT, "facts_rev_origin.json")
    if os.path.exists(fp):
        old = {r_["alg"]: r_ for r_ in json.load(open(fp))["origin"]["rows"]}
        for s in specs[:-1]:
            o = old.get(nm(s))
            if o:
                rep[nm(s)] = max(abs(o[k] - rows[s][k]) for k in ("fixed", "sym", "norm", "cotrans", "acc0"))
    p("| Algorithm | Io fixed box | Io symmetric | Io normalised | Io co-translated | acc0 |")
    p("|---|---|---|---|---|---|")
    for s in specs:
        r_ = rows[s]
        p(f"| {r_['alg']} | {r_['fixed']:.2f} | {r_['sym']:.2f} | {r_['norm']:.2f} | {r_['cotrans']:.2f} | {r_['acc0']:.2f} |")
    p("")
    p("Unrounded M+H: " + ", ".join(f"{k} {rows[MH][k]:.4f}" for k in ("fixed", "sym", "norm", "cotrans", "acc0"))
      + "; HTG-only: " + ", ".join(f"{k} {rows[HTG][k]:.4f}" for k in ("fixed", "sym", "norm", "cotrans", "acc0")))
    p("Reproduction of facts_rev_origin.json for the seven existing rows (max abs difference over the five indices): "
      + ", ".join(f"{k} {v:.1e}" for k, v in rep.items()))
    # place among the 13 algorithms and five variants of Table 2
    allrows = {}
    if os.path.exists(fp):
        for r_ in json.load(open(fp))["origin"]["rows"]:
            allrows[r_["alg"]] = r_
    allrows["M+H"] = rows[MH]
    place = {}
    for k in ("fixed", "norm", "cotrans"):
        order = sorted(allrows, key=lambda a: allrows[a][k])
        place[k] = dict(position=order.index("M+H") + 1, of=len(order), lower=[a for a in order[:order.index("M+H")]])
    p("Position of M+H among the 18 rows of Table 2 (13 algorithms, five variants) plus M+H (1 = least origin-sensitive): "
      + "; ".join(f"{k}: {v['position']} of {v['of']}" for k, v in place.items()))
    p("")
    p("Table 2 row format (median errors at r = 0 and r = 80, three significant digits):")
    p("")
    p("| Algorithm | Sphere r=0 | Sphere r=80 | Ellipsoid r=0 | Ellipsoid r=80 | Rastrigin r=0 | Rastrigin r=80 | Ackley r=0 | Ackley r=80 | Io | Io normalised | Io co-translated |")
    p("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for s in (HTG, MH):
        m = med[s]
        p(f"| {nm(s)} | " + " | ".join(f"{sci(m[k, 0])} | {sci(m[k, 4])}" for k in range(4))
          + f" | {rows[s]['fixed']:.2f} | {rows[s]['norm']:.2f} | {rows[s]['cotrans']:.2f} |")
    p("")
    p("Table S11 format (fixed box, medians at r = 0, 20, 40, 60, 80; two significant digits) and Table S10 format "
      "(co-translated, r = 0, 20, 80, 500):")
    p("")
    p("| Algorithm | Test | " + " | ".join(SF) + " |")
    p("|---|---|" + "---|" * 4)
    for s in (HTG, MH):
        p(f"| {nm(s)} | fixed | " + " | ".join("; ".join(f"{v:.1e}" for v in med[s][k]) for k in range(4)) + " |")
        p(f"| {nm(s)} | co-translated | " + " | ".join("; ".join(f"{v:.1e}" for v in medc[s][k]) for k in range(4)) + " |")
    p("")
    # spread of the runs behind the medians (bimodal functions make a 20-run median unstable)
    spread = {}
    for s in (HTG, MH):
        for test, blk, rr, key in (("fixed", "E13a" if s == MH else "E2a", RADII, "r"),
                                   ("co-translated", "E13b" if s == MH else "E2b", CT_R, "ct")):
            for k in SF:
                e = [np.maximum(A.npz(os.path.join(RV, blk, tag(s), f"{k}_{key}{r}_D30.npz"))["errors"], S.FLOOR) for r in rr]
                spread[f"{nm(s)}|{test}|{k}"] = dict(
                    q25=[float(np.percentile(x, 25)) for x in e], q75=[float(np.percentile(x, 75)) for x in e],
                    below_1e2=[int((x < 1e-2).sum()) for x in e])
    p("Ackley, runs (of 20) ending below 1e-2 at each r (fixed: r = 0..80; co-translated: r = 0, 20, 80, 500): "
      + "; ".join(f"{k.split('|')[0]} {k.split('|')[1]} {v['below_1e2']}" for k, v in spread.items() if k.endswith("ackley")))
    terms = {}
    for s in ("fedo_final", HTG, MH):
        terms[nm(s)] = dict(fixed=[float(np.log10(med[s][k, 1:].max()) - np.log10(med[s][k, 0])) for k in range(4)],
                            cotrans=[float(np.log10(medc[s][k, 1:].max()) - np.log10(medc[s][k, 0])) for k in range(4)])
    p("Per-function terms of the index (sphere, ellipsoid, Rastrigin, Ackley): " + "; ".join(
        f"{k} fixed " + ", ".join(f"{x:.2f}" for x in v["fixed"]) + ", co-translated " + ", ".join(f"{x:.2f}" for x in v["cotrans"])
        for k, v in terms.items()))
    no_ack = {k: dict(fixed=float(np.mean(v["fixed"][:3])), cotrans=float(np.mean(v["cotrans"][:3]))) for k, v in terms.items()}
    p("Index over sphere, ellipsoid and Rastrigin only (Ackley left out): " + "; ".join(
        f"{k} fixed {v['fixed']:.2f}, co-translated {v['cotrans']:.2f}" for k, v in no_ack.items()))
    p("")
    r_ = rows[MH]
    h = rows[HTG]
    p(f"Statement: M+H, which lacks the rewrite, is origin-sensitive like HTG-only: fixed-box index {r_['fixed']:.2f} "
      f"(HTG-only {h['fixed']:.2f}, FEDO {rows['fedo_final']['fixed']:.2f}), normalised {r_['norm']:.2f} "
      f"(HTG-only {h['norm']:.2f}, FEDO {rows['fedo_final']['norm']:.2f}), co-translated {r_['cotrans']:.2f} "
      f"(HTG-only {h['cotrans']:.2f}, FEDO {rows['fedo_final']['cotrans']:.2f}); the co-translated value of M+H is "
      f"lowered by its Ackley median at r = 0 (without Ackley: M+H {no_ack['M+H']['cotrans']:.2f}, HTG-only "
      f"{no_ack['HTG-only']['cotrans']:.2f}).")
    p("")
    F["origin"] = dict(rows={nm(s): rows[s] for s in specs}, init_error=e0.tolist(), reproduction=rep, place=place,
                       spread=spread, terms=terms, without_ackley=no_ack,
                       med_fixed={nm(s): med[s].tolist() for s in (HTG, MH)},
                       med_cotrans={nm(s): medc[s].tolist() for s in (HTG, MH)})


# ====================================================================== application helpers
def J_cold(a, inst):
    if a == MH:
        return A.block_J("E13c", MH, inst)
    if a == EH:
        return A.block_J("E14", EH, inst)
    return A.app_J(a, inst)


def J_warm(a, inst):
    if a == MH:
        return A.block_J("E13d", MH, inst)
    if a == EH:
        return A.block_J("E14", EH, inst + "-seeded")
    return A.app_J(a, inst, seeded=True)


def pair_app(x, sx, y, sy):
    """As analyse_rev.sec_e3 (Table S16): A12 of x over y (higher J better) [CI], mean difference x - y [CI],
    signed-rank p on seed-matched runs (rank-sum if the seeds differ)."""
    paired = bool(np.array_equal(sx, sy))
    a, lo, hi = S.a12_ci(-x + 10, -y + 10, B=1000)
    md = S.boot_mean_diff(x, y, paired=paired)
    if paired:
        pv, note = wilcoxon_p(x, y)
    else:
        pv, note = float(stats.ranksums(x, y).pvalue), "rank-sum (seeds differ)"
    return dict(a12=[a, lo, hi], mean_diff=list(md), p=pv, paired=paired, note=note)


def fmt_pair(r_):
    a, md = r_["a12"], r_["mean_diff"]
    return (f"A12 {a[0]:.2f} [{a[1]:.2f}, {a[2]:.2f}]; mean diff {md[0]:+.4f} [{md[1]:+.4f}, {md[2]:+.4f}]; "
            f"{'signed-rank' if r_['paired'] else 'rank-sum'} p={S.fmt_p(r_['p'])}" + (f" ({r_['note']})" if r_['note'] else ""))


def vgpm_rule(inst):
    n, Q, s = BL.VGPM_NAMED[inst]
    pr = revprob.make(BL.vgpm_def(inst + "-seeded", n, Q, s, seeded=True))
    return float(-pr.f(np.atleast_2d(pr.meta["instance"].seed_z))[0])


def cold_table(extra, label):
    """Tables 12/14 with one extra optimiser: ranks among 15, FEDO vs extra (Holm over the 14 comparisons)."""
    res = {}
    for inst in A.DPS_NAMED + A.VGPM_NAMED:
        J = {a: J_cold(a, inst) for a in ALGS14 + [extra]}
        if J[extra] is None:
            res[inst] = None
            continue
        algs = ALGS14 + [extra]
        means = {a: float(J[a][0].mean()) for a in algs}
        sds = {a: float(J[a][0].std(ddof=1)) for a in algs}
        order = sorted(algs, key=lambda a: -means[a])
        order14 = sorted(ALGS14, key=lambda a: -means[a])
        x, sx, _ = J["fedo_final"]
        pv = []
        for a in algs[1:]:
            y, sy, _ = J[a]
            pv.append(wilcoxon_p(x, y)[0] if np.array_equal(sx, sy) else float(stats.ranksums(x, y).pvalue))
        ph = S.holm(pv)
        ph13 = S.holm(pv[:-1])
        y, sy, t = J[extra]
        res[inst] = dict(mean=means[extra], sd=sds[extra], sec=float(t.mean()),
                         rank15=order.index(extra) + 1, fedo_rank15=order.index("fedo_final") + 1,
                         fedo_rank14=order14.index("fedo_final") + 1,
                         above=[nm(a) for a in order[:order.index(extra)]],
                         fedo_mean=means["fedo_final"], htg_mean=means[HTG],
                         vs_fedo=pair_app(x, sx, y, sy), p_holm14=float(ph[-1]),
                         holm_changes=[nm(a) for a, h13, h14 in zip(algs[1:-1], ph13, ph[:-1]) if (h13 < 0.05) != (h14 < 0.05)],
                         vs_htg=pair_app(y, sy, *J[HTG][:2]),
                         order=[nm(a) for a in order], means={nm(a): means[a] for a in algs})
    return res


def warm_table(extra):
    res = {}
    for inst in A.VGPM_NAMED:
        J = {a: J_warm(a, inst) for a in ALGS14 + [extra]}
        if J[extra] is None:
            res[inst] = None
            continue
        rule = vgpm_rule(inst)
        algs = ALGS14 + [extra]
        rows = {}
        for a in algs:
            y, sy, t = J[a]
            gain = y - rule
            rows[a] = dict(mean=float(y.mean()), sd=float(y.std(ddof=1)), gain_pct=float(100 * gain.mean() / rule),
                           improved=int((gain > 1e-12).sum()), sec=float(t.mean()))
        x, sx, _ = J["fedo_final"]
        pv = []
        for a in algs[1:]:
            y, sy, _ = J[a]
            pv.append(wilcoxon_p(x, y)[0] if np.array_equal(sx, sy) else float(stats.ranksums(x, y).pvalue))
        ph = S.holm(pv)
        order = sorted(algs, key=lambda a: -rows[a]["mean"])
        y, sy, _ = J[extra]
        best_sw = max(SWARM_OTHER, key=lambda a: rows[a]["mean"])
        res[inst] = dict(rule=rule, row=rows[extra], fedo=rows["fedo_final"], htg=rows[HTG],
                         rank15=order.index(extra) + 1, fedo_rank15=order.index("fedo_final") + 1,
                         above=[nm(a) for a in order[:order.index(extra)]], p_holm14=float(ph[-1]),
                         vs_fedo=pair_app(y, sy, x, sx), vs_htg=pair_app(y, sy, *J[HTG][:2]),
                         best_swarm=nm(best_sw), best_swarm_mean=rows[best_sw]["mean"],
                         vs_best_swarm=pair_app(y, sy, *J[best_sw][:2]),
                         swarm_above=[nm(a) for a in SWARM_OTHER if rows[a]["mean"] > rows[extra]["mean"]],
                         means={nm(a): rows[a]["mean"] for a in algs})
    return res


# ====================================================================== 2. applications (E13c, E13d)
def sec_apps():
    p("## 2. Applications: M+H on the eight named instances (E13c cold, E4a seeds; E13d warm, E4b seeds; 30 runs, 30,000 FEs)")
    p("Comparators are the stored records read by analyse_rev.app_J. Rank: by mean J among the 14 optimisers of "
      "Tables 12, 14 and 15 plus M+H (15). FEDO vs M+H: Wilcoxon signed-rank on the 30 seed-matched runs (as Table "
      "S16), A12 = P(FEDO run has higher J) + 0.5 P(tie) [95% CI, 1000 bootstraps], mean difference FEDO - M+H "
      "[95% CI]; pHolm(14) = Holm over the 13 comparisons of Tables 12/14/15 plus M+H. Recorded seconds come from "
      "a run with 10 parallel workers and are not comparable with the single-process times of Tables 12 and 15.")
    p("")
    # reproduction of Table S16 (FEDO vs HTG-only) with the same code
    rep = {}
    for inst in A.DPS_NAMED + A.VGPM_NAMED:
        x, sx, _ = A.app_J("fedo_final", inst)
        y, sy, _ = A.app_J(HTG, inst)
        rep[inst] = pair_app(x, sx, y, sy)
    p("Check, FEDO vs HTG-only with the same code (Table S16): " + "; ".join(
        f"{k} A12 {v['a12'][0]:.2f} [{v['a12'][1]:.2f}, {v['a12'][2]:.2f}], p={S.fmt_p(v['p'])}" for k, v in rep.items()))
    p("")
    cold = cold_table(MH, "M+H")
    p("### Cold start (Tables 12 and 14)")
    p("| Instance | FEDO mean | HTG-only mean | M+H mean (SD) | M+H rank of 15 | FEDO rank of 15 | FEDO vs M+H | pHolm(14) | M+H vs HTG-only |")
    p("|---|---|---|---|---|---|---|---|---|")
    for inst, r_ in cold.items():
        if r_ is None:
            p(f"| {inst} | missing |")
            continue
        v = r_["vs_htg"]
        p(f"| {inst} | {f4(r_['fedo_mean'])} | {f4(r_['htg_mean'])} | {f4(r_['mean'])} ({r_['sd']:.4f}) | {r_['rank15']} | "
          f"{r_['fedo_rank15']} | {fmt_pair(r_['vs_fedo'])} | {S.fmt_p(r_['p_holm14'])} | "
          f"diff {v['mean_diff'][0]:+.4f} [{v['mean_diff'][1]:+.4f}, {v['mean_diff'][2]:+.4f}], p={S.fmt_p(v['p'])} |")
    p("")
    mr = {}
    for fam, insts in (("DPS", A.DPS_NAMED), ("VGPM", A.VGPM_NAMED)):
        ok = [cold[i] for i in insts if cold[i] is not None]
        if len(ok) == 4:
            mr[fam] = dict(mh=float(np.mean([r_["rank15"] for r_ in ok])), fedo=float(np.mean([r_["fedo_rank15"] for r_ in ok])))
            p(f"{fam}: mean rank of M+H among 15 over the four instances {mr[fam]['mh']:.2f}; FEDO {mr[fam]['fedo']:.2f}; "
              "optimisers above M+H: " + "; ".join(f"{i}: {', '.join(cold[i]['above'])}" for i in insts))
    p("Unrounded mean J, M+H minus FEDO (cold): " + ", ".join(
        f"{i} {r_['mean'] - r_['fedo_mean']:+.6f}" for i, r_ in cold.items() if r_))
    chg = {i: r_["holm_changes"] for i, r_ in cold.items() if r_ and r_["holm_changes"]}
    p("Existing FEDO comparisons whose Holm decision at 0.05 would change if M+H joined the family: "
      + (str(chg) if chg else "none"))
    p("")
    warm = warm_table(MH)
    p("### Warm start (Table 15; first initial member = hardship-premium placement)")
    p("| Instance | Rule J | FEDO mean (SD) gain % | HTG-only mean gain % | M+H mean (SD) gain % | M+H runs improving | M+H rank of 15 | M+H vs FEDO | pHolm(14) | M+H vs HTG-only | Best other swarm (mean) |")
    p("|---|---|---|---|---|---|---|---|---|---|---|")
    for inst, r_ in warm.items():
        if r_ is None:
            p(f"| {inst} | missing |")
            continue
        w, fd, h = r_["row"], r_["fedo"], r_["htg"]
        v = r_["vs_htg"]
        p(f"| {inst} | {f4(r_['rule'])} | {f4(fd['mean'])} ({fd['sd']:.4f}) {fd['gain_pct']:+.2f} | {f4(h['mean'])} {h['gain_pct']:+.2f} | "
          f"{f4(w['mean'])} ({w['sd']:.4f}) {w['gain_pct']:+.2f} | {w['improved']}/30 | {r_['rank15']} | "
          f"{fmt_pair(r_['vs_fedo'])} (A12 and diff: M+H over FEDO) | {S.fmt_p(r_['p_holm14'])} | "
          f"diff {v['mean_diff'][0]:+.4f}, p={S.fmt_p(v['p'])} | {r_['best_swarm']} {f4(r_['best_swarm_mean'])} |")
    p("")
    # statement
    ok = [r_ for r_ in cold.values() if r_ is not None]
    if len(ok) == 8:
        nb = sum(1 for r_ in ok if r_["vs_fedo"]["mean_diff"][0] > 0 and r_["vs_fedo"]["p"] < 0.05)
        nw = sum(1 for r_ in ok if r_["vs_fedo"]["mean_diff"][0] < 0 and r_["vs_fedo"]["p"] < 0.05)
        nbh = sum(1 for r_ in ok if r_["vs_fedo"]["mean_diff"][0] > 0 and r_["p_holm14"] < 0.05)
        nhb = sum(1 for r_ in ok if r_["vs_htg"]["mean_diff"][0] > 0)
        p(f"Statement (cold): FEDO's mean J is higher than M+H's on "
          f"{sum(1 for r_ in ok if r_['vs_fedo']['mean_diff'][0] > 0)} of the 8 instances, significantly on {nb} "
          f"(unadjusted signed-rank p<0.05; {nbh} after Holm over 14), lower significantly on {nw}; M+H's mean is above "
          f"HTG-only's on {nhb} of 8; M+H ranks {', '.join(str(r_['rank15']) for r_ in ok)} of 15 on DPS-1 to DPS-4 and "
          f"VGPM-1 to VGPM-4.")
    okw = [r_ for r_ in warm.values() if r_ is not None]
    if len(okw) == 4:
        p("Statement (warm): M+H gains " + ", ".join(f"{r_['row']['gain_pct']:+.2f}%" for r_ in okw)
          + " over the rule on VGPM-1 to VGPM-4 (FEDO " + ", ".join(f"{r_['fedo']['gain_pct']:+.2f}%" for r_ in okw)
          + "; HTG-only " + ", ".join(f"{r_['htg']['gain_pct']:+.2f}%" for r_ in okw) + "), runs improving "
          + ", ".join(f"{r_['row']['improved']}" for r_ in okw) + " of 30; rank " + ", ".join(str(r_["rank15"]) for r_ in okw)
          + " of 15.")
    p("")
    F["apps"] = dict(cold=cold, warm=warm, mean_rank=mr, check_fedo_vs_htg=rep)


# ====================================================================== 3. full CEC2017 budget (E13e)
def fb_path(f, D):
    return os.path.join(RV, "E13e", tag(MH), f"F{f}_D{D}.npz")


def fb_get(spec, f, D):
    if spec == MH:
        path = fb_path(f, D)
        if PROXY_FB and not os.path.exists(path):
            return A.cecfb(HTG, f, D)
        e, s, r, t = A._sorted(A.npz(path))
        if not np.array_equal(r, np.arange(1, 31)):
            raise ValueError(f"E13e runs incomplete F{f} D{D}: {r}")
        return S.floor(e), s, t
    return A.cecfb(spec, f, D)


def pair_cec(a, b, get):
    """As analyse_rev.sec_e3 (Table S15) for any pair: per-cell A12 (a better), median paired log10 error ratio
    a/b, per-cell signed-rank W/T/L; pooled mean A12 and median log ratio with bootstrap CI over functions."""
    A12, LR, SR = np.zeros((29, 4)), np.zeros((29, 4)), np.empty((29, 4), object)
    for fi, f in enumerate(FIDS):
        for di, D in enumerate(DIMS):
            x, sx, _ = get(a, f, D)
            y, sy, _ = get(b, f, D)
            assert np.array_equal(sx, sy), (a, b, f, D)
            A12[fi, di] = S.a12(x, y)
            LR[fi, di] = np.median(np.log10(x) - np.log10(y))
            SR[fi, di] = S.signedrank_sign(x, y)[0]
    a_est = S.cluster_boot(lambda ii: A12[ii].mean(), 29)
    lr_est = S.cluster_boot(lambda ii: np.median(LR[ii]), 29)
    cnt = {k: int((SR == k).sum()) for k in "+=-"}
    perdim = {}
    for di, D in enumerate(DIMS):
        of = S.over_functions(np.log10([get(a, f, D)[0].mean() for f in FIDS]),
                              np.log10([get(b, f, D)[0].mean() for f in FIDS]))
        perdim[D] = dict(a12=float(A12[:, di].mean()), wtl={k: int((SR[:, di] == k).sum()) for k in "+=-"},
                         over_functions=list(of))
    return dict(mean_a12=list(a_est), median_log10_ratio=list(lr_est), signedrank_wtl=cnt, per_dim=perdim)


def fmt_pair_cec(r_):
    a, lr, c = r_["mean_a12"], r_["median_log10_ratio"], r_["signedrank_wtl"]
    return (f"pooled A12 {a[0]:.3f} [{a[1]:.3f}, {a[2]:.3f}]; median paired log10 error ratio {lr[0]:+.3f} "
            f"[{lr[1]:+.3f}, {lr[2]:+.3f}]; per-cell signed-rank W/T/L {c['+']}/{c['=']}/{c['-']}")


def sec_fb():
    p("## 3. Full CEC2017 budget: M+H (E13e; 10,000 D FEs, 30 runs, E5 seeds)")
    have = sum(os.path.exists(fb_path(f, D)) for f in FIDS for D in DIMS)
    p(f"E13e cells present: {have} of 116." + (" PROXY MODE: missing cells replaced by HTG-only (code test only)."
                                               if PROXY_FB else ""))
    if have < 116 and not PROXY_FB:
        p("E13e incomplete: section not computed.")
        p("")
        F["fb"] = dict(cells_present=have, complete=False)
        return
    # Table 9 with M+H added (twelve algorithms; Holm over the eleven competitors of FEDO at each dimension)
    specs = A.FB + [MH]
    A.L.clear()
    A.compare_table("Table 9 set plus M+H (twelve algorithms), full budget", specs, fb_get, "t9mh")
    res = A.F["t9mh"]
    p("Table 9 recomputed with M+H as a twelfth algorithm (analyse_rev.compare_table; Friedman over 12; Holm over "
      "the 11 competitors of FEDO at each dimension; pooled A12 = mean over the 116 function-dimension pairs, "
      "FEDO better > 0.5, bootstrap CI over functions):")
    p("")
    L.extend(A.L[1:])
    # FEDO vs M+H row
    j = len(specs) - 2
    rowmh = {D: res["dims"][D]["rows"][j] for D in DIMS}
    # placement of M+H and FEDO in the twelve-algorithm ranking
    names = [nm(s) for s in specs]
    pl = {}
    for D in DIMS:
        mrk = np.array(res["dims"][D]["mean_ranks"])
        o = list(np.argsort(mrk))
        pl[D] = dict(mh=o.index(len(specs) - 1) + 1, fedo=o.index(0) + 1, mh_rank=float(mrk[-1]), fedo_rank=float(mrk[0]),
                     htg_rank=float(mrk[names.index("HTG-only")]))
    pr = np.array(res["pooled_mean_ranks"])
    o = list(np.argsort(pr))
    pl["pooled"] = dict(mh=o.index(len(specs) - 1) + 1, fedo=o.index(0) + 1, mh_rank=float(pr[-1]), fedo_rank=float(pr[0]),
                        htg_rank=float(pr[names.index("HTG-only")]))
    p("Placement in the twelve-algorithm ranking (position by mean rank, 1 = best): " + "; ".join(
        f"{k}: M+H {v['mh']} ({v['mh_rank']:.2f}), FEDO {v['fedo']} ({v['fedo_rank']:.2f}), HTG-only ({v['htg_rank']:.2f})"
        for k, v in pl.items()))
    # check: existing competitors' pooled A12 against the stored Table 9 read-out; Holm decisions that change
    chk, chg = {}, []
    fp = os.path.join(OUT, "facts_rev_tables.json")
    if os.path.exists(fp):
        old = json.load(open(fp))["table_full"]
        for c in old["pooled_a12"]:
            chk[c] = max(abs(a - b) for a, b in zip(old["pooled_a12"][c], res["pooled_a12"][c]))
        for D in DIMS:
            for ro, rn in zip(old["dims"][str(D)]["rows"], res["dims"][D]["rows"]):
                assert ro["comp"] == rn["comp"]
                if (ro["p_holm"] < 0.05) != (rn["p_holm"] < 0.05):
                    chg.append(f"D={D} {rn['comp']}: {ro['p_holm']:.3f} -> {rn['p_holm']:.3f}")
    p("Check: pooled A12 of the ten existing competitors equal to facts_rev_tables.json (max abs diff): "
      + ", ".join(f"{k} {v:.1e}" for k, v in chk.items()))
    p("Existing FEDO comparisons whose Holm decision at 0.05 changes when the family grows from 10 to 11: "
      + ("; ".join(chg) if chg else "none"))
    p("")
    # Table S15 style pairs
    p("Table S15 format (analyse_rev.sec_e3 statistics; over functions: unadjusted Wilcoxon signed-rank on log10 "
      "mean errors, functions first better:worse; per-function signed-rank on seed-matched runs):")
    p("")
    pairs = {}
    for lab, a, b, get in (("FEDO vs M+H, full budget", "fedo_final", MH, fb_get),
                           ("M+H vs HTG-only, full budget", MH, HTG, fb_get),
                           ("FEDO vs HTG-only, full budget (check against Table S15)", "fedo_final", HTG, fb_get),
                           ("FEDO vs M+H, 30,000 FEs", "fedo_final", MH, A.cec30),
                           ("M+H vs HTG-only, 30,000 FEs", MH, HTG, A.cec30)):
        r_ = pair_cec(a, b, get)
        pairs[lab] = r_
        p(f"- {lab}: {fmt_pair_cec(r_)}")
        for D in DIMS:
            d_ = r_["per_dim"][D]
            of = d_["over_functions"]
            p(f"  - D={D}: mean A12 {d_['a12']:.3f}; W/T/L {d_['wtl']['+']}/{d_['wtl']['=']}/{d_['wtl']['-']}; "
              f"over functions p={S.fmt_p(of[0])} ({of[1]}:{of[2]})")
    p("")
    p("FEDO vs M+H in the Table 9 family (Holm over 11): " + "; ".join(
        f"D={D}: p={S.fmt_p(rowmh[D]['p'])}, pHolm={S.fmt_p(rowmh[D]['p_holm'])} ({rowmh[D]['better']}:{rowmh[D]['worse']}), "
        f"A12 {rowmh[D]['a12'][0]:.2f} [{rowmh[D]['a12'][1]:.2f}, {rowmh[D]['a12'][2]:.2f}]" for D in DIMS)
      + f"; pooled A12 {res['pooled_a12']['M+H'][0]:.2f} [{res['pooled_a12']['M+H'][1]:.2f}, {res['pooled_a12']['M+H'][2]:.2f}]")
    sig_b = [D for D in DIMS if rowmh[D]["p_holm"] < 0.05 and rowmh[D]["better"] > rowmh[D]["worse"]]
    sig_w = [D for D in DIMS if rowmh[D]["p_holm"] < 0.05 and rowmh[D]["better"] < rowmh[D]["worse"]]
    sig_txt = []
    if sig_b:
        sig_txt.append(f"FEDO is significantly better than M+H at D = {', '.join(map(str, sig_b))}")
    if sig_w:
        sig_txt.append(f"significantly worse at D = {', '.join(map(str, sig_w))}")
    if not sig_txt:
        sig_txt.append("FEDO and M+H are not separated at any dimension")
    p(f"Statement: at the full budget M+H ranks {pl['pooled']['mh']} of 12 in the pooled ranking ({pl['pooled']['mh_rank']:.2f}; "
      f"FEDO {pl['pooled']['fedo_rank']:.2f}, position {pl['pooled']['fedo']}); " + " and ".join(sig_txt)
      + f" (pHolm over the 11 competitors of FEDO); pooled A12 (FEDO better) "
      f"{res['pooled_a12']['M+H'][0]:.2f} [{res['pooled_a12']['M+H'][1]:.2f}, {res['pooled_a12']['M+H'][2]:.2f}].")
    p("")
    F["fb"] = dict(cells_present=have, complete=have == 116, proxy=PROXY_FB, table9_plus_mh=res, fedo_vs_mh=rowmh,
                   placement=pl, check_pooled_a12=chk, holm_changes=chg, pairs=pairs)


# ====================================================================== 4. E14 elite admitted to the hub pool
def sec_e14():
    p("## 4. E14: FEDO with the best site admitted to the hub pool (fedo_final elite_hub=True), VGPM-1 to VGPM-4, 30 runs")
    p("Warm cells use the E4b seeds and the same warm start as Table 15; cold cells the E4a seeds as Table 14. "
      "Comparisons are seed-matched Wilcoxon signed-rank tests; A12 = P(FEDO+elite run has higher J) + 0.5 P(tie); "
      "mean difference FEDO+elite minus comparator [95% CI]. pHolm(4) = Holm over the four instances for the "
      "comparison with FEDO; pHolm(14) = Holm over the 13 comparisons of Table 15 plus FEDO+elite (FEDO as control). "
      "'Gap closed' = (FEDO+elite mean - FEDO mean) / (best other swarm mean - FEDO mean).")
    p("")
    warm = warm_table(EH)
    cold = cold_table(EH, "FEDO+elite")
    cold = {k: v for k, v in cold.items() if k.startswith("VGPM")}
    if any(v is None for v in warm.values()) or any(v is None for v in cold.values()):
        p("E14 records incomplete.")
    pw = [r_["vs_fedo"]["p"] for r_ in warm.values() if r_]
    hw = S.holm(pw) if pw else []
    pc = [r_["vs_fedo"]["p"] for r_ in cold.values() if r_]
    hc = S.holm(pc) if pc else []
    p("### Warm start")
    p("| Instance | Rule J | FEDO mean (SD) gain %; improving | FEDO+elite mean (SD) gain %; improving | vs FEDO | pHolm(4) | Rank of 15 | Best other swarm: mean | vs best other swarm | Other swarm algorithms above FEDO+elite | Gap closed |")
    p("|---|---|---|---|---|---|---|---|---|---|---|")
    wi = [k for k, v in warm.items() if v]
    for (inst, r_), h in zip([(k, warm[k]) for k in wi], hw):
        w, fd = r_["row"], r_["fedo"]
        gap = (w["mean"] - fd["mean"]) / (r_["best_swarm_mean"] - fd["mean"]) if r_["best_swarm_mean"] != fd["mean"] else float("nan")
        r_["gap_closed"] = gap
        r_["p_holm4"] = float(h)
        p(f"| {inst} | {f4(r_['rule'])} | {f4(fd['mean'])} ({fd['sd']:.4f}) {fd['gain_pct']:+.2f}; {fd['improved']}/30 | "
          f"{f4(w['mean'])} ({w['sd']:.4f}) {w['gain_pct']:+.2f}; {w['improved']}/30 | {fmt_pair(r_['vs_fedo'])} | {S.fmt_p(h)} | "
          f"{r_['rank15']} | {r_['best_swarm']} {f4(r_['best_swarm_mean'])} | {fmt_pair(r_['vs_best_swarm'])} | "
          f"{len(r_['swarm_above'])} of 9 ({', '.join(r_['swarm_above'])}) | {gap:.2f} |")
    p("")
    p("pHolm(14) of FEDO+elite against FEDO within the Table 15 family: " + ", ".join(
        f"{k} {S.fmt_p(v['p_holm14'])}" for k, v in warm.items() if v))
    p("")
    p("### Cold start (cost of admitting the incumbent)")
    p("| Instance | FEDO mean (SD) | FEDO+elite mean (SD) | vs FEDO | pHolm(4) | Rank of 15 (FEDO rank) |")
    p("|---|---|---|---|---|---|")
    ci = [k for k, v in cold.items() if v]
    for (inst, r_), h in zip([(k, cold[k]) for k in ci], hc):
        r_["p_holm4"] = float(h)
        p(f"| {inst} | {f4(r_['fedo_mean'])} | {f4(r_['mean'])} ({r_['sd']:.4f}) | {fmt_pair(r_['vs_fedo'])} (FEDO over FEDO+elite) | "
          f"{S.fmt_p(h)} | {r_['rank15']} ({r_['fedo_rank15']}) |")
    p("")
    if len(wi) == 4:
        gaps = [warm[k]["gap_closed"] for k in wi]
        nbetter = sum(1 for k in wi if warm[k]["vs_fedo"]["mean_diff"][0] > 0 and warm[k]["p_holm4"] < 0.05)
        nall = sum(1 for k in wi if not warm[k]["swarm_above"])
        p(f"Statement (warm): admitting the best site to the hub pool raises FEDO's warm-start mean on {nbetter} of 4 "
          f"instances significantly (pHolm over 4 < 0.05); gains over the rule "
          + ", ".join(f"{warm[k]['row']['gain_pct']:+.2f}%" for k in wi) + " against FEDO's "
          + ", ".join(f"{warm[k]['fedo']['gain_pct']:+.2f}%" for k in wi) + "; share of the gap to the best other swarm "
          "algorithm closed " + ", ".join(f"{g:.2f}" for g in gaps) + f"; FEDO+elite is at or above every other swarm "
          f"algorithm's mean on {nall} of 4 instances.")
    if len(ci) == 4:
        p("Statement (cold): FEDO+elite minus FEDO, cold start: " + ", ".join(
            f"{k} {cold[k]['vs_fedo']['mean_diff'][0] * -1:+.4f} (p={S.fmt_p(cold[k]['vs_fedo']['p'])})" for k in ci) + ".")
    p("")
    F["e14"] = dict(warm=warm, cold=cold)


# ====================================================================== 5. linked assessment with SBOA and CPO
OPT4 = ["fedo_final", "lshade", "jso", "cmaes"]
OPT6 = OPT4 + BL.LINK_X
MS = [("J_hp", "premium rule"), ("J_ls", "local search"), ("J_fedo", "FEDO matching")]
RULES3 = ["coordinated_greedy", "menu_first_come", "self_selected"]


def sec_link():
    p("## 5. Linked assessment with SBOA and CPO (E8x scheduling runs, E8 seeds; matched by link_rev_x.py)")
    cohorts = [c[0] for c in BL.link_cohorts()]
    # scheduling stage (available before the matching step)
    p("### Scheduling stage (30 runs per optimiser and cohort; J of DPS, maximised)")
    p("| Cohort | " + " | ".join(nm(a) for a in OPT6) + " | Order |")
    p("|---|" + "---|" * (len(OPT6) + 1))
    sched = {}
    for c in cohorts:
        J = {}
        for a in OPT6:
            blk = "E8x" if a in BL.LINK_X else "E8"
            path = os.path.join(RV, blk, tag(a), f"{c}.npz")
            if os.path.exists(path):
                e, s, r, _ = A._sorted(A.npz(path))
                J[a] = (-e, s)
        if len(J) < len(OPT6):
            p(f"| {c} | missing |")
            continue
        means = {a: float(J[a][0].mean()) for a in OPT6}
        tests = {}
        x, sx = J["fedo_final"]
        for a in BL.LINK_X + ["cmaes"]:
            y, sy = J[a]
            tests[nm(a)] = dict(paired=bool(np.array_equal(sx, sy)), p=wilcoxon_p(x, y)[0], diff=float(x.mean() - y.mean()))
        order = sorted(OPT6, key=lambda a: -means[a])
        sched[c] = dict(mean={nm(a): means[a] for a in OPT6}, sd={nm(a): float(J[a][0].std(ddof=1)) for a in OPT6},
                        order=[nm(a) for a in order], fedo_vs=tests)
        p(f"| {c} | " + " | ".join(f"{means[a]:.4f} ({J[a][0].std(ddof=1):.4f})" for a in OPT6) + f" | {' > '.join(nm(a) for a in order)} |")
    p("")
    p("FEDO vs SBOA, CPO and CMA-ES in scheduling J (seed-matched signed-rank, unadjusted): " + "; ".join(
        f"{c}: " + ", ".join(f"{k} {v['diff']:+.4f} p={S.fmt_p(v['p'])}" for k, v in t["fedo_vs"].items())
        for c, t in sched.items()))
    p("")
    F["link"] = dict(scheduling=sched)
    px = LINK_X_PATH or os.path.join(RV, "E8_link", "link_records_x.json")
    if LINK_X_PATH:
        p(f"TEST MODE: matched records of SBOA and CPO read from {px} (code test only).")
    if not os.path.exists(px):
        p("link_records_x.json not yet written: matching stage not computed.")
        p("")
        F["link"]["matching_complete"] = False
        return
    recs = json.load(open(os.path.join(RV, "E8_link", "link_records.json"))) + json.load(open(px))
    by = {}
    for r_ in recs:
        by.setdefault((r_["cohort"], r_["source"]), {})[r_["run"]] = r_
    # integrity of the matched records
    integ = {}
    for c in cohorts:
        for a in BL.LINK_X:
            rs = by.get((c, a), {})
            npzp = os.path.join(RV, "E8x", tag(a), f"{c}.npz")
            e, s, r, _ = A._sorted(A.npz(npzp))
            ok = sorted(rs) == list(r) and all(abs(rs[k]["J_sched"] + e[i]) < 1e-9 for i, k in enumerate(r))
            integ[f"{c}|{nm(a)}"] = dict(n=len(rs), runs_ok=bool(ok),
                                         finite=bool(all(np.isfinite([rs[k][m] for k in rs for m, _ in MS]))))
    p("Matched records of SBOA and CPO: " + ("all 12 cohort-optimiser sets have 30 plans whose run numbers and "
                                              "scheduling J equal the E8x cells, finite matched J"
                                              if all(v["n"] == 30 and v["runs_ok"] and v["finite"] for v in integ.values())
                                              else f"PROBLEM {integ}"))
    p("")
    out = {}
    for c in cohorts:
        src = {}
        for a in OPT6:
            rs = by[(c, a)]
            arr = {k: np.array([rs[i][k] for i in sorted(rs)]) for k in ("J_sched", "J_hp", "J_ls", "J_fedo", "comp_mean")}
            best = max(rs.values(), key=lambda r_: r_["J_sched"])
            src[a] = dict(n=len(rs), **{k + "_mean": float(v.mean()) for k, v in arr.items()},
                          **{k + "_sd": float(v.std(ddof=1)) for k, v in arr.items()},
                          best=dict(run=best["run"], J_sched=best["J_sched"], J_hp=best["J_hp"], J_ls=best["J_ls"],
                                    J_fedo=best["J_fedo"]),
                          rho_sched_ls=float(stats.spearmanr(arr["J_sched"], arr["J_ls"])[0]))
        single = {}
        rules = {k: by[(c, k)][0] for k in RULES3}
        br = max(rules, key=lambda k: rules[k]["J_sched"])
        single["best rule"] = dict(name=br, **{m: rules[br][m] for m, _ in MS}, J_sched=rules[br]["J_sched"])
        for k in ("milp_menu", "milp_full", "uniform_curriculum"):
            if (c, k) in by:
                r0 = by[(c, k)][0]
                single[k] = dict(**{m: r0[m] for m, _ in MS}, J_sched=r0["J_sched"])
        # seed-matched tests, FEDO's plans against each other optimiser (Section 6.4)
        tests = {}
        for m, _ in MS:
            pv, rows = [], []
            f_ = by[(c, "fedo_final")]
            for a in OPT6[1:]:
                o = by[(c, a)]
                runs = sorted(set(f_) & set(o))
                x = np.array([f_[k][m] for k in runs])
                y = np.array([o[k][m] for k in runs])
                pv.append(wilcoxon_p(x, y)[0])
                rows.append((a, len(runs), float(x.mean() - y.mean()), float(stats.mannwhitneyu(x, y, alternative="two-sided").pvalue)))
            h5 = S.holm(pv)
            h3 = S.holm(pv[:3])
            h2 = S.holm(pv[3:])
            for i, (a, n_, md, prs) in enumerate(rows):
                tests[f"{m}|{nm(a)}"] = dict(n=n_, diff=md, p=pv[i], p_holm5=float(h5[i]),
                                             p_holm3=(float(h3[i]) if i < 3 else None),
                                             p_holm2=(float(h2[i - 3]) if i >= 3 else None), p_ranksum=prs)
        out[c] = dict(sources={nm(a): v for a, v in src.items()}, single=single, tests=tests)
    # Table 17 / S42 for the six optimisers
    p("### Table 17 format (local-search matching): mean (SD) of 30 plans; deployed plan (highest scheduling J)")
    p("| Plan source | " + " | ".join(cohorts) + " |")
    p("|---|" + "---|" * len(cohorts))
    for a in OPT6:
        p(f"| {nm(a)} mean (SD) | " + " | ".join(f"{out[c]['sources'][nm(a)]['J_ls_mean']:.4f} ({out[c]['sources'][nm(a)]['J_ls_sd']:.4f})" for c in cohorts) + " |")
    for a in OPT6:
        p(f"| {nm(a)} deployed | " + " | ".join(f"{out[c]['sources'][nm(a)]['best']['J_ls']:.4f}" for c in cohorts) + " |")
    for k in ("best rule", "milp_menu", "milp_full", "uniform_curriculum"):
        p(f"| {k} | " + " | ".join((f"{out[c]['single'][k]['J_ls']:.4f}" if k in out[c]["single"] else "-") for c in cohorts) + " |")
    p("")
    p("### Table S42 format for SBOA and CPO (scheduling J, matched J by premium rule / local search / FEDO matching: mean (SD); mean competence; deployed plan: J sched / hp / ls / FEDO)")
    p("| Cohort | Plan source | Scheduling J | Premium rule | Local search | FEDO matching | Mean competence | Deployed: sched / hp / ls / FEDO |")
    p("|---|---|---|---|---|---|---|---|")
    for c in cohorts:
        for a in OPT6:
            s_ = out[c]["sources"][nm(a)]
            b_ = s_["best"]
            p(f"| {c} | {nm(a)} | {s_['J_sched_mean']:.4f} ({s_['J_sched_sd']:.4f}) | {s_['J_hp_mean']:.4f} ({s_['J_hp_sd']:.4f}) | "
              f"{s_['J_ls_mean']:.4f} ({s_['J_ls_sd']:.4f}) | {s_['J_fedo_mean']:.4f} ({s_['J_fedo_sd']:.4f}) | "
              f"{s_['comp_mean_mean']:.3f} | {b_['J_sched']:.4f} / {b_['J_hp']:.4f} / {b_['J_ls']:.4f} / {b_['J_fedo']:.4f} |")
    p("")
    # Table S43 format with the five comparisons
    p("### Seed-matched comparison (Section 6.4, Table S43): FEDO's 30 plans against each other optimiser's 30 plans "
      "with the same scheduling seed; Wilcoxon signed-rank; pHolm(5) over the five comparisons of a cohort and "
      "matching method; pHolm(3) as published (L-SHADE, jSO, CMA-ES); pHolm(2) over SBOA and CPO only; rank-sum p "
      "unadjusted as a check")
    p("| Cohort | Matching | Against | FEDO minus other (mean) | p | pHolm(5) | pHolm(3) or pHolm(2) | rank-sum p |")
    p("|---|---|---|---|---|---|---|---|")
    for c in cohorts:
        for m, mname in MS:
            for a in OPT6[1:]:
                t = out[c]["tests"][f"{m}|{nm(a)}"]
                h = t["p_holm3"] if t["p_holm3"] is not None else t["p_holm2"]
                p(f"| {c} | {mname} | {nm(a)} | {t['diff']:+.5f} | {S.fmt_p(t['p'])} | {S.fmt_p(t['p_holm5'])} | {S.fmt_p(h)} | {S.fmt_p(t['p_ranksum'])} |")
    p("")
    # across cohorts: claims of Section 6.4
    acr = {}
    for m, mname in MS:
        d = {}
        for grp, opts in (("4", OPT4), ("6", OPT6)):
            dep_best = {}
            mean_best = {}
            spread, margin = [], []
            below = 0
            milp_dep, milp_mean_exc = [], []
            for c in cohorts:
                s_ = out[c]["sources"]
                top = max(opts, key=lambda a: s_[nm(a)]["best"][m])
                dep_best[nm(top)] = dep_best.get(nm(top), 0) + 1
                topm = max(opts, key=lambda a: s_[nm(a)][m + "_mean"])
                mean_best[nm(topm)] = mean_best.get(nm(topm), 0) + 1
                means = [s_[nm(a)][m + "_mean"] for a in opts]
                spread.append((max(means) - min(means), c))
                margin.append((min(means) - out[c]["single"]["uniform_curriculum"][m], c))
                below += sum(1 for a in opts if s_[nm(a)]["best"][m] < s_[nm(a)][m + "_mean"])
                milp = max(out[c]["single"][k][m] for k in ("milp_menu", "milp_full") if k in out[c]["single"])
                milp_dep.append(milp > max(s_[nm(a)]["best"][m] for a in opts))
                if not milp > max(means):
                    milp_mean_exc.append(c)
            d[grp] = dict(deployed_best=dep_best, mean_best=mean_best, max_spread=max(spread)[0],
                          max_spread_cohort=max(spread)[1], min_margin_uniform=min(margin)[0],
                          min_margin_cohort=min(margin)[1], deployed_below_mean=below, pairs=len(opts) * len(cohorts),
                          milp_above_all_deployed=int(sum(milp_dep)), milp_not_above_all_means=milp_mean_exc)
        # significance counts (FEDO higher and pHolm < 0.05)
        sig = {}
        for a in OPT6[1:]:
            k = f"{m}|{nm(a)}"
            sig[nm(a)] = dict(
                holm5_fedo_higher=[c for c in cohorts if out[c]["tests"][k]["p_holm5"] < 0.05 and out[c]["tests"][k]["diff"] > 0],
                holm5_fedo_lower=[c for c in cohorts if out[c]["tests"][k]["p_holm5"] < 0.05 and out[c]["tests"][k]["diff"] < 0],
                max_p_holm5=max(out[c]["tests"][k]["p_holm5"] for c in cohorts))
        d["significance"] = sig
        acr[m] = d
    rhos = {nm(a): [out[c]["sources"][nm(a)]["rho_sched_ls"] for c in cohorts] for a in OPT6}
    p("### Claims of Section 6.4 with four and with six optimisers")
    for m, mname in MS:
        d = acr[m]
        for grp in ("4", "6"):
            g = d[grp]
            p(f"- {mname}, {grp} optimisers: deployed plan highest matched J: "
              + ", ".join(f"{k} {v}" for k, v in sorted(g["deployed_best"].items(), key=lambda z: -z[1]))
              + "; highest mean: " + ", ".join(f"{k} {v}" for k, v in sorted(g["mean_best"].items(), key=lambda z: -z[1]))
              + f"; means within {g['max_spread']:.4f} (largest spread, {g['max_spread_cohort']}); lowest mean at least "
              f"{g['min_margin_uniform']:.4f} above the uniform curriculum ({g['min_margin_cohort']}); deployed plan below "
              f"its optimiser's mean in {g['deployed_below_mean']} of {g['pairs']} optimiser-cohort pairs; a MILP plan above "
              f"all deployed plans in {g['milp_above_all_deployed']} of 6 cohorts; cohorts where no MILP plan exceeds every "
              f"optimiser mean: {g['milp_not_above_all_means'] or 'none'}")
        p(f"  - FEDO significantly higher (pHolm(5) < 0.05) than: " + "; ".join(
            f"{k} in {len(v['holm5_fedo_higher'])} cohorts (largest pHolm(5) {S.fmt_p(v['max_p_holm5'])})"
            + (f" (significantly lower in {v['holm5_fedo_lower']})" if v["holm5_fedo_lower"] else "")
            for k, v in d["significance"].items()))
    p("- Spearman rho between scheduling J and local-search matched J over the 30 plans: " + "; ".join(
        f"{k} " + ", ".join(f"{v:.2f}" for v in vals) for k, vals in rhos.items())
      + f". Range over four optimisers {min(min(rhos[nm(a)]) for a in OPT4):.2f} to {max(max(rhos[nm(a)]) for a in OPT4):.2f}; "
      f"over six {min(min(v) for v in rhos.values()):.2f} to {max(max(v) for v in rhos.values()):.2f}")
    p("")
    g4, g6 = acr["J_ls"]["4"], acr["J_ls"]["6"]
    p(f"Statement: with SBOA and CPO added, FEDO's deployed plan gives the highest local-search matched J in "
      f"{g6['deployed_best'].get('FEDO', 0)} of 6 cohorts (with four optimisers: {g4['deployed_best'].get('FEDO', 0)}), and the "
      f"six optimisers' means lie within {g6['max_spread']:.4f} of each other in every cohort (four: {g4['max_spread']:.4f}).")
    p("")
    F["link"].update(matching_complete=True, integrity=integ, cohorts=out, across=acr, rho=rhos)


SECTIONS = dict(integrity=sec_integrity, origin=sec_origin, apps=sec_apps, fb=sec_fb, e14=sec_e14, link=sec_link)


def main():
    global PROXY_FB, LINK_X_PATH
    ap = argparse.ArgumentParser()
    ap.add_argument("sections", nargs="*")
    ap.add_argument("--out", default=None)
    ap.add_argument("--proxy-fb", action="store_true")
    ap.add_argument("--link-x", default=None, help="code test only: matched SBOA/CPO records from another file")
    a = ap.parse_args()
    PROXY_FB = a.proxy_fb
    LINK_X_PATH = a.link_x
    if (PROXY_FB or LINK_X_PATH) and not a.out:
        sys.exit("test options need --out (the summary files are for read-outs only)")
    want = a.sections or ["origin", "apps", "fb", "e14", "link", "integrity"]
    p("# FEDO revision 1: read-outs of the last checks E13a-E13e, E14, E8x (generated by rev1/code/analyse_r5_runs.py)")
    p("")
    p("Sources: rev1/results/E13a, E13b, E13c, E13d, E13e, E14, E8x (written by revrun.py from launch_r5.ps1), "
      "rev1/results/E8_link/link_records_x.json (link_rev_x.py); comparators as read by analyse_rev.py "
      "(_work/results and rev1/results E1, E2a, E2b, E4a, E4b, E5, E8, E8_link/link_records.json).")
    p("")
    for k in want:
        try:
            SECTIONS[k]()
        except FileNotFoundError as e:
            p(f"## {k}: records missing ({e})")
            p("")
    prefix = a.out or os.path.join(OUT, "report_rev_r5_runs")
    md = prefix + ".md" if a.out else prefix + ".md"
    js = (a.out + ".json") if a.out else os.path.join(OUT, "facts_rev_r5_runs.json")
    open(md, "w", encoding="utf-8").write("\n".join(L) + "\n")
    json.dump(F, open(js, "w"), indent=1, default=lambda o: (
        o.tolist() if isinstance(o, np.ndarray) else float(o) if isinstance(o, (np.floating,)) else int(o)
        if isinstance(o, np.integer) else bool(o) if isinstance(o, np.bool_) else str(o)))
    sys.stdout.reconfigure(encoding="utf-8")
    print("\n".join(L))
    print(f"\nwritten: {md}\n         {js}")


if __name__ == "__main__":
    main()
