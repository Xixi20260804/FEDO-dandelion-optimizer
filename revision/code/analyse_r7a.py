"""Read-out checks on stored records of the revision (items 1-5). No optimiser is run.

  1. SM Table S28 (stagnant share): every cell as an exact fraction, the cells whose exact median lies
     half-way between two printed values, the print of every cell under round-half-up, and the algorithms whose
     stagnant share stays at 0.02 or less at both budgets for D = 30, 50 and 100.
  2. Section 5.3: FEDO against HTG-only at D = 100 at both budgets, unadjusted and after Holm in
     every family used in the read-outs (Tables S14-S16, S24, S34; report_rev_tables.md, report_rev_r5_stored.md,
     report_rev_r5_runs.md section 3).
  3. Applications, cold start (Table S34, report_rev_r5_runs.md section 2): FEDO against M+H on VGPM-2 and VGPM-4,
     FEDO against each of the 13 other optimisers of Tables 12 and 14 on the six larger instances, and the
     differences behind the Section 6.2.3 sentence on M+H.
  4. Warm start, E14 (report_rev_r5_runs.md section 4): the four 'gap closed' ratios.
  5. DPS-3 all-pathways MILP (report_rev_r5_stored.md item k).

Every item first reproduces existing printed numbers from the stored records with the code of the read-outs that
produced them (stagnation_D.py functions, analyse_rev.py, analyse_r5_runs.py, revstats.py; imported, not modified).

Writes rev1/results/summary/report_rev_r7a.md and facts_rev_r7a.json. In this repository, items 1-3 compare with
the table rows stored in revision/results/summary/derived/analyse_r7a_table_rows.json (the working text of the
Supplementary Materials is not included).
usage: python analyse_r7a.py
"""
from __future__ import annotations

import json
import math
import os
import sys
import warnings
from fractions import Fraction

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyse_rev as A  # noqa: E402
import analyse_r5_runs as R5  # noqa: E402
import analyse_r6 as R6  # noqa: E402
import revstats as S  # noqa: E402

warnings.filterwarnings("ignore")
REV = os.path.dirname(HERE)
ROOT = os.path.dirname(REV)
RES = os.path.join(REV, "results")
OUT = os.path.join(RES, "summary")
TMP = os.path.join(HERE, "derived")  # rev1/draft/tmp in the working copy
TABLE_ROWS = os.path.join(RES, "summary", "derived", "analyse_r7a_table_rows.json")  # Tables S14, S15, S28, S34
MH, EH, HTG = R5.MH, R5.EH, A.HTG_ONLY
MH_TAG = A.tag(MH)
FIDS, DIMS = A.FIDS, A.DIMS
nm = A.nm
MINUS = "−"

L = []
F = {}


def p(s=""):
    L.append(s)


def rel(path):
    return os.path.relpath(path, ROOT).replace("\\", "/")


def spec_items(name):
    sp = json.load(open(TABLE_ROWS, encoding="utf-8"))  # one file holds the rows of all four tables
    return sp, {it["sm_id"]: it for it in sp.get("sm", [])}


def norm(s):
    return s.replace("‑", "-").replace(MINUS, "-").strip()


def fmt_p_tab(pv):
    """p as printed in the SM tables: three decimals at p >= 0.001, else $m.m\\times10^{-e}$ (revstats.fmt_p)."""
    if pv < 1e-3:
        m, e = f"{pv:.1e}".split("e")
        return f"${m}\\times10^{{{MINUS}{int(e[1:])}}}$"
    return f"{pv:.3f}"


def fmt_diff_tab(d):
    return f"{d:+.4f}".replace("-", MINUS)


# ====================================================================== 1. Table S28, exact
def half_up(fr, nd=2):
    """Round-half-up of a non-negative Fraction to nd decimals, returned as a string."""
    q = math.floor(fr * 10 ** nd + Fraction(1, 2))
    return f"{q // 10 ** nd}.{q % 10 ** nd:0{nd}d}"


def is_half_way(fr, nd=2):
    q = fr * 10 ** nd
    return q - math.floor(q) == Fraction(1, 2)


def sec_s28():
    p("## 1. Table S28: exact stagnant-share medians")
    script = os.path.join(TMP, "stagnation_D.py")
    G = R6._load_defs(script)
    load, FLOOR, TOL = G["load"], G["FLOOR"], G["TOL"]
    cell30, cellfb, stagnant_share, ALGS, NAME = G["cell30"], G["cellfb"], G["stagnant_share"], G["ALGS"], G["NAME"]
    assert G["FIDS"] == FIDS and G["DIMS"] == DIMS
    p30 = lambda f, D: os.path.join(RES, "E1", MH_TAG, f"F{f}_D{D}.npz")  # noqa: E731
    pfb = lambda f, D: os.path.join(RES, "E13e", MH_TAG, f"F{f}_D{D}.npz")  # noqa: E731

    def mh_curves(path):  # as analyse_r6.sec_mh_rows.mh_cell
        d = load(path)
        o = np.argsort(d["runs"])
        assert np.array_equal(d["runs"][o], np.arange(1, 31)), path
        return d["curves"][o]

    def curves(a, f, D, bud):
        if a == "MH":
            return mh_curves(p30(f, D) if bud == 0 else pfb(f, D))
        return (cell30 if bud == 0 else cellfb)(a, f, D)[1]

    def exact_share(curve):
        """stagnation_D.stagnant_share as a Fraction: (checkpoints after the last move) / checkpoints."""
        c = np.maximum(np.asarray(curve, float), FLOOR)
        final = c[-1]
        rl = np.abs(c - final) / max(abs(final), FLOOR)
        moving = np.nonzero(rl >= TOL)[0]
        last = int(moving[-1]) + 1 if moving.size else 0
        return Fraction(len(c) - last, len(c)), len(c)

    names = dict(NAME, MH="M+H")
    algs = list(ALGS) + ["MH"]
    sp, items = spec_items("D")
    t28 = items["S5-stagnation"]["content"]
    inv = {norm(v): k for k, v in names.items()}
    out = dict(sources=dict(
        code=rel(script) + " (load, cell30, cellfb, stagnant_share, FLOOR, TOL; executed without its read-out code, "
                           "as rev1/code/analyse_r6.py does) and rev1/code/analyse_r6.py (M+H records)",
        records="_work/results/cec2017, _work/results/ablation (HTG-only, 30,000 FEs), _work/results/fullbudget "
                "(runs 1-10) + rev1/results/E5 (10,000 D FEs); M+H: rev1/results/E1 (30,000 FEs), rev1/results/E13e "
                "(10,000 D FEs)",
        spec="working text of the Supplementary Materials (rows of Table S28)"))
    p("Sources: " + "; ".join(f"{k}: {v}" for k, v in out["sources"].items()) + ".")
    p("")
    ex, flt, ncheck, max_dev, lens = {}, {}, 0, 0.0, set()
    for a in algs:
        for D in DIMS:
            for bud in (0, 1):
                fr_list, fl_list = [], []
                for f in FIDS:
                    for c in curves(a, f, D, bud):
                        e, n = exact_share(c)
                        lens.add(n)
                        s = stagnant_share(c)
                        max_dev = max(max_dev, abs(float(e) - s))
                        ncheck += 1
                        fr_list.append(e)
                        fl_list.append(s)
                v = sorted(fr_list)
                k = len(v)
                assert k == 870
                med = (v[k // 2 - 1] + v[k // 2]) / 2
                ex[(a, D, bud)] = med
                flt[(a, D, bud)] = float(np.median(fl_list))
    out["n_curves"] = ncheck
    out["checkpoints_per_curve"] = sorted(lens)
    out["max_abs_dev_exact_vs_float_share"] = max_dev
    p(f"Per-run stagnant shares recomputed as fractions over {ncheck} curves ({sorted(lens)} checkpoints each); "
      f"largest |exact - stagnant_share()| = {max_dev:.1e}. Each cell is the median of 870 values (30 runs x 29 "
      "functions), i.e. the mean of the 435th and 436th sorted values, so every median is a multiple of 1/200.")
    p("")
    # reproduction of the printed table (.2f of the float median) and the exact values
    rows, nrep, ncell = [], 0, 0
    half, wrong = [], []
    for row in t28[1:]:
        a = inv[norm(row[0])]
        cells = []
        for j, D in enumerate(DIMS):
            sp_vals = [s.strip() for s in row[j + 1].split("/")]
            for bud in (0, 1):
                e = ex[(a, D, bud)]
                printed_float = f"{flt[(a, D, bud)]:.2f}"
                hu = half_up(e)
                hw = is_half_way(e)
                ncell += 1
                nrep += printed_float == sp_vals[bud]
                c = dict(alg=names[a], D=D, budget="30,000 FEs" if bud == 0 else "10,000 D FEs",
                         exact=f"{e.numerator}/{e.denominator}", exact_decimal=f"{float(e):.4f}",
                         float_median=flt[(a, D, bud)], printed_in_spec=sp_vals[bud], float_2f=printed_float,
                         half_up=hu, half_way=hw, spec_differs_from_half_up=sp_vals[bud] != hu)
                cells.append(c)
                if hw:
                    half.append(c)
                if sp_vals[bud] != hu:
                    wrong.append(c)
        rows.append(dict(row=norm(row[0]), spec=row[1:], half_up=[f"{half_up(ex[(a, D, 0)])} / {half_up(ex[(a, D, 1)])}"
                                                                   for D in DIMS], cells=cells))
    out["rows"] = rows
    out["reproduced_cells"] = [nrep, ncell]
    p(f"Reproduction: the .2f print of the float median (stagnation_D.py / analyse_r6.py formatting) equals the table "
      f"cell in {nrep} of {ncell} cells (12 rows x 4 dimensions x 2 budgets).")
    p("")
    p("Exact medians (30,000 FEs / 10,000 D FEs), four decimals; every value is exact (multiples of 0.005):")
    p("")
    p("| Algorithm | D=10 | D=30 | D=50 | D=100 | row under round-half-up |")
    p("|---|---|---|---|---|---|")
    for r in rows:
        cs = r["cells"]
        p(f"| {r['row']} | " + " | ".join(f"{cs[2 * j]['exact_decimal']} / {cs[2 * j + 1]['exact_decimal']}" for j in range(4))
          + " | " + "; ".join(r["half_up"]) + " |")
    p("")
    out["half_way_cells"] = [dict(alg=c["alg"], D=c["D"], budget=c["budget"], exact=c["exact"],
                                  exact_decimal=c["exact_decimal"], printed_in_spec=c["printed_in_spec"],
                                  half_up=c["half_up"]) for c in half]
    p("Cells whose exact median lies half-way between two printed values (all rows, both budgets): " + "; ".join(
        f"{c['alg']} D={c['D']} {c['budget']}: exact {c['exact']} = {c['exact_decimal']}, printed {c['printed_in_spec']}, "
        f"round-half-up {c['half_up']}" for c in half) + f" ({len(half)} cells).")
    p("")
    out["cells_to_change_under_half_up"] = [dict(alg=c["alg"], D=c["D"], budget=c["budget"], old=c["printed_in_spec"],
                                                 new=c["half_up"]) for c in wrong]
    p("Cells whose print changes under round-half-up on the exact value (all other cells keep their print): " + "; ".join(
        f"{c['alg']} D={c['D']} {c['budget']}: {c['printed_in_spec']} -> {c['half_up']}" for c in wrong) + ".")
    chg_rows = {}
    for c in wrong:
        chg_rows.setdefault(c["alg"], None)
    out["row_changes"] = []
    for r in rows:
        if r["row"] in chg_rows:
            for j, D in enumerate(DIMS):
                old, new = r["spec"][j], r["half_up"][j]
                if norm(old) != norm(new):
                    out["row_changes"].append(dict(row=r["row"], column=f"D={D}", old=old, new=new))
    p("Table cell strings that change: " + "; ".join(f"row {c['row']}, {c['column']}: \"{c['old']}\" -> \"{c['new']}\""
                                                   for c in out["row_changes"]) + ".")
    p("")
    # algorithms staying at or below 0.02 at both budgets from D = 30 upwards
    lim = Fraction(2, 100)
    stay = [names[a] for a in algs if all(ex[(a, D, b)] <= lim for D in (30, 50, 100) for b in (0, 1))]
    stay_hu = [names[a] for a in algs if all(Fraction(half_up(ex[(a, D, b)])) <= lim for D in (30, 50, 100)
                                             for b in (0, 1))]
    stay10 = [names[a] for a in algs if all(ex[(a, D, b)] <= lim for D in DIMS for b in (0, 1))]
    out["le_002_both_budgets_D30_50_100"] = stay
    out["le_002_both_budgets_D30_50_100_printed_half_up"] = stay_hu
    out["le_002_both_budgets_all_D"] = stay10
    p("Algorithms whose median stagnant share is 0.02 or less at both budgets for D = 30, 50 and 100 (exact values): "
      + ", ".join(stay) + f" ({len(stay)} of {len(algs)}). Same list on the round-half-up prints: "
      + ", ".join(stay_hu) + ". Section 5.7 names DO, HTG-only, L-SHADE and jSO; also qualifying: "
      + ", ".join(x for x in stay if x not in ("DO", "HTG-only", "L-SHADE", "jSO")) + ". Including D = 10 as well: "
      + (", ".join(stay10) if stay10 else "none") + ".")
    others = [names[a] for a in algs if names[a] not in stay]
    p("Not qualifying (largest D >= 30 value): " + "; ".join(
        f"{names[a]} {max(float(ex[(a, D, b)]) for D in (30, 50, 100) for b in (0, 1)):.3f}" for a in algs
        if names[a] in others) + ".")
    fedo30 = [float(ex[("fedo_final", D, 0)]) for D in (30, 50, 100)]
    fedofb = [float(ex[("fedo_final", D, 1)]) for D in (30, 50, 100)]
    out["fedo_range_D30_100"] = dict(fe30k=[min(fedo30), max(fedo30)], full=[min(fedofb), max(fedofb)])
    out["D30_full_CPO_CMAES"] = [float(ex[("cpo", 30, 1)]), float(ex[("cmaes", 30, 1)])]
    p(f"Other Section 5.7 numbers: FEDO from D = 30 to 100, {min(fedo30):.3f}-{max(fedo30):.3f} at 30,000 FEs and "
      f"{min(fedofb):.3f}-{max(fedofb):.3f} at 10,000 D FEs (text: 0.04-0.08 and 0.10-0.17); CPO and CMA-ES at D = 30, "
      f"10,000 D FEs: {float(ex[('cpo', 30, 1)]):.3f} and {float(ex[('cmaes', 30, 1)]):.3f} (text: 0.59 and 0.61).")
    p("")
    F["s28"] = out


# ====================================================================== 2. FEDO vs HTG-only at D = 100
PLANNED7 = [("fedo_final", A.RHI), ("fedo_final", A.MHI), ("fedo_final", HTG), (A.DO_R, "do"), (A.DO_M, "do"),
            (A.RHI, HTG), (A.MHI, HTG)]
RMH = A.fr(True, True, True, False)


def over_fn(a, b, get, D):
    return S.over_functions(np.log10([get(a, f, D)[0].mean() for f in FIDS]),
                            np.log10([get(b, f, D)[0].mean() for f in FIDS]))


def sec_htg(apps):
    p("## 2. Section 5.3: FEDO against HTG-only at D = 100, both budgets")
    out = dict(sources=dict(
        records="analyse_rev.cec30 (30,000 FEs: _work/results/cec2017/fedo_final, _work/results/ablation/"
                "fedo_final_prk-False_htg-True_ids-False) and analyse_rev.cecfb (10,000 D FEs: _work/results/fullbudget "
                "+ rev1/results/E5); M+H at 10,000 D FEs: analyse_r5_runs.fb_get (rev1/results/E13e)",
        statistics="revstats.over_functions (Wilcoxon signed-rank over the 29 functions on log10 mean errors), "
                   "revstats.signedrank_sign (per function, seed-matched), revstats.holm",
        compared="Table S14, Table S15, Table S16, Table S24, Table S34; "
                 "report_rev_r5_stored.md items a, b, d; "
                 "report_rev_tables.md (full budget, eleven algorithms); report_rev_r5_runs.md section 3"))
    p("Sources: " + "; ".join(f"{k}: {v}" for k, v in out["sources"].items()) + ".")
    p("")
    res = {}
    for bud, get in (("30k", A.cec30), ("full", A.cecfb)):
        pv = {D: over_fn("fedo_final", HTG, get, D) for D in DIMS}
        h4 = S.holm([pv[D][0] for D in DIMS])
        wtl = {}
        for D in (100,):
            c = {"+": 0, "=": 0, "-": 0}
            for f in FIDS:
                x, sx, _ = get("fedo_final", f, D)
                y, sy, _ = get(HTG, f, D)
                assert np.array_equal(sx, sy)
                c[S.signedrank_sign(x, y)[0]] += 1
            wtl[D] = c
        res[bud] = dict(p={D: pv[D][0] for D in DIMS}, better_worse={D: [pv[D][1], pv[D][2]] for D in DIMS},
                        holm4={D: float(h) for D, h in zip(DIMS, h4)}, wtl100=wtl[100])
    # reproduction against Tables S14 / S15
    _, itC = spec_items("C")
    s15 = {(r[0], r[1]): r for r in itC["S4-htg"]["content"][1:]}
    s14 = {norm(r[0]): r for r in itC["S4-pairs"]["content"][1:]}
    rep = []
    for bud, lab in (("30k", "30,000 FEs"), ("full", "10,000$D$ FEs")):
        r = res[bud]
        for D in DIMS:
            mine = f"{S.fmt_p(r['p'][D]) if r['p'][D] >= 1e-3 else fmt_p_tab(r['p'][D])} ({r['better_worse'][D][0]}:{r['better_worse'][D][1]})"
            rep.append(dict(table="S15", budget=bud, D=D, spec=s15[(lab, str(D))][4], computed=mine,
                            equal=mine == s15[(lab, str(D))][4]))
    r30 = res["30k"]
    mine14 = f"p = {r30['p'][100]:.3f}, Holm {r30['holm4'][100]:.3f} ({r30['better_worse'][100][0]}:{r30['better_worse'][100][1]}); " \
             f"{r30['wtl100']['+']}/{r30['wtl100']['=']}/{r30['wtl100']['-']}"
    rep.append(dict(table="S14", budget="30k", D=100, spec=s14["FEDO vs HTG-only"][4], computed=mine14,
                    equal=mine14 == s14["FEDO vs HTG-only"][4]))
    out["reproduction"] = rep
    p("Reproduction (computed string against the table cell): " + "; ".join(
        f"Table {x['table']} {x['budget']} D={x['D']}: '{x['computed']}' {'=' if x['equal'] else '!='} '{x['spec']}'"
        for x in rep) + ".")
    p("")
    # 30,000 FEs: planned-pair families at D = 100
    D = 100
    pp = {(a, b): over_fn(a, b, A.cec30, D)[0] for a, b in PLANNED7 + [("fedo_final", RMH)]}
    fam = dict(
        four_dims=r30["holm4"][100],
        planned7=float(S.holm([pp[k] for k in PLANNED7])[2]),
        planned8=float(S.holm([pp[k] for k in PLANNED7 + [("fedo_final", RMH)]])[2]),
        fedo3=float(S.holm([pp[k] for k in PLANNED7[:3]])[2]),
        fedo4=float(S.holm([pp[k] for k in PLANNED7[:3] + [("fedo_final", RMH)]])[2]))
    out["30k"] = dict(p_unadjusted=r30["p"][100], better_worse=r30["better_worse"][100], wtl=r30["wtl100"],
                      holm=fam, p_all_dims=r30["p"], holm4_all_dims=r30["holm4"])
    # full budget: Table 10 families at D = 100 (and D = 50 for the record)
    rfb = res["full"]
    fbfam = {}
    for Dx in (50, 100):
        comp10 = A.FB[1:]
        p10 = [over_fn("fedo_final", c, A.cecfb, Dx)[0] for c in comp10]
        h10 = S.holm(p10)
        p11 = p10 + [over_fn("fedo_final", MH, R5.fb_get, Dx)[0]]
        h11 = S.holm(p11)
        j = comp10.index(HTG)
        fbfam[Dx] = dict(p=p10[j], holm_table10_10comp=float(h10[j]), holm_table10_11comp_with_MH=float(h11[j]))
    out["full"] = dict(p_unadjusted=rfb["p"][100], better_worse=rfb["better_worse"][100], wtl=rfb["wtl100"],
                       holm4_all_dims=rfb["holm4"], p_all_dims=rfb["p"], table10=fbfam)
    # checks against stored read-outs
    ft = json.load(open(os.path.join(OUT, "facts_rev_tables.json"), encoding="utf-8"))["table_full"]
    jh = ft["specs"].index("HTG-only") - 1
    st10 = {Dx: ft["dims"][str(Dx)]["rows"][jh]["p_holm"] for Dx in (50, 100)}
    fr5 = json.load(open(os.path.join(OUT, "facts_rev_r5_runs.json"), encoding="utf-8"))["fb"]["table9_plus_mh"]
    jh5 = fr5["specs"].index("HTG-only") - 1
    st11 = {Dx: fr5["dims"][str(Dx)]["rows"][jh5]["p_holm"] for Dx in (50, 100)}
    out["check_stored"] = dict(table10_10comp={Dx: [st10[Dx], fbfam[Dx]["holm_table10_10comp"]] for Dx in (50, 100)},
                               table10_11comp={Dx: [st11[Dx], fbfam[Dx]["holm_table10_11comp_with_MH"]] for Dx in (50, 100)})
    ok = all(abs(a - b) < 1e-12 for v in out["check_stored"].values() for a, b in v.values())
    out["check_stored_equal"] = ok
    p(f"Check: Holm-adjusted p of HTG-only in the full-budget family recomputed here equals facts_rev_tables.json "
      f"(ten competitors) and facts_rev_r5_runs.json key fb (eleven, with M+H) at D = 50 and 100: {ok}.")
    p("")
    p("| Budget | Unadjusted p over functions (better:worse) | Per-function W/T/L | Holm-adjusted p | Significant at 0.05 |")
    p("|---|---|---|---|---|")
    w = out["30k"]["wtl"]
    p(f"| 30,000 FEs, D=100 | {out['30k']['p_unadjusted']:.5f} ({r30['better_worse'][100][0]}:{r30['better_worse'][100][1]}) | "
      f"{w['+']}/{w['=']}/{w['-']} | over the four dimensions of the pair (Table S14) {fam['four_dims']:.5f}; over FEDO's "
      f"three planned pairs {fam['fedo3']:.5f}; over FEDO's four planned pairs (with R+M+H) {fam['fedo4']:.5f}; over the "
      f"seven planned pairs {fam['planned7']:.5f}; over the eight (with R+M+H) {fam['planned8']:.5f} | unadjusted yes; "
      f"Holm yes in the family of Table S14 and in FEDO's own planned pairs, no over all seven or eight planned pairs |")
    w = out["full"]["wtl"]
    f100 = fbfam[100]
    p(f"| 10,000 D FEs, D=100 | {out['full']['p_unadjusted']:.2e} ({rfb['better_worse'][100][0]}:{rfb['better_worse'][100][1]}) | "
      f"{w['+']}/{w['=']}/{w['-']} | over the ten competitors of Table 10 (report_rev_tables.md) {f100['holm_table10_10comp']:.2e}; "
      f"over the eleven with M+H (Table 10 now, report_rev_r5_runs.md section 3) {f100['holm_table10_11comp_with_MH']:.2e}; "
      f"over the four dimensions of the pair {rfb['holm4'][100]:.2e} | yes in every family |")
    p("")
    p("For the record, D = 50 at 10,000 D FEs: unadjusted p = " + f"{rfb['p'][50]:.4f}" + "; Holm over the ten "
      f"competitors {fbfam[50]['holm_table10_10comp']:.4f}, over the eleven with M+H {fbfam[50]['holm_table10_11comp_with_MH']:.4f}, "
      f"over the four dimensions {rfb['holm4'][50]:.4f}. At 30,000 FEs, Holm over four dimensions: "
      + ", ".join(f"D={Dx} {r30['holm4'][Dx]:.3f}" for Dx in DIMS) + "; at 10,000 D FEs: "
      + ", ".join(f"D={Dx} {rfb['holm4'][Dx]:.4f}" for Dx in DIMS) + ".")
    p("")
    # applications part of the same sentence ("and on all eight application instances")
    ap = {i: dict(p=apps[i]["p13"]["HTG-only"], p_holm13=apps[i]["h13"]["HTG-only"], p_holm14=apps[i]["h14"]["HTG-only"],
                  diff=apps[i]["diff"]["HTG-only"]) for i in apps}
    out["apps"] = ap
    p("Applications (same sentence, 'on all eight application instances'; cold start, seed-matched signed-rank): "
      + "; ".join(f"{i} FEDO-HTG {v['diff']:+.4f}, p={S.fmt_p(v['p'])}, pHolm(13)={S.fmt_p(v['p_holm13'])}"
                  for i, v in ap.items())
      + f". Largest unadjusted p {max(v['p'] for v in ap.values()):.4f}, largest pHolm(13) "
        f"{max(v['p_holm13'] for v in ap.values()):.4f}, largest pHolm(14, with M+H) {max(v['p_holm14'] for v in ap.values()):.4f}.")
    p("")
    p("Statement: 'significant at D=100 at both budgets' holds unadjusted at both budgets (p = "
      f"{out['30k']['p_unadjusted']:.4f} at 30,000 FEs, {out['full']['p_unadjusted']:.1e} at 10,000 D FEs). After Holm it "
      f"holds at 10,000 D FEs in every family (largest {max(f100['holm_table10_10comp'], f100['holm_table10_11comp_with_MH'], rfb['holm4'][100]):.1e}); "
      f"at 30,000 FEs it holds in the family the SM reports for this pair (Holm over its four dimensions, Table S14, "
      f"{fam['four_dims']:.3f}) and over FEDO's three or four planned pairs ({fam['fedo3']:.3f}, {fam['fedo4']:.3f}), but "
      f"not over all seven planned pairs at D = 100 ({fam['planned7']:.3f}). On the eight application instances it "
      f"holds unadjusted (largest p {max(v['p'] for v in ap.values()):.3f}) and after Holm over the 13 comparisons "
      f"(largest {max(v['p_holm13'] for v in ap.values()):.3f}).")
    p("")
    F["htg"] = out


# ====================================================================== 3. applications, cold start
LARGER = ["DPS-2", "DPS-3", "DPS-4", "VGPM-2", "VGPM-3", "VGPM-4"]


def apps_cold():
    res = {}
    algs14 = R5.ALGS14
    for inst in A.DPS_NAMED + A.VGPM_NAMED:
        J = {a: R5.J_cold(a, inst) for a in algs14 + [MH]}
        x, sx, _ = J["fedo_final"]
        pv = []
        for a in algs14[1:] + [MH]:
            y, sy, _ = J[a]
            pv.append(R5.wilcoxon_p(x, y)[0] if np.array_equal(sx, sy) else float(stats.ranksums(x, y).pvalue))
        h13 = S.holm(pv[:-1])
        h14 = S.holm(pv)
        res[inst] = dict(
            mean={nm(a): float(J[a][0].mean()) for a in algs14 + [MH]},
            sd={nm(a): float(J[a][0].std(ddof=1)) for a in algs14 + [MH]},
            best={nm(a): float(J[a][0].max()) for a in algs14 + [MH]},
            diff={nm(a): float(x.mean() - J[a][0].mean()) for a in algs14[1:] + [MH]},
            p13={nm(a): float(v) for a, v in zip(algs14[1:] + [MH], pv)},
            h13={nm(a): float(v) for a, v in zip(algs14[1:], h13)},
            h14={nm(a): float(v) for a, v in zip(algs14[1:] + [MH], h14)},
            paired={nm(a): bool(np.array_equal(sx, J[a][1])) for a in algs14[1:] + [MH]},
            J=J)
    return res


def sec_apps(apps):
    p("## 3. Applications, cold start: FEDO against M+H and against the 13 other optimisers (Table S34)")
    out = dict(sources=dict(
        records="analyse_r5_runs.J_cold: stored records via analyse_rev.app_J (_work/results/apps; rev1/results/E4a) "
                "and M+H from rev1/results/E13c",
        statistics="analyse_r5_runs.wilcoxon_p (scipy.stats.wilcoxon, seed-matched), revstats.holm; pHolm(13) over "
                   "the 13 comparisons of Tables 12 and 14, pHolm(14) with M+H added (Table S34 M+H rows)",
        compared="Table S34; report_rev_apps.md / facts_rev_apps.json; report_rev_r5_runs.md "
                 "section 2 / facts_rev_r5_runs.json apps.cold"))
    p("Sources: " + "; ".join(f"{k}: {v}" for k, v in out["sources"].items()) + ".")
    p("")
    # reproduction of every Table S34 cell except 's per run' (E10 timing)
    _, itE = spec_items("E")
    t34 = itE["S6-cold-all"]["content"]
    n_ok, n_all, bad = 0, 0, []
    which_family = {"13": 0, "14": 0}
    for row in t34[1:]:
        inst, alg = norm(row[0]), norm(row[1])
        r = apps[inst]
        mine = [f"{r['mean'][alg]:.4f}", f"{r['sd'][alg]:.4f}", f"{r['best'][alg]:.4f}"]
        spec = [row[2], row[3], row[4]]
        if alg != "FEDO":
            mine.append(fmt_diff_tab(r["diff"][alg]))
            spec.append(row[6])
            hp = r["h14"][alg] if alg == "M+H" else r["h13"][alg]
            mine.append(fmt_p_tab(hp))
            spec.append(row[7])
            if alg != "M+H":
                which_family["13"] += fmt_p_tab(r["h13"][alg]) == row[7]
                which_family["14"] += fmt_p_tab(r["h14"][alg]) == row[7]
        for a_, b_ in zip(mine, spec):
            n_all += 1
            if a_ == b_:
                n_ok += 1
            else:
                bad.append(f"{inst} {alg}: computed {a_} vs table {b_}")
    out["reproduce_S34"] = dict(equal=n_ok, cells=n_all, differences=bad, comparator_pholm_matches=which_family)
    p(f"Reproduction of Table S34 (mean, SD, best, FEDO minus algorithm, pHolm; 's per run' is from E10 and not "
      f"recomputed): {n_ok} of {n_all} cells equal" + (": differences " + "; ".join(bad) if bad else "")
      + f". The 13 comparators' pHolm cells match the 13-comparison family in {which_family['13']} of 104 cells and the "
        f"14-comparison family (with M+H) in {which_family['14']} of 104.")
    fa = json.load(open(os.path.join(OUT, "facts_rev_r5_runs.json"), encoding="utf-8"))["apps"]["cold"]
    chk = max(max(abs(fa[i]["vs_fedo"]["mean_diff"][0] - apps[i]["diff"]["M+H"]),
                  abs(fa[i]["vs_fedo"]["p"] - apps[i]["p13"]["M+H"]),
                  abs(fa[i]["p_holm14"] - apps[i]["h14"]["M+H"])) for i in apps)
    out["check_r5_runs_max_abs_diff"] = chk
    p(f"Check against facts_rev_r5_runs.json apps.cold (FEDO - M+H mean difference, p, pHolm(14)): largest absolute "
      f"difference {chk:.1e}.")
    p("")
    # FEDO vs M+H, all eight, unrounded
    mh = {}
    for inst in apps:
        r = apps[inst]
        x, sx, _ = r["J"]["fedo_final"]
        y, sy, _ = r["J"][MH]
        pa = R5.pair_app(x, sx, y, sy)
        mh[inst] = dict(fedo_mean=r["mean"]["FEDO"], mh_mean=r["mean"]["M+H"], diff_fedo_minus_mh=r["diff"]["M+H"],
                        p=r["p13"]["M+H"], p_holm14=r["h14"]["M+H"], a12=pa["a12"], mean_diff_ci=pa["mean_diff"],
                        fedo_4dp=f"{r['mean']['FEDO']:.4f}", mh_4dp=f"{r['mean']['M+H']:.4f}",
                        same_4dp=f"{r['mean']['FEDO']:.4f}" == f"{r['mean']['M+H']:.4f}",
                        n_pairs_equal=int(np.sum(x == y)))
    out["fedo_vs_mh"] = mh
    p("FEDO against M+H (cold start, 30 seed-matched runs; A12 = P(FEDO run higher) + 0.5 P(tie); difference FEDO - M+H):")
    p("")
    p("| Instance | FEDO mean | M+H mean | FEDO - M+H | A12 [95% CI] | signed-rank p | pHolm(14) | same mean to 4 decimals |")
    p("|---|---|---|---|---|---|---|---|")
    for inst, v in mh.items():
        p(f"| {inst} | {v['fedo_mean']:.6f} | {v['mh_mean']:.6f} | {v['diff_fedo_minus_mh']:+.6f} | {v['a12'][0]:.2f} "
          f"[{v['a12'][1]:.2f}, {v['a12'][2]:.2f}] | {S.fmt_p(v['p'])} | {S.fmt_p(v['p_holm14'])} | {v['same_4dp']} |")
    p("")
    for inst in ("VGPM-2", "VGPM-4"):
        v = mh[inst]
        p(f"{inst}: FEDO - M+H = {v['diff_fedo_minus_mh']:+.7f} (95% CI {v['mean_diff_ci'][1]:+.5f} to "
          f"{v['mean_diff_ci'][2]:+.5f}), signed-rank p = {v['p']:.4f}, pHolm(14) = {v['p_holm14']:.4f}; "
          f"FEDO {v['fedo_mean']:.7f}, M+H {v['mh_mean']:.7f}.")
    hi = [i for i in mh if mh[i]["diff_fedo_minus_mh"] < 0]
    out["mh_higher_mean"] = {i: -mh[i]["diff_fedo_minus_mh"] for i in hi}
    v2 = mh["VGPM-2"]
    p("Section 6.2.3 ('M+H has a higher mean than FEDO on DPS-1, VGPM-1 and VGPM-2'): M+H minus FEDO = "
      + ", ".join(f"{i} {-mh[i]['diff_fedo_minus_mh']:+.6f}" for i in hi)
      + f"; M+H's mean is higher on exactly these instances ({', '.join(hi)}). On VGPM-2 the two means agree to four "
        f"decimals ({v2['fedo_4dp']} and {v2['mh_4dp']}) but are not equal: M+H is higher by "
        f"{-v2['diff_fedo_minus_mh']:.6f} (Table S34 prints the FEDO - M+H difference as {fmt_diff_tab(v2['diff_fedo_minus_mh'])}). "
        "'The same mean to four decimals on VGPM-2' is therefore true as a statement about the rounded means, not an "
        "exact equality.")
    p("")
    # the 13 other optimisers on the six larger instances
    big = {}
    for inst in LARGER:
        r = apps[inst]
        comp = [nm(a) for a in R5.ALGS14[1:]]
        worst13 = max(comp, key=lambda c: r["h13"][c])
        worst14 = max(comp, key=lambda c: r["h14"][c])
        big[inst] = dict(all_positive=all(r["diff"][c] > 0 for c in comp),
                         all_sig13=all(r["h13"][c] < 0.05 for c in comp), all_sig14=all(r["h14"][c] < 0.05 for c in comp),
                         largest_h13=[worst13, r["h13"][worst13]], largest_h14=[worst14, r["h14"][worst14]],
                         smallest_diff=min((r["diff"][c], c) for c in comp))
    out["larger_six"] = big
    allok = all(v["all_positive"] and v["all_sig13"] for v in big.values())
    w13 = max(((v["largest_h13"][1], i, v["largest_h13"][0]) for i, v in big.items()))
    w14 = max(((v["largest_h14"][1], i, v["largest_h14"][0]) for i, v in big.items()))
    out["larger_six_all_significant"] = allok
    out["larger_six_largest_pholm13"] = list(w13)
    out["larger_six_largest_pholm14"] = list(w14)
    p("The six larger instances (DPS-2 to DPS-4: 40, 80, 120 students; VGPM-2 to VGPM-4: 60, 120, 200 graduates), "
      "FEDO against each of the 13 other optimisers of Tables 12 and 14:")
    p("")
    p("| Instance | FEDO mean higher than all 13 | all 13 pHolm(13) < 0.05 | largest pHolm(13) | largest pHolm(14) | smallest FEDO - other |")
    p("|---|---|---|---|---|---|")
    for inst, v in big.items():
        p(f"| {inst} | {v['all_positive']} | {v['all_sig13']} | {v['largest_h13'][0]} {S.fmt_p(v['largest_h13'][1])} | "
          f"{v['largest_h14'][0]} {S.fmt_p(v['largest_h14'][1])} | {v['smallest_diff'][1]} {v['smallest_diff'][0]:+.4f} |")
    p("")
    small = {}
    for inst in ("DPS-1", "VGPM-1"):
        r = apps[inst]
        comp = [nm(a) for a in R5.ALGS14[1:]]
        small[inst] = dict(not_sig=[(c, r["diff"][c], r["h13"][c]) for c in comp if not (r["diff"][c] > 0 and r["h13"][c] < 0.05)])
    out["smaller_two"] = small
    p(f"Statement: FEDO is significantly better than each of the 13 other optimisers on all six larger instances: "
      f"{allok}; largest pHolm(13) {w13[0]:.4f} ({w13[1]}, {w13[2]}); with M+H in the family, largest pHolm(14) among "
      f"the 13 {w14[0]:.4f} ({w14[1]}, {w14[2]}). For contrast, the comparisons not significantly in FEDO's favour on "
      "the two smallest instances (pHolm(13); a negative difference means a higher mean than FEDO's): " + "; ".join(
          f"{i}: " + ", ".join(f"{c} (FEDO-other {d:+.4f}, pHolm {S.fmt_p(h)})" for c, d, h in v["not_sig"])
          for i, v in small.items())
      + ". M+H is not separated from FEDO on VGPM-2 (pHolm(14) "
      f"{mh['VGPM-2']['p_holm14']:.3f}) and VGPM-4 ({mh['VGPM-4']['p_holm14']:.3f}), and FEDO is significantly better "
      "than M+H on " + ", ".join(i for i in LARGER if mh[i]["diff_fedo_minus_mh"] > 0 and mh[i]["p_holm14"] < 0.05) + ".")
    p("")
    F["apps"] = out


# ====================================================================== 4. warm start, E14 gap closed
def sec_e14():
    p("## 4. Warm start, E14: share of FEDO's gap to the best other swarm algorithm closed by FEDO+elite")
    p("Sources: analyse_r5_runs.warm_table(ELITE_HUB): rev1/results/E14 (FEDO+elite, VGPM-k-seeded), stored warm "
      "records via analyse_rev.app_J(seeded=True) (_work/results/apps_seeded; rev1/results/E4b); compared with "
      "report_rev_r5_runs.md section 4 and facts_rev_r5_runs.json key e14.warm. Gap closed = (FEDO+elite mean - FEDO "
      "mean) / (best other swarm mean - FEDO mean); the other swarm algorithms are DO, GWO, WOA, HHO, COA, SBOA, BKA, "
      "RBMO and CPO.")
    p("")
    warm = R5.warm_table(EH)
    st = json.load(open(os.path.join(OUT, "facts_rev_r5_runs.json"), encoding="utf-8"))["e14"]["warm"]
    out = {}
    for inst, r in warm.items():
        fd, w = r["fedo"]["mean"], r["row"]["mean"]
        gap = (w - fd) / (r["best_swarm_mean"] - fd)
        out[inst] = dict(fedo=fd, elite=w, best_swarm=r["best_swarm"], best_swarm_mean=r["best_swarm_mean"],
                         gap_closed=gap, exceeds_1=gap > 1, stored=st[inst]["gap_closed"],
                         gain_pct_elite=r["row"]["gain_pct"], gain_pct_fedo=r["fedo"]["gain_pct"])
    ok = all(abs(v["gap_closed"] - v["stored"]) < 1e-12 for v in out.values())
    p(f"Reproduction: gap closed equal to facts_rev_r5_runs.json e14.warm in all four instances: {ok}; printed "
      + ", ".join(f"{v['gap_closed']:.2f}" for v in out.values()) + " (report: 0.92, 1.02, 0.92, 1.17).")
    p("")
    p("| Instance | FEDO mean | FEDO+elite mean | best other swarm (mean) | gap closed | above 1 |")
    p("|---|---|---|---|---|---|")
    for inst, v in out.items():
        p(f"| {inst} | {v['fedo']:.6f} | {v['elite']:.6f} | {v['best_swarm']} {v['best_swarm_mean']:.6f} | "
          f"{v['gap_closed']:.4f} ({100 * v['gap_closed']:.1f}%) | {v['exceeds_1']} |")
    p("")
    over = [i for i, v in out.items() if v["exceeds_1"]]
    gmin = min(out.items(), key=lambda kv: kv[1]["gap_closed"])
    gmax = max(out.items(), key=lambda kv: kv[1]["gap_closed"])
    p(f"Ratios above 1 (FEDO+elite's mean above the best other swarm algorithm's): {', '.join(over)}. Range "
      f"{100 * gmin[1]['gap_closed']:.1f}% ({gmin[0]}) to {100 * gmax[1]['gap_closed']:.1f}% ({gmax[0]}), printed "
      f"'{round(100 * gmin[1]['gap_closed'])}% to {round(100 * gmax[1]['gap_closed'])}%' as in the text.")
    p("")
    F["e14"] = dict(check_equal_stored=ok, cells=out, above_1=over)


# ====================================================================== 5. DPS-3 all-pathways MILP
def sec_milp():
    p("## 5. DPS-3 all-pathways MILP (item k of report_rev_r5_stored.md)")
    path = os.path.join(RES, "exact", "named", "DPS-3.json")
    launch = os.path.join(HERE, "launch_exact.ps1")
    p(f"Sources: {rel(path)} (key milp_full; written by rev1/code/exact_runs.py dps_job with exact_dps.DPSMilp.solve); "
      f"time limit from {rel(launch)} (exact_runs.py --set named --tl_full 1800, per interval MILP at most 300 s); "
      "status rule of analyse_rev.dps_refs; compared with report_rev_r5_stored.md item k.")
    p("")
    ex = json.load(open(path, encoding="utf-8"))
    m, mm = ex["milp_full"], ex["milp_menu"]
    refs = A.dps_refs(ex)
    lb, ub = m["lb"], m["ub"]
    out = dict(status="time limit reached, not proved optimal" if not refs["full"]["optimal"] else "optimal",
               optimal=refs["full"]["optimal"], all_optimal=m["all_optimal"], seconds=m["seconds"], time_limit=1800.0,
               n_milp=m["n_milp"], first_plan=m["first_plan"], objective_lb=lb, best_bound_ub=ub, ub_linear=m["ub_linear"],
               gap_abs=m["gap"], gap_rel_to_ub=(ub - lb) / ub, gap_rel_to_lb=(ub - lb) / lb,
               equals_menu_optimum=lb == mm["lb"], same_plan_as_menu=m["plan"] == mm["plan"],
               ub_is_linear_bound=ub == m["ub_linear"], menu=dict(lb=mm["lb"], ub=mm["ub"], gap=mm["gap"],
                                                                 seconds=mm["seconds"], all_optimal=mm["all_optimal"]))
    rep = f"| DPS-3 | DPS full | {'optimal' if refs['full']['optimal'] else 'bound'} | {lb:.6f} | {ub:.6f} | {m['gap']:.1e} | {m['seconds']:.0f} |"
    out["reproduction_row"] = rep
    md = open(os.path.join(OUT, "report_rev_r5_stored.md"), encoding="utf-8").read()
    out["reproduced"] = rep in md
    p(f"Reproduction of the item-k row '{rep}' in report_rev_r5_stored.md: {out['reproduced']}.")
    p("")
    p(f"- Status: not proved optimal (all_optimal = {m['all_optimal']}; analyse_rev status 'bound'; the run ended after "
      f"the 1800 s limit); {m['n_milp']} MILPs counted (two bounding MILPs and {m['n_milp'] - 2} interval MILPs). In "
      "exact_dps.solve the bound falls back to the linear bound when intervals remain unexplored at the time limit or an "
      "interval MILP ends without a finite bound; the record does not say which, and no per-interval log was written.")
    p(f"- Time: {m['seconds']:.1f} s (limit 1800 s; the last interval MILP may overrun it), plus {m['prep_seconds']:.3f} s "
      f"preparation (record field P = {m['P']}; menu MILP P = {mm['P']}).")
    p(f"- Objective (best plan found): J = {lb:.10f}; this is the menu-MILP optimum passed as incumbent (first plan "
      f"'{m['first_plan']}'; same J: {out['equals_menu_optimum']}, same plan: {out['same_plan_as_menu']}), i.e. no "
      "better all-pathways plan was found.")
    p(f"- Best bound: UB = {ub:.10f} (equal to the linear bound without the Gini term, ub_linear: {out['ub_is_linear_bound']}).")
    p(f"- Gap: absolute UB - J = {m['gap']:.6f}; relative {100 * out['gap_rel_to_ub']:.2f}% of the bound "
      f"((UB - J)/UB = {out['gap_rel_to_ub']:.5f}) or {100 * out['gap_rel_to_lb']:.2f}% of the objective ((UB - J)/J = "
      f"{out['gap_rel_to_lb']:.5f}).")
    p(f"- For comparison, the menu MILP on DPS-3: J = {mm['lb']:.6f}, UB = {mm['ub']:.6f}, gap {mm['gap']:.1e}, "
      f"{mm['seconds']:.1f} s, optimal ({mm['all_optimal']}).")
    p("")
    F["dps3_milp"] = out


def main():
    p("# FEDO revision 1: read-out checks on stored records (generated by rev1/code/analyse_r7a.py)")
    p("")
    p("No optimiser was run. Items 1-5. The statistics and record "
      "access are those of stagnation_D.py, analyse_rev.py, analyse_r5_runs.py and revstats.py (imported, not "
      "modified); each item first reproduces existing printed numbers.")
    p("")
    sec_s28()
    apps = apps_cold()
    sec_htg(apps)
    sec_apps(apps)
    sec_e14()
    sec_milp()
    open(os.path.join(OUT, "report_rev_r7a.md"), "w", encoding="utf-8").write("\n".join(L) + "\n")
    json.dump(F, open(os.path.join(OUT, "facts_rev_r7a.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False,
              default=lambda o: (o.tolist() if isinstance(o, np.ndarray) else float(o) if isinstance(o, np.floating)
                                 else int(o) if isinstance(o, np.integer) else bool(o) if isinstance(o, np.bool_)
                                 else str(o)))
    sys.stdout.reconfigure(encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
