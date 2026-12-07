"""Further stored-data read-outs of the revision (items 1-3). No optimiser is run.

  1. Check of the re-run of analyse_r5.py (item h, best-of-30 bootstrap of the linked assessment, now with all six
     optimisers because rev1/results/E8_link/link_records_x.json exists): item h equals a separate computation of
     that item, and every other item of report_rev_r5_stored.md / facts_rev_r5_stored.json is unchanged.
  2. M+H rows for SM Tables S28 (stagnant share) and S29 (budget gain), computed with the functions
     of rev1/draft/tmp/stagnation_D.py (the code that produced the existing rows; executed here without its
     top-level read-out code), after reproducing every existing row of both tables from the stored records.
  3. Exact values of the Friedman p-values of SM Table S7, in particular the "<0.001" cell.

Writes rev1/results/summary/report_rev_r6.md and facts_rev_r6.json. In this repository, items 2 and 3 compare
with the table rows stored in revision/results/summary/derived/analyse_r6_table_rows.json (the working text of
the Supplementary Materials is not included). The inputs of the comparisons of item 1 (the read-outs before the
re-run, a separate computation of item h, the copy of analyse_r5.py taken before the re-run) are working files
that are not included either; item 1 then reports the six-optimiser counts only.
usage: python analyse_r6.py
"""
from __future__ import annotations

import ast
import difflib
import hashlib
import json
import os
import re
import sys

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
REV = os.path.dirname(HERE)
ROOT = os.path.dirname(REV)
RES = os.path.join(REV, "results")
OUT = os.path.join(RES, "summary")
TMP = os.path.join(HERE, "derived")  # rev1/draft/tmp in the working copy
MH_SPEC = "fedo_rev:rewrite=False:mask=True:htg=True:ids=False"
MH_TAG = "fedo_rev_rewrite-False_mask-True_htg-True_ids-False"

L = []
F = {}


def p(s=""):
    L.append(s)


def rel(path):
    return os.path.relpath(path, ROOT).replace("\\", "/")


def sha256(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


# ====================================================================== 1. re-run of analyse_r5.py, item h
def _sections(lines):
    cur, out = None, []
    for ln in lines:
        if ln.startswith("## "):
            cur = ln[3:].split(" ")[0]
        out.append(cur)
    return out


def sec_r5_rerun():
    p("## 1. Re-run of analyse_r5.py: item h with all six optimisers")
    md_new = os.path.join(OUT, "report_rev_r5_stored.md")
    js_new = os.path.join(OUT, "facts_rev_r5_stored.json")
    md_old = os.path.join(TMP, "r6_report_rev_r5_stored.md_before")
    js_old = os.path.join(TMP, "r6_facts_rev_r5_stored.json_before")
    f5_md = os.path.join(TMP, "F5_boot6.md")
    f5_js = os.path.join(TMP, "F5_boot6.json")
    code = os.path.join(HERE, "analyse_r5.py")
    code_old = os.path.join(TMP, "r6_analyse_r5.py_before")
    out = dict(sources=[rel(x) for x in (md_new, js_new, md_old, js_old, f5_md, f5_js, code)])
    p("Sources: " + ", ".join(out["sources"]) + " (the two *_before files are the read-outs of 03:47 before the "
      "re-run; F5_boot6.* is the item-h section computed by rev1/draft/tmp/F5_boot6.py with analyse_r5.sec_link_boot).")
    p("")
    out["analyse_r5_sha256"] = sha256(code)
    out["analyse_r5_unchanged"] = ((sha256(code_old) == out["analyse_r5_sha256"]) if os.path.exists(code_old)
                                   else "not checked (copy not included)")
    p("analyse_r5.py was re-run without any change (sha256 equal to the copy taken before the re-run: "
      f"{out['analyse_r5_unchanged']}). sec_link_boot already appends E8_link/link_records_x.json (SBOA, CPO) when "
      "that file exists, and takes the optimisers present in the records, so no edit was needed.")
    new = json.load(open(js_new))
    lb = new["link_boot"]
    out["optimisers"] = lb["optimisers"]
    out["extra_records"] = lb["extra_records"]
    if os.path.exists(md_old) and os.path.exists(js_old):
        a = open(md_old, encoding="utf-8").read().splitlines()
        b = open(md_new, encoding="utf-8").read().splitlines()
        sa, sb = _sections(a), _sections(b)
        ch = set()
        for tag, i1, i2, j1, j2 in difflib.SequenceMatcher(None, a, b, autojunk=False).get_opcodes():
            if tag != "equal":
                ch |= {sa[i] for i in range(i1, i2)} | {sb[j] for j in range(j1, j2)}
        old = json.load(open(js_old))
        jch = sorted(k for k in set(old) | set(new) if old.get(k) != new.get(k))
        out["md_sections_changed"] = sorted(str(x) for x in ch)
        out["json_keys_changed"] = jch
        out["old_counts"] = {k: old["link_boot"]["res"][k]["_count"] for k in ("J_ls", "J_hp", "J_fedo")}
        out["old_optimisers"] = old["link_boot"]["optimisers"]
        p(f"Diff of old and new report_rev_r5_stored.md: changed lines only in section(s) {out['md_sections_changed']}; "
          f"facts_rev_r5_stored.json: changed key(s) {jch} (all other keys identical).")
    else:
        p("Copies of the read-outs before the re-run not present; diff not repeated.")
    if os.path.exists(f5_md) and os.path.exists(f5_js):
        b = open(md_new, encoding="utf-8").read().splitlines()
        h = [ln for ln, s in zip(b, _sections(b)) if s == "h."]
        f5 = open(f5_md, encoding="utf-8").read().splitlines()
        while h and not h[-1]:
            h.pop()
        while f5 and not f5[-1]:
            f5.pop()
        out["h_md_equals_F5"] = h == f5
        out["h_json_equals_F5"] = lb == json.load(open(f5_js))
        p(f"Item h of the new read-out equals F5_boot6.md line for line: {out['h_md_equals_F5']}; "
          f"facts link_boot equals F5_boot6.json: {out['h_json_equals_F5']}.")
    p("")
    lab = dict(J_ls="local-search matching", J_hp="hardship-premium rule", J_fedo="one FEDO run")
    p("Cohorts (of 6) in which FEDO's deployed plan (best scheduling J of 30) has the highest matched J; 10,000 "
      "bootstrap samples, seed 2026:")
    p("")
    p("| Matching | Optimisers | Observed | Bootstrap mean | 95% interval | P(at least observed) |")
    p("|---|---|---|---|---|---|")
    out["counts"] = {}
    for k in ("J_ls", "J_hp", "J_fedo"):
        c = lb["res"][k]["_count"]
        out["counts"][k] = c
        if "old_counts" in out:
            o = out["old_counts"][k]
            p(f"| {lab[k]} | {len(out['old_optimisers'])} (before, {', '.join(out['old_optimisers'])}) | {o['observed']} | "
              f"{o['expected']:.2f} | [{o['interval'][0]:.0f}, {o['interval'][1]:.0f}] | {o['p_at_least_observed']:.2f} |")
        p(f"| {lab[k]} | {len(lb['optimisers'])} (now, {', '.join(lb['optimisers'])}) | {c['observed']} | "
          f"{c['expected']:.2f} | [{c['interval'][0]:.0f}, {c['interval'][1]:.0f}] | {c['p_at_least_observed']:.2f} |")
    p("")
    F["r5_rerun"] = out


# ====================================================================== 2. M+H rows of Tables S28 and S29
def _load_defs(path):
    """Execute the imports, constants and functions of a read-out script, stopping before its read-out code."""
    tree = ast.parse(open(path, encoding="utf-8").read())
    body = []
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "L" for t in node.targets):
            break
        if isinstance(node, ast.Expr) and isinstance(getattr(node, "value", None), ast.Constant):
            continue
        body.append(node)
    ns = {"__name__": "stagnation_D_defs", "__file__": path}
    exec(compile(ast.Module(body=body, type_ignores=[]), path, "exec"), ns)
    return ns


def _norm(s):
    return s.replace("‑", "-").strip()


def sec_mh_rows():
    p("## 2. M+H rows for Tables S28 (stagnant share) and S29 (budget gain), full CEC2017 budget")
    script = os.path.join(TMP, "stagnation_D.py")
    spec = os.path.join(RES, "summary", "derived", "analyse_r6_table_rows.json")  # rows of Tables S28 and S29
    G = _load_defs(script)
    load, FLOOR, FIDS, DIMS = G["load"], G["FLOOR"], G["FIDS"], G["DIMS"]
    cell30, cellfb, stagnant_share, ALGS, NAME = G["cell30"], G["cellfb"], G["stagnant_share"], G["ALGS"], G["NAME"]
    p30 = lambda f, D: os.path.join(RES, "E1", MH_TAG, f"F{f}_D{D}.npz")  # noqa: E731
    pfb = lambda f, D: os.path.join(RES, "E13e", MH_TAG, f"F{f}_D{D}.npz")  # noqa: E731

    def mh_cell(path):  # same steps as stagnation_D.cell30 / cellfb: sort by run, runs 1-30, floor the errors
        d = load(path)
        o = np.argsort(d["runs"])
        assert np.array_equal(d["runs"][o], np.arange(1, 31)), path
        return np.maximum(d["errors"][o], FLOOR), d["curves"][o], d["seeds"][o]

    def get30(a, f, D):
        return mh_cell(p30(f, D))[:2] if a == "MH" else cell30(a, f, D)

    def getfb(a, f, D):
        return mh_cell(pfb(f, D))[:2] if a == "MH" else cellfb(a, f, D)

    NAME = dict(NAME, MH="M+H")
    algs = list(ALGS) + ["MH"]
    out = dict(sources=dict(
        code=rel(script) + " (functions load, cell30, cellfb, stagnant_share and constants FLOOR = 1e-8, TOL = 1e-4; "
                           "executed without its read-out code)",
        mh_30k=rel(os.path.join(RES, "E1", MH_TAG)) + "/F<f>_D<D>.npz (factorial block E1, 30,000 FEs, runs 1-30)",
        mh_full=rel(os.path.join(RES, "E13e", MH_TAG)) + "/F<f>_D<D>.npz (10,000 D FEs, runs 1-30, E5 seeds)",
        others="as in stagnation_D.py: _work/results/cec2017, _work/results/ablation (HTG-only, 30,000 FEs), "
               "_work/results/fullbudget (runs 1-10) + rev1/results/E5",
        spec=rel(spec) + " (rows of Tables S28 and S29)"))
    out["mh_spec"] = MH_SPEC
    p(f"M+H = {MH_SPEC}. Code: " + out["sources"]["code"] + ". M+H records: " + out["sources"]["mh_30k"] + "; " + out["sources"]["mh_full"]
      + ". Other rows: " + out["sources"]["others"] + ". Table rows compared: " + out["sources"]["spec"] + ".")
    p("")
    # seeds: M+H must use the seeds of FEDO at both budgets (footer of S28: 'runs 1-30 at both budgets, same seeds')
    seed_ok = True
    fb_seeds_e5 = os.path.join(RES, "E5", "fedo_rev_rewrite-False_mask-False_htg-True_ids-False")
    for f in FIDS:
        for D in DIMS:
            s30 = mh_cell(p30(f, D))[2]
            sfb = mh_cell(pfb(f, D))[2]
            ref30 = load(os.path.join(ROOT, "results", "cec2017", "fedo_final", f"F{f}_D{D}.npz"))
            ref30 = ref30["seeds"][np.argsort(ref30["runs"])]
            reffb = load(os.path.join(fb_seeds_e5, f"F{f}_D{D}.npz"))
            reffb = reffb["seeds"][np.argsort(reffb["runs"])]
            seed_ok &= bool(np.array_equal(s30, ref30) and np.array_equal(sfb, reffb))
    out["mh_seeds_match"] = seed_ok
    p(f"M+H seeds equal to FEDO's campaign seeds at 30,000 FEs and to HTG-only's E5 seeds at 10,000 D FEs in all 116 "
      f"cells: {seed_ok}.")
    p("")
    # stagnant share
    med = {}
    for D in DIMS:
        for a in algs:
            s30 = np.concatenate([[stagnant_share(c) for c in get30(a, f, D)[1]] for f in FIDS])
            sfb = np.concatenate([[stagnant_share(c) for c in getfb(a, f, D)[1]] for f in FIDS])
            med[(a, D)] = (float(np.median(s30)), float(np.median(sfb)))
    gain = {}
    for a in algs:
        gain[a] = sum(int(getfb(a, f, D)[0].mean() < 0.9 * get30(a, f, D)[0].mean()) for D in DIMS for f in FIDS)
    sp = json.load(open(spec, encoding="utf-8"))
    items = {it["sm_id"]: it for it in sp["sm"]}
    t28 = items["S5-stagnation"]["content"]
    t29 = items["S5-budget-gain"]["content"]
    inv = {v: k for k, v in NAME.items()}
    # reproduction of the existing rows
    rep28, rep29 = [], []
    for row in t28[1:]:
        a = inv[_norm(row[0])]
        mine = [f"{med[(a, D)][0]:.2f} / {med[(a, D)][1]:.2f}" for D in DIMS]
        rep28.append(dict(row=_norm(row[0]), spec=row[1:], computed=mine, equal=mine == row[1:]))
    for row in t29[1:]:
        a = inv[_norm(row[0])]
        rep29.append(dict(row=_norm(row[0]), spec=row[1], computed=str(gain[a]), equal=str(gain[a]) == row[1]))
    out["reproduce_S28"] = rep28
    out["reproduce_S29"] = rep29
    p("### Reproduction of the existing rows (computed string against the table string)")
    p("")
    p("| Row | Table S28: computed (D = 10; 30; 50; 100) | equal to table | Table S29: computed | equal to table |")
    p("|---|---|---|---|---|")
    r29 = {r["row"]: r for r in rep29}
    for r in rep28:
        q = r29.get(r["row"])
        p(f"| {r['row']} | {'; '.join(r['computed'])} | {r['equal']} | {q['computed'] if q else '-'} | "
          f"{q['equal'] if q else '-'} |")
    n28, n29 = sum(r["equal"] for r in rep28), sum(r["equal"] for r in rep29)
    p("")
    p(f"Rows reproduced exactly: Table S28 {n28} of {len(rep28)}, Table S29 {n29} of {len(rep29)}.")
    p("")
    # M+H rows
    mh28 = ["M+H"] + [f"{med[('MH', D)][0]:.2f} / {med[('MH', D)][1]:.2f}" for D in DIMS]
    mh29 = ["M+H", str(gain["MH"])]
    out["MH_S28_row"] = mh28
    out["MH_S29_row"] = mh29
    out["MH_stagnant_median_unrounded"] = {str(D): dict(fe30k=med[("MH", D)][0], full=med[("MH", D)][1]) for D in DIMS}
    out["HTG_stagnant_median_unrounded"] = {str(D): dict(fe30k=med[(G["HTG"], D)][0], full=med[(G["HTG"], D)][1])
                                            for D in DIMS}
    out["FEDO_stagnant_median_unrounded"] = {str(D): dict(fe30k=med[("fedo_final", D)][0], full=med[("fedo_final", D)][1])
                                             for D in DIMS}
    out["MH_budget_gain"] = gain["MH"]
    out["budget_gain_all"] = {NAME[a]: gain[a] for a in algs}
    p("### M+H rows (same format as the existing rows)")
    p("")
    p("Table S28, header Algorithm | $D=10$ | $D=30$ | $D=50$ | $D=100$:")
    p("")
    p("    " + json.dumps(mh28, ensure_ascii=False))
    p("")
    p("Unrounded medians (30,000 FEs / 10,000 D FEs), over 870 values (30 runs x 29 functions) each: " + "; ".join(
        f"D={D} {med[('MH', D)][0]:.4f} / {med[('MH', D)][1]:.4f}" for D in DIMS) + ".")
    p("For comparison, FEDO: " + "; ".join(f"D={D} {med[('fedo_final', D)][0]:.4f} / {med[('fedo_final', D)][1]:.4f}"
                                          for D in DIMS) + "; HTG-only: " + "; ".join(
        f"D={D} {med[(G['HTG'], D)][0]:.4f} / {med[(G['HTG'], D)][1]:.4f}" for D in DIMS) + ".")
    p("")
    # medians that fall exactly half-way between two printed values (even count 870: mean of the two middle values)
    ties = [f"{NAME[a]} D={D} {'30,000 FEs' if i == 0 else '10,000 D FEs'} {med[(a, D)][i]:.4f} printed "
            f"{med[(a, D)][i]:.2f}" for a in algs for D in DIMS for i in (0, 1)
            if abs(med[(a, D)][i] * 100 - np.floor(med[(a, D)][i] * 100 + 1e-9) - 0.5) < 1e-6]
    out["half_way_medians"] = ties
    p("Medians exactly half-way between two printed values (the two middle values of the 870 differ by one "
      "checkpoint; printed with the same .2f formatting as the existing rows), all rows: "
      + ("; ".join(ties) if ties else "none") + ".")
    p("")
    p("Table S29, header Algorithm | Pairs:")
    p("")
    p("    " + json.dumps(mh29, ensure_ascii=False))
    p("")
    p(f"M+H: {gain['MH']} of 116 function-dimension pairs with the 30-run mean error (floored) at 10,000 D FEs below "
      f"0.9 times the 30-run mean at 30,000 FEs (FEDO {gain['fedo_final']}, HTG-only {gain[G['HTG']]}).")
    p("")
    # the 30,000-FE records of the two HTG-carrying rows come from different blocks: state it
    p("Note on the 30,000-FE side: the M+H row uses the factorial block rev1/results/E1 (fedo_rev implementation), the "
      "HTG-only row the stored ablation records _work/results/ablation/fedo_final_prk-False_htg-True_ids-False, as in "
      "analyse_rev.fac_path; FEDO uses the stored campaign. At 10,000 D FEs, M+H (E13e) and HTG-only (E5) both come "
      "from revrun.py with the same seeds.")
    p("")
    F["mh_rows"] = out


# ====================================================================== 3. Friedman p-values of Table S7
def _friedman_from_ranks(R):
    R = np.asarray(R, float)
    N, k = R.shape
    mr = R.mean(axis=0)
    chi2 = 12 * N / (k * (k + 1)) * (np.sum(mr ** 2) - k * (k + 1) ** 2 / 4)
    return mr, float(chi2), float(stats.chi2.sf(chi2, k - 1))


def _fmt_p(pv):  # revstats.fmt_p, written in the table's maths form
    if pv < 1e-3:
        m, e = f"{pv:.1e}".split("e")
        return f"${m}\\times10^{{−{int(e[1:])}}}$"
    return f"{pv:.3f}"


def sec_s7():
    p("## 3. Table S7: exact Friedman p-values")
    spec = os.path.join(RES, "summary", "derived", "analyse_r6_table_rows.json")  # rows of Table S7
    sens_p = os.path.join(ROOT, "results", "summary", "sensitivity.json")
    e12_p = os.path.join(OUT, "facts_rev_e12.json")
    facts_md = os.path.join(ROOT, "results", "summary", "facts.md")
    out = dict(sources=dict(
        spec=rel(spec) + " (rows of Table S7)",
        cec2017=rel(sens_p) + " (written by _work/code/experiments/analyze.py with _work/code/experiments/stats.friedman; "
                              "keys <param>/cmp/dims/<D>/p_chi2, Friedman chi-square p without tie correction, df = 3)",
        cec2017_text=rel(facts_md) + " (line 'chi2 D30 10.7 (p 0.014), D100 24.7 (p 1.8e-05)')",
        cec2014=rel(e12_p) + " (rev1/code/analyse_rev.py sec_e12 with revstats.friedman, same formula)"))
    p("Sources: " + "; ".join(f"{k}: {v}" for k, v in out["sources"].items()) + ".")
    p("")
    sp = json.load(open(spec, encoding="utf-8"))
    item = {it["sm_id"]: it for it in sp["sm"]}["S2-sweep"]
    head = item["content"][0]
    sens = json.load(open(sens_p, encoding="utf-8"))
    e12 = json.load(open(e12_p, encoding="utf-8"))["e12"]["sweep"]
    par_map = {"$p_{\\mathrm{hub}}$": ("p_hub", "phub"), "$s$": ("share", "s")}
    cells = []
    for row in item["content"][1:]:
        if row[1] != "Friedman $p$":
            continue
        k17, k14 = par_map[row[0]]
        for j in range(2, 6):
            hdr = head[j]
            D = "30" if "D=30" in hdr else "100"
            if "CEC2017" in hdr:
                d = sens[k17]["cmp"]["dims"][D]
                mr, chi2, pv = _friedman_from_ranks(d["ranks"])
                stored = float(d["p_chi2"])
                check = dict(chi2_stored=float(d["chi2"]), chi2_from_ranks=chi2, p_from_ranks=pv,
                             agree=bool(abs(pv - stored) <= 1e-12 * max(1.0, stored) + 1e-300 and
                                        abs(chi2 - float(d["chi2"])) < 1e-9),
                             mean_ranks=[round(float(x), 2) for x in mr], specs=sens[k17]["cmp"]["specs"],
                             p_ff_iman_davenport=float(d["p_ff"]))
                src = f"sensitivity.json {k17}/cmp/dims/{D}/p_chi2"
            else:
                stored = float(e12[k14]["p" + D])
                check = {}
                src = f"facts_rev_e12.json e12/sweep/{k14}/p{D}"
            cells.append(dict(param=row[0], column=hdr, in_table=row[j], exact=stored, source=src,
                              revstats_fmt=_fmt_p(stored), is_lt=row[j].strip() == "<0.001", **check))
    out["cells"] = cells
    p("| Parameter | Column | In Table S7 | Exact p (stored) | Formatted as revstats.fmt_p | Source key |")
    p("|---|---|---|---|---|---|")
    for c in cells:
        p(f"| {c['param']} | {c['column']} | {c['in_table']} | {c['exact']:.6g} | {c['revstats_fmt']} | {c['source']} |")
    p("")
    lt = [c for c in cells if c["is_lt"]]
    out["lt_cells"] = [dict(param=c["param"], column=c["column"], exact=c["exact"], chi2=c.get("chi2_stored"),
                            suggested=c["revstats_fmt"]) for c in lt]
    for c in lt:
        p(f"'<0.001' cell: {c['param']} row 'Friedman $p$', column '{c['column']}': p = {c['exact']:.10g} "
          f"(Friedman chi2(3) = {c['chi2_stored']:.4f}, 29 functions, 4 values of s; Iman-Davenport p = "
          f"{c['p_ff_iman_davenport']:.4g}, not used in the table). In the form of the CEC2014 cells of the same row: "
          f"{c['revstats_fmt']}.")
    n17 = [c for c in cells if "CEC2017" in c["column"]]
    out["recomputed_from_stored_ranks_agree"] = all(c["agree"] for c in n17)
    p("")
    p("Check: for the four CEC2017 cells, chi2 and p recomputed from the stored per-function ranks in sensitivity.json "
      "(formula of revstats.friedman) equal the stored values: " + str(out["recomputed_from_stored_ranks_agree"]) + ".")
    p("The CEC2017 mean ranks stored with them: " + "; ".join(
        f"{c['param']} {c['column']}: {c['mean_ranks']}" for c in n17) + " (column order "
      + "; ".join(sorted({f"{c['param']}: {c['specs']}" for c in n17})) + ").")
    p("")
    p("Number formats now in the two Friedman p rows: three decimals (0.356, 0.102, 0.031, 0.014), two decimals "
      "(0.34; exact 0.3433, three decimals 0.343), maths form with two significant digits ($9.6\\times10^{−4}$, "
      "$1.9\\times10^{−6}$) and '<0.001'. revstats.fmt_p, used for the CEC2014 columns, gives three decimals at "
      "p >= 0.001 and two significant digits below. The main-text Table 4 footer gives the same CEC2017 values as "
      "p=0.031, p=0.34, p=0.014 and p<0.001.")
    p("")
    F["s7"] = out


SECTIONS = [sec_r5_rerun, sec_mh_rows, sec_s7]


def main():
    p("# FEDO revision 1: further analyses of stored records (generated by rev1/code/analyse_r6.py)")
    p("")
    p("No optimiser was run. Items 1-3.")
    p("")
    for fn in SECTIONS:
        fn()
    open(os.path.join(OUT, "report_rev_r6.md"), "w", encoding="utf-8").write("\n".join(L) + "\n")
    json.dump(F, open(os.path.join(OUT, "facts_rev_r6.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False,
              default=lambda o: (o.tolist() if isinstance(o, np.ndarray) else float(o) if isinstance(o, np.floating)
                                 else int(o) if isinstance(o, np.integer) else bool(o) if isinstance(o, np.bool_)
                                 else str(o)))
    sys.stdout.reconfigure(encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
