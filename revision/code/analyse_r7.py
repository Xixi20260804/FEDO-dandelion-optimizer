"""Read-out of E15: generator parameters and unvaried coefficients of the two
planning models, one at a time, on the three size-3 random instances of E7b; six optimisers, 10 runs.

Writes rev1/results/summary/report_rev_r7.md and facts_rev_r7.json. Descriptive only (no test).
Record access and reference conventions as analyse_rev.py (cell_summary: mean J = -error, SD with ddof = 1, rank by
mean); plan quantities with the functions of analyse_r5.py (Tables S49 and S50).
usage: python analyse_r7.py
"""
from __future__ import annotations

import json
import os
import re
import sys
import warnings
from datetime import datetime

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyse_rev as A  # noqa: E402
import analyse_r5 as A5  # noqa: E402
import blocks as BL  # noqa: E402
import revprob  # noqa: E402

warnings.filterwarnings("ignore")
SIX = BL.SIX
NM = {a: A.nm(a) for a in SIX}
REF15 = os.path.join(A.RV, "E15", "reference")
L = []
F = {}

LABEL = {  # quantity, default, unit of the levels
    "rho_rep": ("repetition factor rho_rep", "0.70"), "pk_min": ("prerequisite a_min", "0.45"),
    "lr_pen": ("prerequisite factor (research gain below a_min)", "0.5"), "g_scale": ("gains g_k, factor", "1"),
    "u_half": ("learning-efficiency half-width", "0.3"), "cross_p": ("share of non-forestry entrants", "0.30"),
    "goal_ag": ("destination share of agency or farm", "0.50"), "seat_scale": ("seat shares, factor", "1"),
    "req_c": ("requirement growth above 0.40, factor", "1"),
    "b0": ("b0", "-0.5"), "b1": ("b1", "2.0"), "b2": ("b2", "1.0"), "b4": ("b4", "3.0"),
    "v_prem": ("public-value premium of county and remote posts, factor", "1"),
    "pub_bonus": ("public-post preference bonus", "0.15"), "seats_pg": ("seats per graduate", "1.15"),
    "post_ag": ("share of agency or farm posts", "0.50"), "remote_x": ("remote regions, factor (of 4 in 12)", "1"),
}


def p(s=""):
    L.append(s)


def f4(x):
    return "n/a" if x is None or not np.isfinite(x) else f"{x:.4f}"


def fsd(x):
    return f"{x:.4f}" if x >= 1e-4 else f"{x:.1e}"


# ------------------------------------------------------------------ records and references
def load_cell(block, cell, check_seeds=True):
    J, sd, mean, secs = {}, {}, {}, {}
    for a in SIX:
        path = os.path.join(A.RV, block, A.tag(a), f"{cell}.npz")
        d = A.npz(path)
        e, s, r, t = A._sorted(d)
        if check_seeds:
            assert list(r[:10]) == list(range(1, 11)), (path, r)
            assert all(int(s[i]) == BL.app_seed(cell, i + 1) for i in range(10)), path
        J[a] = -e[:10]
        mean[a] = float(J[a].mean())
        sd[a] = float(J[a].std(ddof=1))
        secs[a] = float(t[:10].sum())
    order = sorted(SIX, key=lambda a: -mean[a])
    return dict(means=mean, sd=sd, order=order, fedo_rank=order.index("fedo_final") + 1, leader=order[0],
                run_seconds=secs)


def dps_ref(ex):
    rules = {k: ex[k]["J"] for k in ("coordinated_greedy", "menu_first_come", "self_selected", "uniform_curriculum")}
    br = max(rules, key=rules.get)
    m = ex["milp_menu"]
    cands = {"best rule": rules[br]}
    if m.get("crashed"):  # solver stopped the process; no MILP value (e15_exact.py --rules_only)
        menu = dict(lb=None, ub=None, gap=None, infeasible=False, optimal=False, seconds=0.0, crashed=True,
                    note=m.get("note"))
    else:
        infeas = m.get("linear_status") == 2
        menu = dict(lb=m["lb"], ub=m["ub"], gap=m["gap"], infeasible=infeas,
                    optimal=(not infeas) and (m["all_optimal"] or m["gap"] <= 1e-5), seconds=m["seconds"], crashed=False)
        if not infeas:
            cands["menu MILP"] = m["lb"]
    k = max(cands, key=cands.get)
    return dict(rules=rules, best_rule=(br, rules[br]), menu=menu, best=(k, cands[k]),
                seconds=sum(ex[r]["seconds"] for r in rules) + menu["seconds"])


def vgpm_ref(ex):
    rules = {k: v["J"] for k, v in ex["rules_unrestricted"].items()}
    br = max(rules, key=rules.get)
    ls = ex["ls_unrestricted"]["J"]
    cands = {"best rule": rules[br], "local search": ls}
    k = max(cands, key=cands.get)
    out = dict(rules=rules, best_rule=(br, rules[br]), ls=ls, ub=float(ex["ub_simple"]), best=(k, cands[k]),
               seconds=sum(v["seconds"] for v in ex["rules_unrestricted"].values()) + ex["ls_unrestricted"]["seconds"])
    if "milp_unrestricted" in ex:  # base instances only (E7a references), for orientation
        out["milp"] = ex["milp_unrestricted"]["lb"]
    return out


def ref_of(fam, path):
    if not os.path.exists(path):
        return None
    ex = json.load(open(path))
    return (dps_ref(ex) if fam == "DPS" else vgpm_ref(ex)), ex


def summarise(cs, ref):
    best_opt = cs["means"][cs["leader"]]
    out = dict(cs)
    if ref is not None:
        r = ref[0]
        out["ref"] = r
        out["ref_above_all"] = bool(r["best"][1] > best_opt)
        out["fedo_below_ref_pct"] = 100.0 * (r["best"][1] - cs["means"]["fedo_final"]) / r["best"][1]
    out["gap_leader_fedo"] = best_opt - cs["means"]["fedo_final"]
    out["gap_in_fedo_sd"] = out["gap_leader_fedo"] / cs["sd"]["fedo_final"] if cs["sd"]["fedo_final"] > 0 else np.nan
    return out


# ------------------------------------------------------------------ tables
def cell_table(fam, rows):
    if fam == "DPS":
        p("| Setting | Instance | " + " | ".join(NM[a] for a in SIX) + " | FEDO rank | Highest mean | Best rule | "
          "Menu MILP | Reference above all |")
        p("|---|---|" + "---|" * (len(SIX) + 5))
    else:
        p("| Setting | Instance | " + " | ".join(NM[a] for a in SIX) + " | FEDO rank | Highest mean | Best rule | "
          "Local search | UB | Reference above all |")
        p("|---|---|" + "---|" * (len(SIX) + 6))
    for tag_, inst, cs in rows:
        vals = " | ".join((f"<b>{cs['means'][a]:.4f}</b>" if a == cs["leader"] else f"{cs['means'][a]:.4f}")
                          + f" ({fsd(cs['sd'][a])})" for a in SIX)
        r = cs.get("ref")
        if fam == "DPS":
            if r is None:
                refs = "not run | not run | n/a"
            else:
                mm = r["menu"]
                ms = ("solver crashed" if mm.get("crashed") else "infeasible" if mm["infeasible"]
                      else f"{mm['lb']:.4f}" + ("*" if mm["optimal"] else ""))
                refs = f"{r['best_rule'][1]:.4f} ({r['best_rule'][0]}) | {ms} | {'yes' if cs['ref_above_all'] else 'no'}"
        else:
            if r is None:
                refs = "not run | not run | n/a | n/a"
            else:
                refs = (f"{r['best_rule'][1]:.4f} ({r['best_rule'][0]}) | {r['ls']:.4f} | {r['ub']:.4f} | "
                        f"{'yes' if cs['ref_above_all'] else 'no'}")
        p(f"| {tag_} | {inst} | {vals} | {cs['fedo_rank']} | {NM[cs['leader']]} | {refs} |")
    p("")


def counts(cells, label):
    n = len(cells)
    first = sum(1 for c in cells if c["fedo_rank"] == 1)
    lead = {}
    for c in cells:
        if c["fedo_rank"] != 1:
            lead[NM[c["leader"]]] = lead.get(NM[c["leader"]], 0) + 1
    ranks = np.array([c["fedo_rank"] for c in cells])
    dist = {int(k): int((ranks == k).sum()) for k in range(1, 7)}
    refs = [c for c in cells if c.get("ref") is not None]
    above = sum(1 for c in refs if c["ref_above_all"])
    # the MILP (DPS, over the menus, when a plan within the menus exists) or the local search (VGPM)
    ex_cells, ex_above, rule_above = 0, 0, 0
    for c in refs:
        r = c["ref"]
        top = c["means"][c["leader"]]
        if "menu" in r:
            ok = not r["menu"].get("crashed") and not r["menu"]["infeasible"]
            v = r["menu"]["lb"] if ok else None
        else:
            ok, v = True, r["ls"]
        if ok:
            ex_cells += 1
            ex_above += int(v > top)
        rule_above += int(r["best_rule"][1] > top)
    out = dict(cells=n, fedo_first=first, leaders_otherwise=lead, fedo_mean_rank=float(ranks.mean()),
               rank_distribution=dist, with_reference=len(refs), reference_above_all=above,
               milp_or_ls_cells=ex_cells, milp_or_ls_above_all=ex_above, best_rule_above_all=rule_above)
    p(f"- {label}: FEDO has the highest mean in {first} of {n} cells; elsewhere the highest mean is "
      + (", ".join(f"{k} {v}" for k, v in sorted(lead.items(), key=lambda z: -z[1])) or "none")
      + f". FEDO's mean rank {ranks.mean():.2f}; ranks 1-6: {dist}. The best reference is above every optimiser's "
      f"mean in {above} of {len(refs)} cells with references; the menu MILP or the local search found a solution in "
      f"{ex_cells} cells and is above every optimiser's mean in {ex_above}; the best rule is above every optimiser's "
      f"mean in {rule_above}.")
    return out


# ------------------------------------------------------------------ plans (Tables S49 and S50)
def plan_rows(fam, cell, block, pdef, ex):
    inst = revprob.make(pdef).meta["instance"]
    bx, err, run = A5._best_run(block, cell)
    bad = []
    if fam == "DPS":
        c = inst.components(bx[None])
        if abs(float(c["J"][0]) + err) > 1e-9:
            bad.append((cell, "FEDO", float(c["J"][0]), -err))
        mf = A5._dps_metrics(inst, c["A"][0])
        mr = None
        if ex is not None:
            m = ex["milp_menu"]
            if not m.get("crashed") and m.get("linear_status") != 2 and m.get("plan") is not None:
                mr = A5._dps_metrics(inst, m["plan"])
                if abs(mr["J"] - m["lb"]) > 1e-9:
                    bad.append((cell, "MILP", mr["J"], m["lb"]))
    else:
        xf = inst.decode(bx[None])[0]
        mf = A5._vgpm_metrics(inst, xf)
        if abs(mf["J"] + err) > 1e-9:
            bad.append((cell, "FEDO", mf["J"], -err))
        mr = None
        if ex is not None:
            mr = A5._vgpm_metrics(inst, ex["ls_unrestricted"]["x"])
            if abs(mr["J"] - ex["ls_unrestricted"]["J"]) > 1e-9:
                bad.append((cell, "LS", mr["J"], ex["ls_unrestricted"]["J"]))
    mf["run"] = run
    return mf, mr, bad


DPS_PLAN_COLS = [("J", "J", 4), ("theory", "Theory share", 3), ("practice", "Practice share", 3),
                 ("te_ie", "TE+IE share", 3), ("readiness_mean", "Mean readiness", 3), ("gini", "Readiness Gini", 4),
                 ("weakest", "Weakest student", 3), ("social", "Social value", 3), ("off_menu", "Students off menu", 1)]
VG_PLAN_COLS = [("J", "J", 4), ("urban_fill", "Urban fill", 3), ("county_fill", "County fill", 3),
                ("remote_fill", "Remote fill", 3), ("equity", "Regional equity", 3), ("retention", "Retention", 3),
                ("public_value", "Public value", 3), ("satisfaction", "Satisfaction", 3)]


def plan_table(fam, groups):
    cols = DPS_PLAN_COLS if fam == "DPS" else VG_PLAN_COLS
    refname = "MILP, menus" if fam == "DPS" else "Local search"
    p("| Setting | Plan | " + " | ".join(c[1] for c in cols) + " |")
    p("|---|---|" + "---|" * len(cols))
    out = {}
    for tag_, fl, rl, why in groups:
        out[tag_] = {}
        for src, rs in (("FEDO, best run", fl), (refname, rl)):
            rs = [r for r in rs if r is not None]
            if not rs:
                p(f"| {tag_} | {src} | " + (f"no plan ({why})" if fam == "DPS" else "not run") + " |"
                  + " |" * (len(cols) - 1))
                out[tag_][src] = None
                continue
            vals = {c[0]: float(np.mean([r[c[0]] for r in rs])) for c in cols}
            out[tag_][src] = dict(vals, n=len(rs))
            note = "" if len(rs) == 3 else f" ({len(rs)} of 3; {why})"
            p(f"| {tag_} | {src}{note} | " + " | ".join(f"{vals[c[0]]:.{c[2]}f}" for c in cols) + " |")
    p("")
    return out


# ------------------------------------------------------------------ main
def run_info():
    steps = os.path.join(A.RV, "log_e15_steps.txt")
    info = {}
    if os.path.exists(steps):
        ts = {}
        for line in open(steps, encoding="utf-8-sig").read().splitlines():
            line = line.lstrip("\ufeff")
            m = re.search(r"(\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d)", line)
            if not m:
                continue
            key = ("start" if line.startswith("E15 start") else "runs_done" if line.startswith("runs done")
                   else "references_done" if line.startswith("done ") else "note")
            if key == "note":
                info.setdefault("notes", []).append(line)
            else:
                ts[key] = m.group(1)
        info.update(ts)
        if "start" in ts and "runs_done" in ts:
            info["runs_minutes"] = (datetime.fromisoformat(ts["runs_done"])
                                    - datetime.fromisoformat(ts["start"])).total_seconds() / 60
        if "references_done" in ts:
            info["references_minutes"] = (datetime.fromisoformat(ts["references_done"])
                                          - datetime.fromisoformat(ts["runs_done"])).total_seconds() / 60
    rlog = os.path.join(A.RV, "log_e15_ref.txt")
    if os.path.exists(rlog):
        raw = open(rlog, "rb").read()
        txt = raw.decode("utf-16") if raw[:2] in (b"\xff\xfe", b"\xfe\xff") else raw.decode("utf-8", errors="replace")
        done = re.findall(r"^(\S+): done \(([\d.]+) s; ([\d.]+) min\)", txt.replace("\r\n", "\n"), flags=re.M)
        if done:
            info["references_logged_done"] = len(done)
            info["references_last_done_minutes"] = max(float(d[2]) for d in done)
            info["references_cell_seconds_max"] = max(float(d[1]) for d in done)
    crashed = []
    if os.path.isdir(REF15):
        for f in sorted(os.listdir(REF15)):
            if f.endswith(".json"):
                m = json.load(open(os.path.join(REF15, f))).get("milp_menu")
                if m and m.get("crashed"):
                    crashed.append(dict(cell=f[:-5], note=m.get("note"), scipy=m.get("scipy")))
    info["menu_milp_crashed"] = crashed
    return info


def main():
    p("# FEDO revision 1: E15, generator parameters and unvaried coefficients (generated by "
      "rev1/code/analyse_r7.py)")
    p("")
    p("Design: written on 2026-12-07 at 08:00, before any E15 run. "
      "One quantity at a time, two levels each, on the three size-3 random instances of E7b (DPSr3-1301 to 1303, "
      "VGPMr3-2301 to 2303); FEDO, DO, HTG-only, L-SHADE, jSO and CMA-ES; 10 runs of 30,000 FEs per optimiser and "
      "cell; seeds app_seed(cell, r). Instances built by rev1/code/e15prob.py (identity and isolation check: "
      "rev1/results/E15/identity_check.txt). Values are mean J (SD over the 10 runs); the highest mean of a cell in "
      "bold. Descriptive only: no test (three instances per setting), as for Table 16.")
    p("")
    info = run_info()
    F["run"] = info
    # ---------------- records
    cells = {"DPS": [], "VGPM": []}
    total_secs = 0.0
    missing = []
    for fam, grid in (("DPS", BL.E15_DPS), ("VGPM", BL.E15_VGPM)):
        for par, val in grid:
            for k in (1, 2, 3):
                base = BL.rand_dps(3, k)[0] if fam == "DPS" else BL.rand_vgpm(3, k)[0]
                cell = BL.e15_cell(base, par, val)
                try:
                    cs = load_cell("E15", cell)
                except FileNotFoundError as e:
                    missing.append(str(e))
                    continue
                total_secs += sum(cs["run_seconds"].values())
                ref = ref_of(fam, os.path.join(REF15, cell + ".json"))
                c = summarise(cs, ref)
                c.update(cell=cell, base=base, par=par, val=val, tag=BL.e15_tag(par, val))
                cells[fam].append(c)
    nrec = sum(len(v) for v in cells.values())
    p("## 1. Run")
    p("")
    p(f"- Jobs: {len(BL.E15())} runs in {len(BL.E15()) // 10} cells (36 settings x 3 instances x 6 optimisers); "
      f"records found for {nrec} of 108 setting-instance cells (all six optimisers, runs 1-10, seeds checked against "
      f"app_seed); missing: {len(missing)}.")
    if info.get("runs_minutes") is not None:
        p(f"- Optimiser runs: started {info['start']}, finished {info['runs_done']} ({info['runs_minutes']:.0f} min "
          f"wall-clock, 6 workers, below-normal priority, one BLAS thread); summed run time {total_secs / 3600:.2f} h.")
    if info.get("references_minutes") is not None:
        p(f"- References: finished {info['references_done']} ({info['references_minutes']:.0f} min wall-clock, "
          "6 workers).")
    elif info.get("references_logged_done"):
        p(f"- References (rev1/code/e15_exact.py, 6 workers, started when the runs finished): "
          f"{info['references_logged_done']} cells finished within {info['references_last_done_minutes']:.1f} min "
          f"(longest cell {info['references_cell_seconds_max']:.0f} s).")
    for c in info.get("menu_milp_crashed", []):
        p(f"- {c['cell']}: {c['note']} (scipy {c['scipy']}). Its record holds the four rules only "
          "(e15_exact.py --rules_only), so its reference is the best rule.")
    for n_ in info.get("notes", []):
        p(f"- rev1/results/log_e15_steps.txt, {n_}")
    nref = sum(1 for v in cells.values() for c in v if c.get("ref") is not None)
    p(f"- Reference records: {nref} of 108 cells.")
    p("")
    F["records"] = dict(cells_found=nrec, missing=missing, references=nref, run_seconds_total=total_secs)
    # ---------------- base instances (E7a)
    p("## 2. Base instances for orientation (E7a: the six optimisers on the same three instances, default "
      "parameters, runs 1-10; references from rev1/results/exact/random)")
    p("")
    base_cells = {"DPS": [], "VGPM": []}
    for fam in ("DPS", "VGPM"):
        rows = []
        for k in (1, 2, 3):
            base = BL.rand_dps(3, k)[0] if fam == "DPS" else BL.rand_vgpm(3, k)[0]
            cs = load_cell("E7a", base)
            ref = ref_of(fam, os.path.join(A.RV, "exact", "random", base + ".json"))
            c = summarise(cs, ref)
            c.update(cell=base, base=base, par="default", val=None, tag="default")
            base_cells[fam].append(c)
            rows.append(("default", base, c))
        p(f"### {fam}")
        p("")
        cell_table(fam, rows)
        if fam == "VGPM":
            p("Unrestricted MILP of E7a (time limit 900 s), not run in E15: "
              + "; ".join(f"{c['base']} {c['ref']['milp']:.4f}" for c in base_cells[fam]) + ".")
            p("")
        counts(base_cells[fam], f"{fam} base")
        p("")
    # ---------------- E15 cells
    p("## 3. E15 cells: mean J (SD) of the six optimisers, FEDO's rank and the references")
    p("")
    p("DPS references: best of the four rules (planning with the cell's coefficients) and the MILP over the menus "
      "(time limit 600 s; * proven optimal over the menus; 'infeasible': no plan within the menus meets the seat "
      "limits). VGPM references: best of the three rules, the local search started from the hardship-premium "
      "placement, and the simple upper bound (UB); the MILP was not run. 'Reference above all': the better of the "
      "references exceeds every optimiser's mean.")
    p("")
    for fam, grid in (("DPS", BL.E15_DPS), ("VGPM", BL.E15_VGPM)):
        p(f"### {fam}")
        p("")
        rows = [(c["tag"], c["base"], c) for c in cells[fam]]
        cell_table(fam, rows)
    # ---------------- per setting
    p("## 4. Per setting: means over the three instances")
    p("")
    F["settings"] = {}
    for fam, grid in (("DPS", BL.E15_DPS), ("VGPM", BL.E15_VGPM)):
        p(f"### {fam}")
        p("")
        p("| Quantity (default) | Level | " + " | ".join(NM[a] for a in SIX) + " | FEDO ranks | Highest means | "
          "Best reference (mean) | FEDO below best reference (%) |")
        p("|---|---|" + "---|" * (len(SIX) + 4))
        bl = base_cells[fam]
        mb = {a: float(np.mean([c["means"][a] for c in bl])) for a in SIX}
        refb = [c["ref"]["best"][1] for c in bl if c.get("ref")]
        p(f"| default | – | " + " | ".join(f"{mb[a]:.4f}" for a in SIX) + " | "
          + "/".join(str(c["fedo_rank"]) for c in bl) + " | " + "/".join(NM[c["leader"]] for c in bl) + " | "
          + (f"{np.mean(refb):.4f}" if len(refb) == 3 else "n/a") + " | "
          + f"{np.mean([c['fedo_below_ref_pct'] for c in bl]):.2f} |")
        for par, val in grid:
            cs = [c for c in cells[fam] if c["par"] == par and c["val"] == val]
            if len(cs) != 3:
                p(f"| {LABEL[par][0]} ({LABEL[par][1]}) | {val:g} | missing |")
                continue
            m = {a: float(np.mean([c["means"][a] for c in cs])) for a in SIX}
            refs = [c["ref"]["best"][1] for c in cs if c.get("ref")]
            below = [c["fedo_below_ref_pct"] for c in cs if c.get("ref")]
            mark = ""
            if fam == "DPS" and len(refs) == 3:
                st = [("solver crash" if c["ref"]["menu"].get("crashed") else "infeasible" if c["ref"]["menu"]["infeasible"]
                       else "") for c in cs]
                if any(st):
                    mark = (" (best rule only where the menu MILP has no plan: "
                            + ", ".join(f"{c['base']} {s_}" for c, s_ in zip(cs, st) if s_) + ")")
            p(f"| {LABEL[par][0]} ({LABEL[par][1]}) | {val:g} | "
              + " | ".join((f"<b>{m[a]:.4f}</b>" if m[a] == max(m.values()) else f"{m[a]:.4f}") for a in SIX)
              + " | " + "/".join(str(c["fedo_rank"]) for c in cs) + " | " + "/".join(NM[c["leader"]] for c in cs)
              + " | " + (f"{np.mean(refs):.4f}{mark}" if len(refs) == 3 else "n/a") + " | "
              + (f"{np.mean(below):.2f}" if len(below) == 3 else "n/a") + " |")
            F["settings"][f"{fam}:{BL.e15_tag(par, val)}"] = dict(
                quantity=LABEL[par][0], default=LABEL[par][1], level=val, means={NM[a]: m[a] for a in SIX},
                fedo_ranks=[c["fedo_rank"] for c in cs], leaders=[NM[c["leader"]] for c in cs],
                best_reference_mean=float(np.mean(refs)) if len(refs) == 3 else None,
                fedo_below_best_reference_pct=float(np.mean(below)) if len(below) == 3 else None)
        p("")
        p("FEDO ranks and highest means are listed for the instances in the order r3-1, r3-2, r3-3 (seeds 1301-1303 "
          "or 2301-2303); the bold value is the highest of the six means averaged over the three instances. Best "
          "reference: per instance the better of " + ("the best rule and the menu MILP" if fam == "DPS" else
                                                      "the best rule and the local search")
          + ", averaged; FEDO below best reference: 100 x (reference - FEDO mean) / reference, averaged over the "
          "instances (negative: FEDO's mean above the reference).")
        p("")
    # ---------------- counts
    p("## 5. Counts (cells = setting x instance)")
    p("")
    cnt = {}
    for fam in ("DPS", "VGPM"):
        cnt[fam] = counts(cells[fam], f"{fam}, E15 ({len(cells[fam])} cells)")
    cnt["total"] = counts(cells["DPS"] + cells["VGPM"], "Both problems")
    p("")
    p("By quantity (FEDO highest mean in k of 6 cells: two levels x three instances; leaders otherwise):")
    p("")
    p("| Problem | Quantity | FEDO first | Leaders otherwise | FEDO ranks on r3-1/r3-2/r3-3 (level) |")
    p("|---|---|---|---|---|")
    byq = {}
    for fam, grid in (("DPS", BL.E15_DPS), ("VGPM", BL.E15_VGPM)):
        for par in dict.fromkeys(pv[0] for pv in grid):
            cs = [c for c in cells[fam] if c["par"] == par]
            lv = sorted({c["val"] for c in cs})
            first = sum(1 for c in cs if c["fedo_rank"] == 1)
            lead = {}
            for c in cs:
                if c["fedo_rank"] != 1:
                    lead[NM[c["leader"]]] = lead.get(NM[c["leader"]], 0) + 1
            rk = "; ".join("/".join(str(c["fedo_rank"]) for c in cs if c["val"] == v) + f" ({v:g})" for v in lv)
            byq[f"{fam}:{par}"] = dict(fedo_first=first, of=len(cs), leaders=lead)
            p(f"| {fam} | {LABEL[par][0]} ({LABEL[par][1]}) | {first} of {len(cs)} | "
              + (", ".join(f"{k} {v}" for k, v in lead.items()) or "–") + f" | {rk} |")
    p("")
    p("Cells in which FEDO does not have the highest mean (gap = highest mean minus FEDO's mean, also in units of "
      "FEDO's SD over its 10 runs):")
    p("")
    p("| Cell | FEDO rank | Highest mean | Gap | Gap / FEDO SD |")
    p("|---|---|---|---|---|")
    exc = []
    for fam in ("DPS", "VGPM"):
        for c in cells[fam]:
            if c["fedo_rank"] != 1:
                exc.append(dict(cell=c["cell"], rank=c["fedo_rank"], leader=NM[c["leader"]], gap=c["gap_leader_fedo"],
                                gap_sd=c["gap_in_fedo_sd"]))
                p(f"| {c['cell']} | {c['fedo_rank']} | {NM[c['leader']]} | {c['gap_leader_fedo']:.4f} | "
                  f"{c['gap_in_fedo_sd']:.1f} |")
    p("")
    F["counts"] = cnt
    F["by_quantity"] = byq
    F["exceptions"] = exc
    F["base_counts"] = {fam: dict(fedo_first=sum(1 for c in base_cells[fam] if c["fedo_rank"] == 1),
                                  ranks=[c["fedo_rank"] for c in base_cells[fam]],
                                  leaders=[NM[c["leader"]] for c in base_cells[fam]]) for fam in base_cells}
    # ---------------- plans
    p("## 6. Plans (quantities of Tables S49 and S50): FEDO's best run and the reference plan, means over the "
      "three instances")
    p("")
    p("Computed with analyse_r5._dps_metrics and _vgpm_metrics (the functions behind Tables S49 and S50); every plan "
      "re-decoded and re-scored, J checked against the stored value. The reference plan is the menu-MILP plan in "
      "DPS (as in Table S49) and the local-search placement in VGPM (Table S50 uses the MILP placement, which E15 "
      "did not compute; the default row here uses the local search too, from rev1/results/exact/random).")
    p("")
    bad_all = []
    F["plans"] = {}
    for fam, grid in (("DPS", BL.E15_DPS), ("VGPM", BL.E15_VGPM)):
        groups = []
        fl, rl = [], []
        for k in (1, 2, 3):
            if fam == "DPS":
                base, n, s = BL.rand_dps(3, k)
                pdef = BL.dps_def(base, n, s)
            else:
                base, n, Q, s = BL.rand_vgpm(3, k)
                pdef = BL.vgpm_def(base, n, Q, s)
            ex = A.exact("random", base)
            mf, mr, bad = plan_rows(fam, base, "E7a", pdef, ex)
            fl.append(mf); rl.append(mr); bad_all += bad
        groups.append(("default", fl, rl, ""))
        for par, val in grid:
            fl, rl, why = [], [], []
            for k in (1, 2, 3):
                if fam == "DPS":
                    base, n, s = BL.rand_dps(3, k)
                    cell = BL.e15_cell(base, par, val)
                    pdef = BL.dps15_def(cell, n, s, **{par: val})
                else:
                    base, n, Q, s = BL.rand_vgpm(3, k)
                    cell = BL.e15_cell(base, par, val)
                    pdef = BL.vgpm15_def(cell, n, Q, s, **{par: val})
                path = os.path.join(REF15, cell + ".json")
                ex = json.load(open(path)) if os.path.exists(path) else None
                try:
                    mf, mr, bad = plan_rows(fam, cell, "E15", pdef, ex)
                except FileNotFoundError:
                    continue
                fl.append(mf); rl.append(mr); bad_all += bad
                if fam == "DPS" and mr is None and ex is not None:
                    why.append(base + (" solver crash" if ex["milp_menu"].get("crashed") else " infeasible"))
            groups.append((BL.e15_tag(par, val), fl, rl, "menu MILP: " + ", ".join(why) if why else ""))
        p(f"### {fam}")
        p("")
        F["plans"][fam] = plan_table(fam, groups)
        if fam == "DPS":
            allp = [r for _, fl, rl, _w in groups for r in fl + rl if r is not None]
            p(f"TE seats full in every term in {sum(r['te_seats_full'] for r in allp)} of {len(allp)} plans (FEDO and "
              "MILP plans, default rows included). Shares "
              "are of student-terms: theory AC+LR; practice FP+TE+II; TE+IE extension and innovation terms. Students "
              "off menu: pathway not among the student's L menu pathways (full-seat terms turned into coursework).")
        else:
            p("Fill: filled seats as a share of the seats in urban, county and remote regions; regional equity, one "
              "minus the Gini coefficient of the regional fill rates; retention, public value and satisfaction, "
              "means over the graduates.")
        p("")
    p(f"Re-scoring check (plan J against stored J, 1e-9): {'all agree' if not bad_all else 'DIFFERENCES ' + str(bad_all)}.")
    p("")
    F["plans_check"] = bad_all
    F["cells"] = {fam: [dict(cell=c["cell"], par=c["par"], val=c["val"], means={NM[a]: c["means"][a] for a in SIX},
                             sd={NM[a]: c["sd"][a] for a in SIX}, fedo_rank=c["fedo_rank"], leader=NM[c["leader"]],
                             ref=c.get("ref"), ref_above_all=c.get("ref_above_all"),
                             fedo_below_ref_pct=c.get("fedo_below_ref_pct")) for c in cells[fam]] for fam in cells}
    F["base_cells"] = {fam: [dict(cell=c["cell"], means={NM[a]: c["means"][a] for a in SIX},
                                  sd={NM[a]: c["sd"][a] for a in SIX}, fedo_rank=c["fedo_rank"], leader=NM[c["leader"]],
                                  ref=c.get("ref"), ref_above_all=c.get("ref_above_all"),
                                  fedo_below_ref_pct=c.get("fedo_below_ref_pct")) for c in base_cells[fam]]
                       for fam in base_cells}
    open(os.path.join(A.OUT, "report_rev_r7.md"), "w", encoding="utf-8").write("\n".join(L) + "\n")
    json.dump(F, open(os.path.join(A.OUT, "facts_rev_r7.json"), "w", encoding="utf-8"), indent=1, default=lambda o: (
        o.tolist() if isinstance(o, np.ndarray) else float(o) if isinstance(o, (np.floating,)) else int(o)
        if isinstance(o, np.integer) else bool(o) if isinstance(o, np.bool_) else str(o)))
    sys.stdout.reconfigure(encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
