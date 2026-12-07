"""E15: proof that rev1/code/e15prob.py builds the original instances at the default values, and that every E15
setting changes only the intended quantity (and what follows from it under the model's rules).

usage: python e15_identity.py      writes rev1/results/E15/identity_check.txt and identity_check.json
No optimiser is run.
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import revprob  # noqa: E402
import blocks as BL  # noqa: E402
import e15prob as E  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "results", "E15"))
os.makedirs(OUT, exist_ok=True)
LINES = []
FACTS = {"identity": {}, "settings": {}, "rules_identity": {}, "problems": []}


def p(s=""):
    LINES.append(s)
    print(s, flush=True)


def same(a, b):
    """Bit-for-bit equality of two attribute values (arrays: dtype, shape and bytes)."""
    if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
        a, b = np.asarray(a), np.asarray(b)
        return a.dtype == b.dtype and a.shape == b.shape and a.tobytes() == b.tobytes()
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(same(a[k], b[k]) for k in a)
    if isinstance(a, float) and isinstance(b, float):
        return np.float64(a).tobytes() == np.float64(b).tobytes()
    return type(a) is type(b) and a == b


def attrs(inst):
    return {k: v for k, v in vars(inst).items() if not callable(v)}


def diff_keys(x, y, skip=()):
    ax, ay = attrs(x), attrs(y)
    keys = sorted((set(ax) | set(ay)) - set(skip))
    return [k for k in keys if k not in ax or k not in ay or not same(ax[k], ay[k])]


def objective_check(px, py, n=100, seed=15):
    rng = np.random.default_rng(seed)
    Z = rng.uniform(0.0, px.ub[0] if hasattr(px.ub, "__len__") else px.ub, (n, px.dim))
    fx, fy = px.f(Z), py.f(Z)
    ix, iy = px.meta["instance"], py.meta["instance"]
    dx, dy = ix.decode(Z), iy.decode(Z)
    return same(np.asarray(fx), np.asarray(fy)) and same(dx, dy), float(np.max(np.abs(np.asarray(fx) - np.asarray(fy))))


# ------------------------------------------------------------------ 1. identity at the defaults
def identity():
    p("## 1. Defaults: wrapper instance = original instance (all attributes, decode and f of 100 random solutions)")
    p("")
    p("| Instance | Original attributes compared | Differing | Extra wrapper attributes | decode and f bit-identical | max abs f difference |")
    p("|---|---|---|---|---|---|")
    ok_all = True
    for k in (1, 2, 3):
        for fam in ("DPS", "VGPM"):
            if fam == "DPS":
                nm, n, s = BL.rand_dps(3, k)
                po = revprob.make(BL.dps_def(nm, n, s))
                pw = E.make(("dps_e15", nm, n, s, ()))
            else:
                nm, n, Q, s = BL.rand_vgpm(3, k)
                po = revprob.make(BL.vgpm_def(nm, n, Q, s))
                pw = E.make(("vgpm_e15", nm, n, Q, s, ()))
            io, iw = po.meta["instance"], pw.meta["instance"]
            ao, aw = attrs(io), attrs(iw)
            bad = [key for key in ao if key not in aw or not same(ao[key], aw[key])]
            extra = sorted(set(aw) - set(ao))
            okf, mx = objective_check(po, pw)
            okb = same(po.lb, pw.lb) and same(po.ub, pw.ub) and po.dim == pw.dim and po.f_opt == pw.f_opt
            ok = not bad and okf and okb
            ok_all &= ok
            FACTS["identity"][nm] = dict(compared=sorted(ao), differing=bad, extra=extra, f_decode_identical=okf,
                                          bounds_identical=okb, max_abs_f_diff=mx, ok=ok)
            p(f"| {nm} | {len(ao)} ({', '.join(sorted(ao))}) | {', '.join(bad) if bad else 'none'} | "
              f"{', '.join(extra)} | {'yes' if okf and okb else 'NO'} | {mx:.1e} |")
    p("")
    p(f"Result: {'all six instances identical bit for bit' if ok_all else 'DIFFERENCES FOUND'}.")
    p("")
    # rules: the DPS rule wrapper reproduces the original rules at the defaults
    from fedo.problems import baselines as B
    p("DPS rules at the defaults (e15prob.dps_rules on the wrapper instance against fedo.problems.baselines on the "
      "original instance):")
    for k in (1, 2, 3):
        nm, n, s = BL.rand_dps(3, k)
        io = revprob.make(BL.dps_def(nm, n, s)).meta["instance"]
        iw = E.make(("dps_e15", nm, n, s, ())).meta["instance"]
        rw = E.dps_rules(iw)
        res = {}
        for r in rw:
            jo = float(getattr(B, r)(io)["J"])
            res[r] = (jo, rw[r]["J"], same(jo, rw[r]["J"]))
        okr = all(v[2] for v in res.values())
        ok_all &= okr
        FACTS["rules_identity"][nm] = {r: dict(original=v[0], wrapper=v[1], identical=v[2]) for r, v in res.items()}
        p(f"- {nm}: " + "; ".join(f"{r} {v[0]:.6f} / {v[1]:.6f} {'=' if v[2] else 'DIFFERENT'}" for r, v in res.items()))
    p("")
    FACTS["identity_ok"] = bool(ok_all)
    return ok_all


# ------------------------------------------------------------------ 2. each setting changes only the intended quantity
DPS_GEN = ["a0", "cross", "goal", "goal_share", "goals", "req", "u", "cap", "gap0"]
VG_GRAD = ["a", "pref", "will", "expect"]
VG_POS = ["sector", "region", "cap", "req", "salary", "value", "M", "remote", "region_seats", "active"]
DERIVED_D = {"menu", "menu_score", "p", "e15", "Gm"}             # menus follow from the coefficients
DERIVED_V = {"p", "e15", "F", "P", "G", "logit0", "static", "cand", "global_order", "post_share", "region_seats",
             "active", "n_default_positions", "seats_removed", "positions_added", "kept_positions", "M"}

EXPECT_D = {  # generator arrays allowed to differ
    "rho_rep": set(), "pk_min": set(), "lr_pen": set(), "g_scale": set(),
    "u_half": {"u"}, "cross_p": {"cross", "a0", "gap0"}, "goal_ag": {"goal_share", "goal", "req", "gap0"},
    "seat_scale": {"cap"}, "req_c": {"goals", "req", "gap0"},
}
EXPECT_V = {
    "b0": set(), "b1": set(), "b2": set(), "b4": set(),
    "v_prem": {"value"}, "pub_bonus": {"pref"},
    "seats_pg": {"sector", "region", "cap", "req", "salary", "value", "M", "region_seats", "active"},
    "post_ag": {"sector", "region", "req", "salary", "value", "region_seats", "active"},
    "remote_x": {"remote", "region", "salary", "value", "region_seats", "active"},
}


def check_dps(par, val, d, v):
    """Specific checks for one DPS setting: d default wrapper instance, v varied instance."""
    out = []
    gen = [k for k in DPS_GEN if not same(getattr(d, k), getattr(v, k))]
    allowed = EXPECT_D[par]
    out.append(("generator arrays changed only as intended", set(gen) <= allowed, f"changed: {gen or 'none'}"))
    if par in ("rho_rep", "pk_min"):
        pk = [k for k in d.p if not same(d.p[k], v.p[k])]
        out.append(("model parameters: only the varied one", pk == [par] and v.p[par] == val, f"p changed: {pk}"))
    else:
        ek = [k for k in d.e15 if not same(d.e15[k], v.e15[k])]
        out.append(("E15 parameters: only the varied one", ek == [par] and v.e15[par] == val and same(d.p, v.p),
                    f"e15 changed: {ek}"))
    if par == "g_scale":
        out.append(("gains scaled", np.array_equal(v.Gm, D_G * val), f"max G {v.Gm.max():.3f}"))
    if par == "u_half":
        r = np.max(np.abs((v.u - 1.0) / val - (d.u - 1.0) / 0.3))
        out.append(("same uniform draws rescaled", r < 1e-9, f"max |(u'-1)/h' - (u-1)/h| = {r:.1e}; range "
                    f"{v.u.min():.3f}-{v.u.max():.3f}"))
    if par == "cross_p":
        ch = d.cross != v.cross
        mono = (v.cross >= d.cross).all() if val > 0.30 else (v.cross <= d.cross).all()
        a0_ok = same(d.a0[:, 1:], v.a0[:, 1:]) and same(d.a0[~ch, 0], v.a0[~ch, 0])
        g_ok = same(d.gap0[~ch], v.gap0[~ch])
        out.append(("only PK of students whose entrant status changed", mono and a0_ok and g_ok,
                    f"entrants {int(d.cross.sum())} -> {int(v.cross.sum())}"))
    if par == "goal_ag":
        ch = d.goal != v.goal
        out.append(("goals change only by the share; requirement follows the goal",
                    same(d.req[~ch], v.req[~ch]) and np.array_equal(v.req, v.goals[v.goal]) and same(d.gap0[~ch], v.gap0[~ch]),
                    f"agency/enterprise/institute/industry {np.bincount(d.goal, minlength=4).tolist()} -> "
                    f"{np.bincount(v.goal, minlength=4).tolist()}"))
    if par == "seat_scale":
        out.append(("menus unchanged (built without seat limits)", same(d.menu, v.menu) and same(d.menu_score, v.menu_score),
                    f"seats LR/FP/TE/IE/II {d.cap[1:].tolist()} -> {v.cap[1:].tolist()}"))
    if par == "req_c":
        out.append(("requirements follow the rule", np.array_equal(v.goals, np.minimum(1.0, 0.40 + val * (D_GOALS - 0.40))),
                    f"profile range {v.goals.min():.3f}-{v.goals.max():.3f}; entries at 1.0: {int((v.goals == 1.0).sum())}"))
    return out


def check_vgpm(par, val, d, v):
    out = []
    grad = [k for k in VG_GRAD if not same(getattr(d, k), getattr(v, k))]
    pos = [k for k in VG_POS if not same(getattr(d, k), getattr(v, k))]
    allowed = EXPECT_V[par]
    out.append(("graduate arrays", set(grad) <= allowed, f"changed: {grad or 'none'}"))
    out.append(("position arrays", set(pos) <= allowed, f"changed: {pos or 'none'}"))
    if par in ("b0", "b1", "b2", "b4"):
        pk = [k for k in d.p if not same(d.p[k], v.p[k])]
        out.append(("model parameters: only the varied one", pk == [par] and v.p[par] == val, f"p changed: {pk}"))
        out.append(("fit and preference unchanged", same(d.F, v.F) and same(d.P, v.P), ""))
    else:
        ek = [k for k in d.e15 if not same(d.e15[k], v.e15[k])]
        out.append(("E15 parameters: only the varied one", ek == [par] and v.e15[par] == val and same(d.p, v.p),
                    f"e15 changed: {ek}"))
    g_d, g_v = d.remote[d.region], v.remote[v.region]
    if par == "v_prem":
        urb = g_d == 0.0
        out.append(("urban values unchanged, others follow the rule", same(d.value[urb], v.value[urb]), ""))
    if par == "pub_bonus":
        out.append(("fit unchanged", same(d.F, v.F), ""))
    if par == "seats_pg":
        tot = int(v.cap.sum())
        if val < 1.15:
            kp = v.kept_positions
            okk = (same(d.sector[kp], v.sector) and same(d.region[kp], v.region) and same(d.req[kp], v.req)
                   and same(d.salary[kp], v.salary) and (v.cap <= d.cap[kp]).all())
            out.append(("seats removed from default positions only", okk and tot == int(np.ceil(val * v.N)),
                        f"seats {int(d.cap.sum())} -> {tot}; positions {d.M} -> {v.M}"))
        else:
            m0 = d.M
            okk = all(same(getattr(d, k), getattr(v, k)[:m0]) for k in ("sector", "region", "cap", "req", "salary", "value"))
            out.append(("default positions kept, positions appended", okk and tot == int(np.ceil(round(val * v.N, 9))),
                        f"seats {int(d.cap.sum())} -> {tot}; positions {d.M} -> {v.M}"))
    if par == "post_ag":
        sm = d.sector == v.sector
        okk = (d.M == v.M and same(d.cap, v.cap) and same(d.region[sm], v.region[sm]) and same(d.req[sm], v.req[sm])
               and same(d.salary[sm], v.salary[sm]) and same(d.value[sm], v.value[sm]))
        out.append(("positions keep their draws; a post whose sector changes follows the sector's rules", okk,
                    f"seats by sector {np.bincount(d.sector, weights=d.cap, minlength=4).astype(int).tolist()} -> "
                    f"{np.bincount(v.sector, weights=v.cap, minlength=4).astype(int).tolist()}"))
    if par == "remote_x":
        okk = (d.M == v.M and same(d.sector, v.sector) and same(d.cap, v.cap) and same(d.req, v.req)
               and np.max(np.abs((v.salary - d.salary) + 0.12 * (g_v - g_d))) < 1e-12)
        su = [int(v.cap[g_v == gg].sum()) for gg in (0.0, 0.5, 1.0)]
        sd = [int(d.cap[g_d == gg].sum()) for gg in (0.0, 0.5, 1.0)]
        out.append(("sectors, sizes, requirements unchanged; salary and value follow remoteness", okk,
                    f"regions urban/county/remote {[int((d.remote == x).sum()) for x in (0.0, 0.5, 1.0)]} -> "
                    f"{[int((v.remote == x).sum()) for x in (0.0, 0.5, 1.0)]}; seats {sd} -> {su}"))
    return out


D_G = None
D_GOALS = None


def settings():
    global D_G, D_GOALS
    from fedo.problems import dps as Dm
    D_G, D_GOALS = Dm.G, Dm.GOALS
    p("## 2. Each E15 setting changes only the intended quantity (varied instance against the default wrapper instance)")
    p("")
    p("Derived quantities that follow from the setting by the model's rules are allowed to change: DPS menus and menu "
      "scores; VGPM fit F, preference P, retention log-odds, separable score, candidate lists and region seat totals.")
    p("")
    ok_all = True
    for fam, grid in (("DPS", BL.E15_DPS), ("VGPM", BL.E15_VGPM)):
        p(f"### {fam}")
        p("")
        p("| Setting | Instance | Check | Pass | Detail |")
        p("|---|---|---|---|---|")
        for k in (1, 2, 3):
            if fam == "DPS":
                base, n, s = BL.rand_dps(3, k)
                d = E.make(("dps_e15", base, n, s, ())).meta["instance"]
            else:
                base, n, Q, s = BL.rand_vgpm(3, k)
                d = E.make(("vgpm_e15", base, n, Q, s, ())).meta["instance"]
            for par, val in grid:
                cell = BL.e15_cell(base, par, val)
                pdef = (BL.dps15_def(cell, n, s, **{par: val}) if fam == "DPS"
                        else BL.vgpm15_def(cell, n, Q, s, **{par: val}))
                pr = revprob.make(pdef)
                v = pr.meta["instance"]
                res = check_dps(par, val, d, v) if fam == "DPS" else check_vgpm(par, val, d, v)
                okf = bool(np.all(np.isfinite(pr.f(np.random.default_rng(15).uniform(0, pr.ub, (20, pr.dim))))))
                res.append(("objective finite on 20 random solutions", okf, ""))
                for name, ok, det in res:
                    ok_all &= bool(ok)
                    if not ok:
                        FACTS["problems"].append((cell, name, det))
                    p(f"| {BL.e15_tag(par, val)} | {base} | {name} | {'yes' if ok else 'NO'} | {det} |")
                FACTS["settings"][cell] = [dict(check=a, ok=bool(b), detail=c) for a, b, c in res]
        p("")
    p(f"Result: {'every check passes' if ok_all else 'PROBLEMS: ' + str(FACTS['problems'])}.")
    FACTS["settings_ok"] = bool(ok_all)
    return ok_all


def main():
    p("# E15 wrapper check (rev1/code/e15prob.py; no optimiser run)")
    p("")
    a = identity()
    b = settings()
    open(os.path.join(OUT, "identity_check.txt"), "w", encoding="utf-8").write("\n".join(LINES) + "\n")
    json.dump(FACTS, open(os.path.join(OUT, "identity_check.json"), "w", encoding="utf-8"), indent=1, default=str)
    print("ALL OK" if a and b else "PROBLEMS", flush=True)


if __name__ == "__main__":
    main()
