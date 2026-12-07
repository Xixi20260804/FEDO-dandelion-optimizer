"""Application read-outs (Section 6): best plans/placements, the linked campus-to-society
experiment and behavioural-parameter sensitivity.  Writes results/summary/apps_readout.json"""
from __future__ import annotations

import json
import os
import sys
import warnings
import zlib
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
warnings.filterwarnings("ignore")

R = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "results")
OUT = os.path.join(R, "summary")
FES = 30000


def seed_of(name, run_idx):
    return 7_000_000 + 1000 * (zlib.crc32(name.encode()) % 1000) + run_idx


def best_x(prob, seed, **params):
    """Re-run FEDO with a given seed and return the best solution (deterministic)."""
    import fedo.algorithms.fedo_final as F
    from fedo.core import Evaluator
    rng = np.random.default_rng(seed)
    ev = Evaluator(prob, FES)
    F.optimise(ev, 30, rng, **params)
    return ev.best_x, ev.best_f


def best_run(name, out="apps", alg="fedo_final"):
    from experiments.run_bench import cell_path
    d = np.load(cell_path(os.path.join(R, out), alg, name, 0))
    i = int(np.argmin(d["errors"]))
    return int(d["runs"][i]), float(-d["errors"][i])


# ------------------------------------------------------------------ DPS read-out
def dps_readout(name):
    from fedo.problems.dps import ACTS, get_problem
    from fedo.problems import baselines as B
    p = get_problem(name)
    inst = p.meta["instance"]
    r_idx, j_best = best_run(name)
    x, fb = best_x(p, seed_of(name, r_idx))
    assert abs(-fb - j_best) < 1e-9, (fb, j_best)
    c = inst.components(x[None])
    plans = {"FEDO": dict(A=c["A"][0], R=c["R"][0], V=c["V"][0], J=float(c["J"][0]))}
    for k in ["coordinated_greedy", "menu_first_come", "self_selected", "uniform_curriculum"]:
        rr = getattr(B, k)(inst)
        plans[k] = dict(A=rr["A"], R=rr["R"], V=rr["V"], J=rr["J"])
    out = {}
    from fedo.problems.dps import gini_rows, PRACTICE, THEORY
    for k, v in plans.items():
        A = v["A"]
        mix = [[int((A[:, t] == a).sum()) for a in range(6)] for t in range(inst.T)]
        trans = np.mean([any(THEORY[A[i, t]] and PRACTICE[A[i, t + 1]] for t in range(inst.T - 1)) for i in range(inst.N)])
        out[k] = dict(J=v["J"], readiness_mean=float(v["R"].mean()), readiness_p10=float(np.percentile(v["R"], 10)),
                      readiness_min=float(v["R"].min()), gini=float(gini_rows(v["R"][None])[0]),
                      social_value=float(v["V"].mean()), theory_to_practice_share=float(trans), mix=mix,
                      readiness=v["R"].tolist())
    out["activities"] = ACTS
    out["seats"] = inst.cap.tolist()
    return out


# ------------------------------------------------------------------ VGPM read-out
def vgpm_metrics(inst, x):
    from fedo.problems import baselines as B
    r = B.vgpm_evaluate(inst, x)
    g = inst.remote[inst.region[x]]
    q = inst.region[x]
    nq = np.bincount(q, minlength=inst.Q)
    isolated = int(np.sum((g == 1.0) & (nq[q] == 1)))
    remote_seats = float((inst.region_seats * (inst.remote == 1.0)).sum())
    return dict(J=r["J"], retention=float(r["rho"].mean()), retention_remote=float(r["rho"][g == 1.0].mean()) if (g == 1.0).any() else None,
                public_value=float(r["V"].mean()), satisfaction=float(r["U"].mean()), equity=float(r["E"]),
                remote_filled=int((g == 1.0).sum()), remote_seats=remote_seats, isolated_remote=isolated,
                sector_counts=[int((inst.sector[x] == s).sum()) for s in range(4)],
                fill_by_remoteness=[float((g == gg).sum() / max(1.0, (inst.region_seats * (inst.remote == gg)).sum())) for gg in (0.0, 0.5, 1.0)])


def vgpm_readout(name):
    from fedo.problems.vgpm import get_problem
    from fedo.problems import baselines as B
    p = get_problem(name)
    inst = p.meta["instance"]
    r_idx, j_best = best_run(name)
    z, fb = best_x(p, seed_of(name, r_idx))
    x = inst.decode(z[None])[0]
    out = {"FEDO": vgpm_metrics(inst, x)}
    for k in ["best_fit_assignment", "hardship_premium", "preference_first"]:
        rr = getattr(B, k)(inst)
        out[k] = vgpm_metrics(inst, rr["x"])
        if "mu" in rr:
            out[k]["mu"] = rr["mu"]
    return out


# ------------------------------------------------------------------ linked experiment
def _linked_job(a):
    label, comp, goal, run_idx = a
    from fedo.problems.vgpm import VGPMInstance
    inst = VGPMInstance(80, 12, 303, competences=comp, goal=goal)
    p = inst.problem("LINK-" + label)
    z, fb = best_x(p, 9_100_000 + 100 * ["FEDO", "coordinated_greedy", "menu_first_come", "uniform_curriculum"].index(label) + run_idx)
    x = inst.decode(z[None])[0]
    return label, run_idx, vgpm_metrics(inst, x)


def linked():
    from fedo.problems.dps import get_problem
    from fedo.problems import baselines as B
    from fedo.problems.vgpm import VGPMInstance
    p = get_problem("DPS-3")
    inst = p.meta["instance"]
    r_idx, _ = best_run("DPS-3")
    x, _ = best_x(p, seed_of("DPS-3", r_idx))
    cohorts = {"FEDO": inst.components(x[None])["a"][0]}
    for k in ["coordinated_greedy", "menu_first_come", "uniform_curriculum"]:
        A = getattr(B, k)(inst)["A"]
        cohorts[k] = inst.simulate(A[None])[0][0]
    res = {}
    jobs = [(k, np.clip(v, 0.0, 1.0), inst.goal, r) for k, v in cohorts.items() for r in range(1, 11)]
    with Pool(10) as pool:
        for label, r, m in pool.imap_unordered(_linked_job, jobs):
            res.setdefault(label, []).append(m)
    summary = {}
    for k, v in cohorts.items():
        vi = VGPMInstance(80, 12, 303, competences=np.clip(v, 0.0, 1.0), goal=inst.goal)
        rules = {rk: vgpm_metrics(vi, getattr(B, rk)(vi)["x"]) for rk in ["best_fit_assignment", "hardship_premium"]}
        runs = res[k]
        summary[k] = dict(
            competence_mean=np.mean(v, axis=0).tolist(),
            fit_mean=float(vi.F.max(axis=1).mean()),
            FEDO_J=[m["J"] for m in runs], FEDO_public_value=[m["public_value"] for m in runs],
            FEDO_retention=[m["retention"] for m in runs], FEDO_equity=[m["equity"] for m in runs],
            rules=rules)
    return summary


# ------------------------------------------------------------------ sensitivity
def _sens_job(a):
    kind, par, val, run_idx = a
    if kind == "VGPM":
        from fedo.problems.vgpm import VGPMInstance, VGPM_INSTANCES
        n, q, s = VGPM_INSTANCES["VGPM-3"]
        inst = VGPMInstance(n, q, s, **{par: val})
        p = inst.problem("VGPM-3-" + par)
        z, fb = best_x(p, 9_300_000 + run_idx)
        m = vgpm_metrics(inst, inst.decode(z[None])[0])
    else:
        from fedo.problems.dps import DPSInstance, DPS_INSTANCES
        n, s = DPS_INSTANCES["DPS-3"]
        inst = DPSInstance(n, s, **{par: val})
        p = inst.problem("DPS-3-" + par)
        z, fb = best_x(p, 9_400_000 + run_idx)
        m = dict(J=float(-fb))
    return kind, par, val, run_idx, m


def sensitivity():
    from fedo.problems import baselines as B
    from fedo.problems.vgpm import VGPMInstance, VGPM_INSTANCES
    from fedo.problems.dps import DPSInstance, DPS_INSTANCES
    grid = [("VGPM", "b5", v) for v in (0.0, 1.0, 2.0)] + [("VGPM", "b3", v) for v in (1.5, 2.5, 3.5)] + \
           [("DPS", "zeta", v) for v in (0.0, 0.3, 0.6)]
    jobs = [(k, p_, v, r) for k, p_, v in grid for r in range(1, 11)]
    res = {}
    with Pool(10) as pool:
        for k, p_, v, r, m in pool.imap_unordered(_sens_job, jobs):
            res.setdefault(f"{k}:{p_}={v}", []).append(m)
    out = {}
    for k, p_, v in grid:
        key = f"{k}:{p_}={v}"
        if k == "VGPM":
            n, q, s = VGPM_INSTANCES["VGPM-3"]
            inst = VGPMInstance(n, q, s, **{p_: v})
            rules = {rk: vgpm_metrics(inst, getattr(B, rk)(inst)["x"]) for rk in ["best_fit_assignment", "hardship_premium"]}
        else:
            n, s = DPS_INSTANCES["DPS-3"]
            inst = DPSInstance(n, s, **{p_: v})
            rules = {rk: dict(J=getattr(B, rk)(inst)["J"]) for rk in ["coordinated_greedy", "menu_first_come"]}
        out[key] = dict(FEDO=res[key], rules=rules)
    return out


def main():
    os.makedirs(OUT, exist_ok=True)
    res = {}
    res["dps"] = {nm: dps_readout(nm) for nm in ["DPS-3", "DPS-4"]}
    print("dps done", flush=True)
    res["vgpm"] = {nm: vgpm_readout(nm) for nm in ["VGPM-3", "VGPM-4"]}
    print("vgpm done", flush=True)
    res["linked"] = linked()
    print("linked done", flush=True)
    res["sensitivity"] = sensitivity()
    print("sensitivity done", flush=True)
    json.dump(res, open(os.path.join(OUT, "apps_readout.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
