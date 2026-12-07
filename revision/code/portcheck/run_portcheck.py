"""Run the DO / RBMO / CPO port check: port (fedo.algorithms.*, unmodified) vs literal MATLAB
transcriptions driven by the port's own random draws.

Usage (PowerShell, from the project root):
  $env:PYTHONPATH = "code"; $env:OMP_NUM_THREADS = "1"
  python revision/code/portcheck/run_portcheck.py [--algs do rbmo cpo] [--quick]
Writes revision/code/portcheck/out/results_<algs>.json and prints one line per case.
"""
import argparse
import json
import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402

from fedo.cec2017 import get_problem  # noqa: E402
from fedo.algorithms import do as do_port, rbmo as rbmo_port, cpo as cpo_port  # noqa: E402

from _common import (RecordingRNG, TracingEvaluator, rowwise_problem, Fobj, FeedMismatch,  # noqa: E402
                     maxabs, at_bound_count, first_diff_index)
import do_matlab  # noqa: E402
import rbmo_matlab  # noqa: E402
import cpo_matlab  # noqa: E402

N = 30  # population size of the study protocol


def make_problem(fid, D, box=None):
    base = get_problem(fid, D)
    if box is None:
        return rowwise_problem(base), True
    lb = np.full(D, float(box[0]))
    ub = np.full(D, float(box[1]))
    return rowwise_problem(base, lb, ub, name=f"{base.name}[{box[0]},{box[1]}]"), False


def run_port(alg, prob, fes, seed):
    rng = RecordingRNG(seed)
    ev = TracingEvaluator(prob, fes)
    mod = {"do": do_port, "rbmo": rbmo_port, "cpo": cpo_port}[alg]
    mod.optimise(ev, N, rng)
    assert ev.exhausted
    return rng, ev


CPO_SUM = {"sequential": None, "numpy": np.sum}   # None -> cpo_matlab default (left-to-right sum)


def run_matlab(alg, prob, fes, feed, is_cec, cpo_sum="sequential"):
    D = prob.dim
    fob = Fobj(prob)
    feed.fe_counter = lambda: fob.count
    trace = []
    info = {}
    if alg == "do":
        Maxiteration = 1 + (fes - N) // N          # same T as do.py (schedule rule 1)
        info["Maxiteration"] = Maxiteration
        bf, bx, cc = do_matlab.DO(N, Maxiteration, prob.lb, prob.ub, D, fob, feed, trace)
        info["final_best"] = float(bf)
    elif alg == "rbmo":
        T = max(1, (fes - N) // (2 * N))           # same T as rbmo.py
        info["T"] = T
        bv, xf, conv, FES = rbmo_matlab.RBMO(N, T, prob.lb, prob.ub, D, fob, feed, trace)
        info["final_best"] = float(bv)
        info["FES(main loop)"] = FES
    else:
        Tmax = fes - N                             # cpo.py: main-loop FE budget
        n_min = int(round(N * 120.0 / 130.0))      # cpo.py default (official 120 is > N=30)
        info["Tmax"] = Tmax
        info["N_min"] = n_min
        opt = prob.f_opt if is_cec else None       # opt = fobj*100 (known CEC optimum)
        kw = {} if CPO_SUM[cpo_sum] is None else {"sum_fn": CPO_SUM[cpo_sum]}
        info["sum(fitness)"] = cpo_sum
        gf, gs, cc, early = cpo_matlab.CPO(N, Tmax, prob.ub, prob.lb, D, fob, feed, trace, N_min=n_min, opt=opt, **kw)
        info["final_best"] = float(gf)
        info["early_stop_triggered"] = bool(early)
    return fob, trace, info


def compare(alg, prob, ev, fob, trace, info):
    Xp, fp = ev.flat()
    Xm, fm = fob.flat()
    n = min(len(fp), len(fm))
    res = {
        "port_FEs": int(len(fp)), "matlab_FEs": int(len(fm)), "matched_FEs": int(n),
        "port_extra_FEs": int(len(fp) - n), "matlab_extra_FEs": int(len(fm) - n),
        "max_abs_pos": maxabs(Xp[:n], Xm[:n]),
        "max_abs_fit": maxabs(fp[:n], fm[:n]),
        "max_rel_fit": float(np.max(np.abs(fp[:n] - fm[:n]) / np.maximum(np.abs(fm[:n]), 1e-300))) if n else 0.0,
        "positions_identical": bool(np.array_equal(Xp[:n], Xm[:n])),
        "fitness_identical": bool(np.array_equal(fp[:n], fm[:n])),
        "first_diff_FE": first_diff_index(np.c_[Xp[:n], fp[:n]], np.c_[Xm[:n], fm[:n]]),
        "components_at_bound": at_bound_count(Xp, prob.lb, prob.ub),
        "components_total": int(Xp.size),
    }
    # best-so-far at the transcription's own update points
    run_min_incl = np.minimum.accumulate(fp)
    diffs_alg, diffs_eval = [], []
    for tr in trace:
        c = tr["fe_end"]
        if c > len(fp):
            continue
        if alg == "rbmo":
            # RBMO.m: BestValue/Xfood only see main-loop evaluations (port: `best`, xfood)
            port_alg_best = float(np.min(fp[N:c])) if c > N else np.inf
        else:
            port_alg_best = float(run_min_incl[c - 1])
        diffs_alg.append(abs(tr["best"] - port_alg_best) if np.isfinite(tr["best"]) or np.isfinite(port_alg_best) else 0.0)
        diffs_eval.append(tr["best"] - float(run_min_incl[c - 1]))
    res["max_abs_best_alg"] = float(max(diffs_alg)) if diffs_alg else 0.0
    res["n_best_checkpoints"] = len(diffs_alg)
    # scoring used by the study: Evaluator best-so-far (includes the initial population)
    res["n_checkpoints_matlab_best_ne_evaluator_best"] = int(np.sum(np.array(diffs_eval) != 0))
    res["max_matlab_best_minus_evaluator_best"] = float(max(diffs_eval)) if diffs_eval else 0.0
    # final scores
    res["matlab_final_best"] = info["final_best"]
    res["evaluator_final_best"] = float(ev.best_f)
    res["evaluator_best_after_matched_FEs"] = float(run_min_incl[n - 1]) if n else np.nan
    if alg == "do":
        # Best_position vs the evaluator's best_x after each population evaluation
        bx_diff = 0.0
        for k, tr in enumerate(trace):
            if k < len(ev.calls) and ev.calls[k][3] is not None and tr["fe_end"] <= len(fp):
                bx_diff = max(bx_diff, maxabs(tr["best_x"], ev.calls[k][3]))
        res["max_abs_best_position"] = bx_diff
    return res


def one_case(alg, fid, D, fes, seed, box=None, perturb=None, cpo_sum="sequential"):
    prob, is_cec = make_problem(fid, D, box)
    t0 = time.perf_counter()
    rng, ev = run_port(alg, prob, fes, seed)
    t1 = time.perf_counter()
    feed = {"do": lambda: do_matlab.build_feed(rng.log, N, D),
            "rbmo": lambda: rbmo_matlab.build_feed(rng.log, N, D),
            "cpo": lambda: cpo_matlab.build_feed(rng.log, N, D)}[alg]()
    if perturb is not None:
        # negative control: multiply one mapped random value that enters the arithmetic
        # (selected by its source label) by (1 + 1e-9); a difference must appear from the
        # FE that uses it onwards, and none before
        keyword, k = perturb
        while keyword not in feed.entries[k].src:
            k += 1
        e = feed.entries[k]
        e.value = np.array(e.value, dtype=float) * (1 + 1e-9)
        e.params = dict(e.params, watch=True)
        perturbed = f"feed entry {k} ({e.kind}{e.size}, {e.src}) x (1+1e-9)"
    out = {"alg": alg, "problem": prob.name, "fid": fid, "D": D, "max_fes": fes, "seed": seed,
           "box": None if box is None else list(box), "port_draw_calls": len(rng.log)}
    try:
        fob, trace, info = run_matlab(alg, prob, fes, feed, is_cec, cpo_sum)
        out.update(info)
        out.update(compare(alg, prob, ev, fob, trace, info))
        out["feed"] = feed.stats()
        out["status"] = "ok"
    except FeedMismatch as exc:
        out["status"] = "FEED MISMATCH"
        out["error"] = str(exc)
    out["seconds_port"] = round(t1 - t0, 3)
    out["seconds_total"] = round(time.perf_counter() - t0, 3)
    if perturb is not None:
        out["negative_control_perturbed"] = perturbed
        out["negative_control_value_consumed_after_FE"] = feed.watch_hit_fe
    return out


def case_list(alg, quick=False):
    fids = [1, 5, 10, 22, 30]
    seeds = [1, 2]
    if quick:
        fids, seeds = [5], [1]
    cases = []
    for D in (10, 30):
        short = {"do": {10: 3000, 30: 6000}, "rbmo": {10: 3030, 30: 6030}, "cpo": {10: 3000, 30: 6000}}[alg][D]
        for fid in fids:
            for s in seeds:
                cases.append(dict(fid=fid, D=D, fes=short, seed=s, tag="short"))
    if quick:
        return cases
    # budget that is not an exact MATLAB budget (partial last iteration in the port)
    odd = {"do": 3017, "rbmo": 3000, "cpo": 3001}[alg]
    cases.append(dict(fid=5, D=10, fes=odd, seed=3, tag="odd-budget"))
    # boundary stress: optimum far outside a small box -> many components clipped / re-initialised
    st = {"do": (3000, 6000), "rbmo": (3030, 6030), "cpo": (3000, 6000)}[alg]
    cases.append(dict(fid=1, D=10, fes=st[0], seed=4, box=(-1.0, 1.0), tag="bound-stress"))
    cases.append(dict(fid=22, D=30, fes=st[1], seed=5, box=(50.0, 50.5), tag="bound-stress"))
    cases.append(dict(fid=5, D=10, fes=st[0], seed=6, box=(-100.0, -99.0), tag="bound-stress"))
    # long run at the study's protocol budget
    cases.append(dict(fid=10, D=30, fes=30000, seed=7, tag="long"))
    # negative control: one random input perturbed by 1e-9 (relative) must produce a difference
    key = {"do": "levy u", "rbmo": "Rand2/3", "cpo": "tau3"}[alg]
    cases.append(dict(fid=5, D=10, fes=st[0], seed=1, tag="negative-control", perturb=(key, 1000)))
    return cases


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--algs", nargs="+", default=["do", "rbmo", "cpo"])
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--only-tag", default=None, help="run only the cases with this tag")
    a = ap.parse_args()
    os.makedirs(os.path.join(HERE, "out"), exist_ok=True)
    allres = []
    for alg in a.algs:
        # CPO: sum(fitness) is run both as a left-to-right sum (literal) and as numpy's
        # pairwise np.sum (what cpo.py uses) to separate rounding from logic differences
        modes = ["sequential", "numpy"] if alg == "cpo" else ["-"]
        for c in case_list(alg, a.quick):
          if a.only_tag and c["tag"] != a.only_tag:
              continue
          for mode in modes:
            r = one_case(alg, c["fid"], c["D"], c["fes"], c["seed"], c.get("box"), c.get("perturb"),
                         cpo_sum=mode if alg == "cpo" else "sequential")
            r["tag"] = c["tag"] + ("" if mode == "-" else f"/sum={mode[:3]}")
            allres.append(r)
            if r["status"] != "ok":
                print(f"{alg:5s} {r['tag']:20s} F{c['fid']:<2d} D={c['D']:<2d} FEs={c['fes']:<6d} seed={c['seed']}: "
                      f"{r['status']}: {r['error']}", flush=True)
                continue
            print(f"{alg:5s} {r['tag']:20s} {r['problem']:26s} D={c['D']:<2d} FEs={c['fes']:<6d} seed={c['seed']} "
                  f"matched={r['matched_FEs']:<6d} +port={r['port_extra_FEs']:<3d} +mat={r['matlab_extra_FEs']:<2d} "
                  f"dpos={r['max_abs_pos']:.3g} dfit={r['max_abs_fit']:.3g} dbest={r['max_abs_best_alg']:.3g} "
                  f"ident={r['positions_identical'] and r['fitness_identical']} firstdiff={r['first_diff_FE']} "
                  f"atbound={r['components_at_bound']}/{r['components_total']} "
                  f"bndrand={r['feed']['boundary_rands']} overrun={r['feed']['overrun_calls(after port draws ended)']} "
                  f"evalbest-ne={r['n_checkpoints_matlab_best_ne_evaluator_best']} t={r['seconds_total']}s", flush=True)
            if "negative_control_perturbed" in r:
                print(f"      perturbed {r['negative_control_perturbed']}; consumed after FE "
                      f"{r['negative_control_value_consumed_after_FE']}; first differing FE index "
                      f"{r['first_diff_FE']} (0-based)", flush=True)
    name = ("results_" + "_".join(a.algs) + ("_quick" if a.quick else "") +
            (f"_{a.only_tag}" if a.only_tag else "") + ".json")
    with open(os.path.join(HERE, "out", name), "w", encoding="utf-8") as fh:
        json.dump(allres, fh, indent=1, default=lambda o: o.tolist() if isinstance(o, np.ndarray) else str(o))
    print("wrote", os.path.join(HERE, "out", name))


if __name__ == "__main__":
    main()
