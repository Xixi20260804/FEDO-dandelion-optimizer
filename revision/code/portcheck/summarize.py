"""Print markdown tables (per case and per algorithm) from out/results_*.json."""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")


def load(names):
    res = []
    for n in names:
        with open(os.path.join(OUT, n), encoding="utf-8") as fh:
            res += json.load(fh)
    return res


def g(x):
    return "0" if x == 0 else f"{x:.2e}"


def main():
    res = load(["results_do_rbmo.json", "results_cpo.json"])
    print("| alg | case | problem | D | max FEs | seed | matched FEs | port extra | MATLAB extra | max abs pos | max abs fit (rel) | max abs best | identical | first diff FE | at-bound comps | CPO re-inits |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in res:
        if r["status"] != "ok":
            print(f"| {r['alg']} | {r['tag']} | {r['problem']} | {r['D']} | {r['max_fes']} | {r['seed']} | {r['status']} |")
            continue
        print(f"| {r['alg']} | {r['tag']} | {r['problem']} | {r['D']} | {r['max_fes']} | {r['seed']} | {r['matched_FEs']} | "
              f"{r['port_extra_FEs']} | {r['matlab_extra_FEs']} | {g(r['max_abs_pos'])} | {g(r['max_abs_fit'])}"
              f"{'' if r['max_abs_fit'] == 0 else ' (' + g(r.get('max_rel_fit', 0.0)) + ')'} | "
              f"{g(r['max_abs_best_alg'])} | {'yes' if r['positions_identical'] and r['fitness_identical'] else 'no'} | "
              f"{'-' if r['first_diff_FE'] is None else r['first_diff_FE']} | "
              f"{r['components_at_bound']}/{r['components_total']} | {r['feed']['boundary_rands'] if r['alg'] == 'cpo' else '-'} |")
    print()
    # aggregate per algorithm / mode (negative controls excluded)
    groups = {}
    for r in res:
        if r["status"] != "ok" or r["tag"].startswith("negative-control"):
            continue
        key = (r["alg"], r["tag"].split("/")[1] if "/" in r["tag"] else "")
        groups.setdefault(key, []).append(r)
    print("| alg | sum mode | cases | matched FEs | identical cases | max abs pos | max abs fit | max rel fit | max abs best (alg) | max abs Best_position (DO) | early stop triggered (CPO) | scoring: checkpoints MATLAB best != evaluator best | final MATLAB best != evaluator best |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for (alg, mode), rs in groups.items():
        ident = sum(1 for r in rs if r["positions_identical"] and r["fitness_identical"])
        fin = sum(1 for r in rs if r["matlab_final_best"] != r["evaluator_best_after_matched_FEs"])
        print(f"| {alg} | {mode or '-'} | {len(rs)} | {sum(r['matched_FEs'] for r in rs)} | {ident} | "
              f"{g(max(r['max_abs_pos'] for r in rs))} | {g(max(r['max_abs_fit'] for r in rs))} | "
              f"{g(max(r.get('max_rel_fit', 0.0) for r in rs))} | "
              f"{g(max(r['max_abs_best_alg'] for r in rs))} | "
              f"{g(max(r.get('max_abs_best_position', 0.0) for r in rs)) if alg == 'do' else '-'} | "
              f"{sum(1 for r in rs if r.get('early_stop_triggered')) if alg == 'cpo' else '-'} | "
              f"{sum(r['n_checkpoints_matlab_best_ne_evaluator_best'] for r in rs)} / {sum(r['n_best_checkpoints'] for r in rs)} | "
              f"{fin} |")
    # RBMO scoring detail
    print()
    for r in res:
        if (r["alg"] == "rbmo" and r["status"] == "ok" and r["n_checkpoints_matlab_best_ne_evaluator_best"]
                and not r["tag"].startswith("negative-control")):
            print(f"RBMO {r['tag']} {r['problem']} D={r['D']} seed={r['seed']}: {r['n_checkpoints_matlab_best_ne_evaluator_best']} "
                  f"of {r['n_best_checkpoints']} phase-end checkpoints have MATLAB BestValue > evaluator best "
                  f"(max excess {r['max_matlab_best_minus_evaluator_best']:.4g}); final MATLAB {r['matlab_final_best']:.10g} "
                  f"vs evaluator(matched FEs) {r['evaluator_best_after_matched_FEs']:.10g}")


if __name__ == "__main__":
    main()
