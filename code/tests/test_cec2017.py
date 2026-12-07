"""Validation of fedo/cec2017.py (CEC 2017, F1 and F3-F30, D = 10/30/50/100).

usage:  python tests/test_cec2017.py [--points 50] [--dims 10,30,50,100] [--official-dir DIR]
                                     [--json OUT.json]

Checks
  [data]    opfunu's data_2017/ files against the canonical manifest of the official
            input_data (tests/data/cec2017_official/input_data_manifest.json) and, if
            --official-dir is given, number-by-number against that directory.
  [C-port]  vectorised module vs. a literal scalar transliteration of the official
            cec17_test_func.cpp (tests/cec2017_c_port.py) at the same random points.
  [opfunu]  vs. opfunu 1.0.1:
              (literal) opfunu.cec_based.cec2017.F<fid>2017(ndim=D), as named;
              (matched) the opfunu class that implements the same function type (opfunu uses the
                        29-function numbering of the Oct-2016 report: official F<fid> ->
                        opfunu F<fid-1> for fid >= 3), constructed with the official data files
                        of F<fid>, so that only formula differences remain.
  [tables]  hybrid/composition/shrink-rate tables parsed from the official C source.
  [optimum] f(o) - 100*fid for F1-F20 at the stored shift o, and f(o_1) - 100*fid for the
            composition functions at their first optimum; F9 additionally at o + M^{-1} 1.
  [speed]   time for one 30 x D batch.
Exit status 1 if the vectorised code and the C port differ by more than 1e-12 (relative) or
if any optimum check (except the documented F9 case) is off by more than 1e-8.
"""
import argparse
import hashlib
import json
import os
import sys
import time
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)
warnings.filterwarnings("ignore", category=UserWarning)  # opfunu's pkg_resources warning

from fedo import cec2017 as C                   # noqa: E402
from cec2017_c_port import CEC17                # noqa: E402


def rel_diff(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    den = np.maximum(np.maximum(np.abs(a), np.abs(b)), 1e-300)
    return float(np.max(np.abs(a - b) / den))


def check_data(official_dir=None):
    man_path = os.path.join(HERE, "data", "cec2017_official", "input_data_manifest.json")
    man = json.load(open(man_path))["files"]
    files = sorted(os.listdir(C.DATA_DIR))
    bad = []
    for f, info in man.items():
        p = os.path.join(C.DATA_DIR, f)
        if not os.path.exists(p):
            bad.append((f, "missing"))
            continue
        txt = open(p).read()
        arr = np.array(txt.split(), dtype=np.int64 if f.startswith("shuffle") else np.float64)
        key = "sha256_parsed_" + str(arr.dtype)
        lines = [ln for ln in txt.splitlines() if ln.strip()]
        if (hashlib.sha256(np.ascontiguousarray(arr).tobytes()).hexdigest() != info[key]
                or arr.size != info["n_tokens"] or len(lines) != info["n_lines"]
                or sorted(set(len(ln.split()) for ln in lines)) != info["fields_per_line"]):
            bad.append((f, "content differs"))
    extra = sorted(set(files) - set(man))
    print(f"[data] {len(man)} official files; opfunu dir {C.DATA_DIR}")
    print(f"[data] manifest check: {len(man) - len(bad)}/{len(man)} identical (parsed numbers, line layout); "
          f"mismatches={bad}; extra files in opfunu dir={extra}")
    max_abs = None
    if official_dir:
        max_abs = 0.0
        for f in man:
            a = np.array(open(os.path.join(official_dir, f)).read().split(), float)
            b = np.array(open(os.path.join(C.DATA_DIR, f)).read().split(), float)
            max_abs = max(max_abs, float(np.max(np.abs(a - b))) if a.shape == b.shape else np.inf)
        print(f"[data] direct comparison with {official_dir}: max |official - opfunu| = {max_abs}")
    return {"n_files": len(man), "mismatches": bad, "extra": extra, "direct_max_abs": max_abs}


def check_tables_against_c_source():
    """Parse the official C file and compare hybrid proportions/sub-functions, composition
    delta/bias/components/lambdas, shrink rates and the dispatcher with fedo/cec2017.py."""
    import re
    with open(os.path.join(HERE, "data", "cec2017_official", "cec17_test_func.cpp"), encoding="latin-1") as fh:
        src = fh.read()

    def body(name):
        i = src.index("void " + name + " (double *x")
        return src[i:src.index("\n}", i)]
    cmap = {"ellips_func": "ellips", "bent_cigar_func": "bent_cigar", "discus_func": "discus",
            "zakharov_func": "zakharov", "levy_func": "levy", "rosenbrock_func": "rosenbrock",
            "rastrigin_func": "rastrigin", "ackley_func": "ackley", "weierstrass_func": "weierstrass",
            "griewank_func": "griewank", "schwefel_func": "schwefel", "katsuura_func": "katsuura",
            "grie_rosen_func": "grie_rosen", "escaffer6_func": "escaffer6", "happycat_func": "happycat",
            "hgbat_func": "hgbat", "schaffer_F7_func": "schaffer_f7", "bi_rastrigin_func": "bi_rastrigin",
            "step_rastrigin_func": "step_rastrigin"}
    bad = []
    for k in range(1, 11):
        b = body(f"hf{k:02d}")
        gp = tuple(float(v) for v in re.search(r"Gp\[\d\]=\{([^}]*)\}", b).group(1).split(","))
        fn = tuple(cmap[m] for m in re.findall(r"\n\s*(\w+_func)\(&y\[G\[i\]\]", b))
        if (gp, fn) != C.HYBRID[10 + k]:
            bad.append(f"hf{k:02d}")
    for k in range(1, 9):
        b = body(f"cf{k:02d}")
        delta = tuple(int(v) for v in re.search(r"delta\[\d\] = \{([^}]*)\}", b).group(1).split(","))
        bias = tuple(int(v) for v in re.search(r"bias\[\d\] = \{([^}]*)\}", b).group(1).split(","))
        comps = []
        for blk in re.split(r"\n\s*i=\d;", b)[1:]:
            f = cmap[re.search(r"(\w+_func)\(x,", blk).group(1)]
            m = re.search(r"fit\[i\]=([0-9e+.]+)\*fit\[i\]/([0-9e+.]+);", blk)
            comps.append((f, None if m is None else (float(m.group(1)), float(m.group(2)))))
        md, mb, mc = C.COMPOSITION[20 + k]
        mc = [(n, None if l is None else (float(l[0]), float(l[1]))) for n, l in mc]
        if (delta, bias, comps) != (tuple(md), tuple(mb), mc):
            bad.append(f"cf{k:02d}")
    for k in (9, 10):
        b = body(f"cf{k:02d}")
        got = tuple(10 + int(v) for v in re.findall(r"hf(\d\d)\(x", b))
        delta = tuple(int(v) for v in re.search(r"delta\[\d\] = \{([^}]*)\}", b).group(1).split(","))
        bias = tuple(int(v) for v in re.search(r"bias\[\d\] = \{([^}]*)\}", b).group(1).split(","))
        d, bb, comps = C.COMPOSITION[20 + k]
        if got != tuple(n[1] for n, _ in comps) or delta != tuple(d) or bias != tuple(bb):
            bad.append(f"cf{k:02d}")
    for cname, mine in cmap.items():
        m = re.search(r"sr_func \(x, z, nx, Os, Mr, ?([0-9./]+), s_flag, r_flag\)", body(cname))
        if m and mine in C.RATE and C.RATE[mine] != eval(m.group(1)):
            bad.append(f"rate {cname}")
    sw = re.findall(r"case (\d+):\s*\n\s*(\w+)\(&x\[i\*nx\],&f\[i\],nx,OShift,M,(?:SS,)?1(?:,1)?\);"
                    r"\s*\n\s*f\[i\]\+=([0-9.]+);", src)
    cases = {int(c): (cmap.get(fn, fn), float(b)) for c, fn, b in sw}
    if sorted(cases) != list(C.FIDS):
        bad.append("dispatcher cases")
    for fid, (fn, b) in cases.items():
        if b != 100.0 * fid or (fid <= 10 and fid != 8 and C._SIMPLE[fid] != fn):
            bad.append(f"case {fid}")
    print(f"[tables] hybrid/composition/shrink-rate/dispatcher tables vs parsed C source: "
          f"{'all match' if not bad else 'MISMATCH ' + str(bad)} (F8 = step_rastrigin_func, whose rounding "
          f"loop is dead code -> rastrigin kernel)")
    return bad


def opfunu_literal(fid, D):
    import opfunu
    cls = getattr(opfunu.cec_based.cec2017, f"F{fid}2017", None)
    return None if cls is None else cls(ndim=D)


def opfunu_matched(fid, D):
    import opfunu
    mod = opfunu.cec_based.cec2017
    if fid == 1:
        return mod.F12017(ndim=D)
    cls = getattr(mod, f"F{fid - 1}2017")
    if fid <= 10:
        return cls(ndim=D, f_shift=f"shift_data_{fid}", f_matrix=f"M_{fid}_D", f_bias=100.0 * fid)
    if fid <= 20:
        return cls(ndim=D, f_shift=f"shift_data_{fid}", f_matrix=f"M_{fid}_D",
                   f_shuffle=f"shuffle_data_{fid}_D", f_bias=100.0 * fid)
    return cls(ndim=D)  # opfunu F20..F29 already load shift_data_21..30 / M_21..30


def opfunu_eval(obj, X):
    return np.array([obj.evaluate(x) for x in X])


def check_opfunu_basic(rng):
    """Basic functions on identical post-sr inputs z: opfunu operator vs fedo kernels."""
    from opfunu.utils import operator as op
    pairs = {  # fedo kernel : (opfunu callable, half-width of the z sample)
        "ellips": (op.elliptic_func, 5), "bent_cigar": (op.bent_cigar_func, 5),
        "discus": (op.discus_func, 5), "zakharov": (op.zakharov_func, 5),
        "levy": (lambda z: op.levy_func(z, shift=0.0), 5),
        "rosenbrock": (lambda z: op.rosenbrock_func(z, shift=1.0), 5),
        "rastrigin": (op.rastrigin_func, 5), "ackley": (op.ackley_func, 5),
        "weierstrass": (op.weierstrass_norm_func, 0.5), "griewank": (op.griewank_func, 600),
        "schwefel": (op.modified_schwefel_func, 1000), "katsuura": (op.katsuura_func, 5),
        "grie_rosen": (op.grie_rosen_cec_func, 5), "escaffer6": (op.expanded_schaffer_f6_func, 5),
        "happycat": (lambda z: op.happy_cat_func(z, shift=-1.0), 5),
        "hgbat": (lambda z: op.hgbat_func(z, shift=-1.0), 5),
        "schaffer_f7": (op.schaffer_f7_func, 100),
    }
    res = {}
    print("\n[opfunu-basic] basic functions at identical z (200 points, D=10), max relative difference:")
    for name, (g, a) in pairs.items():
        Z = rng.uniform(-a, a, (200, 10))
        mine = C.k_schaffer_f7(Z) if name == "schaffer_f7" else C.KERNEL[name](Z)
        theirs = np.array([g(z.copy()) for z in Z])
        res[name] = rel_diff(mine, theirs)
        print(f"   {name:12s} {res[name]:.2e}")
    return res


def check_f5_scale_only(D, rng):
    """Official F5(x) equals opfunu's Rastrigin class (given F5's data) evaluated at
    o + (5.12/100)(x - o): the missing shrink rate is the only difference."""
    om = opfunu_matched(5, D)
    o, _, _ = C.load_data(5, D)
    X = rng.uniform(-100, 100, (50, D))
    mine = C.get_problem(5, D).f(X)
    theirs = opfunu_eval(om, o + (5.12 / 100.0) * (X - o))
    return rel_diff(mine, theirs)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--points", type=int, default=50)
    ap.add_argument("--dims", default="10,30,50,100")
    ap.add_argument("--official-dir", default=None)
    ap.add_argument("--json", default=None)
    ap.add_argument("--no-opfunu", action="store_true")
    args = ap.parse_args()
    dims = [int(d) for d in args.dims.split(",")]
    out = {"data": check_data(args.official_dir), "rows": [], "speed": {}}
    fail = []
    out["tables_mismatch"] = check_tables_against_c_source()
    if out["tables_mismatch"]:
        fail.append(f"tables differ from C source: {out['tables_mismatch']}")
    if out["data"]["mismatches"]:
        fail.append(f"data mismatches: {out['data']['mismatches']}")
    if not args.no_opfunu:
        out["opfunu_basic"] = check_opfunu_basic(np.random.default_rng(99))
        out["opfunu_F4_at_rescaled_x_vs_F5"] = {D: check_f5_scale_only(D, np.random.default_rng(D)) for D in dims}
        print("[opfunu-basic] official F5(x) vs opfunu F42017[F5 data](o + 0.0512 (x - o)): max rel diff "
              + ", ".join(f"D={D}: {v:.2e}" for D, v in out["opfunu_F4_at_rescaled_x_vs_F5"].items()))
    for D in dims:
        rng = np.random.default_rng(2017 + D)
        X = rng.uniform(-100.0, 100.0, (args.points, D))
        print(f"\n=== D = {D}  ({args.points} uniform points in [-100,100]^D, seed {2017 + D}) ===")
        print(f"{'F':>4} {'C-port relF':>12} {'C-port relErr':>13} {'opfunu lit relF':>15} "
              f"{'opfunu match relErr':>19} {'f(o)-f*':>11} {'f(o)-f* Cport':>13}")
        for fid in C.FIDS:
            p = C.get_problem(fid, D)
            fv = p.f(X)
            ref = CEC17(C.DATA_DIR, fid, D)
            fr = np.array([ref(x) for x in X])
            r_cport = rel_diff(fv, fr)
            r_cport_err = rel_diff(fv - p.f_opt, fr - p.f_opt)
            if not (r_cport <= 1e-12) or not np.all(np.isfinite(fv)):
                fail.append(f"C-port mismatch F{fid} D{D}: {r_cport}")
            # optimum
            o, M, _ = C.load_data(fid, D)
            xo = (o if fid <= 20 else o[0])[None, :]
            e_opt = float(p.f(xo)[0] - p.f_opt)
            e_opt_ref = float(ref(xo[0]) - p.f_opt)
            row = {"fid": fid, "D": D, "cport_rel_f": r_cport, "cport_rel_err": r_cport_err,
                   "f_o_minus_fopt": e_opt, "f_o_minus_fopt_cport": e_opt_ref}
            if fid == 9:
                xs = o + np.linalg.solve(M, np.ones(D))  # z = M(x - o) = 1  ->  w = 1
                row["F9_x_star_in_bounds"] = bool(np.all(np.abs(xs) <= 100))
                row["F9_f_at_o_plus_Minv1_minus_fopt"] = float(p.f(xs[None])[0] - p.f_opt)
            elif abs(e_opt) > 1e-8:
                fail.append(f"optimum F{fid} D{D}: {e_opt}")
            lit = mat = None
            if not args.no_opfunu:
                with np.errstate(all="ignore"):
                    ol = opfunu_literal(fid, D)
                    if ol is not None:
                        fl = opfunu_eval(ol, X)
                        lit = rel_diff(fv, fl) if np.all(np.isfinite(fl)) else "NaN-in-opfunu"
                    om = opfunu_matched(fid, D)
                    fo = opfunu_eval(om, X)
                mat = rel_diff(fv - p.f_opt, fo - om.f_bias) if np.all(np.isfinite(fo)) else "NaN-in-opfunu"
                row["opfunu_matched_class"] = type(om).__name__
            row["opfunu_literal_rel_f"] = lit
            row["opfunu_matched_rel_err"] = mat
            out["rows"].append(row)
            fmt = lambda v: "n/a" if v is None else (v if isinstance(v, str) else f"{v:.2e}")
            print(f"{fid:>4} {r_cport:12.2e} {r_cport_err:13.2e} {fmt(lit):>15} {fmt(mat):>19} "
                  f"{e_opt:11.3e} {e_opt_ref:13.3e}")
            if fid == 9:
                print(f"     F9: x* = o + M^-1 1 in bounds: {row['F9_x_star_in_bounds']}, "
                      f"f(x*) - 900 = {row['F9_f_at_o_plus_Minv1_minus_fopt']:.3e}")
        # speed: one 30 x D batch, best of several repeats, per function
        Xb = rng.uniform(-100.0, 100.0, (30, D))
        times = {}
        for fid in C.FIDS:
            f = C.make_function(fid, D)
            f(Xb)
            reps = 200
            t0 = time.perf_counter()
            for _ in range(reps):
                f(Xb)
            times[fid] = (time.perf_counter() - t0) / reps
        tv = np.array(list(times.values()))
        out["speed"][D] = {"per_call_s": times, "mean_s": float(tv.mean()), "max_s": float(tv.max()),
                           "argmax_fid": int(list(times)[int(tv.argmax())])}
        print(f"[speed] D={D}: one 30x{D} batch: mean {tv.mean() * 1e3:.3f} ms over 29 functions, "
              f"max {tv.max() * 1e3:.3f} ms (F{out['speed'][D]['argmax_fid']}); "
              f"30,000 FEs = 1000 batches -> mean {tv.mean() * 1e3:.2f} s, max {tv.max() * 1e3:.2f} s")
    # determinism / API
    p = C.get_problem(30, dims[0])
    Xd = np.random.default_rng(5).uniform(-100, 100, (7, dims[0]))
    assert np.array_equal(p.f(Xd), p.f(Xd.copy())), "not deterministic"
    assert p.f(Xd).shape == (7,) and p.lb.shape == (dims[0],) and p.f_opt == 3000.0
    try:
        C.get_problem(2, 10)
        fail.append("F2 should be rejected")
    except ValueError:
        pass
    worst = max(r["cport_rel_f"] for r in out["rows"])
    print(f"\n[summary] max relative difference vectorised vs literal C port over all F/D: {worst:.3e}")
    if args.json:
        with open(args.json, "w") as fh:
            json.dump(out, fh, indent=1, default=float)
        print(f"[summary] results written to {args.json}")
    if fail:
        print("FAIL:\n  " + "\n  ".join(fail))
        sys.exit(1)
    print("[summary] all checks passed")


if __name__ == "__main__":
    main()
