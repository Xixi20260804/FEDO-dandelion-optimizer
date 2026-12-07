"""Read-outs of the revision experiments. Writes
  rev1/results/summary/report_rev.md   (all numbers used in the revised text)
  rev1/results/summary/facts_rev.json  (the same numbers, machine-readable)
usage: python analyse_rev.py [section ...]   sections: fac origin e3 tables apps menus random exact e12 time
Missing records are reported as missing; nothing is imputed.
"""
from __future__ import annotations

import glob
import json
import os
import sys
import warnings

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import revstats as S  # noqa: E402

warnings.filterwarnings("ignore")
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
ST = os.path.join(ROOT, "results")
RV = os.path.join(ROOT, "revision", "results")
OUT = os.path.join(RV, "summary")
os.makedirs(OUT, exist_ok=True)

FIDS = [1] + list(range(3, 31))
DIMS = [10, 30, 50, 100]
NAME = {"fedo_final": "FEDO", "do": "DO", "gwo": "GWO", "woa": "WOA", "hho": "HHO", "coa": "COA", "sboa": "SBOA",
        "bka": "BKA", "rbmo": "RBMO", "cpo": "CPO", "lshade": "L-SHADE", "jso": "jSO", "cmaes": "CMA-ES",
        "mdo": "mDO", "rwdo": "RWDO"}
MAIN = ["fedo_final", "do", "gwo", "woa", "hho", "coa", "sboa", "bka", "rbmo", "cpo"]
EVO = ["fedo_final", "do", "mdo", "rwdo", "lshade", "jso", "cmaes"]


def fr(R, M, H, I):
    return f"fedo_rev:rewrite={R}:mask={M}:htg={H}:ids={I}"


HTG_ONLY = fr(False, False, True, False)
RHI = fr(True, False, True, True)
MHI = fr(False, True, True, True)
DO_R = fr(True, False, False, False)
DO_M = fr(False, True, False, False)
NAME.update({HTG_ONLY: "HTG-only", RHI: "FEDO w/o mask (R+H+I)", MHI: "FEDO w/o rewrite (M+H+I)",
             DO_R: "DO+R", DO_M: "DO+M"})
FB = ["fedo_final", "do", "sboa", "rbmo", "cpo", "lshade", "jso", "cmaes", HTG_ONLY, "mdo", "rwdo"]
APP_OLD = ["fedo_final", "do", "gwo", "woa", "hho", "coa", "sboa", "bka", "rbmo", "cpo"]
APP_NEW = ["lshade", "jso", "cmaes", HTG_ONLY]
DPS_NAMED = ["DPS-1", "DPS-2", "DPS-3", "DPS-4"]
VGPM_NAMED = ["VGPM-1", "VGPM-2", "VGPM-3", "VGPM-4"]

L = []        # report lines
F = {}        # facts


def p(s=""):
    L.append(s)


def tag(spec):
    return spec.replace(":", "_").replace("=", "-")


def nm(spec):
    return NAME.get(spec, spec)


_C = {}


def npz(path):
    if path not in _C:
        if not os.path.exists(path):
            raise FileNotFoundError(path)
        d = np.load(path)
        _C[path] = {k: d[k] for k in d.files}
    return _C[path]


def _sorted(d):
    o = np.argsort(d["runs"])
    return d["errors"][o], d["seeds"][o], d["runs"][o], d["seconds"][o]


# ------------------------------------------------------------------ CEC2017 access
def fac_path(R, M, H, I, f, D):
    if R == M:
        if R and H and I:
            return os.path.join(ST, "cec2017", "fedo_final", f"F{f}_D{D}.npz")
        if not R and not H and not I:
            return os.path.join(ST, "cec2017", "do", f"F{f}_D{D}.npz")
        return os.path.join(ST, "ablation", f"fedo_final_prk-{R}_htg-{H}_ids-{I}", f"F{f}_D{D}.npz")
    return os.path.join(RV, "E1", tag(fr(R, M, H, I)), f"F{f}_D{D}.npz")


def spec_bits(spec):
    if spec == "fedo_final":
        return (True, True, True, True)
    if spec == "do":
        return (False, False, False, False)
    if spec.startswith("fedo_rev"):
        kv = dict(x.split("=") for x in spec.split(":")[1:])
        return tuple(kv[k] == "True" for k in ("rewrite", "mask", "htg", "ids"))
    return None


def cec30(spec, f, D):
    """Errors (floored), seeds, seconds of the 30 runs at 30,000 FEs."""
    b = spec_bits(spec)
    path = fac_path(*b, f, D) if b is not None else os.path.join(ST, "cec2017", spec, f"F{f}_D{D}.npz")
    e, s, r, t = _sorted(npz(path))
    return S.floor(e), s, t


def cecfb(spec, f, D):
    """Full budget (10,000 D FEs), 30 runs: stored runs 1-10 + E5 runs 11-30, or E5 runs 1-30."""
    parts = []
    p_old = os.path.join(ST, "fullbudget", spec, f"F{f}_D{D}.npz")
    if os.path.exists(p_old):
        parts.append(npz(p_old))
    parts.append(npz(os.path.join(RV, "E5", tag(spec), f"F{f}_D{D}.npz")))
    e = np.concatenate([x["errors"] for x in parts]); s = np.concatenate([x["seeds"] for x in parts])
    r = np.concatenate([x["runs"] for x in parts]); t = np.concatenate([x["seconds"] for x in parts])
    o = np.argsort(r)
    if not np.array_equal(r[o], np.arange(1, 31)):
        raise ValueError(f"full budget runs incomplete for {spec} F{f} D{D}: {r[o]}")
    return S.floor(e[o]), s[o], t[o]


def mean_mat(getter, specs, dims=DIMS):
    """(len(dims), 29, k) mean errors."""
    return np.array([[[getter(s, f, D)[0].mean() for s in specs] for f in FIDS] for D in dims])


# ------------------------------------------------------------------ comparison table (E11)
def compare_table(title, specs, getter, key, dims=DIMS):
    """Friedman ranks + FEDO vs each competitor: over-function Wilcoxon (Holm) and per-function W/T/L."""
    p(f"### {title}")
    M = mean_mat(getter, specs, dims)
    res = dict(specs=[nm(s) for s in specs], dims={})
    comp = specs[1:]
    pooled_rows = []
    A_all = np.zeros((len(comp), len(FIDS), len(dims)))      # per-function A12 (FEDO better), for pooled CIs
    for di, D in enumerate(dims):
        fr_ = S.friedman(M[di])
        pooled_rows.append(fr_["ranks"])
        logm = np.log10(M[di])
        pv, rows = [], []
        for j, c in enumerate(comp, start=1):
            pval, nb, nw, md = S.over_functions(logm[:, 0], logm[:, j])
            pv.append(pval)
            wtl_rs, wtl_sr = {"+": 0, "=": 0, "-": 0}, {"+": 0, "=": 0, "-": 0}
            for fi, f in enumerate(FIDS):
                x, sx, _ = getter(specs[0], f, D)
                y, sy, _ = getter(c, f, D)
                wtl_rs[S.ranksum_sign(x, y)[0]] += 1
                A_all[j - 1, fi, di] = S.a12(x, y)
                if wtl_sr is not None and np.array_equal(sx, sy):
                    wtl_sr[S.signedrank_sign(x, y)[0]] += 1
                else:
                    wtl_sr = None
            Aj = A_all[j - 1, :, di]
            a_est = S.cluster_boot(lambda idx: Aj[idx].mean(), len(FIDS), B=2000, seed=7 + di * 100 + j)
            dlog = logm[:, 0] - logm[:, j]
            ld_est = S.cluster_boot(lambda idx: float(np.median(dlog[idx])), len(FIDS), B=2000, seed=11 + di * 100 + j)
            rows.append(dict(comp=nm(c), p=pval, better=nb, worse=nw, median_log_diff=md, wtl_ranksum=wtl_rs,
                             wtl_signedrank=wtl_sr, a12=a_est, median_log_diff_ci=ld_est))
        ph = S.holm(pv)
        for r_, h in zip(rows, ph):
            r_["p_holm"] = float(h)
        res["dims"][D] = dict(mean_ranks=fr_["mean_ranks"].tolist(), chi2=fr_["chi2"], p=fr_["p"], cd=fr_["cd"],
                              rows=rows)
    allr = np.vstack(pooled_rows)
    res["pooled_mean_ranks"] = allr.mean(axis=0).tolist()
    # pooled effect size: mean A12 over all function-dimension cells, CI by resampling functions (all four
    # dimensions of a function together)
    res["pooled_a12"] = {}
    for j, c in enumerate(comp):
        Aj = A_all[j]
        res["pooled_a12"][nm(c)] = S.cluster_boot(lambda idx: Aj[idx].mean(), len(FIDS), B=2000, seed=500 + j)
    # report
    p("| Algorithm | " + " | ".join(f"D={D}" for D in dims) + " | Pooled |")
    p("|---|" + "---|" * (len(dims) + 1))
    for j, s in enumerate(specs):
        p(f"| {nm(s)} | " + " | ".join(f"{res['dims'][D]['mean_ranks'][j]:.2f}" for D in dims)
          + f" | {res['pooled_mean_ranks'][j]:.2f} |")
    p("")
    p("Friedman: " + "; ".join(f"D={D} chi2={res['dims'][D]['chi2']:.1f}, p={S.fmt_p(res['dims'][D]['p'])}, "
                               f"CD={res['dims'][D]['cd']:.2f}" for D in dims))
    p("")
    p("FEDO vs competitor: Wilcoxon signed-rank over the 29 functions on log10 mean errors (Holm within the "
      "table and dimension); functions FEDO better:worse; per-function W/T/L by rank-sum (RS) and signed-rank "
      "(SR); mean A12 over functions (FEDO better > 0.5) [95% CI, bootstrap over functions].")
    p("")
    p("| Competitor | " + " | ".join(f"D={D}" for D in dims) + " | Pooled A12 |")
    p("|---|" + "---|" * (len(dims) + 1))
    for j, c in enumerate(comp):
        cells = []
        for D in dims:
            r_ = res["dims"][D]["rows"][j]
            rs, sr = r_["wtl_ranksum"], r_["wtl_signedrank"]
            srs = f"{sr['+']}/{sr['=']}/{sr['-']}" if sr else "n/a"
            a = r_["a12"]
            cells.append(f"p_H={S.fmt_p(r_['p_holm'])} ({r_['better']}:{r_['worse']}); "
                         f"RS {rs['+']}/{rs['=']}/{rs['-']}; SR {srs}; A12 {a[0]:.2f} [{a[1]:.2f}, {a[2]:.2f}]")
        pa = res["pooled_a12"][nm(c)]
        p(f"| {nm(c)} | " + " | ".join(cells) + f" | {pa[0]:.2f} [{pa[1]:.2f}, {pa[2]:.2f}] |")
    p("")
    F[key] = res
    return res


# ------------------------------------------------------------------ section: 2^4 factorial (E1)
def sec_factorial():
    p("## E1. PRK split: 2^4 factorial over rewrite (R), mask (M), HTG (H), IDS (I), CEC2017, 30,000 FEs, 30 runs")
    combos = [(R, M, H, I) for R in (False, True) for M in (False, True) for H in (False, True) for I in (False, True)]
    specs = [fr(*c) for c in combos]
    lab = ["".join("RMHI"[i] if c[i] else "-" for i in range(4)) for c in combos]
    get = lambda s, f, D: cec30(s, f, D)  # noqa: E731
    M = mean_mat(get, specs)  # (4, 29, 16)
    ranks = np.array([[stats.rankdata(M[di, fi]) for fi in range(29)] for di in range(4)])  # (4, 29, 16)
    out = dict(labels=lab, dims={})
    p("Friedman mean ranks of the 16 variants (1 = best). '-' marks a component switched off.")
    p("")
    p("| Variant | " + " | ".join(f"D={D}" for D in DIMS) + " | Pooled |")
    p("|---|" + "---|" * 5)
    pooled = ranks.reshape(-1, 16).mean(axis=0)
    for j in np.argsort(pooled):
        p(f"| {lab[j]} | " + " | ".join(f"{ranks[di, :, j].mean():.2f}" for di in range(4)) + f" | {pooled[j]:.2f} |")
    p("")
    cb = np.array(combos)

    def effect(rk, a):  # mean rank with factor a on minus off
        return rk[:, cb[:, a]].mean() - rk[:, ~cb[:, a]].mean()

    def inter(rk, a, b):  # half difference of the effect of a between b on and off
        on = rk[:, cb[:, b] & cb[:, a]].mean() - rk[:, cb[:, b] & ~cb[:, a]].mean()
        off = rk[:, ~cb[:, b] & cb[:, a]].mean() - rk[:, ~cb[:, b] & ~cb[:, a]].mean()
        return 0.5 * (on - off)

    names = "RMHI"
    p("Main effects and two-factor interactions in rank units (negative = the factor lowers the mean rank, i.e. "
      "helps); pooled CI: bootstrap over functions (all four dimensions of a function kept together).")
    p("")
    p("| Term | " + " | ".join(f"D={D}" for D in DIMS) + " | Pooled [95% CI] |")
    p("|---|" + "---|" * 5)
    terms = [(a,) for a in range(4)] + [(a, b) for a in range(4) for b in range(a + 1, 4)]
    out["effects"] = {}
    for t in terms:
        fn = (lambda rk, t=t: effect(rk, t[0])) if len(t) == 1 else (lambda rk, t=t: inter(rk, t[0], t[1]))
        per = [fn(ranks[di]) for di in range(4)]
        est, lo, hi = S.cluster_boot(lambda idx, fn=fn: fn(ranks[:, idx].reshape(-1, 16)), 29)
        name = "x".join(names[i] for i in t)
        out["effects"][name] = dict(per_dim=per, pooled=est, ci=[lo, hi])
        p(f"| {name} | " + " | ".join(f"{v:+.2f}" for v in per) + f" | {est:+.2f} [{lo:+.2f}, {hi:+.2f}] |")
    p("")
    # targeted comparisons
    p("Targeted comparisons (first vs second): Wilcoxon over functions on log10 mean errors per dimension "
      "(functions better:worse) and per-function signed-rank W/T/L; pooled mean-rank difference within the "
      "16-variant ranking with bootstrap CI over functions.")
    p("")
    pairs = [("fedo_final", RHI), ("fedo_final", MHI), ("fedo_final", HTG_ONLY), (DO_R, "do"), (DO_M, "do"),
             (RHI, HTG_ONLY), (MHI, HTG_ONLY)]
    idx = {s: specs.index(fr(*spec_bits(s))) for s in set(sum(pairs, ()))}
    out["pairs"] = {}
    p("| Comparison | " + " | ".join(f"D={D}" for D in DIMS) + " | Rank diff pooled [CI] |")
    p("|---|" + "---|" * 5)
    for a, b in pairs:
        ia, ib = idx[a], idx[b]
        cells, rec = [], {}
        for di, D in enumerate(DIMS):
            la, lb = np.log10(M[di, :, ia]), np.log10(M[di, :, ib])
            pv, nb, nw, md = S.over_functions(la, lb)
            w = {"+": 0, "=": 0, "-": 0}
            for f in FIDS:
                x, _, _ = cec30(a, f, D); y, _, _ = cec30(b, f, D)
                w[S.signedrank_sign(x, y)[0]] += 1
            rec[D] = dict(p=pv, better=nb, worse=nw, wtl=w)
            cells.append(f"p={S.fmt_p(pv)} ({nb}:{nw}); {w['+']}/{w['=']}/{w['-']}")
        est, lo, hi = S.cluster_boot(lambda ii: (ranks[:, ii, ia] - ranks[:, ii, ib]).mean(), 29)
        rec["rank_diff"] = [est, lo, hi]
        out["pairs"][f"{nm(a)} vs {nm(b)}"] = rec
        p(f"| {nm(a)} vs {nm(b)} | " + " | ".join(cells) + f" | {est:+.2f} [{lo:+.2f}, {hi:+.2f}] |")
    p("")
    F["factorial"] = out
    return ranks, specs


# ------------------------------------------------------------------ section: origin tests (E2)
SHIFT_FUNCS = ["sphere", "ellipsoid", "rastrigin", "ackley"]
SWARM13 = ["fedo_final", "do", "gwo", "woa", "hho", "coa", "sboa", "bka", "rbmo", "cpo", "lshade", "jso", "cmaes"]
VARS5 = [DO_R, DO_M, RHI, MHI, HTG_ONLY]


def init_error(kind, r, D=30, n=30, draws=400, seed=1):
    """Median over draws of the best of n uniform points in [-100,100]^D (fixed box, optimum at r s)."""
    import revprob
    f, _ = revprob._rot_funcs(kind, D, lambda s_: r * s_)
    rng = np.random.default_rng(seed)
    X = rng.uniform(-100, 100, (draws, n, D))
    v = f(X.reshape(-1, D)).reshape(draws, n).min(axis=1)
    return float(np.median(v))


def sec_origin():
    p("## E2. Origin tests (D = 30, 20 runs, 30,000 FEs)")
    radii = [0, 20, 40, 60, 80]
    med = {}  # errors below 1e-8 count as 1e-8, as in Table 2
    for a in SWARM13:
        d = npz(os.path.join(ST, "diag_shift", f"{a}_D30.npz"))
        med[a] = np.median(np.maximum(d["errors"], S.FLOOR), axis=2)  # (4, 5)
    for v in VARS5:
        med[v] = np.array([[np.median(np.maximum(npz(os.path.join(RV, "E2a", tag(v), f"{k}_r{r}_D30.npz"))["errors"],
                                                 S.FLOOR)) for r in radii] for k in SHIFT_FUNCS])
    # co-translated
    ct_r = [0, 20, 80, 500]
    medc, errc = {}, {}
    for a in SWARM13 + VARS5:
        E = np.array([[_sorted(npz(os.path.join(RV, "E2b", tag(a), f"{k}_ct{r}_D30.npz")))[0] for r in ct_r]
                      for k in SHIFT_FUNCS])  # (4, 4, 20)
        errc[a] = E
        medc[a] = np.median(np.maximum(E, S.FLOOR), axis=2)

    def idx_fixed(m):  # Table 2 index: mean over functions of log10(max_{r>0} median / median at r = 0)
        return float(np.mean([np.log10(m[k, 1:].max()) - np.log10(m[k, 0]) for k in range(4)]))

    def idx_sym(m):
        return float(np.mean([np.max(np.abs(np.log10(m[k, 1:]) - np.log10(m[k, 0]))) for k in range(4)]))

    e0 = np.array([init_error(k, 0) for k in SHIFT_FUNCS])

    def idx_norm(m):
        return float(np.mean([(np.log10(m[k, 1:].max()) - np.log10(m[k, 0])) / (np.log10(e0[k]) - np.log10(m[k, 0]))
                              for k in range(4)]))

    rows = []
    for a in SWARM13 + VARS5:
        rows.append(dict(alg=nm(a), fixed=idx_fixed(med[a]), sym=idx_sym(med[a]), norm=idx_norm(med[a]),
                         cotrans=idx_fixed(medc[a]), acc0=float(np.mean(np.log10(med[a][:, 0])))))
    p("Index of Table 2 (orders of magnitude lost, mean over the four functions) in four versions: fixed box "
      "(as submitted, r = 0..80); symmetric (largest |change| either way); normalised (share of the log-error "
      "decrease from a random initial population that is lost); co-translated (box, optimum and initial "
      "population moved together, r = 0, 20, 80, 500). acc0 = mean log10 median error at r = 0.")
    p("")
    p("| Algorithm | fixed | symmetric | normalised | co-translated | acc0 |")
    p("|---|---|---|---|---|---|")
    for r_ in rows:
        p(f"| {r_['alg']} | {r_['fixed']:.2f} | {r_['sym']:.2f} | {r_['norm']:.2f} | {r_['cotrans']:.2f} | "
          f"{r_['acc0']:.2f} |")
    p("")
    base = rows[:13]
    rho = {}
    for k in ("sym", "norm", "cotrans"):
        rho[k] = stats.spearmanr([r_["fixed"] for r_ in base], [r_[k] for r_ in base])
    racc = stats.spearmanr([r_["fixed"] for r_ in base], [r_["acc0"] for r_ in base])
    rnacc = stats.spearmanr([r_["norm"] for r_ in base], [r_["acc0"] for r_ in base])
    p("Spearman correlations over the 13 algorithms of Table 2: fixed vs symmetric "
      f"rho={rho['sym'].statistic:.2f} (p={S.fmt_p(rho['sym'].pvalue)}), fixed vs normalised "
      f"rho={rho['norm'].statistic:.2f} (p={S.fmt_p(rho['norm'].pvalue)}), fixed vs co-translated "
      f"rho={rho['cotrans'].statistic:.2f} (p={S.fmt_p(rho['cotrans'].pvalue)}); index vs accuracy at r = 0: "
      f"fixed rho={racc.statistic:.2f} (p={S.fmt_p(racc.pvalue)}), normalised rho={rnacc.statistic:.2f} "
      f"(p={S.fmt_p(rnacc.pvalue)}). Initial errors used for the normalisation (best of 30 uniform points, median): "
      + ", ".join(f"{k} {v:.3g}" for k, v in zip(SHIFT_FUNCS, e0)))
    p("")
    # FEDO agreement in the co-translated test
    E = errc["fedo_final"]
    agree = {}
    for ri, r in enumerate(ct_r[1:], start=1):
        rel = np.abs(E[:, ri] - E[:, 0]) / np.maximum(np.abs(E[:, 0]), 1e-300)
        agree[r] = dict(identical=int((E[:, ri] == E[:, 0]).sum()), within_1e6=int((rel <= 1e-6).sum()),
                        within_1e3=int((rel <= 1e-3).sum()), max_rel=float(rel.max()),
                        median_abs_log_ratio=float(np.median(np.abs(np.log10(np.maximum(E[:, ri], 1e-300))
                                                                    - np.log10(np.maximum(E[:, 0], 1e-300))))),
                        n=int(E[:, ri].size))
    p("FEDO, co-translated test, final errors at r > 0 against the same seeds at r = 0 (80 runs = 4 functions x "
      "20): " + "; ".join(f"r={r}: identical {a['identical']}/{a['n']}, within 1e-6 relative {a['within_1e6']}/"
                          f"{a['n']}, within 1e-3 {a['within_1e3']}/{a['n']}, largest relative difference "
                          f"{a['max_rel']:.2e}, median |log10 ratio| {a['median_abs_log_ratio']:.3f}"
                          for r, a in agree.items()))
    p("")
    p("Median final errors, co-translated test (rows: function; columns: r = 0, 20, 80, 500):")
    p("")
    p("| Algorithm | " + " | ".join(SHIFT_FUNCS) + " |")
    p("|---|" + "---|" * 4)
    for a in SWARM13 + VARS5:
        p(f"| {nm(a)} | " + " | ".join("; ".join(f"{v:.1e}" for v in medc[a][k]) for k in range(4)) + " |")
    p("")
    p("Median final errors, fixed-box test for the five variants (r = 0, 20, 40, 60, 80):")
    p("")
    p("| Variant | " + " | ".join(SHIFT_FUNCS) + " |")
    p("|---|" + "---|" * 4)
    for a in ["fedo_final", "do"] + VARS5:
        p(f"| {nm(a)} | " + " | ".join("; ".join(f"{v:.1e}" for v in med[a][k]) for k in range(4)) + " |")
    p("")
    F["origin"] = dict(rows=rows, spearman={k: [float(v.statistic), float(v.pvalue)] for k, v in rho.items()},
                       index_vs_acc=[float(racc.statistic), float(racc.pvalue)],
                       norm_vs_acc=[float(rnacc.statistic), float(rnacc.pvalue)], fedo_cotrans_agreement=agree,
                       init_error=e0.tolist())


# ------------------------------------------------------------------ section: FEDO vs HTG-only (E3)
def app_J(alg, inst, seeded=False):
    """J of the 30 runs (sorted by run), seeds, seconds; stored or new records."""
    if alg in APP_OLD:
        sub = "apps_seeded" if seeded else "apps"
        d = npz(os.path.join(ST, sub, alg, f"F{inst}_D0.npz"))
    else:
        d = npz(os.path.join(RV, "E4b" if seeded else "E4a", tag(alg), f"{inst}.npz"))
    e, s, r, t = _sorted(d)
    return -e, s, t


def sec_e3():
    p("## E3. FEDO vs HTG-only: effect sizes")
    out = {}
    for bud, get in (("30k", cec30), ("full", cecfb)):
        A, LR, SR = np.zeros((29, 4)), np.zeros((29, 4)), np.empty((29, 4), object)
        cells = []
        for fi, f in enumerate(FIDS):
            for di, D in enumerate(DIMS):
                x, sx, _ = get("fedo_final", f, D)
                y, sy, _ = get(HTG_ONLY, f, D)
                assert np.array_equal(sx, sy)
                A[fi, di] = S.a12(x, y)
                LR[fi, di] = np.median(np.log10(x) - np.log10(y))
                SR[fi, di] = S.signedrank_sign(x, y)[0]
                a, lo, hi = S.a12_ci(x, y, B=500, seed=fi * 10 + di)
                cells.append(dict(f=f, D=D, a12=a, ci=[lo, hi], med_log_ratio=float(LR[fi, di]), sr=SR[fi, di]))
        a_est = S.cluster_boot(lambda ii: A[ii].mean(), 29)
        lr_est = S.cluster_boot(lambda ii: np.median(LR[ii]), 29)
        cnt = {k: int((SR == k).sum()) for k in "+=-"}
        perdim = {D: dict(a12=float(A[:, di].mean()), wtl={k: int((SR[:, di] == k).sum()) for k in "+=-"},
                          over_functions=S.over_functions(np.log10([get("fedo_final", f, D)[0].mean() for f in FIDS]),
                                                          np.log10([get(HTG_ONLY, f, D)[0].mean() for f in FIDS])))
                  for di, D in enumerate(DIMS)}
        out[bud] = dict(mean_a12=a_est, median_log10_ratio=lr_est, signedrank_wtl=cnt, per_dim=perdim, cells=cells)
        p(f"- {bud}: mean A12 (FEDO better) {a_est[0]:.3f} [95% CI {a_est[1]:.3f}, {a_est[2]:.3f}] over 116 "
          f"function-dimensions; median paired log10 error ratio {lr_est[0]:+.3f} [{lr_est[1]:+.3f}, {lr_est[2]:+.3f}];"
          f" per-cell signed-rank W/T/L {cnt['+']}/{cnt['=']}/{cnt['-']}")
        for D in DIMS:
            pdm = perdim[D]
            of = pdm["over_functions"]
            p(f"  - D={D}: mean A12 {pdm['a12']:.3f}; W/T/L {pdm['wtl']['+']}/{pdm['wtl']['=']}/{pdm['wtl']['-']}; "
              f"over functions p={S.fmt_p(of[0])} ({of[1]}:{of[2]})")
    # applications
    p("- Applications (30 runs, seed-matched): ")
    out["apps"] = {}
    for inst in DPS_NAMED + VGPM_NAMED:
        x, sx, _ = app_J("fedo_final", inst)
        y, sy, _ = app_J(HTG_ONLY, inst)
        paired = np.array_equal(sx, sy)
        # larger J is better: A12 of FEDO better = P(x > y) + 0.5 P(x = y) -> use negatives as errors
        a, lo, hi = S.a12_ci(-x + 10, -y + 10, B=1000)
        md = S.boot_mean_diff(x, y, paired=paired)
        pv = stats.wilcoxon(x, y).pvalue if paired else stats.ranksums(x, y).pvalue
        out["apps"][inst] = dict(a12=[a, lo, hi], mean_diff=md, p=float(pv), paired=paired,
                                 fedo=float(x.mean()), htg=float(y.mean()))
        p(f"  - {inst}: FEDO {x.mean():.4f} vs HTG-only {y.mean():.4f}; A12 {a:.2f} [{lo:.2f}, {hi:.2f}]; "
          f"mean diff {md[0]:+.4f} [{md[1]:+.4f}, {md[2]:+.4f}]; {'signed-rank' if paired else 'rank-sum'} "
          f"p={S.fmt_p(pv)}")
    p("")
    F["e3"] = out


# ------------------------------------------------------------------ section: tables (E11)
def sec_tables():
    p("## E11. Benchmark tables with paired and over-function tests")
    compare_table("Table 6 set (nine swarm competitors), 30,000 FEs", MAIN, cec30, "table6")
    compare_table("Table 9 set (DO variants and evolutionary baselines), 30,000 FEs", EVO, cec30, "table9")
    compare_table("Full budget (10,000 D FEs), 30 runs, eleven algorithms", FB, cecfb, "table_full")
    # runtime at full budget is not controlled; reported separately (E10)


# ------------------------------------------------------------------ exact records
def exact(sub, name):
    path = os.path.join(RV, "exact", sub, name + ".json")
    return json.load(open(path)) if os.path.exists(path) else None


def dps_refs(ex):
    if ex is None:
        return {}
    rules = {k: ex[k]["J"] for k in ("coordinated_greedy", "menu_first_come", "self_selected", "uniform_curriculum")}
    out = dict(best_rule=max(rules.values()), best_rule_name=max(rules, key=rules.get), rules=rules)
    for w in ("menu", "full"):
        m = ex.get("milp_" + w)
        if m:
            # linear_status 2: no plan of the pathway set meets the seat limits (the first MILP is infeasible), so
            # every interval MILP is infeasible too and lb is only the fallback plan (outside the set): not optimal
            infeas = m.get("linear_status") == 2
            out[w] = dict(lb=m["lb"], ub=m["ub"], gap=m["gap"], infeasible=infeas,
                          optimal=(not infeas) and (m["all_optimal"] or m["gap"] <= 1e-5),
                          seconds=m["seconds"], first=m.get("first_plan"))
    out["menu_build_seconds"] = ex.get("menu_build_seconds")
    return out


def vgpm_refs(ex):
    if ex is None:
        return {}
    out = dict(ub_simple=ex["ub_simple"], list_build_seconds=ex.get("list_build_seconds"))
    # The restricted rules penalise a pair outside a list by 1e3, so the assignment first minimises the number of
    # graduates outside their lists: a positive count means that no assignment inside the lists exists, the
    # list-restricted MILP is infeasible, and its lb is only the incumbent (restricted local search) value.
    forced_out = int(ex["rules_restricted"]["best_fit"]["outside_lists"])
    out["forced_outside"] = forced_out
    for t in ("restricted", "unrestricted"):
        rr = ex["rules_" + t]
        out["rules_" + t] = {k: v["J"] for k, v in rr.items()}
        out["outside_" + t] = {k: v.get("outside_lists") for k, v in rr.items()}
        out["ls_" + t] = dict(J=ex["ls_" + t]["J"], seconds=ex["ls_" + t]["seconds"])
        m = ex["milp_" + t]
        infeas = t == "restricted" and forced_out > 0
        ub = min(m["ub"], ex["ub_simple"]) if np.isfinite(m["ub"]) else ex["ub_simple"]
        if infeas:
            ub = np.nan
        out["milp_" + t] = dict(lb=m["lb"], ub=ub, ub_milp=m["ub"], gap=ub - m["lb"], seconds=m["seconds"],
                                infeasible=infeas,
                                optimal=(not infeas) and (bool(m["all_optimal"]) or (np.isfinite(m["gap"]) and m["gap"] <= 1e-5)))
    return out


# ------------------------------------------------------------------ section: applications (E4)
def sec_apps():
    p("## E4. Applications: named instances (30 runs, 30,000 FEs)")
    algs = APP_OLD + APP_NEW
    out = {"cold": {}, "warm": {}}
    for inst in DPS_NAMED + VGPM_NAMED:
        J = {a: app_J(a, inst) for a in algs}
        means = {a: float(J[a][0].mean()) for a in algs}
        order = sorted(algs, key=lambda a: -means[a])
        x, sx, _ = J["fedo_final"]
        pv, rec = [], {}
        for a in algs[1:]:
            y, sy, _ = J[a]
            paired = np.array_equal(sx, sy)
            pv.append(stats.wilcoxon(x, y).pvalue if paired else stats.ranksums(x, y).pvalue)
        ph = S.holm(pv)
        for a, pp, hh in zip(algs[1:], pv, ph):
            rec[nm(a)] = dict(p=float(pp), p_holm=float(hh), diff=float(x.mean() - J[a][0].mean()))
        ex = exact("named", inst)
        refs = dps_refs(ex) if inst.startswith("DPS") else vgpm_refs(ex)
        out["cold"][inst] = dict(mean=means, sd={a: float(J[a][0].std(ddof=1)) for a in algs},
                                 best={a: float(J[a][0].max()) for a in algs}, sec={a: float(J[a][2].mean()) for a in algs},
                                 fedo_rank=order.index("fedo_final") + 1, order=[nm(a) for a in order], tests=rec,
                                 refs=refs)
        p(f"### {inst} (cold start)")
        p("| Algorithm | Mean J | SD | Best | s/run | FEDO vs (Holm p) |")
        p("|---|---|---|---|---|---|")
        for a in order:
            t = rec.get(nm(a))
            p(f"| {nm(a)} | {means[a]:.4f} | {J[a][0].std(ddof=1):.4f} | {J[a][0].max():.4f} | {J[a][2].mean():.2f} | "
              + (f"{t['diff']:+.4f} ({S.fmt_p(t['p_holm'])})" if t else "") + " |")
        if refs:
            if inst.startswith("DPS"):
                p(f"Rules: best {refs['best_rule_name']} {refs['best_rule']:.4f}. " + " ".join(
                    (f"MILP {w}: INFEASIBLE (no plan inside the pathway set meets the seat limits; fallback plan "
                     f"J={refs[w]['lb']:.6f}), {refs[w]['seconds']:.0f} s." if refs[w].get("infeasible") else
                     f"MILP {w}: J={refs[w]['lb']:.6f}, UB={refs[w]['ub']:.6f}, gap={refs[w]['gap']:.1e}, "
                     f"{refs[w]['seconds']:.0f} s{' (optimal)' if refs[w]['optimal'] else ''}.") for w in ("menu", "full")
                    if w in refs))
            else:
                p("Rules (unrestricted): " + ", ".join(f"{k} {v:.4f}" for k, v in refs["rules_unrestricted"].items())
                  + f"; local search unrestricted {refs['ls_unrestricted']['J']:.4f} ({refs['ls_unrestricted']['seconds']:.1f} s),"
                  f" restricted {refs['ls_restricted']['J']:.4f}; MILP unrestricted J={refs['milp_unrestricted']['lb']:.4f} "
                  f"UB={refs['milp_unrestricted']['ub']:.4f}{' (optimal)' if refs['milp_unrestricted']['optimal'] else ''}"
                  f" ({refs['milp_unrestricted']['seconds']:.0f} s), "
                  + (f"restricted MILP INFEASIBLE ({refs['forced_outside']} graduates cannot be placed inside their "
                     f"lists; restricted rules/search keep them outside)" if refs['milp_restricted']['infeasible'] else
                     f"restricted J={refs['milp_restricted']['lb']:.4f} UB={refs['milp_restricted']['ub']:.4f}"
                     f"{' (optimal)' if refs['milp_restricted']['optimal'] else ''} ({refs['milp_restricted']['seconds']:.0f} s)")
                  + f"; outside lists (unrestricted rules): {refs['outside_unrestricted']}; simple UB {refs['ub_simple']:.4f}")
        else:
            p("Exact/rule references: not yet available.")
        p("")
    # warm start
    p("### Warm start (first initial member = hardship-premium placement), VGPM, 30 runs")
    import revprob
    import blocks as BL
    for inst in VGPM_NAMED:
        n, Q, s = BL.VGPM_NAMED[inst]
        pr = revprob.make(BL.vgpm_def(inst + "-seeded", n, Q, s, seeded=True))
        rule = float(-pr.f(np.atleast_2d(pr.meta["instance"].seed_z))[0])
        J = {a: app_J(a, inst, seeded=True) for a in algs}
        x, sx, _ = J["fedo_final"]
        pv = []
        rows = {}
        for a in algs:
            y, sy, t = J[a]
            gain = y - rule
            rows[a] = dict(mean=float(y.mean()), sd=float(y.std(ddof=1)), gain_pct=float(100 * gain.mean() / rule),
                           improved=int((gain > 1e-12).sum()), sec=float(t.mean()),
                           gain_per_s=float(gain.mean() / t.mean()))
            if a != "fedo_final":
                pv.append(stats.wilcoxon(x, y).pvalue if np.array_equal(sx, sy) else stats.ranksums(x, y).pvalue)
        ph = S.holm(pv)
        for a, pp, hh in zip(algs[1:], pv, ph):
            rows[a]["p_vs_fedo"] = float(pp); rows[a]["p_holm"] = float(hh)
        out["warm"][inst] = dict(rule=rule, rows={nm(a): r_ for a, r_ in rows.items()})
        p(f"{inst}: rule J = {rule:.4f}")
        p("")
        p("| Algorithm | Mean J | SD | Gain % | Runs improving | s/run | Gain/s | FEDO vs (Holm p) |")
        p("|---|---|---|---|---|---|---|---|")
        for a in sorted(algs, key=lambda a: -rows[a]["mean"]):
            r_ = rows[a]
            p(f"| {nm(a)} | {r_['mean']:.4f} | {r_['sd']:.4f} | {r_['gain_pct']:+.2f} | {r_['improved']}/30 | "
              f"{r_['sec']:.2f} | {r_['gain_per_s']:.2e} | " + (S.fmt_p(r_['p_holm']) if 'p_holm' in r_ else "") + " |")
        p("")
    F["apps"] = out


# ------------------------------------------------------------------ generic block of instance cells
def block_J(block, alg, cell):
    path = os.path.join(RV, block, tag(alg), f"{cell}.npz")
    if not os.path.exists(path):
        return None
    e, s, r, t = _sorted(npz(path))
    return -e, s, t


def cell_summary(block, algs, cell, sub, name_for_exact=None):
    J = {a: block_J(block, a, cell) for a in algs}
    if any(v is None for v in J.values()):
        return None
    means = {a: float(J[a][0].mean()) for a in algs}
    order = sorted(algs, key=lambda a: -means[a])
    ex = exact(sub, name_for_exact or cell)
    refs = (dps_refs(ex) if cell.startswith("DPS") else vgpm_refs(ex))
    return dict(means=means, sd={a: float(J[a][0].std(ddof=1)) for a in algs}, order=order,
                fedo_rank=order.index("fedo_final") + 1, sec={a: float(J[a][2].mean()) for a in algs}, refs=refs)


def best_reference(refs, family):
    """Best feasible J from rules/exact/problem-specific search (unrestricted where available)."""
    if not refs:
        return None, None
    if family == "DPS":
        c = {"best rule": refs["best_rule"]}
        for w in ("menu", "full"):
            if w in refs:
                c[f"MILP {w}"] = refs[w]["lb"]
    else:
        c = {"best rule": max(refs["rules_unrestricted"].values()), "local search": refs["ls_unrestricted"]["J"],
             "MILP": refs["milp_unrestricted"]["lb"]}
    k = max(c, key=c.get)
    return k, c[k]


def sec_menus():
    p("## E6. Menu and list sizes (10 runs, 30,000 FEs)")
    algs = ["fedo_final", "do", HTG_ONLY, "lshade", "jso", "cmaes"]
    out = {}
    for base, Ls in (("DPS-2", (6, 12, 24, 48)), ("DPS-3", (6, 12, 24, 48)), ("VGPM-2", (5, 10, 20, 40)),
                     ("VGPM-3", (5, 10, 20, 40))):
        p(f"### {base}")
        fam = base.split("-")[0]
        if fam == "DPS":
            full = dps_refs(exact("named", base)).get("full")
            p(f"Unrestricted optimum (all 900 pathways, MILP): "
              + (f"J={full['lb']:.4f}, UB={full['ub']:.4f}" if full else "not yet available"))
            p("")
            p("| L | " + " | ".join(nm(a) for a in algs) + " | FEDO rank | Best rule | MILP (menu) | build s | MILP s |")
            p("|---|" + "---|" * (len(algs) + 6))
        else:
            p("| L | " + " | ".join(nm(a) for a in algs) + " | FEDO rank | Rule restr. | LS restr. | MILP restr. [UB] | "
              "Rule unr. | LS unr. | MILP unr. [UB] |")
            p("|---|" + "---|" * (len(algs) + 7))
        for Lv in Ls:
            cell = f"{base}_L{Lv}"
            cs = cell_summary("E6", algs, cell, "menus")
            if cs is None:
                p(f"| {Lv} | missing |"); continue
            out[cell] = cs
            r_ = cs["refs"]
            vals = " | ".join(f"{cs['means'][a]:.4f}" for a in algs)
            if fam == "DPS":
                m = r_.get("menu")
                p(f"| {Lv} | {vals} | {cs['fedo_rank']} | {r_.get('best_rule', float('nan')):.4f} | "
                  + (("infeasible" if m.get("infeasible") else f"{m['lb']:.4f}{'*' if m['optimal'] else ''}") if m else "n/a")
                  + " | "
                  + (f"{r_.get('menu_build_seconds', float('nan')):.2f}" if r_ else "n/a") + " | "
                  + (f"{m['seconds']:.0f}" if m else "n/a") + " |")
            else:
                if r_:
                    mr, mu = r_["milp_restricted"], r_["milp_unrestricted"]
                    p(f"| {Lv} | {vals} | {cs['fedo_rank']} | {max(r_['rules_restricted'].values()):.4f} | "
                      f"{r_['ls_restricted']['J']:.4f} | "
                      + (f"infeasible ({r_['forced_outside']} out)" if mr["infeasible"] else
                         f"{mr['lb']:.4f}{'*' if mr['optimal'] else ''} [{mr['ub']:.4f}]")
                      + f" | {max(r_['rules_unrestricted'].values()):.4f} | {r_['ls_unrestricted']['J']:.4f} | "
                      f"{mu['lb']:.4f}{'*' if mu['optimal'] else ''} [{mu['ub']:.4f}] |")
                else:
                    p(f"| {Lv} | {vals} | {cs['fedo_rank']} | n/a |")
        p("")
    F["menus"] = {k: dict(means={nm(a): v for a, v in c["means"].items()}, fedo_rank=c["fedo_rank"], refs=c["refs"])
                  for k, c in out.items()}


def sec_random():
    import blocks as BL
    p("## E7a. Random instances (five per size, default weights, 10 runs)")
    algs = BL.EIGHT
    out = {}
    for fam in ("DPS", "VGPM"):
        p(f"### {fam}")
        p("| Instance | " + " | ".join(nm(a) for a in algs) + " | FEDO rank | Best reference (J) |")
        p("|---|" + "---|" * (len(algs) + 2))
        for size in (1, 2, 3, 4):
            for k in range(1, 6):
                name = BL.rand_dps(size, k)[0] if fam == "DPS" else BL.rand_vgpm(size, k)[0]
                cs = cell_summary("E7a", algs, name, "random")
                if cs is None:
                    p(f"| {name} | missing |"); continue
                ref_k, ref_v = best_reference(cs["refs"], fam)
                cs["best_ref"] = (ref_k, ref_v)
                out[name] = cs
                p(f"| {name} | " + " | ".join(f"{cs['means'][a]:.4f}" for a in algs) + f" | {cs['fedo_rank']} | "
                  + (f"{ref_k} {ref_v:.4f}" if ref_k else "n/a") + " |")
        p("")
        sub = {k: v for k, v in out.items() if k.startswith(fam)}
        ranks = np.array([v["fedo_rank"] for v in sub.values()])
        first = {}
        for v in sub.values():
            first[nm(v["order"][0])] = first.get(nm(v["order"][0]), 0) + 1
        beat = [v for v in sub.values() if v.get("best_ref") and v["best_ref"][1] is not None
                and v["best_ref"][1] > max(v["means"].values())]
        p(f"{fam}: FEDO mean rank among the eight optimisers {ranks.mean():.2f} (median {np.median(ranks):.0f}); "
          f"best optimiser by instance: " + ", ".join(f"{k} {c}" for k, c in sorted(first.items(), key=lambda z: -z[1]))
          + f"; a rule/exact/search reference above every optimiser's mean on {len(beat)} of "
          f"{sum(1 for v in sub.values() if v.get('best_ref') and v['best_ref'][1] is not None)} instances with references.")
        p("")
    p("## E7b. Weight settings (size-3 random instances, 10 runs)")
    algs6 = ["fedo_final", "do", HTG_ONLY, "lshade", "jso", "cmaes"]
    outw = {}
    for fam in ("DPS", "VGPM"):
        p(f"### {fam}")
        p("| Setting | " + " | ".join(nm(a) for a in algs6) + " | FEDO rank | Best reference (J) |")
        p("|---|" + "---|" * (len(algs6) + 2))
        for k in (1, 2, 3):
            if fam == "DPS":
                base = BL.rand_dps(3, k)[0]
                cells = [f"{base}_lv{lv:g}_lg{lg:g}" for lv, lg in BL.DPS_W]
            else:
                base = BL.rand_vgpm(3, k)[0]
                cells = [f"{base}_{BL.wtag(w)}" for w in BL.VGPM_W]
            for cell in cells:
                cs = cell_summary("E7b", algs6, cell, "weights")
                if cs is None:
                    p(f"| {cell} | missing |"); continue
                ref_k, ref_v = best_reference(cs["refs"], fam)
                cs["best_ref"] = (ref_k, ref_v)
                outw[cell] = cs
                p(f"| {cell} | " + " | ".join(f"{cs['means'][a]:.4f}" for a in algs6) + f" | {cs['fedo_rank']} | "
                  + (f"{ref_k} {ref_v:.4f}" if ref_k else "n/a") + " |")
        p("")
        sub = {k: v for k, v in outw.items() if k.startswith(fam)}
        if sub:
            ranks = np.array([v["fedo_rank"] for v in sub.values()])
            first = {}
            for v in sub.values():
                first[nm(v["order"][0])] = first.get(nm(v["order"][0]), 0) + 1
            p(f"{fam} weights: FEDO mean rank among six {ranks.mean():.2f}; best optimiser by setting: "
              + ", ".join(f"{k} {c}" for k, c in sorted(first.items(), key=lambda z: -z[1])))
            p("")
    F["random"] = {k: dict(means={nm(a): x for a, x in v["means"].items()}, fedo_rank=v["fedo_rank"],
                           best_ref=v.get("best_ref"), refs=v["refs"]) for k, v in out.items()}
    F["weights"] = {k: dict(means={nm(a): x for a, x in v["means"].items()}, fedo_rank=v["fedo_rank"],
                            best_ref=v.get("best_ref"), refs=v["refs"]) for k, v in outw.items()}


# ------------------------------------------------------------------ section: E12 official CEC2014
def sec_e12():
    import blocks as BL
    p("## E12. Official CEC2014 code (development suite): 30 runs, 30,000 FEs")
    chk = os.path.join(RV, "cec2014_check", "validate_cec2014.json")
    if os.path.exists(chk):
        rows = json.load(open(chk))
        agree = sorted({r_["f"] for r_ in rows if all(x["max_rel"] < 1e-9 for x in rows if x["f"] == r_["f"])})
        p(f"Implementation check (opfunu 1.0.1 vs official C, 61 points per function and D in 10/20/30/50/100): "
          f"agreement to 1e-9 on F{', F'.join(map(str, agree))}; different on the other {30 - len(agree)} functions.")
        F["cec2014_check_agree"] = agree
    specs = BL.E12_ALGS

    def get(spec, f, D):
        d = npz(os.path.join(RV, "E12", tag(spec), f"C14F{f}_D{D}.npz"))
        e, s, r, t = _sorted(d)
        return S.floor(e), s, t

    try:
        get(specs[-1], 30, 100)
    except FileNotFoundError:
        p("E12 runs not complete.")
        p("")
        return
    F14 = list(range(1, 31))
    if True:
        res = {}
        for D in (30, 100):
            M = np.array([[get(s, f, D)[0].mean() for s in specs] for f in F14])
            res[D] = M
        p("Parameter sweep (Friedman mean ranks among the four values of each parameter, other at default; CD for "
          "k = 4, N = 30):")
        p("")
        p("| Parameter | Value | D=30 | D=100 |")
        p("|---|---|---|---|")
        sweeps = {"phub": [1, 0, 2, 3], "s": [0, 4, 5, 6]}
        lab = {0: "default (0.1 / U(0,1))", 1: "0.05", 2: "0.2", 3: "0.3", 4: "0.2", 5: "0.5", 6: "0.9"}
        sw = {}
        for par, cols in sweeps.items():
            fr30 = S.friedman(res[30][:, cols]); fr100 = S.friedman(res[100][:, cols])
            sw[par] = dict(cols=[lab[c] for c in cols], D30=fr30["mean_ranks"].tolist(), D100=fr100["mean_ranks"].tolist(),
                           p30=fr30["p"], p100=fr100["p"], cd=fr30["cd"])
            for j, c in enumerate(cols):
                p(f"| {par} | {lab[c]} | {fr30['mean_ranks'][j]:.2f} | {fr100['mean_ranks'][j]:.2f} |")
            p(f"| {par} | Friedman p | {S.fmt_p(fr30['p'])} | {S.fmt_p(fr100['p'])} |")
        p(f"CD (k = 4, N = 30) = {sw['phub']['cd']:.2f}")
        p("")
        comps = [RHI, HTG_ONLY, "do"]
        p("FEDO (default) vs FEDO without mask, HTG-only and DO: Wilcoxon over the 30 functions on log10 mean errors "
          "(Holm within the three), functions better:worse, per-function signed-rank W/T/L.")
        p("")
        cmp_ = {}
        for D in (30, 100):
            logm = np.log10(res[D])
            pv, rows = [], []
            for c in comps:
                j = specs.index(c)
                pval, nb, nw, md = S.over_functions(logm[:, 0], logm[:, j])
                w = {"+": 0, "=": 0, "-": 0}
                for f in F14:
                    w[S.signedrank_sign(get("fedo_final", f, D)[0], get(c, f, D)[0])[0]] += 1
                pv.append(pval); rows.append(dict(comp=nm(c), p=pval, better=nb, worse=nw, wtl=w))
            for r_, h in zip(rows, S.holm(pv)):
                r_["p_holm"] = float(h)
            cmp_[D] = rows
            p(f"- D={D}: " + "; ".join(f"vs {r_['comp']}: p_H={S.fmt_p(r_['p_holm'])} ({r_['better']}:{r_['worse']}), "
                                       f"W/T/L {r_['wtl']['+']}/{r_['wtl']['=']}/{r_['wtl']['-']}" for r_ in rows))
        p("")
        F["e12"] = dict(sweep=sw, compare=cmp_)
    p("")


# ------------------------------------------------------------------ section: recorded run times (not controlled)
def sec_time():
    p("## Recorded run times (seconds per run; parallel campaigns, not controlled; E10 gives controlled times)")
    for key, specs, get in (("30k", MAIN + ["lshade", "jso", "cmaes", "mdo", "rwdo"], cec30),):
        for D in DIMS:
            p(f"- D={D}: " + ", ".join(f"{nm(s)} {np.mean([get(s, f, D)[2].mean() for f in FIDS]):.2f}" for s in specs))
    p("")


# ------------------------------------------------------------------ section: E8 linked assessment
def sec_link():
    path = os.path.join(RV, "E8_link", "link_records.json")
    recs = json.load(open(path))
    p("## E8. Linked assessment: scheduling plans -> competences at graduation -> matching (80 graduates, 12 regions)")
    p("Every plan is matched by the hardship-premium rule (hp), the move/swap local search from it (ls) and one FEDO "
      "run (fedo). Optimiser rows: 30 scheduling runs each (upstream variability included); rules and MILP: one plan.")
    p("")
    cohorts = sorted({r["cohort"] for r in recs}, key=lambda c: min(r["ci"] for r in recs if r["cohort"] == c))
    srcs_opt = ["fedo_final", "lshade", "jso", "cmaes"]
    out = {}
    for c in cohorts:
        rc = [r for r in recs if r["cohort"] == c]
        srcs = [s for s in srcs_opt if any(r["source"] == s for r in rc)] + \
            sorted({r["source"] for r in rc} - set(srcs_opt))
        p(f"### Cohort {c}")
        p("| Plan source | n | J scheduling mean (SD) | Matched J: hp mean (SD) | ls mean (SD) | FEDO mean (SD) | "
          "mean competence | best-of-30 plan: J sched / hp / ls / FEDO |")
        p("|---|---|---|---|---|---|---|---|")
        oc = {}
        for s in srcs:
            rs = [r for r in rc if r["source"] == s]
            a = {k: np.array([r[k] for r in rs]) for k in ("J_sched", "J_hp", "J_ls", "J_fedo", "comp_mean")}
            best = max(rs, key=lambda r: r["J_sched"])
            oc[s] = dict(n=len(rs), **{k + "_mean": float(v.mean()) for k, v in a.items()},
                         **{k + "_sd": float(v.std(ddof=1)) if len(v) > 1 else 0.0 for k, v in a.items()},
                         best=dict(J_sched=best["J_sched"], J_hp=best["J_hp"], J_ls=best["J_ls"], J_fedo=best["J_fedo"]),
                         rho_sched_ls=(float(stats.spearmanr(a["J_sched"], a["J_ls"])[0]) if len(rs) > 2 else None))
            sd = lambda k: f" ({a[k].std(ddof=1):.4f})" if len(rs) > 1 else ""  # noqa: E731
            p(f"| {nm(s)} | {len(rs)} | {a['J_sched'].mean():.4f}{sd('J_sched')} | {a['J_hp'].mean():.4f}{sd('J_hp')} | "
              f"{a['J_ls'].mean():.4f}{sd('J_ls')} | {a['J_fedo'].mean():.4f}{sd('J_fedo')} | {a['comp_mean'].mean():.3f} | "
              f"{best['J_sched']:.4f} / {best['J_hp']:.4f} / {best['J_ls']:.4f} / {best['J_fedo']:.4f} |")
        # FEDO-planned vs other optimisers' plans, downstream (rank-sum; runs are independent)
        tests = {}
        for s in srcs_opt[1:]:
            if s not in oc:
                continue
            for k in ("J_hp", "J_ls", "J_fedo"):
                x = np.array([r[k] for r in rc if r["source"] == "fedo_final"])
                y = np.array([r[k] for r in rc if r["source"] == s])
                tests[f"{nm(s)}|{k}"] = float(stats.mannwhitneyu(x, y, alternative="two-sided").pvalue)
        rho = {nm(s): v["rho_sched_ls"] for s, v in oc.items() if v["rho_sched_ls"] is not None}
        p("")
        p("FEDO plans vs other optimisers' plans, downstream J (rank-sum p, unadjusted): "
          + "; ".join(f"{k}: {S.fmt_p(v)}" for k, v in tests.items()))
        p("Spearman rho between scheduling J and matched J (ls) over the 30 runs: "
          + ", ".join(f"{k} {v:.2f}" for k, v in rho.items()))
        p("")
        out[c] = dict(sources={nm(s): v for s, v in oc.items()}, tests=tests)
    # across cohorts
    p("### Across cohorts")
    for k in ("J_hp", "J_ls", "J_fedo"):
        wins = {}
        for c, v in out.items():
            src = v["sources"]
            top = max(src, key=lambda s: src[s][k + "_mean"])
            wins[top] = wins.get(top, 0) + 1
        p(f"- Highest mean matched J ({k[2:]}): " + ", ".join(f"{s} {n}" for s, n in sorted(wins.items(), key=lambda z: -z[1]))
          + f" of {len(out)} cohorts")
        winsb = {}
        for c, v in out.items():
            src = v["sources"]
            top = max(src, key=lambda s: src[s]["best"][k])
            winsb[top] = winsb.get(top, 0) + 1
        p(f"- Highest matched J of the best-of-30 plan (rules/MILP: their single plan) ({k[2:]}): "
          + ", ".join(f"{s} {n}" for s, n in sorted(winsb.items(), key=lambda z: -z[1])))
    p("")
    F["link"] = out


def sec_e10():
    path = os.path.join(RV, "E10", "times.jsonl")
    rows = [json.loads(x) for x in open(path)]
    p("## E10. Run times measured in a single process (single-threaded BLAS; one unrelated single-worker job and "
      "short document builds ran on the same 12-thread machine; seconds per run, mean of 3 runs per cell)")
    cec = [r for r in rows if r["part"] == "cec"]
    if cec:
        specs = list(dict.fromkeys(r["spec"] for r in cec))
        p("| Algorithm | D=30 | D=100 | errors equal to campaign |")
        p("|---|---|---|---|")
        out = {}
        for s in specs:
            t = {D: np.mean([r["seconds"] for r in cec if r["spec"] == s and r["D"] == D] or [np.nan]) for D in (30, 100)}
            # reproduction check against the stored 30,000-FE campaign (same seeds)
            same, tot = 0, 0
            for r in cec:
                if r["spec"] != s:
                    continue
                e_st = cec30(s, r["f"], r["D"])[0][r["run"] - 1]
                e_new = float(S.floor(np.array([r["error"]]))[0])
                tot += 1
                same += abs(e_new - e_st) <= 1e-9 * max(1.0, abs(e_st))
            out[nm(s)] = {str(D): float(t[D]) for D in t}
            out[nm(s)]["reproduced"] = [int(same), int(tot)]
            p(f"| {nm(s)} | {t[30]:.2f} | {t[100]:.2f} | {same}/{tot} |")
        F["e10_cec"] = out
        p("")
    apps = [r for r in rows if r["part"] == "apps"]
    if apps:
        cells = list(dict.fromkeys(r["cell"] for r in apps))
        specs = list(dict.fromkeys(r["spec"] for r in apps))
        p("| Algorithm | " + " | ".join(cells) + " |")
        p("|---|" + "---|" * len(cells))
        oa = {}
        for s in specs:
            vals = {c: float(np.mean([r["seconds"] for r in apps if r["spec"] == s and r["cell"] == c] or [np.nan]))
                    for c in cells}
            oa[nm(s)] = vals
            p(f"| {nm(s)} | " + " | ".join(f"{vals[c]:.2f}" for c in cells) + " |")
        F["e10_apps"] = oa
        p("")
    ex = os.path.join(RV, "E10", "exact_named.json")
    if os.path.exists(ex):
        e = json.load(open(ex))
        p("Exact and problem-specific methods, named instances (single process):")
        for k, v in e.items():
            if k.startswith("DPS"):
                mm, mf = v.get("milp_menu", {}), v.get("milp_full")
                p(f"- {k}: instance + menus {v['menu_build_seconds']:.2f} s; rules "
                  + ", ".join(f"{r} {v[r]['seconds']:.3f} s" for r in ("coordinated_greedy", "menu_first_come",
                                                                        "self_selected", "uniform_curriculum"))
                  + f"; menu MILP {mm.get('seconds', float('nan')):.1f} s (status {mm.get('linear_status')}, J={mm.get('lb')})"
                  + (f"; full MILP {mf['seconds']:.1f} s (J={mf['lb']}, UB={mf['ub']})" if mf else ""))
            else:
                p(f"- {k}: instance + lists {v['list_build_seconds']:.2f} s; rules "
                  + ", ".join(f"{r} {x['seconds']:.3f} s" for r, x in v["rules"].items())
                  + f"; local search {v['ls']['seconds']:.2f} s (J={v['ls']['J']:.4f})"
                  + (f"; MILP {v['milp']['seconds']:.1f} s (J={v['milp']['lb']}, UB={v['milp']['ub']})" if "milp" in v else ""))
        F["e10_exact"] = e
        p("")


SECTIONS = dict(fac=sec_factorial, origin=sec_origin, e3=sec_e3, tables=sec_tables, apps=sec_apps, menus=sec_menus,
                random=sec_random, e12=sec_e12, time=sec_time, link=sec_link, e10=sec_e10)


def main():
    want = sys.argv[1:] or list(SECTIONS)
    p("# FEDO revision 1: read-outs (generated by rev1/code/analyse_rev.py)")
    p("")
    for k in want:
        try:
            SECTIONS[k]()
        except FileNotFoundError as e:
            p(f"## {k}: records missing ({e})")
            p("")
    suffix = "" if not sys.argv[1:] else "_" + "_".join(want)
    open(os.path.join(OUT, f"report_rev{suffix}.md"), "w", encoding="utf-8").write("\n".join(L) + "\n")
    json.dump(F, open(os.path.join(OUT, f"facts_rev{suffix}.json"), "w"), indent=1, default=lambda o: (
        o.tolist() if isinstance(o, np.ndarray) else float(o) if isinstance(o, (np.floating,)) else int(o)
        if isinstance(o, np.integer) else str(o)))
    print("\n".join(L))


if __name__ == "__main__":
    main()
