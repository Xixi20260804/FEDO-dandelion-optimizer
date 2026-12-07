"""Job lists of the revision experiments.
A job is (block, spec, cell, problem definition, run index, seed, FEs, population)."""
from __future__ import annotations

import zlib

FIDS = [1] + list(range(3, 31))
DIMS = [10, 30, 50, 100]
POP = 30
FES = 30000


def cec_seed(D, f, r):
    return 100000 * D + 1000 * f + r


def app_seed(name, r):  # identical to run_bench.py for named application instances
    return 7_000_000 + 1000 * (zlib.crc32(name.encode()) % 1000) + r


def fr(R, M, H, I):
    return f"fedo_rev:rewrite={R}:mask={M}:htg={H}:ids={I}"


HTG_ONLY = fr(False, False, True, False)
DO_R = fr(True, False, False, False)
DO_M = fr(False, True, False, False)
RHI = fr(True, False, True, True)   # FEDO without the mask
MHI = fr(False, True, True, True)   # FEDO without the rewrite
SPLIT8 = [fr(R, M, H, I) for R, M in ((True, False), (False, True)) for H in (False, True) for I in (False, True)]

DPS_NAMED = {"DPS-1": (20, 101), "DPS-2": (40, 102), "DPS-3": (80, 103), "DPS-4": (120, 104)}
VGPM_NAMED = {"VGPM-1": (30, 6, 201), "VGPM-2": (60, 9, 202), "VGPM-3": (120, 12, 203), "VGPM-4": (200, 15, 204)}
DPS_SIZES = {1: 20, 2: 40, 3: 80, 4: 120}
VGPM_SIZES = {1: (30, 6), 2: (60, 9), 3: (120, 12), 4: (200, 15)}
SWARM13 = ["fedo_final", "do", "gwo", "woa", "hho", "coa", "sboa", "bka", "rbmo", "cpo", "lshade", "jso", "cmaes"]
SHIFT_FUNCS = ["sphere", "ellipsoid", "rastrigin", "ackley"]


def dps_def(name, n, seed, **kw):
    return ("dps", name, n, seed, tuple(sorted(kw.items())))


def vgpm_def(name, n, Q, seed, seeded=False, **kw):
    return ("vgpm_seeded" if seeded else "vgpm", name, n, Q, seed, tuple(sorted(kw.items())))


# ---------------------------------------------------------------- E1: 2^4 factorial completion
def E1():
    out = []
    for spec in SPLIT8:
        for D in DIMS:
            for f in FIDS:
                for r in range(1, 31):
                    out.append(("E1", spec, f"F{f}_D{D}", ("cec", f, D), r, cec_seed(D, f, r), FES, POP))
    return out


# ---------------------------------------------------------------- E2: origin tests (D = 30, 20 runs)
def E2a():  # fixed box, as in Section 3.1 (seeds of diag_shift.py)
    out = []
    radii = [0, 20, 40, 60, 80]
    for spec in [DO_R, DO_M, RHI, MHI, HTG_ONLY]:
        for ki, k in enumerate(SHIFT_FUNCS):
            for ri, rr in enumerate(radii):
                for r in range(1, 21):
                    out.append(("E2a", spec, f"{k}_r{rr}_D30", ("shift", k, 30, rr), r,
                                500000 + 1000 * ri + 100 * ki + r, FES, POP))
    return out


def E2b():  # co-translated: box, optimum and initial population moved together (same seed for every r)
    out = []
    for spec in SWARM13 + [DO_R, DO_M, RHI, MHI, HTG_ONLY]:
        for ki, k in enumerate(SHIFT_FUNCS):
            for rr in (0, 20, 80, 500):
                for r in range(1, 21):
                    out.append(("E2b", spec, f"{k}_ct{rr}_D30", ("cotrans", k, 30, rr), r,
                                600000 + 100 * ki + r, FES, POP))
    return out


# ---------------------------------------------------------------- E4: applications
NEW_APP_ALGS = ["lshade", "jso", "cmaes", HTG_ONLY]


def E4a():
    out = []
    for spec in NEW_APP_ALGS:
        for nm, (n, s) in DPS_NAMED.items():
            for r in range(1, 31):
                out.append(("E4a", spec, nm, dps_def(nm, n, s), r, app_seed(nm, r), FES, POP))
        for nm, (n, Q, s) in VGPM_NAMED.items():
            for r in range(1, 31):
                out.append(("E4a", spec, nm, vgpm_def(nm, n, Q, s), r, app_seed(nm, r), FES, POP))
    return out


def E4b():  # warm start from the hardship-premium placement (seeds of run_bench.py: name + "-seeded"? no: name)
    out = []
    for spec in NEW_APP_ALGS:
        for nm, (n, Q, s) in VGPM_NAMED.items():
            for r in range(1, 31):
                out.append(("E4b", spec, nm, vgpm_def(nm + "-seeded", n, Q, s, seeded=True), r,
                            app_seed(nm, r), FES, POP))
    return out


# ---------------------------------------------------------------- E5: full CEC2017 budget, 30 runs
FB_OLD = ["fedo_final", "do", "sboa", "rbmo", "cpo", "lshade", "jso", "cmaes"]
FB_NEW = [HTG_ONLY, "mdo", "rwdo"]


def E5():
    out = []
    for D in (100, 50, 30, 10):  # long cells first
        for f in FIDS:
            for spec in FB_OLD:
                for r in range(11, 31):
                    out.append(("E5", spec, f"F{f}_D{D}", ("cec", f, D), r, cec_seed(D, f, r), 10000 * D, POP))
            for spec in FB_NEW:
                for r in range(1, 31):
                    out.append(("E5", spec, f"F{f}_D{D}", ("cec", f, D), r, cec_seed(D, f, r), 10000 * D, POP))
    return out


# ---------------------------------------------------------------- E6: menu and list sizes
SIX = ["fedo_final", "do", HTG_ONLY, "lshade", "jso", "cmaes"]


def E6():
    out = []
    for nm in ("DPS-2", "DPS-3"):
        n, s = DPS_NAMED[nm]
        for L in (6, 12, 24, 48):
            cell = f"{nm}_L{L}"
            for spec in SIX:
                for r in range(1, 11):
                    out.append(("E6", spec, cell, dps_def(cell, n, s, L=L), r, app_seed(cell, r), FES, POP))
    for nm in ("VGPM-2", "VGPM-3"):
        n, Q, s = VGPM_NAMED[nm]
        for L in (5, 10, 20, 40):
            cell = f"{nm}_L{L}"
            for spec in SIX:
                for r in range(1, 11):
                    out.append(("E6", spec, cell, vgpm_def(cell, n, Q, s, L=L), r, app_seed(cell, r), FES, POP))
    return out


# ---------------------------------------------------------------- E7: random instances and weights
EIGHT = ["fedo_final", "do", HTG_ONLY, "sboa", "cpo", "lshade", "jso", "cmaes"]


def rand_dps(size, k):
    return f"DPSr{size}-{1000 + 100 * size + k}", DPS_SIZES[size], 1000 + 100 * size + k


def rand_vgpm(size, k):
    n, Q = VGPM_SIZES[size]
    return f"VGPMr{size}-{2000 + 100 * size + k}", n, Q, 2000 + 100 * size + k


def E7a():
    out = []
    for size in (1, 2, 3, 4):
        for k in range(1, 6):
            nm, n, s = rand_dps(size, k)
            for spec in EIGHT:
                for r in range(1, 11):
                    out.append(("E7a", spec, nm, dps_def(nm, n, s), r, app_seed(nm, r), FES, POP))
            nm, n, Q, s = rand_vgpm(size, k)
            for spec in EIGHT:
                for r in range(1, 11):
                    out.append(("E7a", spec, nm, vgpm_def(nm, n, Q, s), r, app_seed(nm, r), FES, POP))
    return out


DPS_W = [(lv, lg) for lv in (0.15, 0.3, 0.6) for lg in (0.25, 0.5, 1.0) if (lv, lg) != (0.3, 0.5)]
VGPM_W = [dict(w_v=0.25), dict(w_v=1.0), dict(w_u=0.25), dict(w_u=1.0), dict(w_e=0.25), dict(w_e=1.0)]


def wtag(d):
    return "_".join(f"{k}{v:g}" for k, v in sorted(d.items()))


def E7b():
    out = []
    for k in (1, 2, 3):
        base, n, s = rand_dps(3, k)
        for lv, lg in DPS_W:
            cell = f"{base}_lv{lv:g}_lg{lg:g}"
            for spec in SIX:
                for r in range(1, 11):
                    out.append(("E7b", spec, cell, dps_def(cell, n, s, lam_v=lv, lam_g=lg), r, app_seed(cell, r), FES, POP))
        base, n, Q, s = rand_vgpm(3, k)
        for w in VGPM_W:
            cell = f"{base}_{wtag(w)}"
            for spec in SIX:
                for r in range(1, 11):
                    out.append(("E7b", spec, cell, vgpm_def(cell, n, Q, s, **w), r, app_seed(cell, r), FES, POP))
    return out


# ---------------------------------------------------------------- E8: linked assessment (scheduling stage)
LINK_ALGS = ["fedo_final", "lshade", "jso", "cmaes"]


def link_cohorts():
    c = [("DPS-3", 80, 103)]
    for k in range(1, 6):
        c.append(rand_dps(3, k))
    return c


def E8():
    out = []
    for nm, n, s in link_cohorts():
        for spec in LINK_ALGS:
            for r in range(1, 31):
                out.append(("E8", spec, nm, dps_def(nm, n, s), r, app_seed(nm, r), FES, POP))
    return out


# ---------------------------------------------------------------- E13/E14/E8x: last checks
MH = fr(False, True, True, False)   # mask + HTG (best-ranked factorial cell up to D = 50)
ELITE_HUB = "fedo_final:elite_hub=True"
LINK_X = ["sboa", "cpo"]


def _swap(jobs, block, spec, keep_old=None):
    return [(block, spec) + j[2:] for j in jobs if keep_old is None or j[1] == keep_old]


def E13a():  # fixed-box shift test, E2a seeds
    return _swap(E2a(), "E13a", MH, keep_old=HTG_ONLY)


def E13b():  # co-translated test, E2b seeds
    return _swap(E2b(), "E13b", MH, keep_old=HTG_ONLY)


def E13c():  # applications, cold start, E4a seeds
    return _swap(E4a(), "E13c", MH, keep_old=HTG_ONLY)


def E13d():  # warm start, E4b seeds
    return _swap(E4b(), "E13d", MH, keep_old=HTG_ONLY)


def E13e():  # full CEC2017 budget, runs 1-30, E5 seeds (long cells first)
    return _swap(E5(), "E13e", MH, keep_old=HTG_ONLY)


def E14():  # elite admitted to the hub pool: VGPM cold (E4a seeds) and warm (E4b seeds)
    cold = [j for j in _swap(E4a(), "E14", ELITE_HUB, keep_old=HTG_ONLY) if j[3][0] == "vgpm"]
    warm = [(j[0], j[1], j[2] + "-seeded") + j[3:] for j in _swap(E4b(), "E14", ELITE_HUB, keep_old=HTG_ONLY)]
    return cold + warm


def E8x():  # SBOA and CPO in the linked assessment's scheduling stage, E8 seeds
    out = []
    for spec in LINK_X:
        out += _swap(E8(), "E8x", spec, keep_old="fedo_final")
    return out


# ---------------------------------------------------------------- E15: generator parameters and unvaried coefficients
# One at a time, two levels each, on the three size-3 random instances of E7b, with the six optimisers and 10
# runs of E7b. Problem builder: rev1/code/e15prob.py.
E15_DPS = [("rho_rep", 0.35), ("rho_rep", 1.0), ("pk_min", 0.225), ("pk_min", 0.9), ("lr_pen", 0.25), ("lr_pen", 1.0),
           ("g_scale", 0.5), ("g_scale", 1.5), ("u_half", 0.15), ("u_half", 0.6), ("cross_p", 0.15), ("cross_p", 0.6),
           ("goal_ag", 0.25), ("goal_ag", 0.75), ("seat_scale", 0.5), ("seat_scale", 2.0), ("req_c", 0.5), ("req_c", 1.5)]
E15_VGPM = [("b0", -0.25), ("b0", -1.0), ("b1", 1.0), ("b1", 4.0), ("b2", 0.5), ("b2", 2.0), ("b4", 1.5), ("b4", 6.0),
            ("v_prem", 0.5), ("v_prem", 2.0), ("pub_bonus", 0.075), ("pub_bonus", 0.3), ("seats_pg", 1.0),
            ("seats_pg", 1.3), ("post_ag", 0.25), ("post_ag", 0.75), ("remote_x", 0.5), ("remote_x", 2.0)]


def e15_tag(par, val):
    return f"{par}{val:g}"


def e15_cell(base, par, val):
    return f"{base}_{e15_tag(par, val)}"


def dps15_def(name, n, seed, **kw):
    return ("dps_e15", name, n, seed, tuple(sorted(kw.items())))


def vgpm15_def(name, n, Q, seed, **kw):
    return ("vgpm_e15", name, n, Q, seed, tuple(sorted(kw.items())))


def E15():
    out = []
    for k in (1, 2, 3):
        base, n, s = rand_dps(3, k)
        for par, val in E15_DPS:
            cell = e15_cell(base, par, val)
            for spec in SIX:
                for r in range(1, 11):
                    out.append(("E15", spec, cell, dps15_def(cell, n, s, **{par: val}), r, app_seed(cell, r), FES, POP))
        base, n, Q, s = rand_vgpm(3, k)
        for par, val in E15_VGPM:
            cell = e15_cell(base, par, val)
            for spec in SIX:
                for r in range(1, 11):
                    out.append(("E15", spec, cell, vgpm15_def(cell, n, Q, s, **{par: val}), r, app_seed(cell, r), FES, POP))
    return out


# ---------------------------------------------------------------- E12: official CEC2014 (development suite)
SWEEP7 = ["fedo_final", "fedo_final:p_hub=0.05", "fedo_final:p_hub=0.2", "fedo_final:p_hub=0.3",
          "fedo_final:share=0.2", "fedo_final:share=0.5", "fedo_final:share=0.9"]
E12_ALGS = SWEEP7 + [RHI, HTG_ONLY, "do"]


def E12():
    out = []
    for spec in E12_ALGS:
        for D in (30, 100):
            for f in range(1, 31):
                for r in range(1, 31):
                    out.append(("E12", spec, f"C14F{f}_D{D}", ("cec14", f, D), r, cec_seed(D, f, r), FES, POP))
    return out
