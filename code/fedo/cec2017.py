"""IEEE CEC 2017 single-objective bound-constrained benchmark suite (F1, F3-F30), vectorised.

This is a NumPy port of the *official* C code ``cec17_test_func.cpp`` by N. H. Awad
(C version and Matlab-mex version, "Last update on 29_6_2017"), distributed in
``codes.rar`` of https://github.com/P-N-Suganthan/CEC2017-BoundContrained .
Reference: N. H. Awad, M. Z. Ali, J. J. Liang, B. Y. Qu, P. N. Suganthan, "Problem
Definitions and Evaluation Criteria for the CEC 2017 Special Session and Competition on
Single Objective Real-Parameter Numerical Optimization", Technical Report, 2016.

Numbering and optimum follow the official code: ``fid`` in {1, 3, 4, ..., 30} (F2 was
deleted by the organisers), ``f_opt = 100 * fid``, search box [-100, 100]^D,
D in {10, 30, 50, 100}.

The port reproduces the C code *as written*, including its known quirks (all documented in
specs/cec2017.md):
  * F6 (and the Schaffer-F7 parts of hybrids F14/F20) read the C global buffer ``y``:
    in F6 this is the shifted but UNROTATED vector; inside a hybrid it is the first
    n_i entries of the permuted vector, not the sub-function's own segment;
  * F8: the rounding loop of ``step_rastrigin_func`` is dead code (``y`` is overwritten by
    ``sr_func`` afterwards), so F8 is an ordinary shifted+rotated Rastrigin;
  * F9 (Levy): shift rate 1.0, w = 1 + (z - 1)/4, hence f(o) != 900; the minimum 900 is
    attained at z = 1, i.e. x = o + M^{-1} 1;
  * hybrid sub-functions apply their own shrink rate (2.048/100, 5.12/100, 1000/100, ...)
    to the permuted segment; Lunacek inside F13 flips signs with the first n_i entries
    of the shift vector and is not rotated;
  * the composition weight uses INF = 1e99 at a component optimum and the w_max == 0
    fallback of ``cf_cal``.

Data files (M_<fid>_D<D>.txt, shift_data_<fid>.txt, shuffle_data_<fid>_D<D>.txt) are read
from opfunu's copy of the official ``input_data`` folder (numerically identical, verified in
tests/test_cec2017.py) or from the directory in the environment variable
``FEDO_CEC2017_DATA``. They are read exactly as the C loader does and cached in memory.
"""
from __future__ import annotations

import functools
import importlib.util
import math
import os

import numpy as np

from fedo.core import Problem

# constants exactly as #defined in cec17_test_func.cpp
INF = 1.0e99
PI = 3.1415926535897932384626433832795029
E = 2.7182818284590452353602874713526625
CF_NUM = 10  # cf_num in cec17_test_func(): number of shift vectors / matrices stored for F20-F30

FIDS = (1,) + tuple(range(3, 31))
DIMS = (10, 30, 50, 100)
LB, UB = -100.0, 100.0

_FALLBACK_DATA_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                  "tests", "cec17_official_build", "input_data")


def _default_data_dir() -> str:
    env = os.environ.get("FEDO_CEC2017_DATA")
    if env:
        return env
    spec = importlib.util.find_spec("opfunu")  # locates the package without importing it
    if spec is not None and spec.submodule_search_locations:
        cand = os.path.join(list(spec.submodule_search_locations)[0], "cec_based", "data_2017")
        if os.path.isdir(cand):
            return cand
    return _FALLBACK_DATA_DIR


DATA_DIR = _default_data_dir()

NAMES = {
    1: "Shifted and Rotated Bent Cigar",
    3: "Shifted and Rotated Zakharov",
    4: "Shifted and Rotated Rosenbrock",
    5: "Shifted and Rotated Rastrigin",
    6: "Shifted and Rotated Schaffer F7 (code: schaffer_F7_func)",
    7: "Shifted and Rotated Lunacek Bi-Rastrigin",
    8: "Shifted and Rotated Non-Continuous Rastrigin (code: rounding is dead code)",
    9: "Shifted and Rotated Levy",
    10: "Shifted and Rotated Schwefel",
    **{k: f"Hybrid Function {k - 10}" for k in range(11, 21)},
    **{k: f"Composition Function {k - 20}" for k in range(21, 31)},
}


# ----------------------------------------------------------------------------------------
# data loading (mirrors the fscanf logic of cec17_test_func)
# ----------------------------------------------------------------------------------------
def _read_tokens(fname: str) -> list[str]:
    with open(os.path.join(DATA_DIR, fname), "r") as fh:
        return fh.read().split()


def _ro(a: np.ndarray) -> np.ndarray:
    a.setflags(write=False)
    return a


@functools.lru_cache(maxsize=None)
def load_data(fid: int, dim: int):
    """Return (o, M, S) exactly as the C loader fills OShift, M and SS.

    fid <= 19 : o (D,), M (D, D); hybrids additionally S (D,) zero-based.
    fid == 20 : the C code takes the composition branch (func_num < 20 is false) but only the
                first D values of the single shift line and the first D*D matrix entries
                exist/are used, so o (D,), M (D, D), S (D,).
    fid >= 21 : o (10, D)  -- first D numbers of each of the 10 lines (the C code skips the
                rest of each line with fscanf("%*[^\\n]%*c")),
                M (10, D, D) -- 10 matrices stacked row-wise (rows i*D..(i+1)*D-1 = M_i);
                F29/F30 additionally S (10, D) zero-based.
    """
    if fid not in FIDS:
        raise ValueError(f"CEC2017 fid must be one of {FIDS} (F2 was deleted); got {fid}")
    if dim not in DIMS:
        raise ValueError(f"CEC2017 dim must be one of {DIMS}; got {dim}")
    D = dim
    tok = np.array(_read_tokens(f"M_{fid}_D{D}.txt"), dtype=float)
    if fid <= 20:
        M = tok[:D * D].reshape(D, D)
    else:
        if tok.size < CF_NUM * D * D:
            raise ValueError(f"M_{fid}_D{D}.txt holds {tok.size} numbers, expected {CF_NUM * D * D}")
        M = tok[:CF_NUM * D * D].reshape(CF_NUM, D, D)
    if fid <= 20:
        o = np.array(_read_tokens(f"shift_data_{fid}.txt")[:D], dtype=float)
    else:
        with open(os.path.join(DATA_DIR, f"shift_data_{fid}.txt"), "r") as fh:
            lines = [ln.split() for ln in fh.read().splitlines() if ln.strip()]
        if len(lines) < CF_NUM or any(len(ln) < D for ln in lines[:CF_NUM]):
            raise ValueError(f"shift_data_{fid}.txt does not hold {CF_NUM} lines of >= {D} numbers")
        o = np.array([ln[:D] for ln in lines[:CF_NUM]], dtype=float)
    S = None
    if 11 <= fid <= 20:
        S = np.array(_read_tokens(f"shuffle_data_{fid}_D{D}.txt")[:D], dtype=int) - 1
        if not np.array_equal(np.sort(S), np.arange(D)):
            raise ValueError(f"shuffle_data_{fid}_D{D}.txt is not a permutation of 1..{D}")
    elif fid in (29, 30):
        S = np.array(_read_tokens(f"shuffle_data_{fid}_D{D}.txt")[:CF_NUM * D], dtype=int).reshape(CF_NUM, D) - 1
        for row in S:
            if not np.array_equal(np.sort(row), np.arange(D)):
                raise ValueError(f"shuffle_data_{fid}_D{D}.txt rows are not permutations of 1..{D}")
    return _ro(o), _ro(M), (None if S is None else _ro(S))


# ----------------------------------------------------------------------------------------
# basic functions: each kernel receives z = output of sr_func (rows = points) and returns (n,)
# ----------------------------------------------------------------------------------------
@functools.lru_cache(maxsize=None)
def _ellips_coef(d: int) -> np.ndarray:
    return _ro(np.power(10.0, 6.0 * np.arange(d) / (d - 1)))


def k_ellips(z):
    return (_ellips_coef(z.shape[1]) * z * z).sum(axis=1)


def k_bent_cigar(z):
    return z[:, 0] * z[:, 0] + (1.0e6 * z[:, 1:] * z[:, 1:]).sum(axis=1)


def k_discus(z):
    return 1.0e6 * z[:, 0] * z[:, 0] + (z[:, 1:] * z[:, 1:]).sum(axis=1)


def k_zakharov(z):
    c = 0.5 * np.arange(1, z.shape[1] + 1)
    s1 = (z * z).sum(axis=1)
    s2 = (c * z).sum(axis=1)
    return s1 + s2 * s2 + s2 ** 4


def k_levy(z):
    w = 1.0 + (z - 1.0) / 4.0
    term1 = np.sin(PI * w[:, 0]) ** 2
    wl = w[:, -1]
    term3 = (wl - 1) ** 2 * (1 + np.sin(2 * PI * wl) ** 2)
    wi = w[:, :-1]
    s = ((wi - 1) ** 2 * (1 + 10 * np.sin(PI * wi + 1) ** 2)).sum(axis=1)
    return term1 + s + term3


def k_rosenbrock(z):
    z = z + 1.0  # "shift to origin"
    t1 = z[:, :-1] * z[:, :-1] - z[:, 1:]
    t2 = z[:, :-1] - 1.0
    return (100.0 * t1 * t1 + t2 * t2).sum(axis=1)


def k_rastrigin(z):
    return (z * z - 10.0 * np.cos(2.0 * PI * z) + 10.0).sum(axis=1)


def k_schaffer_f7(yv):
    """schaffer_F7_func: NOTE it reads the C global ``y`` (not its own z), see module doc."""
    d = yv.shape[1]
    s = np.sqrt(yv[:, :-1] * yv[:, :-1] + yv[:, 1:] * yv[:, 1:])
    t = np.sin(50.0 * s ** 0.2)
    rs = np.sqrt(s)
    f = (rs + rs * t * t).sum(axis=1)
    return f * f / (d - 1) / (d - 1)


def k_ackley(z):
    d = z.shape[1]
    s1 = (z * z).sum(axis=1)
    s2 = np.cos(2.0 * PI * z).sum(axis=1)
    s1 = -0.2 * np.sqrt(s1 / d)
    s2 = s2 / d
    return E - 20.0 * np.exp(s1) - np.exp(s2) + 20.0


_WK = np.arange(21)
_WA = _ro(0.5 ** _WK)                    # pow(a, j), a = 0.5
_WC = _ro(2.0 * PI * 3.0 ** _WK)         # 2.0*PI*pow(b, j), b = 3
_WSUM2 = float((_WA * np.cos(_WC * 0.5)).sum())


def k_weierstrass(z):
    d = z.shape[1]
    f = (_WA * np.cos(_WC * (z[:, :, None] + 0.5))).sum(axis=(1, 2))
    return f - d * _WSUM2


def k_griewank(z):
    d = z.shape[1]
    s = (z * z).sum(axis=1)
    p = np.prod(np.cos(z / np.sqrt(1.0 + np.arange(d))), axis=1)
    return 1.0 + s / 4000.0 - p


def k_schwefel(z):
    d = z.shape[1]
    z = z + 4.209687462275036e+002
    fm = np.fmod(z, 500.0)
    fa = np.fmod(np.abs(z), 500.0)
    t_hi = -(500.0 - fm) * np.sin(np.sqrt(500.0 - fm)) + ((z - 500.0) / 100) ** 2 / d
    t_lo = -(-500.0 + fa) * np.sin(np.sqrt(500.0 - fa)) + ((z + 500.0) / 100) ** 2 / d
    t_mid = -z * np.sin(np.sqrt(np.abs(z)))
    t = np.where(z > 500, t_hi, np.where(z < -500, t_lo, t_mid))
    return t.sum(axis=1) + 4.189828872724338e+002 * d


_KP = _ro(2.0 ** np.arange(1, 33))  # pow(2.0, j), j = 1..32


def k_katsuura(z):
    d = z.shape[1]
    tmp3 = (1.0 * d) ** 1.2
    t2 = _KP * z[:, :, None]
    temp = (np.abs(t2 - np.floor(t2 + 0.5)) / _KP).sum(axis=2)
    f = np.prod((1.0 + np.arange(1, d + 1) * temp) ** (10.0 / tmp3), axis=1)
    t1 = 10.0 / d / d
    return f * t1 - t1


def k_grie_rosen(z):
    z = z + 1.0
    zn = np.roll(z, -1, axis=1)  # pairs (i, i+1) for i < n-1 and the closing pair (n-1, 0)
    t1 = z * z - zn
    t2 = z - 1.0
    temp = 100.0 * t1 * t1 + t2 * t2
    return (temp * temp / 4000.0 - np.cos(temp) + 1.0).sum(axis=1)


def k_escaffer6(z):
    zn = np.roll(z, -1, axis=1)
    ss = z * z + zn * zn
    t1 = np.sin(np.sqrt(ss)) ** 2
    t2 = 1.0 + 0.001 * ss
    return (0.5 + (t1 - 0.5) / (t2 * t2)).sum(axis=1)


def k_happycat(z):
    d = z.shape[1]
    z = z - 1.0
    r2 = (z * z).sum(axis=1)
    sz = z.sum(axis=1)
    return np.abs(r2 - d) ** (2 * (1.0 / 8.0)) + (0.5 * r2 + sz) / d + 0.5


def k_hgbat(z):
    d = z.shape[1]
    z = z - 1.0
    r2 = (z * z).sum(axis=1)
    sz = z.sum(axis=1)
    return np.abs(r2 ** 2 - sz ** 2) ** (2 * (1.0 / 4.0)) + (0.5 * r2 + sz) / d + 0.5


def k_bi_rastrigin(yv, os_vec, M=None):
    """bi_rastrigin_func. ``yv`` = x - o (s_flag=1) or the raw input segment (s_flag=0);
    ``os_vec`` = Os[0..n-1] used for the sign flip; ``M`` = rotation (r_flag=1) or None."""
    d = yv.shape[1]
    mu0, dd = 2.5, 1.0
    s = 1.0 - 1.0 / (2.0 * (d + 20.0) ** 0.5 - 8.2)
    mu1 = -((mu0 * mu0 - dd) / s) ** 0.5
    y = yv * (10.0 / 100.0)
    tmpx = 2 * y
    tmpx = np.where(os_vec < 0.0, -tmpx, tmpx)
    zz = tmpx
    tmpx = tmpx + mu0
    tmp1 = ((tmpx - mu0) ** 2).sum(axis=1)
    tmp2 = ((tmpx - mu1) ** 2).sum(axis=1) * s + dd * d
    yy = zz if M is None else zz @ M.T
    c = np.cos(2.0 * PI * yy).sum(axis=1)
    return np.minimum(tmp1, tmp2) + 10.0 * (d - c)


KERNEL = {
    "ellips": k_ellips, "bent_cigar": k_bent_cigar, "discus": k_discus, "zakharov": k_zakharov,
    "levy": k_levy, "rosenbrock": k_rosenbrock, "rastrigin": k_rastrigin, "ackley": k_ackley,
    "weierstrass": k_weierstrass, "griewank": k_griewank, "schwefel": k_schwefel,
    "katsuura": k_katsuura, "grie_rosen": k_grie_rosen, "escaffer6": k_escaffer6,
    "happycat": k_happycat, "hgbat": k_hgbat,
}
# sh_rate passed to sr_func by each basic function in cec17_test_func.cpp
RATE = {
    "ellips": 1.0, "bent_cigar": 1.0, "discus": 1.0, "zakharov": 1.0, "levy": 1.0,
    "rosenbrock": 2.048 / 100.0, "rastrigin": 5.12 / 100.0, "ackley": 1.0,
    "weierstrass": 0.5 / 100.0, "griewank": 600.0 / 100.0, "schwefel": 1000.0 / 100.0,
    "katsuura": 5.0 / 100.0, "grie_rosen": 5.0 / 100.0, "escaffer6": 1.0,
    "happycat": 5.0 / 100.0, "hgbat": 5.0 / 100.0, "schaffer_f7": 1.0,
}


def basic_sr(X, o, M, name):
    """A basic function called with s_flag = r_flag = 1: z = M ((x - o) * rate)."""
    if name == "bi_rastrigin":
        return k_bi_rastrigin(X - o, o, M)
    y = (X - o) * RATE[name]
    if name == "schaffer_f7":
        return k_schaffer_f7(y)  # reads the global y = shifted, UNROTATED vector
    return KERNEL[name](y @ M.T)


# ----------------------------------------------------------------------------------------
# hybrid functions hf01..hf10 (F11..F20)
# ----------------------------------------------------------------------------------------
HYBRID = {
    11: ((0.2, 0.4, 0.4), ("zakharov", "rosenbrock", "rastrigin")),
    12: ((0.3, 0.3, 0.4), ("ellips", "schwefel", "bent_cigar")),
    13: ((0.3, 0.3, 0.4), ("bent_cigar", "rosenbrock", "bi_rastrigin")),
    14: ((0.2, 0.2, 0.2, 0.4), ("ellips", "ackley", "schaffer_f7", "rastrigin")),
    15: ((0.2, 0.2, 0.3, 0.3), ("bent_cigar", "hgbat", "rastrigin", "rosenbrock")),
    16: ((0.2, 0.2, 0.3, 0.3), ("escaffer6", "hgbat", "rosenbrock", "schwefel")),
    17: ((0.1, 0.2, 0.2, 0.2, 0.3), ("katsuura", "ackley", "grie_rosen", "schwefel", "rastrigin")),
    18: ((0.2, 0.2, 0.2, 0.2, 0.2), ("ellips", "ackley", "rastrigin", "hgbat", "discus")),
    19: ((0.2, 0.2, 0.2, 0.2, 0.2), ("bent_cigar", "rastrigin", "grie_rosen", "weierstrass", "escaffer6")),
    20: ((0.1, 0.1, 0.2, 0.2, 0.2, 0.2), ("hgbat", "katsuura", "ackley", "rastrigin", "schwefel", "schaffer_f7")),
}


@functools.lru_cache(maxsize=None)
def hybrid_groups(hid: int, nx: int):
    """G_nx[i] = ceil(Gp[i]*nx) for i < N-1, last = remainder; G = start offsets."""
    gp = HYBRID[hid][0]
    sizes = [int(math.ceil(p * nx)) for p in gp[:-1]]
    sizes.append(nx - sum(sizes))
    starts = [0]
    for s in sizes[:-1]:
        starts.append(starts[-1] + s)
    return tuple(starts), tuple(sizes)


def hybrid(X, o, M, S, hid):
    """hfXX(x, f, nx, Os, Mr, S, s_flag=1, r_flag=1)."""
    starts, sizes = hybrid_groups(hid, X.shape[1])
    Y = ((X - o) * 1.0) @ M.T
    Y = Y[:, S]                       # y[i] = z[S[i]-1]
    f = 0.0
    for name, g0, gn in zip(HYBRID[hid][1], starts, sizes):
        seg = Y[:, g0:g0 + gn]
        if name == "schaffer_f7":
            fit = k_schaffer_f7(Y[:, :gn])          # C reads y[0..gn-1], not the segment
        elif name == "bi_rastrigin":
            fit = k_bi_rastrigin(seg, o[:gn], None)  # sign flip by Os[0..gn-1]; no rotation
        else:
            fit = KERNEL[name](seg * RATE[name])     # sub-function called with s_flag=r_flag=0
        f = f + fit
    return f


# ----------------------------------------------------------------------------------------
# composition functions cf01..cf10 (F21..F30)
# ----------------------------------------------------------------------------------------
# (delta, bias, [(basic function, lambda as (num, den) meaning fit = num*fit/den, or None)])
COMPOSITION = {
    21: ((10, 20, 30), (0, 100, 200),
         [("rosenbrock", None), ("ellips", (10000, 1e+10)), ("rastrigin", None)]),
    22: ((10, 20, 30), (0, 100, 200),
         [("rastrigin", None), ("griewank", (1000, 100)), ("schwefel", None)]),
    23: ((10, 20, 30, 40), (0, 100, 200, 300),
         [("rosenbrock", None), ("ackley", (1000, 100)), ("schwefel", None), ("rastrigin", None)]),
    24: ((10, 20, 30, 40), (0, 100, 200, 300),
         [("ackley", (1000, 100)), ("ellips", (10000, 1e+10)), ("griewank", (1000, 100)), ("rastrigin", None)]),
    25: ((10, 20, 30, 40, 50), (0, 100, 200, 300, 400),
         [("rastrigin", (10000, 1e+3)), ("happycat", (1000, 1e+3)), ("ackley", (1000, 100)),
          ("discus", (10000, 1e+10)), ("rosenbrock", None)]),
    26: ((10, 20, 20, 30, 40), (0, 100, 200, 300, 400),
         [("escaffer6", (10000, 2e+7)), ("schwefel", None), ("griewank", (1000, 100)),
          ("rosenbrock", None), ("rastrigin", (10000, 1e+3))]),
    27: ((10, 20, 30, 40, 50, 60), (0, 100, 200, 300, 400, 500),
         [("hgbat", (10000, 1000)), ("rastrigin", (10000, 1e+3)), ("schwefel", (10000, 4e+3)),
          ("bent_cigar", (10000, 1e+30)), ("ellips", (10000, 1e+10)), ("escaffer6", (10000, 2e+7))]),
    28: ((10, 20, 30, 40, 50, 60), (0, 100, 200, 300, 400, 500),
         [("ackley", (1000, 100)), ("griewank", (1000, 100)), ("discus", (10000, 1e+10)),
          ("rosenbrock", None), ("happycat", (1000, 1e+3)), ("escaffer6", (10000, 2e+7))]),
    29: ((10, 30, 50), (0, 100, 200), [(("hf", 15), None), (("hf", 16), None), (("hf", 17), None)]),
    30: ((10, 30, 50), (0, 100, 200), [(("hf", 15), None), (("hf", 18), None), (("hf", 19), None)]),
}


def cf_cal(X, O, delta, bias, fits):
    n, nx = X.shape
    k = len(fits)
    W = np.empty((n, k))
    F = np.empty((n, k))
    for i in range(k):
        F[:, i] = fits[i] + bias[i]
        d2 = ((X - O[i]) ** 2).sum(axis=1)
        safe = np.where(d2 != 0, d2, 1.0)
        w = (1.0 / safe) ** 0.5 * np.exp(-safe / 2.0 / nx / (float(delta[i]) ** 2))
        W[:, i] = np.where(d2 != 0, w, INF)
    zero = W.max(axis=1) == 0      # all weights underflowed: C sets w_i = 1, w_sum = cf_num
    if np.any(zero):
        W[zero] = 1.0
    wsum = W.sum(axis=1)
    return ((W / wsum[:, None]) * F).sum(axis=1)


def composition(X, O, M, S, cid):
    delta, bias, comps = COMPOSITION[cid]
    fits = []
    for i, (name, lam) in enumerate(comps):
        if isinstance(name, tuple):   # hybrid component: hfXX(x, ., nx, &Os[i*nx], &Mr[i*nx*nx], &SS[i*nx], 1, 1)
            fit = hybrid(X, O[i], M[i], S[i], name[1])
        else:
            fit = basic_sr(X, O[i], M[i], name)
        if lam is not None:
            fit = lam[0] * fit / lam[1]
        fits.append(fit)
    return cf_cal(X, O, delta, bias, fits)


# ----------------------------------------------------------------------------------------
# public API
# ----------------------------------------------------------------------------------------
_SIMPLE = {1: "bent_cigar", 3: "zakharov", 4: "rosenbrock", 5: "rastrigin", 6: "schaffer_f7",
           7: "bi_rastrigin", 8: "rastrigin", 9: "levy", 10: "schwefel"}


def _category(fid: int) -> str:
    if fid <= 3:
        return "unimodal"
    if fid <= 10:
        return "simple multimodal"
    if fid <= 20:
        return "hybrid"
    return "composition"


def make_function(fid: int, dim: int):
    """Return the raw vectorised objective f(X) -> (n,) including the bias 100*fid."""
    o, M, S = load_data(fid, dim)
    bias = 100.0 * fid
    if fid <= 10:
        name = _SIMPLE[fid]

        def core(X):
            return basic_sr(X, o, M, name)
    elif fid <= 20:
        def core(X):
            return hybrid(X, o, M, S, fid)
    else:
        def core(X):
            return composition(X, o, M, S, fid)

    def f(X):
        X = np.asarray(X, dtype=float)
        if X.ndim == 1:
            X = X[None, :]
        if X.shape[1] != dim:
            raise ValueError(f"CEC2017 F{fid} expects {dim} columns, got {X.shape[1]}")
        return core(X) + bias

    return f


def get_problem(fid: int, dim: int) -> Problem:
    """CEC2017 problem F<fid> in dimension ``dim`` (lb=-100, ub=100, f_opt=100*fid)."""
    fid, dim = int(fid), int(dim)
    f = make_function(fid, dim)
    o, _, _ = load_data(fid, dim)
    x_opt = np.array(o if fid <= 20 else o[0])
    return Problem(name=f"CEC2017-F{fid}", dim=dim, lb=LB, ub=UB, f=f, f_opt=100.0 * fid,
                   meta={"suite": "CEC2017", "fid": fid, "category": _category(fid),
                         "title": NAMES[fid], "shift": x_opt,
                         "note": ("f(shift) != f_opt for F9 (official Levy has its minimum at "
                                  "x = o + M^-1 1)") if fid == 9 else ""})


def all_problems(dim: int):
    return [get_problem(fid, dim) for fid in FIDS]
