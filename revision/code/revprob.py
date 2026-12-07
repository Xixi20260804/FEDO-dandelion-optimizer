"""Problem builders for the revision experiments (same models and decoders as the submission)."""
from __future__ import annotations

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
STUDY = os.path.normpath(os.path.join(HERE, "..", "..", "code"))
for p in (HERE, STUDY):
    if p not in sys.path:
        sys.path.insert(0, p)

FUNCS = ["sphere", "ellipsoid", "rastrigin", "ackley"]


def _rot_funcs(kind, D, o):
    """The four rotated functions of Section 3.1 (diag_shift.py), optimum at o."""
    rng = np.random.default_rng(2024 + D)
    s = rng.choice([-1.0, 1.0], size=D)
    Q, _ = np.linalg.qr(rng.standard_normal((D, D)))
    cond = 10.0 ** (6.0 * np.arange(D) / max(1, D - 1))
    o = o(s) if callable(o) else o

    def z(X):
        return (X - o) @ Q.T

    if kind == "sphere":
        f = lambda X: np.sum(z(X) ** 2, axis=1)
    elif kind == "ellipsoid":
        f = lambda X: np.sum(cond * z(X) ** 2, axis=1)
    elif kind == "rastrigin":
        def f(X):
            Z = 0.0512 * z(X)
            return np.sum(Z ** 2 - 10.0 * np.cos(2 * np.pi * Z) + 10.0, axis=1)
    elif kind == "ackley":
        def f(X):
            Z = 0.32768 * z(X)
            return (-20.0 * np.exp(-0.2 * np.sqrt(np.mean(Z ** 2, axis=1)))
                    - np.exp(np.mean(np.cos(2 * np.pi * Z), axis=1)) + 20.0 + np.e)
    else:
        raise ValueError(kind)
    return f, s


_CEC14 = None


def _cec14_lib():
    """The official CEC2014 C code compiled as a DLL (cec14_official_build/BUILD.txt). The C code reads
    input_data/ relative to the working directory, so the calling process moves into the build folder
    (all paths of the runner are absolute)."""
    global _CEC14
    if _CEC14 is None:
        import ctypes
        build = os.path.join(HERE, "cec14_official_build")
        os.chdir(build)
        lib = ctypes.CDLL(os.path.join(build, "cec14.dll"))
        P = ctypes.POINTER(ctypes.c_double)
        lib.cec14.argtypes = [P, P, ctypes.c_int, ctypes.c_int, ctypes.c_int]
        lib.cec14.restype = None
        _CEC14 = (lib, P)
    return _CEC14


def cec14_problem(fnum, D):
    from fedo.core import Problem
    lib, P = _cec14_lib()

    def f(X):
        X = np.ascontiguousarray(np.atleast_2d(X), dtype=np.float64)
        out = np.zeros(X.shape[0])
        lib.cec14(X.ctypes.data_as(P), out.ctypes.data_as(P), X.shape[1], X.shape[0], int(fnum))
        return out

    return Problem(f"C14F{fnum}", D, -100.0, 100.0, f, f_opt=100.0 * fnum)


def make(pdef):
    """pdef is a tuple; the first element names the family."""
    from fedo.core import Problem
    fam = pdef[0]
    if fam == "cec":
        from fedo.cec2017 import get_problem
        return get_problem(int(pdef[1]), int(pdef[2]))
    if fam == "cec14":  # official CEC2014 C code
        return cec14_problem(int(pdef[1]), int(pdef[2]))
    if fam == "shift":  # fixed box [-100, 100]^D, optimum at r*s (Section 3.1)
        _, kind, D, r = pdef
        f, s = _rot_funcs(kind, D, lambda s_: r * s_)
        return Problem(f"{kind}_r{r}", D, -100.0, 100.0, f, f_opt=0.0)
    if fam == "cotrans":  # box, optimum and initial population translated together by c = r*s
        _, kind, D, r = pdef
        f, s = _rot_funcs(kind, D, lambda s_: r * s_)
        c = r * s
        return Problem(f"{kind}_ct{r}", D, -100.0 + c, 100.0 + c, f, f_opt=0.0)
    if fam == "dps":  # ("dps", name, n, seed, kw)
        from fedo.problems.dps import DPSInstance
        _, name, n, seed, kw = pdef
        return DPSInstance(n, seed, **dict(kw)).problem(name)
    if fam in ("vgpm", "vgpm_seeded"):  # ("vgpm", name, n, Q, seed, kw)
        from fedo.problems.vgpm import VGPMInstance
        _, name, n, Q, seed, kw = pdef
        return VGPMInstance(n, Q, seed, seed_rule=(fam == "vgpm_seeded"), **dict(kw)).problem(name)
    if fam in ("dps_e15", "vgpm_e15"):  # E15: generator and coefficient settings, see e15prob.py
        import e15prob
        return e15prob.make(pdef)
    raise ValueError(fam)
