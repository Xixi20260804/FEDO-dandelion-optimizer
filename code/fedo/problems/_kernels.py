"""Compiled decoders (numba) for the two application models.

They reproduce the reference NumPy decoders in dps.py / vgpm.py exactly (checked in
tests/test_kernels.py); they only remove the Python-loop overhead that dominates when
an optimiser evaluates one candidate at a time.
"""
import os
import sys

import numpy as np


def _ensure_msvc_runtime():
    """numba's extension modules need the Microsoft C++ runtime (msvcp140.dll). On a Windows
    machine without the system-wide Visual C++ Redistributable, point the DLL search at a
    directory that ships a copy: FEDO_DLL_DIR if set, else the PyMuPDF package directory."""
    if sys.platform != "win32":
        return
    import ctypes
    try:
        ctypes.WinDLL("msvcp140.dll")
        return
    except OSError:
        pass
    import importlib.util
    cands = [os.environ.get("FEDO_DLL_DIR")]
    spec = importlib.util.find_spec("pymupdf")
    if spec is not None and spec.submodule_search_locations:
        cands.append(list(spec.submodule_search_locations)[0])
    for d in cands:
        if d and os.path.isfile(os.path.join(d, "msvcp140.dll")):
            os.add_dll_directory(d)
            return


_ensure_msvc_runtime()
from numba import njit  # noqa: E402


@njit(cache=True)
def dps_decode(choice, order, menu, cap):
    n, N = choice.shape
    L, T = menu.shape[1], menu.shape[2]
    K = cap.shape[0]
    A = np.zeros((n, N, T), np.int64)
    for r in range(n):
        used = np.zeros((T, K), np.int64)
        for s in range(N):
            i = order[r, s]
            picked = -1
            for o in range(L):
                c = (choice[r, i] + o) % L
                fits = True
                for t in range(T):
                    k = menu[i, c, t]
                    if k != 0 and used[t, k] >= cap[k]:
                        fits = False
                        break
                if fits:
                    picked = c
                    break
            if picked >= 0:
                for t in range(T):
                    A[r, i, t] = menu[i, picked, t]
            else:
                c = choice[r, i]
                for t in range(T):
                    k = menu[i, c, t]
                    if k != 0 and used[t, k] >= cap[k]:
                        k = 0
                    A[r, i, t] = k
            for t in range(T):
                used[t, A[r, i, t]] += 1
    return A


@njit(cache=True)
def vgpm_decode(choice, order, cand, cap, global_order):
    n, N = choice.shape
    L = cand.shape[1]
    M = cap.shape[0]
    assign = np.full((n, N), -1, np.int64)
    for r in range(n):
        free = cap.copy()
        for s in range(N):
            i = order[r, s]
            start = choice[r, i]
            j = -1
            for o in range(L):
                jj = cand[i, (start + o) % L]
                if free[jj] > 0:
                    j = jj
                    break
            if j < 0:
                for m in range(M):
                    jj = global_order[i, m]
                    if free[jj] > 0:
                        j = jj
                        break
            assign[r, i] = j
            free[j] -= 1
    return assign
