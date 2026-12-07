"""jSO: improved iL-SHADE with weighted current-to-pBest-w/1/bin mutation.

Reference
    J. Brest, M. S. Maucec, B. Boskovic, "Single objective real-parameter
    optimization: Algorithm jSO", 2017 IEEE Congress on Evolutionary Computation
    (CEC), Donostia, San Sebastian, Spain, 2017, pp. 1311-1318.
    doi:10.1109/CEC.2017.7969456

Reconstructed from the authors' C++ reference code for the CEC 2017 competition
(README "Author: Janez Brest, Date: May 29, 2017"; files main.cc, lshade.cc,
search_algorithm.cc, de.h, derived from Tanabe's L-SHADE 1.0 code).  The code is
followed wherever it differs from the paper; see specs/jso.md.

Population sizing is part of the published method:
N_init = round(25 ln(D) sqrt(D)), N_min = 4, linear reduction driven by FEs.
The ``pop_size`` argument of the common API is ignored.

jSO-specific rules (all thresholds on nfes / max_nfes, as in the reference code)
  * memories M_F = 0.3, M_CR = 0.8 initially, H = 5; when the randomly chosen
    memory index is the last one (H-1) the means are fixed to mu_F = mu_CR = 0.9;
  * CR := max(CR, 0.7) while nfes < 0.25 max_nfes, CR := max(CR, 0.6) while
    nfes < 0.5 max_nfes; F := min(F, 0.7) while nfes < 0.6 max_nfes;
  * mutation v = x + Fw (x_pbest - x) + F (x_r1 - x~_r2) with
    Fw = 0.7F (nfes < 0.2 max), 0.8F (nfes < 0.4 max), 1.2F otherwise;
  * x_pbest != x_i is enforced while nfes < 0.5 max_nfes;
  * memory update M_k := (mean_WL(S) + M_k_old) / 2;
  * after each LPSR step p := 0.25 (1 - 0.5 nfes / max_nfes)  (0.25 -> 0.125);
  * archive rate 1 (|A| = N), the beaten parent is archived (jSO fixed the
    archive order of the L-SHADE 1.0 code).
"""
from __future__ import annotations

import math

import numpy as np

from fedo.core import init_uniform


def _cround(x: float) -> int:
    """C/C++ ``round`` (half away from zero) for the non-negative values used here."""
    return int(np.floor(x + 0.5))


def _assign_random_slots(archive, rows, arc_size, rng):
    """Sequential ``archive[rand() % arc_size] = x`` for every row (last write wins)."""
    slots = rng.integers(0, arc_size, size=rows.shape[0])
    rev = slots[::-1]
    uniq, first_in_rev = np.unique(rev, return_index=True)
    last_idx = rows.shape[0] - 1 - first_in_rev
    archive[uniq] = rows[last_idx]


def optimise(ev, pop_size, rng, r_ninit=25.0, n_min=4, memory_size=5,
             arc_rate=1.0, p_best_rate=0.25, **params):
    D = ev.dim
    lb, ub = ev.lb, ev.ub
    max_fes = float(ev.max_fes)
    H = int(memory_size)

    # ---- initialisation (main.cc: (int)round(sqrt(D) * log(D) * 25)) ----
    NP = _cround(math.sqrt(D) * math.log(D) * r_ninit)
    NP = max(NP, n_min)  # guard for D = 1 (log(1) = 0); inactive for D >= 2
    N_init = NP
    X = init_uniform(rng, NP, lb, ub)
    fit = ev(X)
    ev.log_population(X)
    if ev.exhausted:
        return

    arc_size = _cround(NP * arc_rate)
    archive = np.empty((max(arc_size, 1), D))
    arc_count = 0

    M_F = np.full(H, 0.3)
    M_CR = np.full(H, 0.8)
    k = 0
    p_rate = p_best_rate
    p_num = _cround(NP * p_rate)

    while not ev.exhausted:
        nfes = ev.fes                     # FE counter at the start of the generation
        ar = np.arange(NP)
        order = np.argsort(fit, kind="stable")

        # ---- control parameters ----
        r = rng.integers(0, H, size=NP)
        last = r == H - 1
        mu_f = np.where(last, 0.9, M_F[r])
        mu_cr = np.where(last, 0.9, M_CR[r])
        CR = np.clip(rng.normal(mu_cr, 0.1), 0.0, 1.0)
        CR[mu_cr < 0.0] = 0.0                       # terminal value
        if nfes < 0.25 * max_fes:
            CR = np.maximum(CR, 0.7)
        if nfes < 0.50 * max_fes:
            CR = np.maximum(CR, 0.6)
        F = mu_f + 0.1 * np.tan(np.pi * (rng.random(NP) - 0.5))
        bad = F <= 0.0
        while bad.any():
            F[bad] = mu_f[bad] + 0.1 * np.tan(np.pi * (rng.random(bad.sum()) - 0.5))
            bad = F <= 0.0
        F = np.minimum(F, 1.0)
        if nfes < 0.6 * max_fes:
            F = np.minimum(F, 0.7)

        # ---- p-best selection (redraw if p-best == target during the first half) ----
        pbest = order[rng.integers(0, p_num, size=NP)]
        if nfes < 0.5 * max_fes:
            bad = pbest == ar
            guard = 0
            while bad.any():
                pbest[bad] = order[rng.integers(0, p_num, size=bad.sum())]
                bad = pbest == ar
                guard += 1
                if guard > 10000:   # only reachable if p_num == 1 (never in practice)
                    break

        # ---- weighted mutation factor ----
        if nfes < 0.2 * max_fes:
            Fw = 0.7 * F
        elif nfes < 0.4 * max_fes:
            Fw = 0.8 * F
        else:
            Fw = 1.2 * F

        r1 = rng.integers(0, NP - 1, size=NP)
        r1 += (r1 >= ar)
        n_union = NP + arc_count
        r2 = rng.integers(0, n_union, size=NP)
        bad = (r2 == ar) | (r2 == r1)
        while bad.any():
            r2[bad] = rng.integers(0, n_union, size=bad.sum())
            bad = (r2 == ar) | (r2 == r1)
        PA = np.vstack((X, archive[:arc_count])) if arc_count else X
        V = X + Fw[:, None] * (X[pbest] - X) + F[:, None] * (X[r1] - PA[r2])

        mask = rng.random((NP, D)) < CR[:, None]
        mask[ar, rng.integers(0, D, size=NP)] = True
        U = np.where(mask, V, X)

        lo = U < lb
        hi = U > ub
        U = np.where(lo, (lb + X) / 2.0, U)
        U = np.where(hi, (ub + X) / 2.0, U)

        fu = ev(U)

        # ---- selection, archive (parent archived before replacement), success memory ----
        better = fu < fit
        replace = better | (fu == fit)
        idx_b = np.flatnonzero(better)
        if idx_b.size:
            if arc_size > 1:
                parents = X[idx_b]
                m = min(arc_size - arc_count, idx_b.size)
                if m > 0:
                    archive[arc_count:arc_count + m] = parents[:m]
                    arc_count += m
                if m < idx_b.size:
                    _assign_random_slots(archive, parents[m:], arc_size, rng)
            S_F = F[idx_b]
            S_CR = CR[idx_b]
            df = np.abs(fit[idx_b] - fu[idx_b])
        X = np.where(replace[:, None], U, X)
        fit = np.where(replace, fu, fit)
        ev.log_population(X)

        if idx_b.size:
            old_f, old_cr = M_F[k], M_CR[k]
            tot = df.sum()
            if not np.isfinite(tot) or tot <= 0.0:  # robustness guard (non-finite parents only)
                w = np.full(idx_b.size, 1.0 / idx_b.size)
            else:
                w = df / tot
            mf = np.sum(w * S_F * S_F) / np.sum(w * S_F)
            s_cr = np.sum(w * S_CR)
            mcr = -1.0 if s_cr == 0.0 else np.sum(w * S_CR * S_CR) / s_cr
            M_F[k] = (mf + old_f) / 2.0
            M_CR[k] = (mcr + old_cr) / 2.0
            k = (k + 1) % H

        if ev.exhausted:
            break

        # ---- LPSR ----
        plan = _cround((n_min - N_init) / max_fes * ev.fes + N_init)
        if NP > plan:
            red = NP - plan
            if NP - red < n_min:
                red = NP - n_min
            worst = np.argsort(-fit, kind="stable")[:red]
            keep = np.ones(NP, dtype=bool)
            keep[worst] = False
            X = X[keep]
            fit = fit[keep]
            NP = X.shape[0]
            arc_size = int(NP * arc_rate)
            arc_count = min(arc_count, arc_size)
            p_rate = p_best_rate * (1.0 - 0.5 * ev.fes / max_fes)
            p_num = _cround(NP * p_rate)
            if p_num <= 1:
                p_num = 2
