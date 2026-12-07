"""Modified Dandelion Optimizer (mDO).

Izci, D.; Hashim, F.A.; Mostafa, R.R.; Ekinci, S.; Smerat, A.; Migdady, H.;
Abualigah, L. Efficient Optimization of Engineering Problems With A Particular
Focus on High-Order IIR Modeling for System Identification Using Modified
Dandelion Optimizer. Optimal Control Applications and Methods 2025, 46(4),
1470-1510. doi:10.1002/oca.3274

No official code exists (data "available from the corresponding author upon
reasonable request"). Reconstructed from Section 4 (eqs. 18-24) and
Algorithm 1 of the paper; the rising stage inherited from DO (eqs. 4-13)
follows the official DO MATLAB code (fedo/algorithms/do.py). See
specs/mdo.md for the reading adopted for every ambiguity.

Default reading "B" (elitist), one iteration of Algorithm 1:
  4-5. agents' fitness is known; X_elite = best agent (no re-evaluation:
       re-evaluating identical points returns identical values)
  6.   rising stage of DO (sunny: eq. 4, rainy: eq. 10) -> X1 (trial base)
  7.   enhanced descending stage, eqs. 18-19            -> X2 (trial base)
  8.   exploration-exploitation phase, eqs. 20-21: trial U_i from X2_i,
       evaluate (N FEs), greedy against agent i
  9.   self-adaptive crossover, eqs. 22-23: V_i = U_i(1-Cr_i) + x_i^t Cr_i,
       evaluate (N FEs), eq. 24 picks the better of U_i and V_i, greedy
       against agent i
  10.  best-so-far kept
FEs: N (initial) + 2N per iteration -> T = floor((max_fes - N) / 2N).
The landing stage of DO (paper eq. 16) is not part of mDO's Algorithm 1 and
is not used by default; ``with_landing=True`` inserts it after eq. 18 (DO
order) for the sensitivity check described in the spec.

Reading "C" (``reading="C"``) is kept only for the sensitivity check
reported in the spec: agents stay at the descended position X2 when the
greedy test fails, fitness is re-evaluated at the top of every iteration
(Algorithm 1, step 4), 3N FEs per iteration.
"""
import numpy as np

from fedo.core import init_uniform
from fedo.algorithms.do import rising, landing, schedule_T


def _trials(rng, X, elite, tt, T, lb, ub, with_landing=False):
    """Steps 6-8 (trial generation): rising, eq. 18, [eq. 16], eq. 20."""
    N, D = X.shape
    X1, alpha, beta = rising(rng, X, tt, T, lb, ub)             # step 6 (DO.m)
    phi = 2.0 * rng.random(D) - 1.0                             # eq. (19)
    X_mean = X1.sum(axis=0) / N
    X2 = np.clip(X1 - phi * alpha * beta * (X_mean - X1), lb, ub)   # eq. (18)
    if with_landing:   # NOT in Algorithm 1; sensitivity option only (see spec)
        X2 = landing(rng, X2, elite, alpha, 2.0 * tt / T, lb, ub)   # eq. (16)
    F = np.where(rng.random(N) < 0.5, 1.0, -1.0)[:, None]       # eq. (21)
    rn = rng.standard_normal(N)[:, None]
    r = rng.integers(0, N, size=N)
    U = X2 + F * alpha * rn * (X2[r] - X2) + F * phi * alpha * np.abs(elite - X2)  # eq. (20)
    return X2, np.clip(U, lb, ub)


def _crossover(U, Xt, fXt, lb, ub):
    """Eqs. (22)-(23): Cr_i = 0.8 + 0.2 (f_i - f_best)/(f_worst - f_best)."""
    fbest, fworst = fXt.min(), fXt.max()
    ratio = (fXt - fbest) / (fworst - fbest) if fworst > fbest else np.zeros_like(fXt)
    Cr = (0.8 + 0.2 * ratio)[:, None]
    return np.clip(U * (1.0 - Cr) + Xt * Cr, lb, ub)


def optimise(ev, pop_size, rng, reading="B", with_landing=False, **params):
    if reading not in ("B", "C"):
        raise ValueError("reading must be 'B' (default) or 'C'")
    lb, ub = ev.lb, ev.ub
    N = int(pop_size)
    X = init_uniform(rng, N, lb, ub)

    if reading == "B":
        fX = ev(X)
        T = schedule_T(ev.max_fes, N, 2 * N)
        t = 1
        while not ev.exhausted:
            tt = min(t, T)
            elite = X[int(np.argmin(fX))].copy()                # step 5
            Xt, fXt = X.copy(), fX.copy()                       # x_i^t, f(x_i^t)
            _, U = _trials(rng, X, elite, tt, T, lb, ub, with_landing)
            fU = ev(U)                                          # step 8
            acc = fU < fX
            X = np.where(acc[:, None], U, X)
            fX = np.where(acc, fU, fX)
            if ev.exhausted:
                break
            V = _crossover(U, Xt, fXt, lb, ub)                  # step 9
            fV = ev(V)
            pickU = fU < fV                                     # eq. (24)
            Wn = np.where(pickU[:, None], U, V)
            fW = np.where(pickU, fU, fV)
            acc = fW < fX
            X = np.where(acc[:, None], Wn, X)
            fX = np.where(acc, fW, fX)
            ev.log_population(X)
            t += 1
        return

    # reading "C": literal in-place pattern with stale fitness (sensitivity only)
    T = schedule_T(ev.max_fes, 0, 3 * N)
    t = 1
    while not ev.exhausted:
        tt = min(t, T)
        fX = ev(X)                                              # step 4
        if ev.exhausted:
            break
        Xt, fXt = X.copy(), fX.copy()
        elite = X[int(np.argmin(fX))].copy()
        X2, U = _trials(rng, X, elite, tt, T, lb, ub, with_landing)
        fU = ev(U)
        acc = fU < fX
        cur = np.where(acc[:, None], U, X2)
        fcur = np.where(acc, fU, fX)
        if ev.exhausted:
            break
        V = _crossover(U, Xt, fXt, lb, ub)
        fV = ev(V)
        pickU = fU < fV
        Wn = np.where(pickU[:, None], U, V)
        fW = np.where(pickU, fU, fV)
        acc = fW < fcur
        X = np.where(acc[:, None], Wn, cur)
        ev.log_population(X)
        t += 1
