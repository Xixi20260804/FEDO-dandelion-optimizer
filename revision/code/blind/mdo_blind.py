"""mDO, blind second reading (rev1). Written from the paper only, before the
project's existing reconstruction (_work/code/fedo/algorithms/mdo.py) was read.

Izci, D.; Hashim, F.A.; Mostafa, R.R.; Ekinci, S.; Smerat, A.; Migdady, H.;
Abualigah, L. Efficient Optimization of Engineering Problems With A Particular
Focus on High-Order IIR Modeling for System Identification Using Modified
Dandelion Optimizer. Optimal Control Applications and Methods 2025, 46(4),
1470-1510. doi:10.1002/oca.3274 (version of record, pp. 1474-1476:
eqs. 3-24 and Algorithm 1).

Reading implemented (defaults; summarised below)
  per iteration t = 1..T-1 (Algorithm 1: "while (t < T)"):
    1. rising stage of DO, eqs. (4)-(13), clip            -> X1 (not evaluated)
    2. enhanced descending, eqs. (18)-(19), clip            -> X2 (not evaluated)
         X2 = X1 - phi * alpha * beta * (mean(X1) - X1),
         phi = 2 rand(1, D) - 1 (one row per iteration), beta ~ N(0,1)^(N x D)
       (no landing stage: Algorithm 1 has none)
    3. exploration-exploitation, eqs. (20)-(21), clip, evaluate (N FEs) -> Y1
         Y1_i = X2_i + F_i alpha randn_i (X2_r - X2_i) + F_i phi alpha |E - X2_i|
         F_i = +-1, randn_i scalar, r != i random, E = elite
       greedy: keep Y1_i if better than the stored X_i
    4. self-adaptive crossover, eqs. (22)-(24), evaluate (N FEs)
         Y2_i = Y1_i (1 - Cr_i) + X_i Cr_i,
         Cr_i = 0.8 + 0.2 (f(X_i) - f_best) / (f_worst - f_best)   (eq. 23 as printed)
       eq. (24) best of (Y1_i, Y2_i), then greedy against the current member
    5. elite = best-so-far
  FEs: N for the initial population, 2N per iteration.

Base DO operators (rising stage, lognormal pdf, Levy) are taken from
fedo.algorithms.do (the project's DO.m translation), which the task allows.
Options switch the main ambiguities to their alternative readings:
  phi_per_agent   : draw phi = 2 rand(1, D) - 1 separately for every agent
  landing         : keep DO's landing stage (eq. 16-17) between eq. (18) and eq. (20)
  cr_text_range   : Cr in [0.2, 0.8] as the text says (Cr = 0.2 + 0.6 * ratio)
  n_iter          : fix the number of main iterations (paper protocol: 1000);
                    by default it is derived from the FE budget.
"""
from math import pi

import numpy as np

from fedo.core import init_uniform
from fedo.algorithms.do import lognpdf01, landing as do_landing


def _rising(rng, X, alpha, t, T, lb, ub):
    """DO rising stage, eqs. (4)-(13) of the mDO paper (= DO.m)."""
    N, D = X.shape
    q = (t - 1) ** 2 / (T - 1) ** 2 + 1.0          # eq. (12) simplified
    k = 1.0 - rng.random() * q                       # eq. (11)
    if rng.standard_normal() < 1.5:                  # eq. (13): one randn per iteration
        lamb = np.abs(rng.standard_normal((N, D)))
        theta = (2.0 * rng.random(N) - 1.0) * pi    # theta in [-pi, pi]
        r = np.exp(-theta)                           # eq. (7)
        vx = r * np.cos(theta)                       # eq. (8)
        vy = r * np.sin(theta)                       # eq. (9)
        Xs = rng.random((N, D)) * (ub - lb) + lb     # eq. (5), one rand(1, Dim) per agent
        X1 = X + (alpha * vx * vy)[:, None] * lognpdf01(lamb) * (Xs - X)   # eq. (4)
    else:
        X1 = X * k                                   # eq. (10)
    return np.clip(X1, lb, ub)


def optimise(ev, pop_size, rng, phi_per_agent=False, landing=False,
             cr_text_range=False, n_iter=None, **params):
    lb, ub = ev.lb, ev.ub
    N = int(pop_size)
    D = ev.dim
    X = init_uniform(rng, N, lb, ub)                 # eq. (3)
    fit = ev(X)
    ib = int(np.argmin(fit))
    E, fE = X[ib].copy(), float(fit[ib])

    # 2N FEs per iteration (eq. 20 trial + crossover trial)
    if n_iter is None:
        n_iter = max(1, (ev.max_fes - N) // (2 * N))
    T = int(n_iter) + 1                              # loop t = 1..T-1
    t = 1
    idx = np.arange(N)
    while not ev.exhausted:
        tt = min(t, T - 1)
        alpha = rng.random() * (tt ** 2 / T ** 2 - 2.0 * tt / T + 1.0)   # eq. (6)

        # --- rising stage (DO) ---
        X1 = _rising(rng, X, alpha, tt, T, lb, ub)

        # --- enhanced descending stage, eqs. (18)-(19) ---
        beta = rng.standard_normal((N, D))           # Brownian motion beta_t
        phi = 2.0 * rng.random((N if phi_per_agent else 1, D)) - 1.0
        Xmean = X1.mean(axis=0)
        X2 = np.clip(X1 - phi * alpha * beta * (Xmean - X1), lb, ub)

        if landing:  # alternative reading: DO landing kept (eqs. 16-17)
            X2 = do_landing(rng, X2, E, alpha, 2.0 * tt / T, lb, ub)

        # --- new exploration-exploitation phase, eqs. (20)-(21) ---
        F = np.where(rng.random(N) < 0.5, -1.0, 1.0)[:, None]
        rn = rng.standard_normal(N)[:, None]
        r = rng.integers(0, N - 1, size=N)
        r = r + (r >= idx)                            # random partner r != i
        Y1 = X2 + F * alpha * rn * (X2[r] - X2) + F * phi * alpha * np.abs(E - X2)
        Y1 = np.clip(Y1, lb, ub)
        f1 = ev(Y1)
        # greedy selection against the stored (evaluated) member
        better1 = f1 < fit
        Xsel = np.where(better1[:, None], Y1, X)
        fsel = np.where(better1, f1, fit)

        # --- self-adaptive crossover, eqs. (22)-(24) ---
        fb, fw = float(fit.min()), float(fit.max())
        ratio = (fit - fb) / (fw - fb) if fw > fb else np.zeros(N)
        Cr = (0.2 + 0.6 * ratio) if cr_text_range else (0.8 + 0.2 * ratio)
        Y2 = Y1 * (1.0 - Cr)[:, None] + X * Cr[:, None]   # convex: stays in the box
        f2 = ev(Y2)
        # eq. (24): best of (Y1, Y2); then greedy against the current member
        use2 = f2 < f1
        Ynew = np.where(use2[:, None], Y2, Y1)
        fnew = np.where(use2, f2, f1)
        better = fnew < fsel
        X = np.where(better[:, None], Ynew, Xsel)
        fit = np.where(better, fnew, fsel)

        ib = int(np.argmin(fit))
        if fit[ib] < fE:
            E, fE = X[ib].copy(), float(fit[ib])
        ev.log_population(X)
        t += 1
