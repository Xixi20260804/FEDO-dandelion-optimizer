"""Black-winged Kite Algorithm (BKA).

Wang, J.; Wang, W.-c.; Hu, X.-x.; Qiu, L.; Zang, H.-f. Black-winged kite algorithm: a
nature-inspired meta-heuristic for solving benchmark functions and engineering problems.
Artificial Intelligence Review 2024, 57 (4), 98. https://doi.org/10.1007/s10462-024-10723-4

Reconstructed line by line from the official MATLAB code, MATLAB Central File Exchange
#161401 v1.1.2 by Wen-chuan Wang ("Black-winged Kite Algorithm (BKA)/BKA.m",
sha256 46c7455a...39d1).  Equations, FE accounting and deviations: _work/specs/bka.md.

Official semantics kept:
  * p = 0.9 and ONE r = rand drawn once per run (before initialisation): r selects the
    attack rule for the whole run (p < r -> deterministic scaling, else uniform jitter)
    and fixes m = 2*sin(r + pi/2) in the migration rule;
  * the leader is the best member at the start of the iteration (fixed for the iteration);
  * members are processed sequentially: attack -> evaluate -> greedy (strict "<") ->
    migration (compares the member's current fitness with that of a random member s, whose
    fitness may already reflect this iteration's updates) -> evaluate -> greedy;
  * the Cauchy factor is ONE scalar per member and iteration (BKA.m uses
    cauchy_value(:,dim), i.e. only the last of dim draws), not one per dimension;
  * boundary handling by clipping.
FE accounting: N at initialisation, 2N per iteration (constant), so the published t/T in
n = 0.05*exp(-2(t/T)^2) is kept with T = floor((max_fes - N) / (2N)); the < 2N leftover FEs
are spent in one truncated extra iteration whose schedule value is clamped to t = T.
"""
import numpy as np

from fedo.core import init_uniform


def optimise(ev, pop_size, rng, p=0.9, **params):
    N, D = int(pop_size), ev.dim
    lb, ub = ev.lb, ev.ub

    r = rng.random()                         # "p=0.9; r=rand;" -- once per run, before init
    X = init_uniform(rng, N, lb, ub)
    fit = ev(X)
    if ev.exhausted:
        return
    T = max(1, ev.remaining // (2 * N))
    m = 2.0 * np.sin(r + np.pi / 2.0)        # Eq. (8), constant because r is constant
    scale_attack = p < r                     # branch of Eq. (5), fixed for the whole run

    t = 0
    while not ev.exhausted:
        t += 1
        tt = min(t, T)                       # truncated leftover iteration uses t = T
        n = 0.05 * np.exp(-2.0 * (tt / T) ** 2)          # Eq. (6)

        il = int(np.argmin(fit))             # sort(XFit) -> first index of the minimum
        leader = X[il].copy()                # XLeader_Pos, fixed during the iteration

        # Attack candidates depend only on the member's own start-of-iteration position,
        # so they can be generated for all members at once (identical to the per-member loop).
        if scale_attack:
            XA = X + n * (1.0 + np.sin(r)) * X                         # Eq. (5), p < r
        else:
            XA = X * (n * (2.0 * rng.random((N, D)) - 1.0) + 1.0)      # Eq. (5), else
        XA = np.clip(XA, lb, ub)
        s_idx = rng.integers(0, N, size=N)                             # randi([1,30]) in BKA.m
        cauchy = np.tan((rng.random(N) - 0.5) * np.pi)                 # scalar C(0,1) per member

        for i in range(N):
            # ---- attacking behaviour + greedy selection --------------------------------
            fa = ev(XA[i:i + 1])[0]
            if fa < fit[i]:
                X[i] = XA[i]
                fit[i] = fa
            if ev.exhausted:
                return
            # ---- migration behaviour (Eq. 7) + greedy selection -----------------------
            if fit[i] < fit[s_idx[i]]:
                xm = X[i] + cauchy[i] * (X[i] - leader)
            else:
                xm = X[i] + cauchy[i] * (leader - m * X[i])
            xm = np.clip(xm, lb, ub)
            fm = ev(xm[None, :])[0]
            if fm < fit[i]:
                X[i] = xm
                fit[i] = fm
            if ev.exhausted:
                return
        ev.log_population(X)
