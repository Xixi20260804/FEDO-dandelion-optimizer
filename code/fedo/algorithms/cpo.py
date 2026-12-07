"""Crested Porcupine Optimizer (CPO).

Abdel-Basset, M.; Mohamed, R.; Abouhawwash, M. Crested Porcupine Optimizer: A new
nature-inspired metaheuristic. Knowledge-Based Systems 2024, 284, 111257.
https://doi.org/10.1016/j.knosys.2023.111257

Reconstructed from the authors' MATLAB code ("CPO source code demo 1.0, Reda Mohamed
& Mohamed Abdel-Basset", CPO.m + main.m) and the paper's equations; see
specs/cpo.md for sources, equations and every deviation.

Semantics kept from the official code
  * one FE per porcupine step; porcupines are processed sequentially and the
    greedy (personal-best) replacement, the global best and the fitness vector
    are updated immediately, so later porcupines in the same sweep see them;
  * U1 = rand(1,D) > rand is drawn for every porcupine; tau8<tau9 -> exploration
    (tau6<tau7 -> 1st, else 2nd defence), otherwise exploitation (rand < Tf -> 3rd,
    else 4th defence); r2 (tau4 of Eq. 4th defence) is drawn once per sweep;
  * partner indices are randi(Pop_size): drawn with replacement from the first
    Pop_size (currently active) porcupines; S_i and M_i use the sum of the
    fitness of all N' porcupines (inactive ones are kept and return later);
  * out-of-bound components are re-initialised uniformly in [lb, ub];
  * cyclic population reduction is applied after each sweep.

Schedule / FE mapping: the official code already counts t in function
evaluations made after initialisation and Tmax is the FE budget of the main
loop, so here t = ev.fes - FEs(init) and Tmax = ev.max_fes - FEs(init) (the
FE-progress rule restricted to the main-loop budget). This drives gamma_t and the
cyclic population size N(t) with T cycles over the FE budget.

``variant``:
  * "code" (default): bit-faithful to the official CPO.m, including two operator
    precedence effects: ``U2 = rand(1,dim) < 0.5*2-1`` is always 0 (delta = 0) and
    the population formula uses ``rem(t,Tmax/T)/Tmax/T``.
  * "paper": delta in {-1, +1} (Eq. delta) and the paper's population formula
    N = N_min + (N' - N_min)(1 - (t % (Tmax/T)) / (Tmax/T)).
"""
import numpy as np

from fedo.core import init_uniform

_EPS = np.finfo(float).eps  # MATLAB eps


def optimise(ev, pop_size, rng, n_min=None, T=2, alpha=0.2, Tf=0.8,
             variant="code", **params):
    if variant not in ("code", "paper"):
        raise ValueError("variant must be 'code' or 'paper'")
    N0 = int(pop_size)                        # N' (initial population size)
    if n_min is None:
        # official code: N' = 130 (main.m), N_min = 120 -> keep the ratio 120/130
        n_min = int(round(N0 * 120.0 / 130.0))
    n_min = int(min(max(1, n_min), N0))
    lb, ub = ev.lb, ev.ub
    d = ev.dim
    span = ub - lb

    X = init_uniform(rng, N0, lb, ub)
    fitness = ev(X).astype(float)
    fes_init = ev.fes
    if ev.exhausted:
        return
    tmax = float(ev.max_fes - fes_init)     # main-loop FE budget (official Tmax)
    cycle = tmax / T                        # Tmax / T
    ib = int(np.argmin(fitness))
    gb_fit = float(fitness[ib])
    gb_sol = X[ib].copy()
    # X always equals the personal-best positions Xp after each step (the official
    # code reverts X(i,:) = Xp(i,:) on rejection), so one array suffices.
    pop = N0

    while not ev.exhausted:
        r2 = rng.random()
        n = pop
        # pre-draw every random number this sweep may need (same distributions as
        # the per-porcupine MATLAB calls, consumed in a fixed pattern)
        U1 = rng.random((n, d)) > rng.random((n, 1))
        explore = rng.random(n) < rng.random(n)        # tau8 < tau9
        first = rng.random(n) < rng.random(n)          # tau6 < tau7
        third = rng.random(n) < Tf                     # tau10 < Tf
        idx = rng.integers(0, n, size=(n, 3))          # randi(Pop_size) partners
        tau_n = rng.standard_normal(n)                 # randn (1st defence)
        tau_a = rng.random(n)                          # rand (2nd: tau3 / 1st: tau2)
        tau_g = rng.random(n)                          # rand inside gamma_t
        tau_s = rng.random(n)                          # rand in S = rand*U2
        if variant == "code":
            U2 = np.zeros((n, d))                      # rand(1,dim) < 0.5*2-1  -> 0
        else:
            U2 = np.where(rng.random((n, d)) < 0.5, 1.0, -1.0)
        Fr = rng.random((n, d))                        # rand(1,dim) in F_t
        Rb = rng.random((n, d))                        # boundary re-initialisation

        for i in range(n):
            xi = X[i]
            if explore[i]:
                if first[i]:   # 1st defence (sight), Eq. (3)
                    y = (xi + X[idx[i, 0]]) / 2.0
                    new = xi + tau_n[i] * np.abs(2.0 * tau_a[i] * gb_sol - y)
                else:          # 2nd defence (sound), Eq. (4)
                    y = (xi + X[idx[i, 0]]) / 2.0
                    u = U1[i]
                    new = np.where(u, xi, y + tau_a[i] * (X[idx[i, 1]] - X[idx[i, 2]]))
            else:
                t = ev.fes - fes_init
                ratio = t / tmax
                yt = 2.0 * tau_g[i] * (1.0 - ratio) ** ratio      # gamma_t
                S = tau_s[i] * U2[i]
                with np.errstate(over="ignore", invalid="ignore"):
                    st = np.exp(fitness[i] / (np.sum(fitness) + _EPS))
                if third[i]:   # 3rd defence (odour), Eq. (5)
                    S = S * yt * st
                    u = U1[i]
                    new = np.where(u, X[idx[i, 0]] + st * (X[idx[i, 1]] - X[idx[i, 2]]) - S, xi)
                else:          # 4th defence (physical attack), Eq. (6)
                    mt = st
                    vtp = X[idx[i, 0]]
                    Ft = Fr[i] * (mt * (-xi + vtp))
                    S = S * yt * Ft
                    new = (gb_sol + (alpha * (1.0 - r2) + r2) * (U2[i] * gb_sol - xi)) - S
            # boundary: re-initialise violating components uniformly (official code);
            # non-finite components are treated as violations
            bad = (new > ub) | (new < lb) | ~np.isfinite(new)
            if bad.any():
                new = np.where(bad, lb + Rb[i] * span, new)
            nF = ev(new[None, :])[0]
            if not (fitness[i] < nF):          # accept unless strictly worse
                X[i] = new
                fitness[i] = nF
                if nF <= gb_fit:
                    gb_fit = float(nF)
                    gb_sol = new.copy()
            if ev.exhausted:
                return
        # cyclic population reduction (after each sweep)
        t = ev.fes - fes_init
        if variant == "code":
            frac = (np.remainder(t, cycle) / tmax) / T
        else:
            frac = np.remainder(t, cycle) / cycle
        pop = int(np.fix(n_min + (N0 - n_min) * (1.0 - frac)))
        pop = min(max(pop, 1), N0)
        ev.log_population(X[:pop])
