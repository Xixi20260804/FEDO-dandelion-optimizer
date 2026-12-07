"""Secretary Bird Optimization Algorithm (SBOA).

Fu, Y.; Liu, D.; Chen, J.; He, L. Secretary bird optimization algorithm: a new metaheuristic
for solving global optimization problems. Artificial Intelligence Review 2024, 57 (5), 123.
https://doi.org/10.1007/s10462-024-10729-y

Reconstructed line by line from the official MATLAB code, MATLAB Central File Exchange
#164456 v1.0.0 (SBOA/SBOA.m, sha256 ae85ad40...9132; header lists the four authors).
Equations, FE accounting, schedule rule and deviations: _work/specs/sboa.md.

Per iteration t (official code):
  * x_best (Bast_P) is refreshed from the population once, at the start of the iteration;
  * hunting stage, chosen by t:  t < T/3 -> searching for prey (DE-like, Eq. 4);
    T/3 < t < 2T/3 -> consuming prey (Brownian, Eq. 7); otherwise -> attacking prey
    (Levy flight, Eq. 9); greedy selection with "<=" after each candidate;
  * escape stage: ONE r = rand per iteration selects C1 (camouflage) or C2 (run away) for
    the whole population; x_random is one member drawn after the hunting stage;
    greedy selection with "<=".
Stage 1 reads other members (X(r1), X(r2)) that may already have been replaced in the same
loop, so it is evaluated member by member; stages 2, 3 and the escape stage only read the
member itself and fixed copies (Bast_P, x_random), so they are evaluated as one batch, which
is exactly equivalent (same candidates, same FE order).

FE accounting: N at initialisation, 2N per iteration (constant), so the published t/T
schedule is kept with T = floor((max_fes - N) / (2N)).  The < 2N leftover FEs are spent in
one truncated extra iteration whose schedule value is clamped to t = T.
"""
import numpy as np

from fedo.core import init_uniform, levy


def optimise(ev, pop_size, rng, **params):
    N, D = int(pop_size), ev.dim
    lb, ub = ev.lb, ev.ub

    # ---- initialisation (N FEs) -------------------------------------------------------
    X = init_uniform(rng, N, lb, ub)
    fit = ev(X)
    if ev.exhausted:
        return
    T = max(1, ev.remaining // (2 * N))

    bast = X[int(np.argmin(fit))].copy()
    fbest = float(np.min(fit))
    t = 0
    while not ev.exhausted:
        t += 1
        tt = min(t, T)                      # truncated leftover iteration uses t = T
        CF = (1.0 - tt / T) ** (2.0 * tt / T)

        # update the global best (fbest) -- once per iteration, as in SBOA.m
        loc = int(np.argmin(fit))
        if t == 1:
            bast = X[loc].copy()
            fbest = float(fit[loc])
        elif fit[loc] < fbest:
            fbest = float(fit[loc])
            bast = X[loc].copy()

        # ---- hunting strategy (exploration) ---------------------------------------------
        if 3 * tt < T:                                   # t < T/3: searching for prey
            r1 = rng.integers(0, N, size=N)              # randi([1,Rn]), with replacement
            r2 = rng.integers(0, N, size=N)
            R1 = rng.random((N, D))
            for i in range(N):                           # sequential: X(r1), X(r2) may be new
                x1 = np.clip(X[i] + (X[r1[i]] - X[r2[i]]) * R1[i], lb, ub)   # Eq. (4)
                f1 = ev(x1[None, :])[0]
                if f1 <= fit[i]:                         # Eq. (5), "<=" as in SBOA.m
                    X[i] = x1
                    fit[i] = f1
                if ev.exhausted:
                    return
        else:
            if T < 3 * tt < 2 * T:                       # T/3 < t < 2T/3: consuming prey
                RB = rng.standard_normal((N, D))         # Eq. (6)
                X1 = bast + np.exp((tt / T) ** 4) * (RB - 0.5) * (bast - X)  # Eq. (7)
            else:                                        # otherwise: attacking prey
                RL = 0.5 * levy(rng, (N, D), beta=1.5)   # Eq. (11), Levy without the 0.01 of Eq. (12)
                X1 = bast + CF * X * RL                  # Eq. (9)
            X1 = np.clip(X1, lb, ub)
            f1 = ev(X1)
            acc = f1 <= fit                              # Eqs. (8), (10)
            X[acc] = X1[acc]
            fit[acc] = f1[acc]
            if ev.exhausted:
                return

        # ---- escape strategy (exploitation) ---------------------------------------------
        r = rng.random()                                 # one r per iteration
        xr = X[rng.integers(0, N)].copy()                # Xrandom = X(randperm(N,1),:)
        if r < 0.5:                                      # C1: camouflage
            RB = rng.random((N, D))                      # rand (uniform) in SBOA.m
            X2 = bast + (1.0 - tt / T) * (1.0 - tt / T) * (2.0 * RB - 1.0) * X   # Eq. (14) C1
        else:                                            # C2: fly or run away
            K = np.floor(1.0 + rng.random(N) + 0.5)      # Eq. (16): round(1+rand) in {1,2}
            R2 = rng.random((N, D))                      # rand (uniform) in SBOA.m
            X2 = X + R2 * (xr - K[:, None] * X)          # Eq. (14) C2
        X2 = np.clip(X2, lb, ub)
        f2 = ev(X2)
        acc = f2 <= fit                                  # Eq. (15), "<=" as in SBOA.m
        X[acc] = X2[acc]
        fit[acc] = f2[acc]
        ev.log_population(X)
