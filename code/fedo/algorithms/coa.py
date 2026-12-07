"""Crayfish Optimization Algorithm (COA).

Jia, H.; Rao, H.; Wen, C.; Mirjalili, S. Crayfish optimization algorithm.
Artificial Intelligence Review 2023, 56 (Suppl. 2), 1919-1979.
https://doi.org/10.1007/s10462-023-10567-4

Reconstructed line by line from the authors' official MATLAB code
https://github.com/rao12138/COA-s-code (COA/COA.m, commit 730b1e0).
Equations, FE accounting, schedule rule and deviations: _work/specs/coa.md.

Per iteration (official code):
  * one temperature temp = 20 + 15*rand for the whole population;
  * temp > 30  -> summer resort (rand < 0.5, Eq. 6) or competition (Eq. 8, z per dimension);
  * temp <= 30 -> foraging: food size Q = C3*rand*f_i/f(X_food); if Q > (C3+1)/2 the food is
    shredded, X_food <- exp(-1/Q)*X_food (this shrinkage accumulates over the crayfish of the
    same iteration, so the foraging loop is sequential), then Eq. 13, otherwise Eq. 14;
  * all candidates are clipped, evaluated, and each crayfish keeps its candidate only if it
    is strictly better (greedy); X_L (global_position) is the best NEW candidate of the
    iteration, X_G (best_position) the best-so-far population member.

FE accounting.  FEs per iteration vary (N or N + #food re-evaluations), so the published
t/T in C2 = 2 - t/T is replaced by the FE progress ratio ev.fes/ev.max_fes.
With reuse_known_fitness=True (default) the objective is only called for points whose
value is not already known: the official code re-evaluates Xnew(1,:) every iteration and
re-evaluates an unchanged X_food for every crayfish; these duplicate calls of a
deterministic objective are served from the known value, so the search trajectory is the
one of the official code but fewer FEs are charged.  reuse_known_fitness=False charges every
objective call exactly as COA.m makes it.
"""
import numpy as np

from fedo.core import init_uniform


def _food_intake(temp: float, C1: float, mu: float, sigma: float) -> float:
    """Eq. (4) of COA (p_obj in COA.m): Gaussian-shaped intake versus temperature."""
    return C1 * (1.0 / (np.sqrt(2.0 * np.pi) * sigma)) * np.exp(-(temp - mu) ** 2 / (2.0 * sigma ** 2))


def optimise(ev, pop_size, rng, C1=0.2, C3=3.0, mu=25.0, sigma=3.0,
             reuse_known_fitness=True, **params):
    N, D = int(pop_size), ev.dim
    lb, ub = ev.lb, ev.ub
    cols = np.arange(D)
    big_food = (C3 + 1.0) / 2.0  # = 2 for C3 = 3, the hard-coded "P>2" of COA.m

    # ---- initialisation (N FEs) -------------------------------------------------------
    X = init_uniform(rng, N, lb, ub)
    fit = ev(X)
    if ev.exhausted:
        return
    ib = int(np.argmin(fit))           # COA.m: strict "<" scan from +inf -> first minimum
    best_f = float(fit[ib])            # Best_fitness
    best_x = X[ib].copy()              # best_position  (X_G)
    glob_x = best_x.copy()             # global_position (X_L), initialised to best_position

    while not ev.exhausted:
        progress = ev.fes / ev.max_fes             # replaces t/T (FEs per iteration vary)
        C = 2.0 - progress                          # Eq. (7): C2 = 2 - t/T
        temp = rng.random() * 15.0 + 20.0           # Eq. (3)
        xf = (best_x + glob_x) / 2.0                # Eq. (5): cave / shade position

        if temp > 30.0:
            # ---- summer resort (Eq. 6) or competition (Eqs. 8-9), synchronous ----------
            u = rng.random(N)
            R = rng.random((N, D))
            Z = np.floor(rng.random((N, D)) * (N - 1) + 0.5).astype(np.intp)  # round(rand*(N-1)) (+1 in 1-based)
            X_summer = X + C * R * (xf - X)
            X_compete = X - X[Z, cols] + xf
            Xnew = np.where((u < 0.5)[:, None], X_summer, X_compete)
        else:
            # ---- foraging (Eqs. 10-14), sequential because X_food shrinks ---------------
            p = _food_intake(temp, C1, mu, sigma)
            rQ = rng.random(N)
            Rc = rng.random((N, D))   # cos(2*pi*rand) draws of Eq. (13), one per dimension
            Rs = rng.random((N, D))   # sin(2*pi*rand) draws of Eq. (13), independent of Rc
            Rd = rng.random((N, D))   # rand(1,dim) of Eq. (14)
            Xnew = np.empty((N, D))
            x_food = best_x.copy()    # Eq. (8): X_food = X_G (reset every iteration)
            f_food = best_f           # its value is known: best_position has fitness Best_fitness
            food_changed = False
            for i in range(N):
                if (not reuse_known_fitness) or food_changed:
                    f_food = float(ev(x_food[None, :])[0])   # fobj(Xfood) in COA.m
                    food_changed = False
                    if ev.exhausted:
                        return
                with np.errstate(divide="ignore", invalid="ignore"):
                    Q = C3 * rQ[i] * (np.float64(fit[i]) / np.float64(f_food))   # Eq. (11)
                if Q > big_food:
                    # food too big: shred it, Eq. (12); accumulates within the iteration
                    new_food = np.clip(np.exp(-1.0 / Q) * x_food, lb, ub)
                    food_changed = bool(np.any(new_food != x_food))
                    x_food = new_food
                    Xnew[i] = X[i] + x_food * p * (np.cos(2 * np.pi * Rc[i]) - np.sin(2 * np.pi * Rs[i]))  # Eq. (13)
                else:
                    Xnew[i] = (X[i] - x_food) * p + p * Rd[i] * X[i]                                   # Eq. (14)

        # ---- boundary handling: clipping (COA.m) ------------------------------------------
        Xnew = np.clip(Xnew, lb, ub)

        # ---- evaluation, X_L update, greedy selection --------------------------------------
        if not reuse_known_fitness:
            ev(Xnew[:1])                    # COA.m evaluates Xnew(1,:) a second time
            if ev.exhausted:
                return
        fnew = ev(Xnew)
        glob_x = Xnew[int(np.argmin(fnew))].copy()   # best new candidate (first minimum)
        improved = fnew < fit                         # strict greedy selection
        if improved.any():
            X[improved] = Xnew[improved]
            fit[improved] = fnew[improved]
            cand = np.where(improved, fit, np.inf)
            j = int(np.argmin(cand))
            if cand[j] < best_f:
                best_f = float(cand[j])
                best_x = X[j].copy()
        ev.log_population(X)
