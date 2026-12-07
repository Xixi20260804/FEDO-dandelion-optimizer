"""Harris Hawks Optimization (HHO).

Heidari, A.A.; Mirjalili, S.; Faris, H.; Aljarah, I.; Mafarja, M.; Chen, H.
Harris hawks optimization: Algorithm and applications.
Future Generation Computer Systems 2019, 97, 849-872. doi:10.1016/j.future.2019.02.028

Faithful port of the first author's official MATLAB code (HHO.m, "Source codes demo
version 1.0", https://github.com/aliasgharheidaricom/Harris-Hawks-Optimization-Algorithm-and-Applications,
identical to the File Exchange library copy). Spec: _work/specs/hho.md

Semantics kept from HHO.m
  * one main-loop iteration = clip -> evaluate all N hawks -> update rabbit (best so far)
    -> move every hawk IN PLACE, hawk by hawk (sequential): mean(X) and X_rand see the
    already-moved hawks with a smaller index;
  * escaping energy E = E1*E0, E1 = 2(1 - t/T), E0 ~ U(-1, 1) per hawk;
  * |E| >= 1: exploration (q < 0.5: random-hawk perch, q >= 0.5: random tall tree);
    |E| < 1 : soft/hard besiege (r >= 0.5) or soft/hard besiege with progressive Levy
    rapid dives (r < 0.5) with greedy acceptance against the hawk's current fitness;
  * the rabbit is updated only in the evaluation loop (dive evaluations do not move it);
  * Levy step without the 0.01 factor of the paper's Eq. (9) and S ~ U(0,1)^D, as in HHO.m.
FE accounting: every evaluation of a dive candidate Y or Z is one FE drawn from the same
budget; the iteration therefore costs between N and 3N FEs, so the schedule t/T is replaced
by the FE progress ratio (FEs used before the iteration) / max_fes.
Deviations (see spec): dive candidates are clipped to [lb, ub] before evaluation (as in the
co-authors' EvoloPy port) because the harness must never evaluate infeasible points; the
current hawk's fitness is taken from this iteration's evaluation loop instead of being
recomputed (HHO.m calls fobj(X(i,:)) again for every comparison; the value is identical
for a deterministic objective). Set ``reeval_current=True`` to also charge those
redundant re-evaluations to the budget, reproducing HHO.m's FE consumption exactly.
"""
import numpy as np

from fedo.core import init_uniform, levy

DEFAULTS = dict(
    beta=1.5,               # Levy index, HHO.m Levy(): beta=1.5
    levy_scale=1.0,         # HHO.m: 1.0 (no factor); paper Eq. (9) and EvoloPy: 0.01
    reeval_current=False,   # True: charge HHO.m's redundant fobj(X(i,:)) calls to the budget
)


def optimise(ev, pop_size, rng, **params):
    unknown = set(params) - set(DEFAULTS)
    if unknown:
        raise TypeError(f"hho: unknown parameter(s) {sorted(unknown)}")
    p = {**DEFAULTS, **params}
    beta = float(p["beta"]); levy_scale = float(p["levy_scale"])
    reeval = bool(p["reeval_current"])

    N, D = int(pop_size), ev.dim
    lb, ub = ev.lb, ev.ub
    span = ub - lb

    X = init_uniform(rng, N, lb, ub)
    rabbit = np.zeros(D); rabbit_f = np.inf

    def greedy_dive(Y_raw, x_cur, f_cur):
        """Progressive rapid dive (Eqs. 7-10 / 11-13): try Y, then Z = Y + S*LF.
        Returns the accepted position or None. Each candidate costs one FE."""
        Y = np.clip(Y_raw, lb, ub)
        fY = ev(Y[None, :])[0]
        if reeval:
            f_cur = ev(x_cur[None, :])[0]
        if fY < f_cur:
            return Y
        if ev.exhausted:
            return None
        Z = np.clip(Y_raw + rng.random(D) * (levy_scale * levy(rng, D, beta)), lb, ub)
        fZ = ev(Z[None, :])[0]
        if reeval:
            f_cur = ev(x_cur[None, :])[0]
        if fZ < f_cur:
            return Z
        return None

    while not ev.exhausted:
        progress = ev.fes / ev.max_fes          # replaces t/T (FEs per iteration vary)
        X = np.clip(X, lb, ub)                  # "Check boundries"
        fit = ev(X)
        ev.log_population(X)
        ib = int(np.argmin(fit))                # first minimum == sequential strict '<'
        if fit[ib] < rabbit_f:
            rabbit_f = float(fit[ib]); rabbit = X[ib].copy()
        if ev.exhausted:
            break

        E1 = 2.0 * (1.0 - progress)             # E1 = 2*(1-(t/T))
        E0 = 2.0 * rng.random(N) - 1.0          # -1 < E0 < 1
        q = rng.random(N)
        rand_idx = rng.integers(0, N, size=N)   # floor(N*rand()+1)
        rr = rng.random((4, N))                 # r1..r4 of Eq. (1)
        r = rng.random(N)                       # chance of successful escape
        J = 2.0 * (1.0 - rng.random(N))         # jump strength, Eq. (5)

        for i in range(N):
            E = E1 * E0[i]
            aE = abs(E)
            X_cur_row = X[i].copy()             # hawk i has not moved yet in this iteration
            new = None
            if aE >= 1.0:
                # Exploration, Eq. (1)
                if q[i] < 0.5:                  # perch based on other family members
                    Xr = X[rand_idx[i]]
                    new = Xr - rr[0, i] * np.abs(Xr - 2.0 * rr[1, i] * X_cur_row)
                else:                           # perch on a random tall tree
                    new = (rabbit - X.mean(axis=0)) - rr[2, i] * (span * rr[3, i] + lb)
            else:
                if r[i] >= 0.5 and aE < 0.5:    # hard besiege, Eq. (6)
                    new = rabbit - E * np.abs(rabbit - X_cur_row)
                elif r[i] >= 0.5:               # soft besiege, Eqs. (4)-(5)
                    new = (rabbit - X_cur_row) - E * np.abs(J[i] * rabbit - X_cur_row)
                elif aE >= 0.5:                 # soft besiege + progressive rapid dives, Eqs. (7)-(10)
                    Y_raw = rabbit - E * np.abs(J[i] * rabbit - X_cur_row)
                    new = greedy_dive(Y_raw, X_cur_row, fit[i])
                else:                           # hard besiege + progressive rapid dives, Eqs. (11)-(13)
                    Y_raw = rabbit - E * np.abs(J[i] * rabbit - X.mean(axis=0))
                    new = greedy_dive(Y_raw, X_cur_row, fit[i])
                if ev.exhausted:
                    return
            if new is not None:
                X[i] = new
