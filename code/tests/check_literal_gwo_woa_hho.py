"""Equivalence check: vectorised fedo.algorithms.{gwo,woa,hho} vs. literal line-by-line
transcriptions of the official MATLAB codes (GWO.m, WOA.m, HHO.m).

The literal versions use scalar double loops, in-place updates and one-row-at-a-time
evaluation exactly as the MATLAB files, but consume random numbers in the same layout as
the vectorised modules, so both must produce bit-identical best values and curves.
Run:  ../venv/Scripts/python.exe tests/check_literal_gwo_woa_hho.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from fedo.core import Evaluator, Problem, init_uniform, levy  # noqa: E402
from fedo.algorithms import gwo, woa, hho  # noqa: E402


def matlab_bound(x, lb, ub):
    fu = x > ub; fl = x < lb
    return x * (~(fu | fl)) + ub * fu + lb * fl


# ---------------------------------------------------------------- GWO.m
def gwo_literal(ev, N, rng):
    D, lb, ub = ev.dim, ev.lb, ev.ub
    T = max(1, ev.max_fes // N)
    Alpha_pos = np.zeros(D); Alpha_score = np.inf
    Beta_pos = np.zeros(D); Beta_score = np.inf
    Delta_pos = np.zeros(D); Delta_score = np.inf
    Positions = init_uniform(rng, N, lb, ub)
    l = 0
    while not ev.exhausted:
        for i in range(N):
            Positions[i, :] = matlab_bound(Positions[i, :], lb, ub)
            fitness = ev(Positions[i:i + 1, :])[0]
            if fitness < Alpha_score:
                Alpha_score = fitness; Alpha_pos = Positions[i, :].copy()
            if fitness > Alpha_score and fitness < Beta_score:
                Beta_score = fitness; Beta_pos = Positions[i, :].copy()
            if fitness > Alpha_score and fitness > Beta_score and fitness < Delta_score:
                Delta_score = fitness; Delta_pos = Positions[i, :].copy()
        if ev.exhausted:
            break
        a = 2 - l * (2 / T)
        r = rng.random((6, N, D))
        for i in range(N):
            for j in range(D):
                A1 = 2 * a * r[0, i, j] - a; C1 = 2 * r[1, i, j]
                X1 = Alpha_pos[j] - A1 * abs(C1 * Alpha_pos[j] - Positions[i, j])
                A2 = 2 * a * r[2, i, j] - a; C2 = 2 * r[3, i, j]
                X2 = Beta_pos[j] - A2 * abs(C2 * Beta_pos[j] - Positions[i, j])
                A3 = 2 * a * r[4, i, j] - a; C3 = 2 * r[5, i, j]
                X3 = Delta_pos[j] - A3 * abs(C3 * Delta_pos[j] - Positions[i, j])
                Positions[i, j] = (X1 + X2 + X3) / 3
        l += 1


# ---------------------------------------------------------------- WOA.m
def woa_literal(ev, N, rng):
    D, lb, ub = ev.dim, ev.lb, ev.ub
    T = max(1, ev.max_fes // N)
    Leader_pos = np.zeros(D); Leader_score = np.inf
    Positions = init_uniform(rng, N, lb, ub)
    t = 0
    while not ev.exhausted:
        for i in range(N):
            Positions[i, :] = matlab_bound(Positions[i, :], lb, ub)
            fitness = ev(Positions[i:i + 1, :])[0]
            if fitness < Leader_score:
                Leader_score = fitness; Leader_pos = Positions[i, :].copy()
        if ev.exhausted:
            break
        a = 2 - t * (2 / T)
        a2 = -1 + t * (-1 / T)
        R1 = rng.random(N); R2 = rng.random(N); RL = rng.random(N); P = rng.random(N)
        for i in range(N):
            A = 2 * a * R1[i] - a
            C = 2 * R2[i]
            b = 1
            l = (a2 - 1) * RL[i] + 1
            p = P[i]
            kk = rng.integers(0, N, size=D) if (p < 0.5 and abs(A) >= 1) else None
            for j in range(D):
                if p < 0.5:
                    if abs(A) >= 1:
                        X_rand = Positions[kk[j], :]
                        D_X_rand = abs(C * X_rand[j] - Positions[i, j])
                        Positions[i, j] = X_rand[j] - A * D_X_rand
                    elif abs(A) < 1:
                        D_Leader = abs(C * Leader_pos[j] - Positions[i, j])
                        Positions[i, j] = Leader_pos[j] - A * D_Leader
                elif p >= 0.5:
                    distance2Leader = abs(Leader_pos[j] - Positions[i, j])
                    Positions[i, j] = distance2Leader * np.exp(b * l) * np.cos(l * 2 * np.pi) + Leader_pos[j]
        t += 1


# ---------------------------------------------------------------- HHO.m
def hho_literal(ev, N, rng, reeval):
    """reeval=True reproduces HHO.m's `fobj(X1)<fobj(X(i,:))` double calls."""
    D, lb, ub = ev.dim, ev.lb, ev.ub
    Rabbit_Location = np.zeros(D); Rabbit_Energy = np.inf
    X = init_uniform(rng, N, lb, ub)
    while not ev.exhausted:
        progress = ev.fes / ev.max_fes
        fit_now = np.empty(N)
        for i in range(N):
            X[i, :] = matlab_bound(X[i, :], lb, ub)
            fitness = ev(X[i:i + 1, :])[0]
            fit_now[i] = fitness
            if fitness < Rabbit_Energy:
                Rabbit_Energy = fitness; Rabbit_Location = X[i, :].copy()
        if ev.exhausted:
            break
        E1 = 2 * (1 - progress)
        E0s = 2 * rng.random(N) - 1
        Q = rng.random(N); IDX = rng.integers(0, N, size=N); RR = rng.random((4, N))
        Rs = rng.random(N); JS = 2 * (1 - rng.random(N))

        def f_cur(i):
            return ev(X[i:i + 1, :])[0] if reeval else fit_now[i]

        for i in range(N):
            Escaping_Energy = E1 * E0s[i]
            if abs(Escaping_Energy) >= 1:
                q = Q[i]
                X_rand = X[IDX[i], :].copy()
                if q < 0.5:
                    X[i, :] = X_rand - RR[0, i] * abs(X_rand - 2 * RR[1, i] * X[i, :])
                elif q >= 0.5:
                    X[i, :] = (Rabbit_Location - X.mean(axis=0)) - RR[2, i] * ((ub - lb) * RR[3, i] + lb)
            elif abs(Escaping_Energy) < 1:
                r = Rs[i]
                if r >= 0.5 and abs(Escaping_Energy) < 0.5:
                    X[i, :] = Rabbit_Location - Escaping_Energy * abs(Rabbit_Location - X[i, :])
                if r >= 0.5 and abs(Escaping_Energy) >= 0.5:
                    Jump_strength = JS[i]
                    X[i, :] = (Rabbit_Location - X[i, :]) - Escaping_Energy * abs(Jump_strength * Rabbit_Location - X[i, :])
                if r < 0.5 and abs(Escaping_Energy) >= 0.5:
                    Jump_strength = JS[i]
                    X1 = Rabbit_Location - Escaping_Energy * abs(Jump_strength * Rabbit_Location - X[i, :])
                    X1c = np.clip(X1, lb, ub)
                    if ev(X1c[None])[0] < f_cur(i):
                        X[i, :] = X1c
                    elif not ev.exhausted:
                        X2 = Rabbit_Location - Escaping_Energy * abs(Jump_strength * Rabbit_Location - X[i, :]) + rng.random(D) * levy(rng, D, 1.5)
                        X2c = np.clip(X2, lb, ub)
                        if ev(X2c[None])[0] < f_cur(i):
                            X[i, :] = X2c
                elif r < 0.5 and abs(Escaping_Energy) < 0.5:
                    Jump_strength = JS[i]
                    X1 = Rabbit_Location - Escaping_Energy * abs(Jump_strength * Rabbit_Location - X.mean(axis=0))
                    X1c = np.clip(X1, lb, ub)
                    if ev(X1c[None])[0] < f_cur(i):
                        X[i, :] = X1c
                    elif not ev.exhausted:
                        X2 = Rabbit_Location - Escaping_Energy * abs(Jump_strength * Rabbit_Location - X.mean(axis=0)) + rng.random(D) * levy(rng, D, 1.5)
                        X2c = np.clip(X2, lb, ub)
                        if ev(X2c[None])[0] < f_cur(i):
                            X[i, :] = X2c
                if ev.exhausted:
                    return


def problems(D):
    rs = np.random.default_rng(7)
    o = rs.uniform(-80, 80, D)
    M, _ = np.linalg.qr(rs.normal(size=(D, D)))
    sph = Problem("sphere", D, -100.0, 100.0, lambda X: np.sum((X - o) ** 2, axis=1))
    # rotation written as an elementwise product + last-axis sum so that a row gives the
    # same floating-point result whether it is evaluated alone or in a batch (BLAS matmul
    # uses different kernels for 1 row and for N rows, which would differ by ~1 ulp)
    rot = lambda Z: (Z[:, None, :] * M[None, :, :]).sum(axis=-1)
    ras = Problem("rot_rastrigin", D, -100.0, 100.0,
                  lambda X: (lambda Z: np.sum(Z ** 2 - 10 * np.cos(2 * np.pi * Z) + 10, axis=1))(rot(0.05 * (X - o))))
    return [sph, ras]


def compare(name, vec, lit, D, fes, seeds=(0, 1, 2)):
    for prob in problems(D):
        for s in seeds:
            e1 = Evaluator(prob, fes); vec(e1, 30, np.random.default_rng(s))
            e2 = Evaluator(prob, fes); lit(e2, 30, np.random.default_rng(s))
            same = (e1.best_f == e2.best_f) and np.array_equal(e1.curve, e2.curve) and e1.fes == e2.fes == fes
            rel = abs(e1.best_f - e2.best_f) / max(abs(e2.best_f), 1e-300)
            status = "IDENTICAL" if same else f"DIFF rel={rel:.2e}"
            print(f"{name:>12s} {prob.name:>13s} D={D:<3d} FEs={fes} seed={s}: vec={e1.best_f:.10e} lit={e2.best_f:.10e} {status}")
            assert same, f"{name} differs from literal transcription"


if __name__ == "__main__":
    for D, fes in [(10, 30000), (30, 30017)]:   # 30017: budget not a multiple of N
        compare("gwo", gwo.optimise, gwo_literal, D, fes)
        compare("woa", woa.optimise, woa_literal, D, fes)
        compare("hho", hho.optimise, lambda e, n, r: hho_literal(e, n, r, False), D, fes)
        compare("hho(reeval)", lambda e, n, r: hho.optimise(e, n, r, reeval_current=True),
                lambda e, n, r: hho_literal(e, n, r, True), D, fes)
    print("all equivalence checks passed")
