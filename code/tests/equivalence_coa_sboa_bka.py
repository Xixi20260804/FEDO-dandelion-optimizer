"""Literal (statement-by-statement) Python translations of the official COA.m, SBOA.m and BKA.m,
used only to check that the vectorised fedo implementations are semantically equivalent.
Usage (from the code dir): ../venv/Scripts/python.exe tests/equivalence_coa_sboa_bka.py   (about 7 min)"""
import sys, math
import numpy as np
import os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from fedo.core import Problem, Evaluator
from fedo.algorithms import coa, sboa, bka
from scipy.stats import mannwhitneyu


def shifted(kind, D):
    o = np.random.default_rng(123).uniform(-80, 80, D)
    if kind == "sphere":
        f = lambda X: np.sum((X - o) ** 2, axis=1)
    elif kind == "rastrigin":
        f = lambda X: np.sum((X - o) ** 2 - 10 * np.cos(2 * np.pi * (X - o)) + 10, axis=1)
    else:  # shifted rotated-free Rosenbrock-ish ellipsoid to vary landscape
        w = 10.0 ** (6 * np.arange(D) / (D - 1))
        f = lambda X: np.sum(w * (X - o) ** 2, axis=1)
    return Problem(kind, D, -100.0, 100.0, f)


def F(ev, x):
    return float(ev(np.asarray(x)[None, :])[0])


def coa_literal(ev, N, rng):
    D, lb, ub = ev.dim, ev.lb, ev.ub
    X = lb + rng.random((N, D)) * (ub - lb)
    fit = np.zeros(N); Best = np.inf; bp = np.zeros(D)
    for i in range(N):
        fit[i] = F(ev, X[i])
        if fit[i] < Best:
            Best = fit[i]; bp = X[i].copy()
    gp = bp.copy()
    pobj = lambda x: 0.2 * (1 / (math.sqrt(2 * math.pi) * 3)) * math.exp(-(x - 25) ** 2 / (2 * 3 ** 2))
    Xnew = np.zeros((N, D))
    while not ev.exhausted:
        C = 2 - ev.fes / ev.max_fes
        temp = rng.random() * 15 + 20
        xf = (bp + gp) / 2
        Xfood = bp.copy()
        for i in range(N):
            if temp > 30:
                if rng.random() < 0.5:
                    Xnew[i] = X[i] + C * rng.random(D) * (xf - X[i])
                else:
                    for j in range(D):
                        z = int(math.floor(rng.random() * (N - 1) + 0.5))
                        Xnew[i, j] = X[i, j] - X[z, j] + xf[j]
            else:
                with np.errstate(divide="ignore", invalid="ignore"):
                    P = 3 * rng.random() * np.float64(fit[i]) / np.float64(F(ev, Xfood))
                if P > 2:
                    Xfood = np.exp(-1 / P) * Xfood
                    for j in range(D):
                        Xnew[i, j] = X[i, j] + math.cos(2 * math.pi * rng.random()) * Xfood[j] * pobj(temp) \
                            - math.sin(2 * math.pi * rng.random()) * Xfood[j] * pobj(temp)
                else:
                    Xnew[i] = (X[i] - Xfood) * pobj(temp) + pobj(temp) * rng.random(D) * X[i]
        Xnew = np.minimum(np.maximum(Xnew, lb), ub)
        gp = Xnew[0].copy(); gf = F(ev, gp)
        for i in range(N):
            nf = F(ev, Xnew[i])
            if nf < gf:
                gf = nf; gp = Xnew[i].copy()
            if nf < fit[i]:
                fit[i] = nf; X[i] = Xnew[i].copy()
                if fit[i] < Best:
                    Best = fit[i]; bp = X[i].copy()


def levy_m(rng, d, beta=1.5):
    sigma = (math.gamma(1 + beta) * math.sin(math.pi * beta / 2) /
             (math.gamma((1 + beta) / 2) * beta * 2 ** ((beta - 1) / 2))) ** (1 / beta)
    u = rng.standard_normal(d) * sigma; v = rng.standard_normal(d)
    return u / np.abs(v) ** (1 / beta)


def sboa_literal(ev, N, rng, T):
    D, lb, ub = ev.dim, ev.lb, ev.ub
    X = np.zeros((N, D))
    for i in range(D):
        X[:, i] = lb[i] + rng.random(N) * (ub[i] - lb[i])
    fit = np.array([F(ev, X[i]) for i in range(N)])
    for t in range(1, T + 1):
        CF = (1 - t / T) ** (2 * t / T)
        location = int(np.argmin(fit)); best = fit[location]
        if t == 1:
            Bast_P = X[location].copy(); fbest = best
        elif best < fbest:
            fbest = best; Bast_P = X[location].copy()
        for i in range(N):
            if t < T / 3:
                a = rng.integers(0, N); b = rng.integers(0, N)
                R1 = rng.random(D)
                X1 = X[i] + (X[a] - X[b]) * R1
            elif t > T / 3 and t < 2 * T / 3:
                RB = rng.standard_normal(D)
                X1 = Bast_P + math.exp((t / T) ** 4) * (RB - 0.5) * (Bast_P - X[i])
            else:
                RL = 0.5 * levy_m(rng, D)
                X1 = Bast_P + CF * X[i] * RL
            X1 = np.minimum(np.maximum(X1, lb), ub)
            f1 = F(ev, X1)
            if f1 <= fit[i]:
                X[i] = X1; fit[i] = f1
        r = rng.random(); k = rng.integers(0, N); Xrandom = X[k].copy()
        for i in range(N):
            if r < 0.5:
                RB = rng.random(D)
                X2 = Bast_P + (1 - t / T) * (1 - t / T) * (2 * RB - 1) * X[i]
            else:
                K = round(1 + rng.random())
                R2 = rng.random(D)
                X2 = X[i] + R2 * (Xrandom - K * X[i])
            X2 = np.minimum(np.maximum(X2, lb), ub)
            f2 = F(ev, X2)
            if f2 <= fit[i]:
                X[i] = X2; fit[i] = f2


def bka_literal(ev, N, rng, T):
    D, lb, ub = ev.dim, ev.lb, ev.ub
    p = 0.9; r = rng.random()
    X = rng.random((N, D)) * (ub - lb) + lb
    fit = np.array([F(ev, X[i]) for i in range(N)])
    for t in range(1, T + 1):
        si = np.argsort(fit, kind="stable")
        L = X[si[0]].copy()
        for i in range(N):
            n = 0.05 * math.exp(-2 * (t / T) ** 2)
            if p < r:
                Xn = X[i] + n * (1 + math.sin(r)) * X[i]
            else:
                Xn = X[i] * (n * (2 * rng.random(D) - 1) + 1)
            Xn = np.minimum(np.maximum(Xn, lb), ub)
            fn = F(ev, Xn)
            if fn < fit[i]:
                X[i] = Xn; fit[i] = fn
            m = 2 * math.sin(r + math.pi / 2)
            s = rng.integers(0, N)
            ori = rng.random(D); cv = np.tan((ori - 0.5) * math.pi)
            if fit[i] < fit[s]:
                Xn = X[i] + cv[D - 1] * (X[i] - L)
            else:
                Xn = X[i] + cv[D - 1] * (L - m * X[i])
            Xn = np.minimum(np.maximum(Xn, lb), ub)
            fn = F(ev, Xn)
            if fn < fit[i]:
                X[i] = Xn; fit[i] = fn


if __name__ == "__main__":
    D, N, FES, SEEDS = 10, 30, 30000, range(100, 120)
    T = (FES - N) // (2 * N)
    for kind in ["sphere", "rastrigin", "ellipsoid"]:
        prob = shifted(kind, D)
        for name, mine, lit in [
            ("COA(reuse=False)", lambda ev, rng: coa.optimise(ev, N, rng, reuse_known_fitness=False),
             lambda ev, rng: coa_literal(ev, N, rng)),
            ("SBOA", lambda ev, rng: sboa.optimise(ev, N, rng), lambda ev, rng: sboa_literal(ev, N, rng, T)),
            ("BKA", lambda ev, rng: bka.optimise(ev, N, rng), lambda ev, rng: bka_literal(ev, N, rng, T)),
        ]:
            a, b = [], []
            for s in SEEDS:
                for fn, out in [(mine, a), (lit, b)]:
                    ev = Evaluator(prob, FES)
                    fn(ev, np.random.default_rng(s))
                    out.append(ev.curve[98])     # best-so-far at 29,700 FEs (full iterations for both)
            pv = mannwhitneyu(a, b).pvalue
            print(f"{kind:>9s} {name:>17s}  median vectorised={np.median(a):.3e}  literal={np.median(b):.3e}  MWU p={pv:.3f}")
