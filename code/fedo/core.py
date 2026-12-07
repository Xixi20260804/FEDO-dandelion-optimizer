"""Shared experiment core: problem interface, budget-counting evaluator, runner.

Every optimiser in ``fedo.algorithms`` has the signature

    def optimise(ev: Evaluator, pop_size: int, rng: numpy.random.Generator, **params) -> None

and must
  * draw ALL randomness from ``rng`` (never ``np.random.*`` module functions),
  * obtain fitness values only through ``ev(X)`` (X has shape (n, dim)),
  * loop ``while not ev.exhausted:`` (or check ``ev.exhausted`` after each call)
    and return when the budget is used up,
  * keep candidate solutions inside [ev.lb, ev.ub] before calling ``ev``
    (use ``ev.clip`` or the algorithm's own published boundary rule).

The evaluator counts function evaluations (FEs), keeps the best-so-far solution,
and records the best-so-far error on a fixed grid of FE checkpoints so that every
algorithm's convergence curve is sampled at the same budget fractions.
Minimisation is assumed throughout.
"""
from __future__ import annotations

import time
from dataclasses import dataclass, field
from typing import Callable

import numpy as np


@dataclass
class Problem:
    """A box-constrained minimisation problem with a vectorised objective."""

    name: str
    dim: int
    lb: np.ndarray
    ub: np.ndarray
    f: Callable[[np.ndarray], np.ndarray]  # (n, dim) -> (n,)
    f_opt: float = 0.0  # known optimum value (for error reporting); 0 if unknown
    meta: dict = field(default_factory=dict)

    def __post_init__(self):
        self.lb = np.broadcast_to(np.asarray(self.lb, dtype=float), (self.dim,)).copy()
        self.ub = np.broadcast_to(np.asarray(self.ub, dtype=float), (self.dim,)).copy()


class Evaluator:
    """Budget-counting wrapper around a Problem.

    Calling ``ev(X)`` evaluates the rows of X. If fewer FEs remain than rows,
    only the first ``remaining`` rows are evaluated and the others receive +inf;
    ``ev.exhausted`` then becomes True.
    """

    def __init__(self, problem: Problem, max_fes: int, n_checkpoints: int = 100,
                 track_population: bool = False):
        self.problem = problem
        self.dim = problem.dim
        self.lb = problem.lb
        self.ub = problem.ub
        self.max_fes = int(max_fes)
        self.fes = 0
        self.best_f = np.inf
        self.best_x = None
        # checkpoints at k*max_fes/n_checkpoints, k = 1..n_checkpoints
        self.checkpoints = np.linspace(self.max_fes / n_checkpoints, self.max_fes, n_checkpoints).round().astype(int)
        self.curve = np.full(n_checkpoints, np.nan)
        self._next_cp = 0
        self.track_population = track_population
        self.pop_log = []  # list of (fes, diversity) when tracking is on

    @property
    def exhausted(self) -> bool:
        return self.fes >= self.max_fes

    @property
    def remaining(self) -> int:
        return max(0, self.max_fes - self.fes)

    def clip(self, X: np.ndarray) -> np.ndarray:
        return np.clip(X, self.lb, self.ub)

    def __call__(self, X: np.ndarray) -> np.ndarray:
        X = np.atleast_2d(np.asarray(X, dtype=float))
        n = X.shape[0]
        out = np.full(n, np.inf)
        m = min(n, self.remaining)
        if m <= 0:
            return out
        vals = np.asarray(self.problem.f(X[:m]), dtype=float).reshape(m)
        vals = np.where(np.isfinite(vals), vals, np.inf)
        out[:m] = vals
        # update best and checkpoints FE by FE so the curve is exact
        start = self.fes
        running = np.minimum.accumulate(vals)
        ib = int(np.argmin(vals))
        if vals[ib] < self.best_f:
            self.best_x = X[ib].copy()
        prev_best = self.best_f
        best_seq = np.minimum(running, prev_best)
        self.fes += m
        while self._next_cp < len(self.checkpoints) and self.checkpoints[self._next_cp] <= self.fes:
            idx = self.checkpoints[self._next_cp] - start - 1  # index within this batch
            self.curve[self._next_cp] = best_seq[idx] if idx >= 0 else prev_best
            self._next_cp += 1
        self.best_f = float(best_seq[-1])
        return out

    def log_population(self, X: np.ndarray) -> None:
        """Optional hook: record normalised population diversity at the current FE."""
        if not self.track_population:
            return
        Xn = (X - self.lb) / (self.ub - self.lb)
        div = float(np.mean(np.linalg.norm(Xn - Xn.mean(axis=0), axis=1)))
        self.pop_log.append((self.fes, div))

    def error_curve(self) -> np.ndarray:
        return self.curve - self.problem.f_opt


@dataclass
class RunResult:
    algorithm: str
    problem: str
    dim: int
    seed: int
    best_f: float
    error: float
    curve: np.ndarray  # best-so-far error at checkpoints
    fes: int
    seconds: float
    pop_log: list


def run(optimise, problem: Problem, max_fes: int, pop_size: int, seed: int,
        algorithm_name: str = "", n_checkpoints: int = 100, track_population: bool = False,
        **params) -> RunResult:
    rng = np.random.default_rng(seed)
    ev = Evaluator(problem, max_fes, n_checkpoints=n_checkpoints, track_population=track_population)
    t0 = time.perf_counter()
    optimise(ev, pop_size, rng, **params)
    secs = time.perf_counter() - t0
    if not ev.exhausted:
        # an optimiser must use its whole budget; flag silently-terminating code
        raise RuntimeError(f"{algorithm_name} returned with {ev.fes}/{ev.max_fes} FEs used")
    curve = ev.error_curve()
    return RunResult(algorithm_name, problem.name, problem.dim, seed, ev.best_f,
                     ev.best_f - problem.f_opt, curve, ev.fes, secs, ev.pop_log)


def init_uniform(rng: np.random.Generator, n: int, lb: np.ndarray, ub: np.ndarray) -> np.ndarray:
    return lb + rng.random((n, lb.size)) * (ub - lb)


def levy(rng: np.random.Generator, shape, beta: float = 1.5) -> np.ndarray:
    """Mantegna's algorithm for Levy-stable steps (as used by DO, HHO, etc.)."""
    from math import gamma, sin, pi
    sigma = (gamma(1 + beta) * sin(pi * beta / 2) /
             (gamma((1 + beta) / 2) * beta * 2 ** ((beta - 1) / 2))) ** (1 / beta)
    u = rng.normal(0.0, sigma, size=shape)
    v = rng.normal(0.0, 1.0, size=shape)
    return u / np.abs(v) ** (1 / beta)
