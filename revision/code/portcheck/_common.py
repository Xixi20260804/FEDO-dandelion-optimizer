"""Shared machinery for the DO / RBMO / CPO port check (rev1/code/portcheck).

Idea
----
1. Run the port (fedo.algorithms.<alg>.optimise, unmodified) with a RecordingRNG, a thin
   proxy around numpy.random.Generator that logs every draw: method, arguments, value.
   The port also gets a TracingEvaluator (subclass of fedo.core.Evaluator, same
   budget/scoring logic) that logs every evaluated row, its fitness and the evaluator's
   best-so-far after the call.
2. A per-algorithm adapter (in <alg>_matlab.py) walks the port's draw log in order,
   checks that every draw has the expected method/shape/arguments, and rewrites the
   values as the sequence of MATLAB calls (rand, randn, randi, randperm, random('Normal'))
   that the original .m file makes, in MATLAB statement order.  Values the port draws but
   MATLAB never uses are dropped; numbers that MATLAB draws but never uses in any result
   (e.g. U2 in CPO, A(2:N) in RBMO) are filled from a separate auxiliary generator and
   flagged.  Every mapping is documented in the adapter.
3. The literal transcription of the .m file consumes that MatlabFeed.  Each feed call
   states the MATLAB function and size it emulates; the feed raises FeedMismatch when
   the next mapped value has another kind or size, so a difference in draw order, draw
   count or control flow between transcription and port stops the run at the exact call.
4. compare() matches the evaluation logs FE by FE (positions, fitness) and the
   best-so-far values at the transcription's own update points.

Objective evaluation: both sides evaluate one row at a time with the same CEC2017
function (see rowwise_problem) so that a batch-vs-single-row BLAS kernel difference
(~1 ulp) cannot masquerade as a port difference.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from fedo.core import Evaluator, Problem

MATLAB_EPS = 2.220446049250313e-16  # MATLAB eps == np.finfo(float).eps


# --------------------------------------------------------------------------- recording
@dataclass
class Draw:
    k: int
    method: str
    args: tuple
    kwargs: dict
    value: object

    @property
    def shape(self):
        return np.shape(self.value)

    def describe(self):
        a = ", ".join([repr(x) if not isinstance(x, float) else f"{x:.6g}" for x in self.args] +
                      [f"{k}={v!r}" for k, v in self.kwargs.items()])
        return f"port draw #{self.k} rng.{self.method}({a}) shape={self.shape}"


class RecordingRNG:
    """Proxy around numpy.random.Generator that logs every call (method, args, value)."""

    def __init__(self, seed):
        self._g = np.random.default_rng(seed)
        self.log: list[Draw] = []

    def __getattr__(self, name):
        attr = getattr(self._g, name)
        if not callable(attr):
            return attr

        def wrapped(*args, **kwargs):
            val = attr(*args, **kwargs)
            store = val.copy() if isinstance(val, np.ndarray) else val
            self.log.append(Draw(len(self.log), name, args, dict(kwargs), store))
            return val

        return wrapped


class TracingEvaluator(Evaluator):
    """fedo.core.Evaluator with a log of every call (rows actually evaluated)."""

    def __init__(self, problem, max_fes):
        super().__init__(problem, max_fes)
        self.calls = []  # (X evaluated rows, f values, best_f after call, best_x after call)

    def __call__(self, X):
        Xa = np.array(np.atleast_2d(np.asarray(X, dtype=float)), copy=True)
        fes0 = self.fes
        out = super().__call__(X)
        m = self.fes - fes0
        self.calls.append((Xa[:m], np.array(out[:m], copy=True), self.best_f,
                           None if self.best_x is None else self.best_x.copy()))
        return out

    def flat(self):
        if not self.calls:
            return np.zeros((0, self.dim)), np.zeros(0)
        X = np.concatenate([c[0] for c in self.calls], axis=0)
        f = np.concatenate([c[1] for c in self.calls])
        return X, f


def rowwise_problem(problem: Problem, lb=None, ub=None, name=None) -> Problem:
    """Same objective, evaluated one row at a time (as MATLAB's Fobj(x) loop does)."""
    f0 = problem.f

    def f(X):
        X = np.atleast_2d(X)
        return np.array([f0(X[i:i + 1])[0] for i in range(X.shape[0])], dtype=float)

    return Problem(name or problem.name, problem.dim,
                   problem.lb if lb is None else lb, problem.ub if ub is None else ub,
                   f, problem.f_opt, dict(problem.meta))


class Fobj:
    """MATLAB-side objective: Fobj(x) for a 1 x D row; logs every evaluation."""

    def __init__(self, problem: Problem):
        self.f0 = problem.f
        self.X = []
        self.f = []

    def __call__(self, x):
        x = np.array(x, dtype=float, copy=True)
        v = float(self.f0(x[None, :])[0])
        self.X.append(x)
        self.f.append(v)
        return v

    @property
    def count(self):
        return len(self.f)

    def flat(self):
        return np.array(self.X), np.array(self.f)


# --------------------------------------------------------------------------- MATLAB feed
class FeedMismatch(RuntimeError):
    pass


@dataclass
class Entry:
    kind: str            # 'rand' | 'randn' | 'randi' | 'randperm' | 'normal' | 'rand_pool'
    size: tuple          # MATLAB size: () scalar, (1, D) row, (N, 1) column, (N, D) matrix
    value: object
    params: dict = field(default_factory=dict)
    src: str = ""        # which port draw (and element) the value comes from
    matlab_only: bool = False


class RecordReader:
    """Sequential reader of the port's draw log with method/shape/argument checks."""

    def __init__(self, log):
        self.log = log
        self.pos = 0

    @property
    def done(self):
        return self.pos >= len(self.log)

    def peek(self):
        return None if self.done else self.log[self.pos]

    def take(self, method, shape=None, args=None, where=""):
        if self.done:
            raise FeedMismatch(f"[{where}] port draw log exhausted, expected rng.{method}{shape}")
        d = self.log[self.pos]
        if d.method != method:
            raise FeedMismatch(f"[{where}] expected rng.{method}{shape}, found {d.describe()}")
        if shape is not None and tuple(d.shape) != tuple(shape):
            raise FeedMismatch(f"[{where}] expected shape {shape}, found {d.describe()}")
        if args is not None:
            for a, b in zip(args, d.args):
                if a is not None and not (a == b):
                    raise FeedMismatch(f"[{where}] expected args {args}, found {d.describe()}")
        self.pos += 1
        return d


class MatlabFeed:
    """Serves random numbers to the literal MATLAB transcription in MATLAB call order."""

    def __init__(self, entries, aux_seed=987654321, allow_overrun=True):
        self.entries = entries
        self.pos = 0
        self.aux = np.random.default_rng(aux_seed)
        self.allow_overrun = allow_overrun
        self.n_calls = 0
        self.n_values_port = 0       # scalars served from port draws
        self.n_values_matlab_only = 0
        self.n_overrun_calls = 0     # MATLAB calls after the port's draws ran out
        self.n_bound_rands = 0       # CPO: boundary re-initialisation rands served
        self.where = ""
        self.fe_counter = None       # set by the driver: callable returning FEs done so far
        self.watch_hit_fe = None

    # -- internals
    def _drop_pool(self):
        while self.pos < len(self.entries) and self.entries[self.pos].kind == "rand_pool":
            self.pos += 1

    def _next(self, kind, size, params=None):
        self.n_calls += 1
        if kind != "rand_pool":
            self._drop_pool()
        if self.pos >= len(self.entries):
            if not self.allow_overrun:
                raise FeedMismatch(f"[{self.where}] MATLAB call {kind}{size} after the port's draws ended")
            self.n_overrun_calls += 1
            return None
        e = self.entries[self.pos]
        if e.kind != kind or tuple(e.size) != tuple(size):
            raise FeedMismatch(f"[{self.where}] MATLAB call {kind}{size} {params or ''} but next mapped value is "
                               f"{e.kind}{e.size} {e.params} from {e.src}")
        if params:
            for k, v in params.items():
                if k in e.params and not (e.params[k] == v):
                    raise FeedMismatch(f"[{self.where}] MATLAB call {kind}{size} with {k}={v!r} but mapped "
                                       f"value has {k}={e.params[k]!r} ({e.src})")
        self.pos += 1
        if e.params.get("watch") and self.fe_counter is not None:
            self.watch_hit_fe = self.fe_counter()   # FEs done when the watched value was consumed
        n = int(np.size(e.value))
        if e.matlab_only:
            self.n_values_matlab_only += n
        else:
            self.n_values_port += n
        return e

    @staticmethod
    def _shape(size):
        # MATLAB row (1,D) and column (N,1) vectors are returned as 1-D arrays
        if size == ():
            return ()
        if len(size) == 2 and (size[0] == 1 or size[1] == 1):
            return (size[0] * size[1],)
        return size

    # -- MATLAB functions
    def rand(self, *size):
        size = tuple(int(s) for s in size)
        e = self._next("rand", size)
        if e is None:
            return float(self.aux.random()) if size == () else self.aux.random(self._shape(size))
        return float(e.value) if size == () else np.array(e.value, dtype=float).reshape(self._shape(size))

    def randn(self, *size):
        size = tuple(int(s) for s in size)
        e = self._next("randn", size)
        if e is None:
            return float(self.aux.standard_normal()) if size == () else self.aux.standard_normal(self._shape(size))
        return float(e.value) if size == () else np.array(e.value, dtype=float).reshape(self._shape(size))

    def randi(self, spec):
        """randi(imax) or randi([lo, hi]) -> scalar integer (1-based as in MATLAB)."""
        lo, hi = (1, int(spec)) if np.isscalar(spec) else (int(spec[0]), int(spec[1]))
        e = self._next("randi", (), {"lo": lo, "hi": hi})
        if e is None:
            return int(self.aux.integers(lo, hi + 1))
        v = int(e.value)
        if not (lo <= v <= hi):
            raise FeedMismatch(f"[{self.where}] randi value {v} outside [{lo},{hi}] ({e.src})")
        return v

    def randperm(self, n, k=None):
        kk = n if k is None else k
        e = self._next("randperm", (1, kk), {"n": n})
        if e is None:
            return self.aux.permutation(n)[:kk] + 1
        return np.array(e.value, dtype=int)

    def normal(self, mu, sigma, n, m):
        """random('Normal', mu, sigma, n, m)."""
        e = self._next("normal", (n, m), {"mu": mu, "sigma": sigma})
        if e is None:
            return self.aux.normal(mu, sigma, (n, m))
        return np.array(e.value, dtype=float).reshape(n, m)

    def rand_bound(self, j):
        """Scalar `rand` inside a per-component boundary loop (CPO).  The port pre-draws one
        uniform per component (Rb[i, :]); MATLAB draws one per violating component, in j
        order.  The k-th MATLAB call for component j is mapped to Rb[i, j]."""
        self.n_calls += 1
        if self.pos >= len(self.entries) or self.entries[self.pos].kind != "rand_pool":
            if self.pos >= len(self.entries) and self.allow_overrun:
                self.n_overrun_calls += 1
                return float(self.aux.random())
            e = self.entries[self.pos] if self.pos < len(self.entries) else None
            raise FeedMismatch(f"[{self.where}] boundary rand for component {j} but next mapped value is "
                               f"{None if e is None else (e.kind, e.size, e.src)}")
        e = self.entries[self.pos]
        self.n_values_port += 1
        self.n_bound_rands += 1
        return float(e.value[j])

    def remaining_entries(self):
        self._drop_pool()
        return len(self.entries) - self.pos

    def stats(self):
        return {"matlab_calls": self.n_calls, "values_from_port": self.n_values_port,
                "values_matlab_only(aux)": self.n_values_matlab_only,
                "overrun_calls(after port draws ended)": self.n_overrun_calls,
                "boundary_rands": self.n_bound_rands,
                "unconsumed_mapped_entries": self.remaining_entries()}


def init_entries(rr: RecordReader, N, D, vector_bounds, where="init"):
    """initialization.m  <->  fedo.core.init_uniform.

    port:   R = rng.random((N, D)) (row-major stream); X = lb + R * (ub - lb)
    MATLAB (vector bounds, Boundary_no > 1): for i=1:Dim, Positions(:,i)=rand(Popsize,1).*(ub_i-lb_i)+lb_i
            -> column i of R is served as the i-th rand(N,1) call (this IS MATLAB's
               column-major fill order of rand(N,D), so element (r,c) <-> R[r,c]).
    MATLAB (scalar bounds): Positions=rand(N,Dim).*(ub-lb)+lb -> served as one rand(N,D),
            element (r,c) <-> R[r,c].
    """
    d = rr.take("random", (N, D), where=where)
    if vector_bounds:
        return [Entry("rand", (N, 1), d.value[:, c].copy(), src=f"#{d.k} random(({N},{D}))[:, {c}]")
                for c in range(D)]
    return [Entry("rand", (N, D), d.value.copy(), src=f"#{d.k} random(({N},{D}))")]


# --------------------------------------------------------------------------- helpers
def matlab_sort_idx(v):
    """[~, idx] = sort(v): ascending, stable (MATLAB sort is stable), NaN last; 1-based."""
    return np.argsort(np.asarray(v, dtype=float), kind="stable") + 1


def matlab_sum_rows(X):
    """sum(X, 1) accumulated row after row (left to right)."""
    acc = np.array(X[0], dtype=float, copy=True)
    for r in range(1, X.shape[0]):
        acc = acc + X[r]
    return acc


def matlab_sum_vec(v):
    """sum(v) of a vector, accumulated left to right."""
    s = 0.0
    for x in v:
        s = s + float(x)
    return s


def maxabs(a, b):
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if a.size == 0:
        return 0.0
    with np.errstate(invalid="ignore"):
        d = np.abs(a - b)
    same_inf = (a == b)
    d = np.where(same_inf, 0.0, d)
    return float(np.nanmax(d)) if np.isfinite(d).all() else float("inf")


def at_bound_count(X, lb, ub):
    X = np.asarray(X)
    return int(np.sum((X == lb) | (X == ub)))


def first_diff_index(a, b):
    a = np.asarray(a)
    b = np.asarray(b)
    n = min(len(a), len(b))
    if n == 0:
        return None
    eq = np.all((a[:n] == b[:n]).reshape(n, -1), axis=1)
    bad = np.nonzero(~eq)[0]
    return None if bad.size == 0 else int(bad[0])
