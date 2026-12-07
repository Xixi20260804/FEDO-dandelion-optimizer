"""Literal transcription of RBMO.m (Red-billed Blue Magpie Optimizer, Fu et al. 2024),
including its local functions Food_storage and boundaryCheck, + adapter.

Source read (2026-12-04, raw text via the built-in browser):
  https://raw.githubusercontent.com/Pro-cai/SR-ICEEMDAN-NCRBMO-AELM/main/RBMO.m
  blob 8fc2184192615eb2bbf73155e676cf0b30d032c7, last commit c5d9659184a6023553cbdfd660d53fafe3af8e7a
  (author header "Source codes demo version 1.0 using matlab2023a ... Shengwei Fu";
   Food_storage and boundaryCheck are local functions at the end of this file)
Cross-check: Food_storage.m with the same author header,
  https://raw.githubusercontent.com/Tongwen147/Tongwen147/main/%E6%8A%95%E7%A8%BF%E7%A8%8B%E5%BA%8F/Food_storage.m
  blob 0cfa2c27d09a96f8d6bbedf2d20e4349008a8c85 (commit e844a5d019bf0a40a254da3024cf6003c07d2fef): same body.
initialization.m is not in the Pro-cai mirror; the standard function (size(ub,2) test, per-column
rand(N,1) for vector bounds) from the Tongwen147 folder, blob f87d28b0f305e28e3f925c8de763e8e4935fff19,
was used.  It has the same body as DO's initialization.m.
"""
import numpy as np

from _common import Entry, RecordReader, MatlabFeed, init_entries, matlab_sum_rows
from do_matlab import initialization  # identical body (size(ub,2) test, per-column rand(N,1))


def matlab_mean(Xs):
    """mean(Xs) for a k x D matrix (k >= 2): sum over dim 1 divided by k."""
    return matlab_sum_rows(Xs) / Xs.shape[0]


def Food_storage(fit, X, fit_old, X_old):
    # function [fit, X, fit_old, X_old] = Food_storage(fit, X, fit_old, X_old)
    Inx = (fit_old < fit)                                    # Inx = (fit_old < fit);
    Indx = np.repeat(Inx[:, None], X.shape[1], axis=1)       # Indx = repmat(Inx, 1, size(X, 2));
    X = Indx * X_old + (~Indx) * X                           # X = Indx .* X_old + ~Indx .* X;
    fit = Inx * fit_old + (~Inx) * fit                       # fit = Inx .* fit_old + ~Inx .* fit;
    fit_old = fit.copy()                                     # fit_old = fit;
    X_old = X.copy()                                         # X_old = X;
    return fit, X, fit_old, X_old


def boundaryCheck(X, Xmin, Xmax):
    # function X = boundaryCheck(X, Xmin, Xmax)
    X = X.copy()
    for i in range(1, X.shape[0] + 1):                       # for i = 1:size(X, 1)
        FU = X[i - 1, :] > Xmax                              #   FU = X(i, :) > Xmax;
        FL = X[i - 1, :] < Xmin                              #   FL = X(i, :) < Xmin;
        X[i - 1, :] = ((X[i - 1, :] * np.logical_not(FU.astype(float) + FL.astype(float)))
                       + Xmax * FU + Xmin * FL)              #   X(i, :) = (X(i, :) .* (~(FU + FL))) + Xmax .* FU + Xmin .* FL;
    return X


def RBMO(N, T, Xmin, Xmax, D, fobj, feed, trace):
    """function [BestValue, Xfood, Conv,FES] = RBMO(N, T, Xmin, Xmax, D, fobj)

    trace receives one dict per evaluation loop: {t, phase, fe_end, best, best_x}.
    """
    Xmin = np.asarray(Xmin, dtype=float)
    Xmax = np.asarray(Xmax, dtype=float)
    Xfood = np.zeros(D)                                      # Xfood = zeros(1, D);
    BestValue = np.inf                                       # BestValue = inf;
    Conv = np.zeros(T)                                       # Conv = zeros(1, T);
    fitness = np.full(N, np.inf)                             # fitness = inf(N, 1);
    FES = 0                                                  # FES = 0;
    Epsilon = 0.5                                            # Epsilon = 0.5;
    feed.where = "RBMO init"
    X = initialization(N, D, Xmax, Xmin, feed)               # X = initialization(N, D, Xmax, Xmin);
    X_old = X.copy()                                         # X_old = X;
    fitness_old = np.zeros(N)
    for i in range(1, N + 1):                                # for i = 1:N
        fitness_old[i - 1] = fobj(X_old[i - 1, :])           #   fitness_old(i, 1) = fobj(X_old(i, :));
    t = 1                                                    # t = 1;
    while t < T + 1:                                         # while t < T+1
        feed.where = f"RBMO t={t} search"
        # % Search for food
        for i in range(1, N + 1):                            # for i = 1:N
            p = feed.randi([2, 5])                           #   p = randi([2, 5]);
            selected_index_p = feed.randperm(N, p)           #   selected_index_p = randperm(N, p);
            Xp = X[selected_index_p - 1, :]                  #   Xp = X(selected_index_p, :);
            Xpmean = matlab_mean(Xp)                         #   Xpmean = mean(Xp);
            q = feed.randi([10, N])                          #   q = randi([10, N]);
            selected_index_q = feed.randperm(N, q)           #   selected_index_q = randperm(N, q);
            Xq = X[selected_index_q - 1, :]                  #   Xq = X(selected_index_q, :);
            Xqmean = matlab_mean(Xq)                         #   Xqmean = mean(Xq);
            A = feed.randperm(N)                             #   A = randperm(N);
            R1 = A[0]                                        #   R1 = A(1);
            if feed.rand() < Epsilon:                        #   if rand < Epsilon
                X[i - 1, :] = X[i - 1, :] + (Xpmean - X[R1 - 1, :]) * feed.rand()   # X(i, :) = X(i, :) + (Xpmean - X(R1, :)) .* rand; % Eq. (3)
            else:
                X[i - 1, :] = X[i - 1, :] + (Xqmean - X[R1 - 1, :]) * feed.rand()   # X(i, :) = X(i, :) + (Xqmean - X(R1, :)) .* rand; % Eq. (4)
        X = boundaryCheck(X, Xmin, Xmax)                     # X = boundaryCheck(X, Xmin, Xmax);
        for i in range(1, N + 1):                            # for i = 1:N
            fitness[i - 1] = fobj(X[i - 1, :])               #   fitness(i, 1) = fobj(X(i, :));
            if fitness[i - 1] < BestValue:                   #   if fitness(i, 1) < BestValue
                BestValue = fitness[i - 1]                   #     BestValue = fitness(i, 1);
                Xfood = X[i - 1, :].copy()                   #     Xfood = X(i, :);
            FES = FES + 1                                    #   FES = FES + 1;
        trace.append({"t": t, "phase": "search", "fe_end": fobj.count, "best": float(BestValue), "best_x": Xfood.copy()})
        fitness, X, fitness_old, X_old = Food_storage(fitness, X, fitness_old, X_old)  # % Eq. (7)
        CF = (1 - t / T) ** (2 * t / T)                      # CF = (1 - t / T)^(2 * t / T);
        feed.where = f"RBMO t={t} attack"
        # % Exploitation
        for i in range(1, N + 1):                            # for i = 1:N
            p = feed.randi([2, 5])                           #   p = randi([2, 5]);
            selected_index_p = feed.randperm(N, p)           #   selected_index_p = randperm(N, p);
            Xp = X[selected_index_p - 1, :]                  #   Xp = X(selected_index_p, :);
            Xpmean = matlab_mean(Xp)                         #   Xpmean = mean(Xp);
            q = feed.randi([10, N])                          #   q = randi([10, N]);
            selected_index_q = feed.randperm(N, q)           #   selected_index_q = randperm(N, q);
            Xq = X[selected_index_q - 1, :]                  #   Xq = X(selected_index_q, :);
            Xqmean = matlab_mean(Xq)                         #   Xqmean = mean(Xq);
            if feed.rand() < Epsilon:                        #   if rand() < Epsilon
                X[i - 1, :] = Xfood + CF * (Xpmean - X[i - 1, :]) * feed.randn(1, D)   # X(i, :) = Xfood + CF * (Xpmean - X(i, :)) .* randn(1, D); % Eq. (5)
            else:
                X[i - 1, :] = Xfood + CF * (Xqmean - X[i - 1, :]) * feed.randn(1, D)   # X(i, :) = Xfood + CF * (Xqmean - X(i, :)) .* randn(1, D); % Eq. (6)
        X = boundaryCheck(X, Xmin, Xmax)                     # X = boundaryCheck(X, Xmin, Xmax);
        for i in range(1, N + 1):                            # for i = 1:N
            fitness[i - 1] = fobj(X[i - 1, :])               #   fitness(i, 1) = fobj(X(i, :));
            if fitness[i - 1] < BestValue:                   #   if fitness(i, 1) < BestValue
                BestValue = fitness[i - 1]                   #     BestValue = fitness(i, 1);
                Xfood = X[i - 1, :].copy()                   #     Xfood = X(i, :);
            FES = FES + 1                                    #   FES = FES + 1;
        trace.append({"t": t, "phase": "attack", "fe_end": fobj.count, "best": float(BestValue), "best_x": Xfood.copy()})
        fitness, X, fitness_old, X_old = Food_storage(fitness, X, fitness_old, X_old)  # % Eq. (7)
        Conv[t - 1] = BestValue                              # Conv(t) = BestValue;
        t = t + 1                                            # t = t + 1;
    return BestValue, Xfood, Conv, FES


# ------------------------------------------------------------------ adapter: port draws -> RBMO.m call order
def build_feed(log, N, D, vector_bounds=True, aux_seed=24680):
    """Map fedo/algorithms/rbmo.py draws onto RBMO.m calls.

    Per phase the port (_sequential_phase) draws, up front:
      P1 integers(2, 6, size=N)     p_i                -> randi([2,5])            = P1[i]
      P2 integers(10, N+1, size=N)  q_i                -> randi([10,N])           = P2[i]
      P3 random((N,N))              keys for perm_p    -> randperm(N,p_i)         = argsort(P3[i])[:p_i] + 1
      P4 random((N,N))              keys for perm_q    -> randperm(N,q_i)         = argsort(P4[i])[:q_i] + 1
      P5 random(N)                  epsilon test       -> rand  (if rand<Epsilon) = P5[i]
      search phase only:
      P6 integers(0, N, size=N)     rs_i               -> A=randperm(N); R1=A(1)  : A(1) = P6[i]+1,
                                                          A(2:N) = random order of the other indices
                                                          (MATLAB-only values, never used by RBMO.m)
      P7 random(N)                  Rand_2/Rand_3      -> rand (the '.* rand' factor) = P7[i]
      attack phase only:
      P6' standard_normal((N,D))    Randn              -> randn(1,D)              = P6'[i,:]
    MATLAB order per magpie i: randi p, randperm(N,p), randi q, randperm(N,q),
    [randperm(N)], rand (epsilon), rand | randn(1,D).
    """
    aux = np.random.default_rng(aux_seed)
    rr = RecordReader(log)
    E = init_entries(rr, N, D, vector_bounds)
    phase = "search"
    t = 1
    while not rr.done:
        w = f"RBMO t={t} {phase}"
        p = rr.take("integers", (N,), args=(min(2, N), min(5, N) + 1), where=w)
        q = rr.take("integers", (N,), args=(min(10, N), N + 1), where=w)
        kp = rr.take("random", (N, N), where=w)
        kq = rr.take("random", (N, N), where=w)
        sm = rr.take("random", (N,), where=w)
        if phase == "search":
            rs = rr.take("integers", (N,), args=(0, N), where=w)
            r = rr.take("random", (N,), where=w)
        else:
            g = rr.take("standard_normal", (N, D), where=w)
        perm_p = np.argsort(kp.value, axis=1)
        perm_q = np.argsort(kq.value, axis=1)
        for i in range(N):
            pi_, qi = int(p.value[i]), int(q.value[i])
            E.append(Entry("randi", (), pi_, params={"lo": 2, "hi": 5}, src=f"#{p.k} p[{i}]"))
            E.append(Entry("randperm", (1, pi_), perm_p[i, :pi_] + 1, params={"n": N}, src=f"#{kp.k} argsort(keys[{i}])[:{pi_}]"))
            E.append(Entry("randi", (), qi, params={"lo": 10, "hi": N}, src=f"#{q.k} q[{i}]"))
            E.append(Entry("randperm", (1, qi), perm_q[i, :qi] + 1, params={"n": N}, src=f"#{kq.k} argsort(keys[{i}])[:{qi}]"))
            if phase == "search":
                first = int(rs.value[i]) + 1
                rest = np.array([x for x in (aux.permutation(N) + 1) if x != first])
                E.append(Entry("randperm", (1, N), np.concatenate([[first], rest]), params={"n": N},
                               src=f"#{rs.k} rs[{i}]+1 as A(1); A(2:N) aux (MATLAB-only)"))
                E.append(Entry("rand", (), sm.value[i], src=f"#{sm.k} eps-test[{i}]"))
                E.append(Entry("rand", (), r.value[i], src=f"#{r.k} Rand2/3[{i}]"))
            else:
                E.append(Entry("rand", (), sm.value[i], src=f"#{sm.k} eps-test[{i}]"))
                E.append(Entry("randn", (1, D), g.value[i], src=f"#{g.k} Randn[{i}]"))
        if phase == "attack":
            t += 1
        phase = "attack" if phase == "search" else "search"
    return MatlabFeed(E)
