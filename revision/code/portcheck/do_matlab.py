"""Literal transcription of DO.m (Dandelion Optimizer, Zhao et al. 2022) + adapter.

Source read (2026-12-04, raw text via the built-in browser):
  https://raw.githubusercontent.com/Demas-George/Algorithms-matlab-python/main/Sources(MATLAB)/Dandelion-Optimizer%20(DO)/Dandelion-Optimizer/DO.m
  blob f50b2d8158f13a067ed8cb898c99d2b34ee5d8db, last commit da2eb2fb8cbb0bbf10c7e9a84da1401d6567a3d2
  initialization.m in the same folder: blob 85b2b4d4166121145d662d2ef4e936125f5d7058

Each Python statement is preceded or followed by the MATLAB statement it transcribes.
MATLAB 1-based indices are kept in the loop variables (i, j, t) and converted at the
array access (X[i-1, j-1]).  Arrays that MATLAB grows on first assignment
(dandelions_1/2/3) are pre-allocated with the same final size.
"""
from math import gamma, pi, sin

import numpy as np

from _common import (Entry, RecordReader, MatlabFeed, init_entries, matlab_sort_idx,
                     matlab_sum_rows)


# ------------------------------------------------------------------ initialization.m (DO folder)
def initialization(Popsize, Dim, UB, LB, feed):
    UB = np.atleast_1d(np.asarray(UB, dtype=float))
    LB = np.atleast_1d(np.asarray(LB, dtype=float))
    Boundary_no = UB.shape[-1]                                   # Boundary_no= size(UB,2);
    if Boundary_no == 1:                                         # if Boundary_no==1
        Positions = feed.rand(Popsize, Dim) * (UB - LB) + LB     #  Positions=rand(Popsize,Dim).*(UB-LB)+LB;
    if Boundary_no > 1:                                          # if Boundary_no>1
        Positions = np.zeros((Popsize, Dim))
        for i in range(1, Dim + 1):                              #  for i=1:Dim
            ub_i = UB[i - 1]                                     #   ub_i=UB(i);
            lb_i = LB[i - 1]                                     #   lb_i=LB(i);
            Positions[:, i - 1] = feed.rand(Popsize, 1) * (ub_i - lb_i) + lb_i  # Positions(:,i)=rand(Popsize,1).*(ub_i-lb_i)+lb_i;
    return Positions


def lognpdf(x, mu, sigma):
    """MATLAB lognpdf(x,mu,sigma) = exp(-0.5*((log(x)-mu)./sigma).^2) ./ (x.*sqrt(2*pi).*sigma),
    0 for x <= 0 (documented MATLAB behaviour; the toolbox source itself was not read)."""
    x = np.array(x, dtype=float, copy=True)
    x[x <= 0] = np.inf                      # gives exp(-Inf)/Inf = 0, as MATLAB returns 0
    return np.exp(-0.5 * ((np.log(x) - mu) / sigma) ** 2) / (x * np.sqrt(2 * pi) * sigma)


def levy(n, m, beta, feed):
    # function [z] = levy(n,m,beta)
    num = gamma(1 + beta) * sin(pi * beta / 2)                   # num = gamma(1+beta)*sin(pi*beta/2);
    den = gamma((1 + beta) / 2) * beta * 2 ** ((beta - 1) / 2)   # den = gamma((1+beta)/2)*beta*2^((beta-1)/2);
    sigma_u = (num / den) ** (1 / beta)                          # sigma_u = (num/den)^(1/beta);
    u = feed.normal(0, sigma_u, n, m)                            # u = random('Normal',0,sigma_u,n,m);
    v = feed.normal(0, 1, n, m)                                  # v = random('Normal',0,1,n,m);
    z = u / (np.abs(v) ** (1 / beta))                            # z =u./(abs(v).^(1/beta));
    return z


# ------------------------------------------------------------------ DO.m
def DO(Popsize, Maxiteration, LB, UB, Dim, Fobj, feed, trace):
    """function [Best_fitness,Best_position,Convergence_curve]=DO(Popsize,Maxiteration,LB,UB,Dim,Fobj)

    trace: list that receives one dict per main-loop iteration
           {t, fe_end, Best_fitness, Best_position}.
    """
    LBv = np.asarray(LB, dtype=float)
    UBv = np.asarray(UB, dtype=float)
    feed.where = "DO init"
    dandelions = initialization(Popsize, Dim, UB, LB, feed)     # dandelions=initialization(Popsize,Dim,UB,LB);
    dandelionsFitness = np.zeros(Popsize)                       # dandelionsFitness = zeros(1,Popsize);
    Convergence_curve = np.zeros(Maxiteration)                  # Convergence_curve=zeros(1,Maxiteration);
    for i in range(1, Popsize + 1):                             # for i=1:Popsize
        dandelionsFitness[i - 1] = Fobj(dandelions[i - 1, :])   #   dandelionsFitness(1,i)=Fobj(dandelions(i,:));
    sorted_indexes = matlab_sort_idx(dandelionsFitness)         # [~,sorted_indexes]=sort(dandelionsFitness);
    Best_position = dandelions[sorted_indexes[0] - 1, :].copy() # Best_position=dandelions(sorted_indexes(1),:);
    Best_fitness = dandelionsFitness[sorted_indexes[0] - 1]     # Best_fitness = dandelionsFitness(sorted_indexes(1));
    Convergence_curve[0] = Best_fitness                         # Convergence_curve(1)=Best_fitness;
    trace.append({"t": 1, "fe_end": Fobj.count, "best": float(Best_fitness), "best_x": Best_position.copy()})
    t = 2                                                       # t=2;
    dandelions_1 = np.zeros((Popsize, Dim))
    dandelions_2 = np.zeros((Popsize, Dim))
    dandelions_3 = np.zeros((Popsize, Dim))
    T = float(Maxiteration)
    while t < Maxiteration + 1:                                 # while t<Maxiteration+1
        feed.where = f"DO t={t}"
        # %% Rising stage
        beta = feed.randn(Popsize, Dim)                         # beta=randn(Popsize,Dim);
        alpha = feed.rand() * ((1 / T ** 2) * t ** 2 - 2 / T * t + 1)   # alpha=rand()*((1/Maxiteration^2)*t^2-2/Maxiteration*t+1);
        a = 1 / (T ** 2 - 2 * T + 1)                            # a=1/(Maxiteration^2-2*Maxiteration+1);
        b = -2 * a                                              # b=-2*a;
        c = 1 - a - b                                           # c=1-a-b;
        k = 1 - feed.rand() * (c + a * t ** 2 + b * t)          # k=1-rand()*(c+a*t^2+b*t);
        if feed.randn() < 1.5:                                  # if randn()<1.5
            for i in range(1, Popsize + 1):                     #   for i=1:Popsize
                lamb = np.abs(feed.randn(1, Dim))               #     lamb=abs(randn(1,Dim));
                theta = (2 * feed.rand() - 1) * pi              #     theta=(2*rand()-1)*pi;
                row = 1 / np.exp(theta)                         #     row=1/exp(theta);
                vx = row * np.cos(theta)                        #     vx=row*cos(theta);
                vy = row * np.sin(theta)                        #     vy=row*sin(theta);
                NEW = feed.rand(1, Dim) * (UBv - LBv) + LBv     #     NEW=rand(1,Dim).*(UB-LB)+LB;
                dandelions_1[i - 1, :] = (dandelions[i - 1, :] + alpha * vx * vy * lognpdf(lamb, 0, 1)
                                          * (NEW - dandelions[i - 1, :]))
                # dandelions_1(i,:)=dandelions(i,:)+alpha.*vx.*vy.*lognpdf(lamb,0,1).*(NEW(1,:)-dandelions(i,:));
        else:                                                   # else
            for i in range(1, Popsize + 1):                     #   for i=1:Popsize
                dandelions_1[i - 1, :] = dandelions[i - 1, :] * k   # dandelions_1(i,:)=dandelions(i,:).*k;
        dandelions = dandelions_1.copy()                        # dandelions=dandelions_1;
        dandelions = np.fmax(dandelions, LBv)                   # dandelions = max(dandelions,LB);  (MATLAB max ignores NaN -> fmax)
        dandelions = np.fmin(dandelions, UBv)                   # dandelions = min(dandelions,UB);

        # %% Decline stage
        dandelions_mean = matlab_sum_rows(dandelions) / Popsize  # dandelions_mean=sum(dandelions,1)/Popsize;
        for i in range(1, Popsize + 1):                         # for i=1:Popsize
            for j in range(1, Dim + 1):                         #   for j=1:Dim
                dandelions_2[i - 1, j - 1] = (dandelions[i - 1, j - 1] - beta[i - 1, j - 1] * alpha *
                                              (dandelions_mean[j - 1] - beta[i - 1, j - 1] * alpha * dandelions[i - 1, j - 1]))
                # dandelions_2(i,j)=dandelions(i,j)-beta(i,j)*alpha*(dandelions_mean(1,j)-beta(i,j)*alpha*dandelions(i,j));
        dandelions = dandelions_2.copy()                        # dandelions=dandelions_2;
        dandelions = np.fmax(dandelions, LBv)                   # dandelions = max(dandelions,LB);
        dandelions = np.fmin(dandelions, UBv)                   # dandelions = min(dandelions,UB);

        # %% Landing stage
        Step_length = levy(Popsize, Dim, 1.5, feed)             # Step_length=levy(Popsize,Dim,1.5);
        Elite = np.tile(Best_position, (Popsize, 1))            # Elite=repmat(Best_position,Popsize,1);
        for i in range(1, Popsize + 1):                         # for i=1:Popsize
            for j in range(1, Dim + 1):                         #   for j=1:Dim
                dandelions_3[i - 1, j - 1] = (Elite[i - 1, j - 1] + Step_length[i - 1, j - 1] * alpha *
                                              (Elite[i - 1, j - 1] - dandelions[i - 1, j - 1] * (2 * t / T)))
                # dandelions_3(i,j)=Elite(i,j)+Step_length(i,j)*alpha*(Elite(i,j)-dandelions(i,j)*(2*t/Maxiteration));
        dandelions = dandelions_3.copy()                        # dandelions=dandelions_3;
        dandelions = np.fmax(dandelions, LBv)                   # dandelions = max(dandelions,LB);
        dandelions = np.fmin(dandelions, UBv)                   # dandelions = min(dandelions,UB);

        for i in range(1, Popsize + 1):                         # for i=1:Popsize
            dandelionsFitness[i - 1] = Fobj(dandelions[i - 1, :])   # dandelionsFitness(1,i)=Fobj(dandelions(i,:));

        sorted_indexes = matlab_sort_idx(dandelionsFitness)     # [~,sorted_indexes]=sort(dandelionsFitness);
        dandelions = dandelions[sorted_indexes[0:Popsize] - 1, :]   # dandelions=dandelions(sorted_indexes(1:Popsize),:);
        SortfitbestN = dandelionsFitness[sorted_indexes[0:Popsize] - 1]  # SortfitbestN = dandelionsFitness(sorted_indexes(1:Popsize));

        if SortfitbestN[0] < Best_fitness:                      # if SortfitbestN(1)<Best_fitness
            Best_position = dandelions[0, :].copy()             #   Best_position=dandelions(1,:);
            Best_fitness = SortfitbestN[0]                      #   Best_fitness=SortfitbestN(1);
        Convergence_curve[t - 1] = Best_fitness                 # Convergence_curve(t)=Best_fitness;
        trace.append({"t": t, "fe_end": Fobj.count, "best": float(Best_fitness), "best_x": Best_position.copy()})
        t = t + 1                                               # t = t + 1;
    return Best_fitness, Best_position, Convergence_curve


# ------------------------------------------------------------------ adapter: port draws -> DO.m call order
def build_feed(log, N, D, vector_bounds=True):
    """Map fedo/algorithms/do.py draws onto DO.m calls.

    Per iteration the port draws (do.py rising/landing):
      P1 standard_normal((N,D))  beta            -> randn(Popsize,Dim)        element (i,j) <-> (i,j)
      P2 random()                alpha factor    -> rand()                    (alpha line)
      P3 random()                k factor        -> rand()                    (k line)
      P4 standard_normal()       weather xi      -> randn()                   (if randn()<1.5)
      if xi < 1.5:
      P5 standard_normal((N,D))  lambda          -> for i: randn(1,Dim) = P5[i,:]
      P6 random(N)               theta           ->        rand()     = P6[i]
      P7 random((N,D))           NEW             ->        rand(1,Dim)= P7[i,:]
         (MATLAB interleaves P5/P6/P7 per dandelion; the port draws each as one block)
      P8 normal(0,sigma_u,(N,D)) Levy u          -> random('Normal',0,sigma_u,N,D) element (i,j) <-> (i,j)
      P9 normal(0,1,(N,D))       Levy v          -> random('Normal',0,1,N,D)
    MATLAB fills rand/randn(N,D) column-major from its stream, NumPy row-major; the mapping
    is by matrix element (i,j), not by stream position.
    """
    rr = RecordReader(log)
    E = init_entries(rr, N, D, vector_bounds)
    it = 2
    while not rr.done:
        w = f"DO iteration t={it}"
        b = rr.take("standard_normal", (N, D), where=w)
        E.append(Entry("randn", (N, D), b.value, src=f"#{b.k} beta"))
        a = rr.take("random", (), where=w)
        E.append(Entry("rand", (), a.value, src=f"#{a.k} alpha"))
        kk = rr.take("random", (), where=w)
        E.append(Entry("rand", (), kk.value, src=f"#{kk.k} k"))
        xi = rr.take("standard_normal", (), where=w)
        E.append(Entry("randn", (), xi.value, src=f"#{xi.k} weather"))
        if xi.value < 1.5:
            lam = rr.take("standard_normal", (N, D), where=w)
            th = rr.take("random", (N,), where=w)
            nw = rr.take("random", (N, D), where=w)
            for i in range(N):
                E.append(Entry("randn", (1, D), lam.value[i], src=f"#{lam.k} lambda[{i}]"))
                E.append(Entry("rand", (), th.value[i], src=f"#{th.k} theta[{i}]"))
                E.append(Entry("rand", (1, D), nw.value[i], src=f"#{nw.k} NEW[{i}]"))
        u = rr.take("normal", (N, D), where=w)
        E.append(Entry("normal", (N, D), u.value, params={"mu": u.args[0], "sigma": u.args[1]}, src=f"#{u.k} levy u"))
        v = rr.take("normal", (N, D), where=w)
        E.append(Entry("normal", (N, D), v.value, params={"mu": v.args[0], "sigma": v.args[1]}, src=f"#{v.k} levy v"))
        it += 1
    return MatlabFeed(E)
