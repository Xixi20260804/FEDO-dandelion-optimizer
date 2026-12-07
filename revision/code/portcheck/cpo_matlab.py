"""Literal transcription of CPO.m (Crested Porcupine Optimizer, Abdel-Basset et al. 2024)
+ initialization.m, + adapter.

Source read (2026-12-04, raw text via the built-in browser):
  https://raw.githubusercontent.com/NourElDmerdash/CPO/main/CPO/CPO.m
  blob 6f0cd335f7bcd55ee7eccf3197f9400444d99c13, last commit ac600d9100b6559690a66f66d188ba50a307534c
  https://raw.githubusercontent.com/NourElDmerdash/CPO/main/CPO/initialization.m
  blob 9b6a9b4a6eaf1887ac901be6b6e40f6b1ef54270 (author header "CPO source code demo 1.0")
  main.m (blob 88ffb772f5abc468a3f9e384e3d8c30c77ef3b17) only for the calling convention:
  CP_no=130, Tmax=1000000 "Maximum number of Function evaluations", fhd=cec17_func, fobj=Fun_id.

Parameters that the .m file hard-codes are exposed only where the port must differ
(N_min, see cpo.md: N_min=120 > Pop_size=30 would make MATLAB index past X) and for the
known-optimum early stop (opt = fobj*100 with the CEC function id).
"""
import math

import numpy as np

from _common import Entry, RecordReader, MatlabFeed, init_entries, matlab_sum_vec, MATLAB_EPS


def initialization(SearchAgents_no, dim, ub, lb, feed):
    ub = np.atleast_1d(np.asarray(ub, dtype=float))
    lb = np.atleast_1d(np.asarray(lb, dtype=float))
    Boundary_no = len(ub)                                        # Boundary_no= length(ub);
    if Boundary_no == 1:                                         # if Boundary_no==1
        Positions = feed.rand(SearchAgents_no, dim) * (ub - lb) + lb   # Positions=rand(SearchAgents_no,dim).*(ub-lb)+lb;
    if Boundary_no > 1:                                          # if Boundary_no>1
        Positions = np.zeros((SearchAgents_no, dim))
        for i in range(1, dim + 1):                              #   for i=1:dim
            ub_i = ub[i - 1]                                     #     ub_i=ub(i);
            lb_i = lb[i - 1]                                     #     lb_i=lb(i);
            Positions[:, i - 1] = feed.rand(SearchAgents_no, 1) * (ub_i - lb_i) + lb_i  # Positions(:,i)=rand(SearchAgents_no,1).*(ub_i-lb_i)+lb_i;
    return Positions


def matlab_rem(a, b):
    """rem(a,b) for positive a, b (exact, like C fmod)."""
    return math.fmod(a, b)


def CPO(Pop_size, Tmax, ub, lb, dim, fobj, feed, trace, N_min=120, opt=None, sum_fn=matlab_sum_vec):
    """function [Gb_Fit,Gb_Sol,Conv_curve]=CPO(Pop_size,Tmax,ub,lb,dim,fobj,fhd)

    fobj here is the objective callable (MATLAB: feval(fhd, X(i,:)', fobj));
    opt is MATLAB's `opt=fobj*100` (known optimum of the CEC function), None disables it.
    trace receives one dict per main-loop evaluation: {t, fe_end, best, pop_size}.
    """
    ub = np.asarray(ub, dtype=float)
    lb = np.asarray(lb, dtype=float)
    Gb_Fit = np.zeros(dim)                                       # Gb_Fit=zeros(1,dim);
    Gb_Sol = np.inf                                              # Gb_Sol=inf;
    Conv_curve = np.zeros(Tmax)                                  # Conv_curve=zeros(1,Tmax);
    N = Pop_size                                                 # N=Pop_size;
    N_min = N_min                                                # N_min=120;   (exposed, see docstring)
    T = 2                                                        # T=2;
    alpha = 0.2                                                  # alpha=0.2;
    Tf = 0.8                                                     # Tf=0.8;
    feed.where = "CPO init"
    X = initialization(Pop_size, dim, ub, lb, feed)              # X=initialization(Pop_size,dim,ub,lb);
    t = 0                                                        # t=0;
    fitness = np.zeros(Pop_size)
    for i in range(1, Pop_size + 1):                             # for i=1:Pop_size
        fitness[i - 1] = fobj(X[i - 1, :])                       #   fitness(i)=feval(fhd, X(i,:)',fobj);
    index = int(np.argmin(fitness))                              # [Gb_Fit,index]=min(fitness);  (first minimum)
    Gb_Fit = fitness[index]
    Gb_Sol = X[index, :].copy()                                  # Gb_Sol=X(index,:);
    Xp = X.copy()                                                # Xp=X;
    # opt=fobj*100;  -> parameter `opt`
    early_stop = False
    sweep = 0
    while t <= Tmax and not (opt is not None and Gb_Fit == opt):  # while t<=Tmax && Gb_Fit~=opt
        sweep += 1
        feed.where = f"CPO sweep {sweep} start"
        r2 = feed.rand()                                         # r2=rand;
        for i in range(1, Pop_size + 1):                         # for i=1:Pop_size
            feed.where = f"CPO sweep {sweep} i={i} t={t}"
            U1 = feed.rand(1, dim) > feed.rand()                 #   U1=rand(1,dim)>rand;
            U1d = U1.astype(float)                               #   (logical used in arithmetic -> double)
            if feed.rand() < feed.rand():                        #   if rand<rand %% Exploration phase
                if feed.rand() < feed.rand():                    #     if rand<rand %% First defense mechanism
                    y = (X[i - 1, :] + X[feed.randi(Pop_size) - 1, :]) / 2    # y=(X(i,:)+X(randi(Pop_size),:))/2;
                    X[i - 1, :] = X[i - 1, :] + (feed.randn()) * np.abs(2 * feed.rand() * Gb_Sol - y)
                    # X(i,:)=X(i,:)+(randn).*abs(2*rand*Gb_Sol-y);
                else:                                            #     else %% Second defense mechanism
                    y = (X[i - 1, :] + X[feed.randi(Pop_size) - 1, :]) / 2    # y=(X(i,:)+X(randi(Pop_size),:))/2;
                    X[i - 1, :] = (U1d * X[i - 1, :] + (1 - U1d) *
                                   (y + feed.rand() * (X[feed.randi(Pop_size) - 1, :] - X[feed.randi(Pop_size) - 1, :])))
                    # X(i,:)=(U1).*X(i,:)+(1-U1).*(y+rand*(X(randi(Pop_size),:)-X(randi(Pop_size),:)));
            else:
                Yt = 2 * feed.rand() * (1 - t / Tmax) ** (t / Tmax)     # Yt=2*rand*(1-t/(Tmax))^(t/(Tmax));
                U2 = feed.rand(1, dim) < 0.5 * 2 - 1             #   U2=rand(1,dim)<0.5*2-1;
                S = feed.rand() * U2.astype(float)               #   S=rand*U2;
                if feed.rand() < Tf:                             #   if rand<Tf %% Third defense mechanism
                    St = np.exp(fitness[i - 1] / (sum_fn(fitness) + MATLAB_EPS))   # St=exp(fitness(i)/(sum(fitness)+eps));
                    S = S * Yt * St                              #     S=S.*Yt.*St;
                    X[i - 1, :] = ((1 - U1d) * X[i - 1, :] + U1d *
                                   (X[feed.randi(Pop_size) - 1, :] + St * (X[feed.randi(Pop_size) - 1, :] - X[feed.randi(Pop_size) - 1, :]) - S))
                    # X(i,:)= (1-U1).*X(i,:)+U1.*(X(randi(Pop_size),:)+St*(X(randi(Pop_size),:)-X(randi(Pop_size),:))-S);
                else:                                            #   else %% Fourth defense mechanism
                    Mt = np.exp(fitness[i - 1] / (sum_fn(fitness) + MATLAB_EPS))   # Mt=exp(fitness(i)/(sum(fitness)+eps));
                    vt = X[i - 1, :].copy()                      #     vt=X(i,:);
                    Vtp = X[feed.randi(Pop_size) - 1, :].copy()  #     Vtp=X(randi(Pop_size),:);
                    Ft = feed.rand(1, dim) * (Mt * (-vt + Vtp))  #     Ft=rand(1,dim).*(Mt*(-vt+Vtp));
                    S = S * Yt * Ft                              #     S=S.*Yt.*Ft;
                    X[i - 1, :] = (Gb_Sol + (alpha * (1 - r2) + r2) * (U2.astype(float) * Gb_Sol - X[i - 1, :])) - S
                    # X(i,:)= (Gb_Sol+(alpha*(1-r2)+r2)*(U2.*Gb_Sol-X(i,:)))-S;
            # %% Return the search agents that exceed the search space's bounds
            for j in range(1, X.shape[1] + 1):                   #   for j=1:size(X,2)
                if X[i - 1, j - 1] > ub[j - 1]:                  #     if  X(i,j)>ub(j)
                    X[i - 1, j - 1] = lb[j - 1] + feed.rand_bound(j - 1) * (ub[j - 1] - lb[j - 1])   # X(i,j)=lb(j)+rand*(ub(j)-lb(j));
                elif X[i - 1, j - 1] < lb[j - 1]:                #     elseif  X(i,j)<lb(j)
                    X[i - 1, j - 1] = lb[j - 1] + feed.rand_bound(j - 1) * (ub[j - 1] - lb[j - 1])   # X(i,j)=lb(j)+rand*(ub(j)-lb(j));
            nF = fobj(X[i - 1, :])                               #   nF=feval(fhd, X(i,:)',fobj);
            if fitness[i - 1] < nF:                              #   if  fitness(i)<nF
                X[i - 1, :] = Xp[i - 1, :]                       #     X(i,:)=Xp(i,:);
            else:
                Xp[i - 1, :] = X[i - 1, :]                       #     Xp(i,:)=X(i,:);
                fitness[i - 1] = nF                              #     fitness(i)=nF;
                if fitness[i - 1] <= Gb_Fit:                     #     if  fitness(i)<=Gb_Fit
                    Gb_Sol = X[i - 1, :].copy()                  #       Gb_Sol=X(i,:);
                    Gb_Fit = fitness[i - 1]                      #       Gb_Fit=fitness(i);
            trace.append({"t": t, "fe_end": fobj.count, "best": float(Gb_Fit), "pop_size": Pop_size})
            t = t + 1                                            #   t=t+1;
            if t > Tmax:                                         #   if t>Tmax
                break                                            #     break
            Conv_curve[t - 1] = Gb_Fit                           #   Conv_curve(t)=Gb_Fit;
        Pop_size = int(np.fix(N_min + (N - N_min) * (1 - (matlab_rem(t, Tmax / T) / Tmax / T))))
        # Pop_size=fix(N_min+(N-N_min)*(1-(rem(t,Tmax/T)/Tmax/T)));
    if opt is not None and Gb_Fit == opt:
        early_stop = True
    return Gb_Fit, Gb_Sol, Conv_curve, early_stop


# ------------------------------------------------------------------ adapter: port draws -> CPO.m call order
def build_feed(log, N0, D, Tf=0.8, variant="code", vector_bounds=True, aux_seed=13579):
    """Map fedo/algorithms/cpo.py draws onto CPO.m calls.

    Per sweep (n = current Pop_size) the port draws, up front:
      P0  random()               r2                 -> r2=rand
      P1  random((n,D))          U1 left operand    -> rand(1,dim)   = P1[i,:]
      P2  random((n,1))          U1 right operand   -> rand          = P2[i,0]
      P3,P4 random(n), random(n) tau8, tau9          -> if rand<rand  = P3[i], P4[i]
      P5,P6 random(n), random(n) tau6, tau7          -> if rand<rand  = P5[i], P6[i]   (exploration only)
      P7  random(n)              tau10 (vs Tf)       -> if rand<Tf    = P7[i]          (exploitation only)
      P8  integers(0,n,(n,3))    partner indices     -> randi(Pop_size) calls, in textual order,
                                                        = P8[i,0]+1, P8[i,1]+1, P8[i,2]+1 (as many as the branch uses)
      P9  standard_normal(n)     tau1                -> randn         (1st defence)
      P10 random(n)              tau2 / tau3         -> rand          (1st: 2*rand*Gb_Sol, 2nd: y+rand*(...))
      P11 random(n)              rand in gamma_t     -> rand          (Yt line)
      P12 random(n)              rand in S=rand*U2   -> rand          (S line)
      [P12b random((n,D)) only for variant="paper": sign vector U2]
      P13 random((n,D))          rand(1,dim) in Ft   -> rand(1,dim)   (4th defence)
      P14 random((n,D))          boundary re-init    -> per violating component j: rand = P14[i,j]
    MATLAB-only: U2=rand(1,dim)<0.5*2-1 consumes rand(1,dim) in every exploitation step; the port
    (variant "code") draws nothing for it because the comparison is always false.  Those values
    come from an auxiliary generator and cannot influence any result.
    """
    aux = np.random.default_rng(aux_seed)
    rr = RecordReader(log)
    E = init_entries(rr, N0, D, vector_bounds)
    sweep = 0
    while not rr.done:
        sweep += 1
        w = f"CPO sweep {sweep}"
        r2 = rr.take("random", (), where=w)
        E.append(Entry("rand", (), r2.value, src=f"#{r2.k} r2"))
        u1a = rr.take("random", None, where=w)
        n = u1a.shape[0]
        if u1a.shape != (n, D):
            raise RuntimeError(f"{w}: unexpected U1 shape {u1a.shape}")
        u1b = rr.take("random", (n, 1), where=w)
        t8 = rr.take("random", (n,), where=w)
        t9 = rr.take("random", (n,), where=w)
        t6 = rr.take("random", (n,), where=w)
        t7 = rr.take("random", (n,), where=w)
        t10 = rr.take("random", (n,), where=w)
        idx = rr.take("integers", (n, 3), args=(0, n), where=w)
        tn = rr.take("standard_normal", (n,), where=w)
        ta = rr.take("random", (n,), where=w)
        tg = rr.take("random", (n,), where=w)
        ts = rr.take("random", (n,), where=w)
        u2r = rr.take("random", (n, D), where=w) if variant == "paper" else None
        fr = rr.take("random", (n, D), where=w)
        rb = rr.take("random", (n, D), where=w)
        for i in range(n):
            E.append(Entry("rand", (1, D), u1a.value[i], src=f"#{u1a.k} U1 rand(1,dim)[{i}]"))
            E.append(Entry("rand", (), u1b.value[i, 0], src=f"#{u1b.k} U1 rand[{i}]"))
            E.append(Entry("rand", (), t8.value[i], src=f"#{t8.k} tau8[{i}]"))
            E.append(Entry("rand", (), t9.value[i], src=f"#{t9.k} tau9[{i}]"))
            ri = lambda c: Entry("randi", (), int(idx.value[i, c]) + 1, params={"lo": 1, "hi": n},
                                 src=f"#{idx.k} idx[{i},{c}]+1")
            if t8.value[i] < t9.value[i]:
                E.append(Entry("rand", (), t6.value[i], src=f"#{t6.k} tau6[{i}]"))
                E.append(Entry("rand", (), t7.value[i], src=f"#{t7.k} tau7[{i}]"))
                if t6.value[i] < t7.value[i]:
                    E.append(ri(0))
                    E.append(Entry("randn", (), tn.value[i], src=f"#{tn.k} tau1[{i}]"))
                    E.append(Entry("rand", (), ta.value[i], src=f"#{ta.k} tau2[{i}]"))
                else:
                    E.append(ri(0))
                    E.append(Entry("rand", (), ta.value[i], src=f"#{ta.k} tau3[{i}]"))
                    E.append(ri(1))
                    E.append(ri(2))
            else:
                E.append(Entry("rand", (), tg.value[i], src=f"#{tg.k} Yt rand[{i}]"))
                if variant == "paper":
                    raise NotImplementedError("paper variant has no MATLAB counterpart")
                E.append(Entry("rand", (1, D), aux.random(D), matlab_only=True, src="U2 rand(1,dim) (MATLAB-only, aux)"))
                E.append(Entry("rand", (), ts.value[i], src=f"#{ts.k} S rand[{i}]"))
                E.append(Entry("rand", (), t10.value[i], src=f"#{t10.k} tau10[{i}]"))
                if t10.value[i] < Tf:
                    E.append(ri(0))
                    E.append(ri(1))
                    E.append(ri(2))
                else:
                    E.append(ri(0))
                    E.append(Entry("rand", (1, D), fr.value[i], src=f"#{fr.k} Ft rand(1,dim)[{i}]"))
            E.append(Entry("rand_pool", (1, D), rb.value[i], src=f"#{rb.k} boundary pool[{i}]"))
    return MatlabFeed(E)
