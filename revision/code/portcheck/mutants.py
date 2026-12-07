"""Structural negative controls: plausible alternative readings of each algorithm are
patched into the MATLAB transcription (the port is untouched).  Each must be reported as
different by the same comparison that reports the faithful transcription as identical;
otherwise the check would be blind to that kind of error.

  DO-M1   Levy step multiplied by 0.01 (the paper's s = 0.01, not applied in DO.m)
  RBMO-M1 Food storage read literally from the paper's Eq. (7): keep the old point if
          fit_old > fit (i.e. keep the worse one)
  CPO-M1  population size from the paper's Eq. (2), rem(t,Tmax/T)/(Tmax/T), instead of the
          code's rem(t,Tmax/T)/Tmax/T
  CPO-M2  S_i = exp(f_i / (sum of the first 29 fitness values + eps)) instead of all N'=30
All on CEC2017 F5, D=10, seed 1, short budget; sum(fitness) as np.sum for CPO so that the
faithful run is bit-identical.
"""
import math
import os
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np  # noqa: E402

import run_portcheck as R  # noqa: E402
import do_matlab  # noqa: E402
import rbmo_matlab  # noqa: E402
import cpo_matlab  # noqa: E402


def show(name, r):
    if r["status"] != "ok":
        print(f"{name:8s} -> {r['status']}: {r['error'][:220]}")
    else:
        print(f"{name:8s} -> identical={r['positions_identical'] and r['fitness_identical']} "
              f"first_diff_FE={r['first_diff_FE']} max|dpos|={r['max_abs_pos']:.3g} "
              f"max|dfit|={r['max_abs_fit']:.3g} max|dbest|={r['max_abs_best_alg']:.3g}")


# faithful references
show("DO", R.one_case("do", 5, 10, 3000, 1))
show("RBMO", R.one_case("rbmo", 5, 10, 3030, 1))
show("CPO", R.one_case("cpo", 5, 10, 3000, 1, cpo_sum="numpy"))

# DO-M1
orig = do_matlab.levy
do_matlab.levy = lambda n, m, beta, feed: 0.01 * orig(n, m, beta, feed)
show("DO-M1", R.one_case("do", 5, 10, 3000, 1))
do_matlab.levy = orig

# RBMO-M1
orig = rbmo_matlab.Food_storage


def food_storage_paper(fit, X, fit_old, X_old):
    Inx = (fit_old > fit)
    Indx = np.repeat(Inx[:, None], X.shape[1], axis=1)
    X = Indx * X_old + (~Indx) * X
    fit = Inx * fit_old + (~Inx) * fit
    return fit, X, fit.copy(), X.copy()


rbmo_matlab.Food_storage = food_storage_paper
show("RBMO-M1", R.one_case("rbmo", 5, 10, 3030, 1))
rbmo_matlab.Food_storage = orig

# CPO-M1: rem(t,Tmax/T)/Tmax/T  ->  rem(t,Tmax/T)/(Tmax/T)  (T=2: multiply rem by T*T)
orig = cpo_matlab.matlab_rem
cpo_matlab.matlab_rem = lambda a, b: math.fmod(a, b) * 4
show("CPO-M1", R.one_case("cpo", 5, 10, 3000, 1, cpo_sum="numpy"))
cpo_matlab.matlab_rem = orig

# CPO-M2
R.CPO_SUM["first29"] = lambda f: np.sum(f[:29])
show("CPO-M2", R.one_case("cpo", 5, 10, 3000, 1, cpo_sum="first29"))
