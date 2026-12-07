"""What the unmodified CPO.m does with Pop_size=30 and its hard-coded N_min=120.

The literal transcription is run with its own random numbers (MatlabFeed with no port
entries, so every call is served by the auxiliary generator) on CEC2017 F5, D=10.
Pop_size after each sweep is fix(120+(30-120)*(1-rem(t,Tmax/2)/Tmax/2)), which exceeds 30
as soon as rem(t,Tmax/2)/Tmax/2 > 1/90; the next sweep then reads X(31,:), which MATLAB
rejects ("Index exceeds the number of array elements").  Python raises IndexError at the
same statement.
"""
import os
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from fedo.cec2017 import get_problem  # noqa: E402
from _common import MatlabFeed, Fobj, rowwise_problem  # noqa: E402
import cpo_matlab  # noqa: E402

prob = rowwise_problem(get_problem(5, 10))
for nmin in (120, 28):
    feed = MatlabFeed([], aux_seed=1, allow_overrun=True)
    fob = Fobj(prob)
    trace = []
    try:
        gf, gs, cc, early = cpo_matlab.CPO(30, 2970, prob.ub, prob.lb, 10, fob, feed, trace, N_min=nmin, opt=prob.f_opt)
        sizes = sorted({tr["pop_size"] for tr in trace})
        print(f"N_min={nmin}: finished, main-loop FEs={len(trace)}, Pop_size values seen={sizes}, best={gf:.6g}")
    except IndexError as exc:
        last = trace[-1] if trace else {}
        print(f"N_min={nmin}: IndexError after {len(trace)} main-loop FEs "
              f"(t={last.get('t')}, Pop_size of the failing sweep > 30): {exc}")
