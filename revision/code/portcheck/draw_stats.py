"""Summary of the random inputs the ports draw (method, count, range, moments).

Runs each port once (CEC2017 F10, D=30, 30,000 FEs, seed 7, N=30) through RecordingRNG and
prints, per draw role, the number of values, the observed range and simple moments, so the
ranges of randi-type draws (p in 2..5, q in 10..N, partner index in 1..Pop_size) and the
distributions (U(0,1), N(0,1), N(0, sigma_u^2)) can be checked against the MATLAB calls.
"""
import os
import sys
from collections import defaultdict

os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np  # noqa: E402

from fedo.cec2017 import get_problem  # noqa: E402
from fedo.algorithms import do as do_port, rbmo as rbmo_port, cpo as cpo_port  # noqa: E402
from _common import RecordingRNG, TracingEvaluator  # noqa: E402

N = 30


def summarize(alg, mod):
    prob = get_problem(10, 30)
    rng = RecordingRNG(7)
    ev = TracingEvaluator(prob, 30000)
    mod.optimise(ev, N, rng)
    groups = defaultdict(list)
    for d in rng.log:
        key = d.method
        if d.method == "integers":
            key = f"integers(lo={d.args[0]}, hi_excl={d.args[1]})"
        elif d.method == "normal":
            key = f"normal(loc={d.args[0]}, scale={d.args[1]:.6f})"
        groups[key].append(np.ravel(d.value))
    print(f"== {alg}: {len(rng.log)} generator calls, FEs={ev.fes}")
    for key, vals in sorted(groups.items()):
        v = np.concatenate(vals).astype(float)
        if key.startswith("integers"):
            lo_excl = key
            u, c = np.unique(v, return_counts=True)
            span = f"values {int(u.min())}..{int(u.max())}, {len(u)} distinct, min/max share {c.min()/v.size:.4f}/{c.max()/v.size:.4f}"
            print(f"  {key:40s} n={v.size:9d}  {span}")
        else:
            print(f"  {key:40s} n={v.size:9d}  min={v.min():.4g} max={v.max():.4g} mean={v.mean():.4f} std={v.std():.4f}")


if __name__ == "__main__":
    for alg, mod in (("do", do_port), ("rbmo", rbmo_port), ("cpo", cpo_port)):
        summarize(alg, mod)
