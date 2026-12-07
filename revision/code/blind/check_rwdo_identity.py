"""Diagnostic: with the initial population left unsorted (sort_init=False), the
blind RWDO must reproduce fedo.algorithms.rwdo bit for bit on the same seeds.
usage (PYTHONPATH=_work/code): python rev1/code/blind/check_rwdo_identity.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fedo.core import run  # noqa: E402
from fedo.cec2017 import get_problem  # noqa: E402
from fedo.algorithms import rwdo as rw_exist  # noqa: E402
import rwdo_blind  # noqa: E402

n = same = 0
for fid in (1, 4, 5, 10, 13, 22):
    for dim in (10, 30):
        p = get_problem(fid, dim)
        for r in (1, 2, 3):
            seed = 100000 * dim + 1000 * fid + r
            a = run(rw_exist.optimise, p, 30000, 30, seed, "rwdo")
            b = run(rwdo_blind.optimise, p, 30000, 30, seed, "rwdo_blind", sort_init=False)
            n += 1
            same += bool(a.error == b.error and np.array_equal(a.curve, b.curve))
print(f"identical runs (error and full curve): {same}/{n}")
