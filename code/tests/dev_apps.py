"""Design-time check on the two development instances (never reported as results).
usage: python tests/dev_apps.py runs spec1 spec2 ..."""
import sys, os, importlib
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from tests.dev_cec2014 import parse

def job(a):
    spec, inst, seed = a
    from fedo.core import run
    if inst.startswith('DPS'):
        from fedo.problems.dps import get_problem
    else:
        from fedo.problems.vgpm import get_problem
    p = get_problem(inst)
    name, params = parse(spec)
    mod = importlib.import_module('fedo.algorithms.' + name)
    return spec, inst, -run(mod.optimise, p, 30000, 30, seed, name, **params).best_f

if __name__ == '__main__':
    runs, specs = int(sys.argv[1]), sys.argv[2:]
    jobs = [(s, i, r) for s in specs for i in ['DPS-dev', 'VGPM-dev'] for r in range(1, runs + 1)]
    with Pool(10) as pool:
        out = pool.map(job, jobs)
    for s in specs:
        print(f'{s:>55s}', ' '.join(f"{i}: {np.mean([j for ss, ii, j in out if ss == s and ii == i]):.4f}+-{np.std([j for ss, ii, j in out if ss == s and ii == i]):.4f}" for i in ['DPS-dev', 'VGPM-dev']))
