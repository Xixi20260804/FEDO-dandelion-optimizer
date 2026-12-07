"""Development harness on CEC2014 (kept separate from the CEC2017 test suite).
usage: python tests/dev_cec2014.py D runs spec1 spec2 ...   spec = module[:k=v[:k=v]]"""
import sys, os, importlib, warnings, json
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
warnings.filterwarnings('ignore')

def parse(spec):
    name, *kv = spec.split(':')
    params = {}
    for item in kv:
        k_, v_ = item.split('=')
        if v_ in ('True', 'False'): params[k_] = v_ == 'True'
        else:
            try: params[k_] = int(v_)
            except ValueError:
                try: params[k_] = float(v_)
                except ValueError: params[k_] = v_
    return name, params

def job(args):
    spec, fid, D, seed = args
    import opfunu
    from fedo.core import Problem, run
    f = getattr(opfunu.cec_based.cec2014, f'F{fid}2014')(ndim=D)
    p = Problem(f'F{fid}', D, -100, 100, lambda X: np.array([f.evaluate(x) for x in X]), f_opt=f.f_global)
    name, params = parse(spec)
    mod = importlib.import_module('fedo.algorithms.' + name)
    r = run(mod.optimise, p, 30000 if D <= 30 else 30000, 30, seed, name, **params)
    return spec, fid, seed, max(r.error, 1e-8)

if __name__ == '__main__':
    D, runs, specs = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3:]
    fids = list(range(1, 31))
    jobs = [(s, f, D, seed) for s in specs for f in fids for seed in range(1, runs + 1)]
    with Pool(10) as pool:
        out = pool.map(job, jobs, chunksize=1)
    err = {s: {f: [] for f in fids} for s in specs}
    for s, f, seed, e in out: err[s][f].append(e)
    M = np.array([[np.mean(err[s][f]) for s in specs] for f in fids])  # funcs x specs
    from scipy.stats import rankdata
    ranks = np.array([rankdata(row) for row in M])
    print(f'D={D} runs={runs}')
    for j, s in enumerate(specs):
        print(f'{s:>60s}  meanrank={ranks[:, j].mean():.2f}  mean log10 err={np.mean(np.log10(M[:, j])):.3f}')
    print('per-function mean error (rows F1..F30):')
    for i, f in enumerate(fids):
        print(f'F{f:<3d}' + ' '.join(f'{M[i, j]:10.3e}' for j in range(len(specs))))
    os.makedirs('../results/dev', exist_ok=True)
    tag = '_'.join(x.replace(':', '-').replace('=', '') for x in specs)[:150]
    json.dump({'D': D, 'runs': runs, 'specs': specs, 'M': M.tolist()}, open(f'../results/dev/dev2014_D{D}_{tag}.json', 'w'))
