"""Quick comparison on shifted sphere/rastrigin/rosenbrock/ackley/griewank for development."""
import sys, os, importlib
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from fedo.core import Problem, run

def make(kind, D, shift=True):
    rng = np.random.default_rng(7)
    o = rng.uniform(-80, 80, D) if shift else np.zeros(D)
    Q, _ = np.linalg.qr(rng.standard_normal((D, D)))
    def z(X): return (X - o) @ Q.T
    fs = {
     'sphere': lambda X: np.sum(z(X)**2, 1),
     'rastrigin': lambda X: np.sum((0.0512*z(X))**2 - 10*np.cos(2*np.pi*0.0512*z(X)) + 10, 1),
     'rosen': lambda X: (lambda Z: np.sum(100*(Z[:,1:]-Z[:,:-1]**2)**2 + (Z[:,:-1]-1)**2, 1))(0.02048*z(X)+1),
     'ackley': lambda X: (lambda Z: -20*np.exp(-0.2*np.sqrt(np.mean(Z**2,1))) - np.exp(np.mean(np.cos(2*np.pi*Z),1)) + 20 + np.e)(0.32768*z(X)),
     'schwefel': lambda X: (lambda Z: 418.9829*D - np.sum(Z*np.sin(np.sqrt(np.abs(Z))),1))(10*z(X) + 420.9687462275036),
    }
    return Problem(kind, D, -100, 100, fs[kind])

if __name__ == '__main__':
    D = int(sys.argv[1]); runs = int(sys.argv[2]); shift = sys.argv[3] == '1'
    specs = sys.argv[4:]
    for kind in ['sphere','rastrigin','rosen','ackley','schwefel']:
        p = make(kind, D, shift)
        line = f'{kind:>10s}'
        for spec in specs:
            name, *kv = spec.split(':')
            params = {}
            for item in kv:
                k_, v_ = item.split('=')
                params[k_] = (v_ == 'True') if v_ in ('True','False') else float(v_) if '.' in v_ else int(v_)
            mod = importlib.import_module('fedo.algorithms.' + name)
            errs = [run(mod.optimise, p, 30000, 30, s, name, **params).error for s in range(1, runs+1)]
            line += f' | {spec[:28]:>28s} {np.mean(errs):.3e}'
        print(line)
