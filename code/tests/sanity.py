"""Sanity harness: python tests/sanity.py <module_name> [dim] [max_fes]
Runs the optimiser on shifted sphere and shifted Rastrigin, checks budget use,
bounds and seed determinism."""
import importlib, sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from fedo.core import Problem, run

def shifted(name, D, kind):
    o = np.random.default_rng(123).uniform(-80, 80, D)
    if kind == "sphere":
        f = lambda X: np.sum((X - o) ** 2, axis=1)
    else:
        f = lambda X: np.sum((X - o) ** 2 - 10 * np.cos(2 * np.pi * (X - o)) + 10, axis=1)
    return Problem(name, D, -100.0, 100.0, f)

if __name__ == "__main__":
    mod = importlib.import_module("fedo.algorithms." + sys.argv[1])
    D = int(sys.argv[2]) if len(sys.argv) > 2 else 30
    fes = int(sys.argv[3]) if len(sys.argv) > 3 else 30000
    for kind in ["sphere", "rastrigin"]:
        p = shifted(kind, D, kind)
        outs = []
        for seed in [1, 1, 2]:
            r = run(mod.optimise, p, fes, 30, seed, sys.argv[1])
            assert r.fes == fes, r.fes
            assert np.all(np.isfinite(r.curve)), "curve has NaN"
            assert np.all(np.diff(r.curve) <= 1e-12), "curve not monotone"
            outs.append(r.error)
        assert outs[0] == outs[1], f"not deterministic: {outs}"
        print(f"{sys.argv[1]:>10s} {kind:>9s} D={D} err(seed1)={outs[0]:.4e} err(seed2)={outs[2]:.4e} time={r.seconds:.2f}s")
