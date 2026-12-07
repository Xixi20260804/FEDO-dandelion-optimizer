"""Uniform random search (reference baseline for harness tests only)."""
import numpy as np
from fedo.core import init_uniform

def optimise(ev, pop_size, rng, **params):
    while not ev.exhausted:
        ev(init_uniform(rng, pop_size, ev.lb, ev.ub))
