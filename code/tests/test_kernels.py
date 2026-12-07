import numpy as np, time
from fedo.problems.dps import get_problem as gd
from fedo.problems.vgpm import get_problem as gv
for get, names in [(gd, ['DPS-1', 'DPS-4', 'DPS-dev']), (gv, ['VGPM-1', 'VGPM-4', 'VGPM-dev'])]:
    for nm in names:
        p = get(nm); inst = p.meta['instance']
        rng = np.random.default_rng(5)
        Z = rng.uniform(p.lb[0], p.ub[0], (64, inst.dim))
        a = inst.decode(Z); b = inst.decode_ref(Z)
        assert np.array_equal(a, b), nm
        t = time.perf_counter(); [inst.f(Z[:30]) for _ in range(20)]; t30 = (time.perf_counter() - t) / 20
        t = time.perf_counter(); [inst.f(Z[:1]) for _ in range(200)]; t1 = (time.perf_counter() - t) / 200
        print(f'{nm}: identical decoders; f(30 rows) {t30*1e3:.2f} ms, f(1 row) {t1*1e3:.3f} ms')
