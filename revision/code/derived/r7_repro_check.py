"""Spot check: re-run a few E15 jobs in one process (one BLAS thread) and compare with the stored records."""
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..", "code")))
import blocks as BL  # noqa: E402
import revrun  # noqa: E402

J = BL.E15()
pick = [("fedo_final", "DPSr3-1301_seat_scale0.5", 3), ("cmaes", "DPSr3-1303_req_c0.5", 7),
        ("fedo_final", "VGPMr3-2302_seats_pg1.3", 1), ("lshade", "VGPMr3-2303_remote_x2", 10)]
for spec, cell, r in pick:
    j = [x for x in J if x[1] == spec and x[2] == cell and x[4] == r][0]
    out = revrun.job(j)
    d = np.load(revrun.cell_path("E15", spec, cell))
    i = int(np.where(d["runs"] == r)[0][0])
    same = out[5] == d["errors"][i] and np.array_equal(out[8], d["best_x"][i])
    print(spec, cell, r, "stored", d["errors"][i], "rerun", out[5], "identical" if same else "DIFFERENT")
