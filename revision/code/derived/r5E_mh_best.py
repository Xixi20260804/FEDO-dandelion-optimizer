"""Best run (max J), mean, SD of M+H (E13c cold, E13d warm) and FEDO+elite (E14) per instance,
read from the stored records with analyse_rev.block_J (no optimiser run). Also runs improving for warm cells."""
import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import numpy as np
import analyse_r5_runs as R
import analyse_rev as A

out = []
for inst in ["DPS-1", "DPS-2", "DPS-3", "DPS-4", "VGPM-1", "VGPM-2", "VGPM-3", "VGPM-4"]:
    J, s, t = R.J_cold(R.MH, inst)
    F, sf, tf = R.J_cold("fedo_final", inst)
    out.append(f"cold M+H {inst}: n={len(J)} mean={J.mean():.6f} sd={J.std(ddof=1):.6f} best={J.max():.6f} "
               f"seeds_match_fedo={np.array_equal(s, sf)} fedo_minus_mh={F.mean()-J.mean():+.6f}")
for inst in ["VGPM-1", "VGPM-2", "VGPM-3", "VGPM-4"]:
    J, s, t = R.J_warm(R.MH, inst)
    out.append(f"warm M+H {inst}: n={len(J)} mean={J.mean():.6f} sd={J.std(ddof=1):.6f} best={J.max():.6f}")
    J, s, t = R.J_warm(R.EH, inst)
    out.append(f"warm FEDO+elite {inst}: n={len(J)} mean={J.mean():.6f} sd={J.std(ddof=1):.6f} best={J.max():.6f}")
    J, s, t = R.J_cold(R.EH, inst)
    out.append(f"cold FEDO+elite {inst}: n={len(J)} mean={J.mean():.6f} sd={J.std(ddof=1):.6f} best={J.max():.6f}")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "results", "summary", "derived", "r5E_mh_best.txt"), "w", encoding="utf-8").write("\n".join(out))
print("\n".join(out))
