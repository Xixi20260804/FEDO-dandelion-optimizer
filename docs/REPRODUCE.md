# Recomputing all runs

This file gives the order in which the stored runs were produced. Recomputing everything takes several days
on a 6-core desktop (run times: README, section 6.1). Every run has a fixed seed (README, section 6.2), so the
number of worker processes does not change the results; the number of BLAS threads does for CMA-ES, L-SHADE
and jSO at D = 100 (README, section 6.4). The campaign runners skip cells whose record file exists: move the
stored records away first (or write to another folder with `--out` where available).

Environment: `pip install -r requirements.txt`. Leave `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS` and
`MKL_NUM_THREADS` unset for steps 1-4 (as for the stored submission runs; `run_fullbudget_hd.ps1` sets them to 1
itself); the revision scripts set them to 1 themselves.

## Quick check (one run)

From `code/` with `PYTHONPATH=.`, one run of FEDO on CEC2017 F1, D = 10, with the campaign seed of run 1
(100,000 x 10 + 1000 x 1 + 1) must reproduce the stored final error and 100-point curve bit for bit:

```
python -c "import numpy as np; from fedo import cec2017 as C; from fedo.core import run; from fedo.algorithms import fedo_final; d = np.load('../results/cec2017/fedo_final/F1_D10.npz'); i = int(np.where(d['runs'] == 1)[0][0]); r = run(fedo_final.optimise, C.get_problem(1, 10), 30000, 30, 1001001, 'fedo_final'); print(r.error == float(d['errors'][i]), np.array_equal(r.curve, d['curves'][i]))"
```

The expected output is `True True`.
PowerShell launchers use `$env:FEDO_PYTHON` if set, else `python`; bash chains use `$PY`, else `python`.

## Submission (from `code/`, with `PYTHONPATH=.`)

1. Nine swarm algorithms on CEC2017. The command was not stored in a script; the log
   (`results/log_main_competitors.txt`: 1,044 cells, 31,320 runs) matches
   `python experiments/run_bench.py --suite cec2017 --dims 10 30 50 100 --algs do gwo woa hho coa sboa bka rbmo cpo --runs 30 --out ../results/cec2017 --workers 8`
   (worker count not recorded).
2. `bash experiments/chain_fedo.sh`: FEDO on CEC2017; FEDO on DPS and VGPM; `diag_instrument.py`;
   `diag_shift.py` for 13 algorithms; the six ablation variants; the six sensitivity settings.
3. `bash experiments/chain_after_competitors.sh` (waits for "finished" in `log_main_competitors.txt`):
   L-SHADE, jSO, CMA-ES, mDO and RWDO on CEC2017; the nine swarm algorithms on DPS and VGPM.
4. `bash experiments/chain_extra.sh` (warm start on VGPM; full budget at D = 10 and 30, runs 1-10) and
   `powershell -File experiments/run_fullbudget_hd.ps1` (full budget at D = 50 and 100, runs 1-10).
5. Read-outs, in this order (`facts.py` reads `apps_readout.json` and appends `readoffs.md` and
   `fb_stagnation.md`): `python experiments/analyze.py`, `python experiments/app_readout.py`,
   `python experiments/readoffs.py`, `python experiments/fb_stagnation.py`, `python experiments/facts.py`;
   figures: `python figs/fig_cec.py`, `python figs/fig_apps.py` (figure-QA helpers optional, README section 6.3).
6. Checks: `python tests/repro_check_env.py` (re-runs stored cells), `python tests/test_kernels.py`,
   `python tests/check_literal_gwo_woa_hho.py`, `python tests/equivalence_coa_sboa_bka.py`;
   `python tests/test_cec2017.py` needs the official C code first (`python tools/fetch_cec2017_official.py --no-build`
   from the root; see "Implementation checks with the official C code" below).

## Revision (from `revision/code/`)

7. `python tests_rev/selftest.py`: `revalgs/fedo_rev.py` reproduces the stored runs of `fedo_final` and of the
   ablation variants bit for bit; the runner reproduces stored application and full-budget runs.
8. `powershell -File launch.ps1 -Blocks "E1 E2a E2b E4a E4b E6 E7a E7b E8" -Tag main` and
   `powershell -File launch.ps1 -Blocks "E5" -Tag fullbudget` (`-Workers` sets the worker count, default 6;
   logs `revision/results/log_main.txt`, `log_fullbudget.txt`). The jobs of every block are listed in `blocks.py`.
9. `powershell -File launch_exact.ps1` (exact and problem-specific methods; writes `done_exact3.txt`);
   `python ../../tools/fetch_cec2014_official.py`, then `powershell -File launch_e12.ps1` (E12, official
   CEC2014 code; writes `done_e12.txt`); `powershell -File launch_after.ps1` (waits for both flags, then
   `link_rev.py` -> `revision/results/E8_link/` and `timing_rev.py` -> `revision/results/E10/`);
   `python prop1_positions.py`; then `powershell -File launch_r5.ps1` (E13a-E13e, E14 and E8x with
   `revrun.py --workers 10`, then `link_rev_x.py` -> `E8_link/link_records_x.json`; writes `done_r5.txt`);
   then `python e15_identity.py` (check of the E15 instances, no optimiser run) and `powershell -File launch_e15.ps1`
   (E15 with `revrun.py --blocks E15 --workers 6`, then the references with `e15_exact.py --workers 6` ->
   `revision/results/E15/reference/`; writes `done_e15.txt`). In the stored run the menu MILP of
   `DPSr3-1303_goal_ag0.25` stopped its worker process, the launcher was stopped by hand and that cell's record was
   written with `python e15_exact.py --rules_only DPSr3-1303_goal_ag0.25 --note "..."` (README, section 5.5).
10. Read-outs: `python analyse_rev.py fac origin e3`, `python analyse_rev.py origin`, `python analyse_rev.py tables`,
    `python analyse_rev.py apps`, `python analyse_rev.py menus random`, `python analyse_rev.py e12`,
    `python analyse_rev.py link`, `python analyse_rev.py e10 time`, `python analyse_r5_runs.py`,
    `python analyse_r5.py`, `python analyse_r6.py`, `python analyse_r7.py` (E15), `python analyse_r7a.py`; the
    helpers `python derived/<name>.py` (`derived/INDEX.md`);
    Figure 6: `python ../figures/make_fig6.py`.
11. From the repository root with `PYTHONPATH=code`: second reading of mDO and RWDO (folder `revision/code/blind/`)
    (`python revision/code/blind/run_blind_compare.py --group main|sens|paper|rwsoft|full`,
    `python revision/code/blind/analyse_blind.py > revision/results/blind/summary.md`,
    `python revision/code/blind/check_rwdo_identity.py`) and port check
    (`python revision/code/portcheck/run_portcheck.py --algs do rbmo` and `... --algs cpo`, which write
    `out/results_do_rbmo.json` and `out/results_cpo.json`; then `mutants.py`, `draw_stats.py`,
    `demo_cpo_nmin120.py`, `summarize.py` in `revision/code/portcheck/`).

## Implementation checks with the official C code

- CEC2017 (Section S1.1): `python tools/fetch_cec2017_official.py` (root), then from `code/`:
  `python tests/test_cec2017.py --official-dir "../third_party/cec2017/x/codes/C version/input_data"` and
  `python tests/validate_official_dll.py`.
- CEC2014 (Section S2): `python tools/fetch_cec2014_official.py` (root), then from `revision/code/`:
  `python tests_rev/validate_cec2014.py` and `python derived/H2_cec14_summary.py`.
