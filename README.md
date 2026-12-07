# Code and data for: Diagnosing and Repairing the Flight of the Dandelion Optimizer, with Synthetic Planning Models for Forestry Postgraduates

Junke Pan, Pinhan Ren and Xinyu Cai. *Biomimetics* (MDPI), 2026. DOI of the article: to be added on publication.
Repository: https://github.com/Xixi20260804/FEDO-dandelion-optimizer. Release v1.1.0, the version used for the
paper, is archived on Zenodo: https://doi.org/10.5281/zenodo.24913159 (all versions: 10.5281/zenodo.24910685;
release v1.0.0: 10.5281/zenodo.24910686).
Licences: code MIT (`LICENSE`); results CC BY 4.0 (`LICENSE-DATA.md`); section 10.

This repository holds the code, the per-run records and the read-outs behind the paper: the Python
implementation of FEDO (the repaired Dandelion Optimizer), of its component variants and of the fourteen
algorithms it is compared with; the NumPy port of the CEC2017 suite with its checks; the two synthetic
planning models (DPS, development-pathway scheduling; VGPM, value-oriented graduate-position matching) with
their instance generators, practitioner rules, assignment rules and exact or problem-specific reference
methods; the raw results of the runs; and the scripts that regenerate the tables, figures and numbers of the
paper from those results. The application instances are synthetic and generated from fixed seeds; no
individual student data were used.

The official CEC2017 and CEC2014 C code and data files are **not** included (no licence is declared in the
organisers' repositories). `tools/fetch_cec2017_official.py` and `tools/fetch_cec2014_official.py` download
them from the organisers' GitHub repositories at a fixed commit, check them against SHA-256 hashes and build
them (section 3).

The repository has two parts that reflect how the work was done: the code and runs of the submitted
manuscript (`code/`, `results/`) and those added during the revision (`revision/`). The revision code imports
the study package of `code/` and reads the stored runs of `results/`; nothing in `code/` depends on `revision/`.

## 1. Contents

```
README.md  LICENSE (MIT, code)  LICENSE-DATA.md (CC BY 4.0, results)  CITATION.cff  .zenodo.json
THIRD_PARTY_NOTICES.md  SHA256SUMS.txt  requirements.txt  requirements-optional.txt  .gitignore  .gitattributes
docs/REPRODUCE.md              full recomputation order of all runs and the checks
docs/RELEASE_CHANGES.md        every line changed with respect to the working copies used for the paper
code/                          study package and scripts of the submission (run from here)
  fedo/core.py                 evaluator (FE counting, checkpoints, best-so-far curve) and runner
  fedo/cec2017.py              vectorised NumPy port of the CEC2017 suite (F1, F3-F30)
  fedo/algorithms/             FEDO (fedo_final.py), development version (fedo.py), DO and 14 other algorithms
  fedo/problems/               DPS (dps.py), VGPM (vgpm.py), rules (baselines.py), numba decoders (_kernels.py)
  experiments/                 campaign runner (run_bench.py), diagnoses, chains, read-outs
  figs/                        figure scripts of the submission figures (style.py, fig_cec.py, fig_apps.py;
                               legend_layout.py, used when the figure-QA helpers are absent)
  tests/                       CEC2017 checks, port checks, harnesses
results/                       per-run records of the submission campaigns, summary/ read-outs, logs
figures/                       output folder of code/figs (empty in the repository)
revision/
  code/                        revision runner (revrun.py, blocks.py), exact methods, read-outs (analyse_rev.py,
                               analyse_r5.py, analyse_r5_runs.py, analyse_r6.py, analyse_r7.py, analyse_r7a.py),
                               E15 instances and references (e15prob.py, e15_identity.py, e15_exact.py)
    revalgs/fedo_rev.py        FEDO with the two parts of PRK as separate switches (factorial variants, HTG-only)
    blind/                     second reading of mDO and RWDO (Section S1.3)
    portcheck/                 port check of DO, RBMO and CPO against literal transcriptions (Section S1.2)
    tests_rev/                 self-tests, CEC2014 implementation check, smoke tests
    derived/                   small helpers that compute numbers quoted in the text (list: derived/INDEX.md)
    cec14_official_build/      wrapper and build notes; the fetch script adds the official code and the DLL
  results/                     per-run records of the revision experiments (E1-E15, E8x), summary/ read-outs, logs
  figures/make_fig6.py         Figure 6
tools/                         fetch-and-build scripts for the official CEC material, their SHA-256 lists,
                               figure_qa/ (see section 6.3)
third_party/                   download area of the fetch scripts (ignored by git)
```

Where to find each part:

| Part | Location |
|---|---|
| FEDO | `code/fedo/algorithms/fedo_final.py`; `revision/code/revalgs/fedo_rev.py` (PRK split into rewrite and mask; factorial variants; HTG-only); `code/fedo/algorithms/fedo.py` (development version, Section S2) |
| Competitors | `code/fedo/algorithms/{do,gwo,woa,hho,coa,sboa,bka,rbmo,cpo,mdo,rwdo,lshade,jso,cmaes}.py`; second reading of mDO and RWDO `revision/code/blind/{mdo_blind,rwdo_blind}.py` (Section S1.3) |
| Benchmarks | CEC2017: `code/fedo/cec2017.py`, checks in `code/tests/{test_cec2017,cec2017_c_port,validate_official_dll}.py`; CEC2014: opfunu 1.0.1 in `code/tests/dev_cec2014.py`, official code through `revision/code/revprob.py`; origin tests: `code/experiments/diag_shift.py`, `revision/code/revprob.py` |
| Applications | `code/fedo/problems/{dps,vgpm,baselines,_kernels}.py`; `revision/code/{exact_dps,vgpm_exact,exact_runs}.py` (MILP, bounds, local search); `revision/code/{link_rev,link_rev_x}.py` (linked assessment); `revision/code/e15prob.py` (E15: generator parameters and coefficients as arguments) |
| Experiments | `code/experiments/{run_bench,diag_instrument,diag_shift}.py`, `chain_*.sh`, `run_fullbudget_hd.ps1`; `revision/code/{blocks,revrun,revprob,exact_runs,link_rev,link_rev_x,timing_rev,prop1_positions,e15_identity,e15_exact}.py`, `launch*.ps1` |
| Analysis | `code/experiments/{stats,analyze,app_readout,facts,readoffs,fb_stagnation}.py`; `revision/code/{analyse_rev,analyse_r5,analyse_r5_runs,analyse_r6,analyse_r7,analyse_r7a,revstats}.py`, `revision/code/derived/*.py` (`INDEX.md`), `revision/code/blind/analyse_blind.py`, `revision/code/portcheck/summarize.py` |
| Figures | `code/figs/*.py`, `revision/figures/make_fig6.py` |
| Results | `results/`, `revision/results/` |

Module docstrings and comments keep the folder names of the working copies: `_work/code` is `code/`,
`_work/results` is `results/`, `rev1/code` is `revision/code/`, `rev1/results` is `revision/results/` and
`rev1/draft/tmp` is `revision/code/derived/` (the stored outputs of those helpers are in
`revision/results/summary/derived/`). The port specifications that some docstrings cite
(`specs/*.md`) are not part of this release. See `docs/RELEASE_CHANGES.md`.

The second reading of mDO and RWDO (Section S1.3) keeps its working name "blind" in the names of its folders
(`revision/code/blind/`, `revision/results/blind/`), files and configurations and in its docstrings and read-out.
It was written with AI assistance and reviewed by the authors, without access to the first implementation
(`code/fedo/algorithms/{mdo,rwdo}.py`); Section S1.3 lists what it was written from.

## 2. Installation

All reported runs used CPython 3.13 on Windows 10 x64 (AMD Ryzen 5 5600, 16 GB RAM; the full-budget runs at
D = 50 and 100 of the submission were made on a second machine with the same software, `results/summary/facts.md`).

```
python -m venv .venv
.venv\Scripts\activate            (Windows)   or   source .venv/bin/activate
pip install -r requirements.txt
pip install -r requirements-optional.txt   # only to build the official CEC code (zig 0.16.0)
```

Notes
- `opfunu==1.0.1` supplies the CEC2017 data files read at run time (`code/fedo/cec2017.py` uses
  `$FEDO_CEC2017_DATA`, else opfunu's `cec_based/data_2017`, else `code/tests/cec17_official_build/input_data`)
  and the CEC2014 functions of the development runs. It imports `pkg_resources`, hence `setuptools<81`.
- numba on Windows needs the Microsoft C++ runtime (`msvcp140.dll`). Without the Visual C++ Redistributable,
  set `FEDO_DLL_DIR` to a folder that contains `msvcp140.dll` (`code/fedo/problems/_kernels.py`); see
  `requirements-optional.txt`.
- BLAS threads: the revision runners (`revrun.py`, `exact_runs.py`, `e15_exact.py`, `link_rev.py`, `link_rev_x.py`,
  `timing_rev.py`, `prop1_positions.py`), the PowerShell launchers and `run_fullbudget_hd.ps1` set
  `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS` and `MKL_NUM_THREADS` to 1 themselves; the port-check scripts set
  `OMP_NUM_THREADS` to 1 if it is unset; the other scripts, including the bash chains and `run_bench.py` of the
  submission, leave the thread count as they find it. Three algorithms depend on it at D = 100 (section 6.4).
  Every campaign parallelises over runs with `multiprocessing`.
- Some file names under `results/dev/` are long; on Windows enable long paths for git
  (`git config core.longpaths true`) if the clone lies in a deep folder.
- `SHA256SUMS.txt` lists the SHA-256 hash of every file of the release (`sha256sum -c SHA256SUMS.txt`).

## 3. Official CEC material (not redistributed)

| Needed for | Script | Source (fixed commit) |
|---|---|---|
| CEC2017 implementation checks of Section S1.1 only (no experiment uses the official C code) | `python tools/fetch_cec2017_official.py` | github.com/P-N-Suganthan/CEC2017-BoundContrained, commit `2c54cad22f015e803edb09ea86d4c961f5bab644`, `codes.rar` |
| CEC2014 implementation check (Section S2) and the E12 runs | `python tools/fetch_cec2014_official.py` | github.com/P-N-Suganthan/CEC2014, commit `98488087d590c29aaded9978ccfe2a356d10dd63`, `cec14-c-code.zip` |

Both scripts are run from the repository root. They download into `third_party/`, stop if the SHA-256 of the
archive or of any file differs from `tools/cec20*_official_sha256.json` (hashes of the copies used for the
reported runs), write the patched C file (`"%Lf"` -> `"%lf"` in the five `fscanf` calls that read `double`
variables), copy `input_data/` next to it and build the DLL with zig 0.16.0
(`python -m ziglang c++ -shared -O2 -mcpu=baseline -ffp-contract=off -fno-fast-math -w`). `codes.rar` needs an
external RAR extractor (7-Zip, unrar or a libarchive `tar`). The wrappers `cec17_dll.cpp` and `cec14_dll.cpp`
include `<windows.h>`: the builds are Windows x86-64 builds, and bit-identical E12 values are only expected
from the same build. Build notes: `code/tests/cec17_official_build/BUILD.txt`,
`revision/code/cec14_official_build/BUILD.txt`.

## 4. How to run

- Submission scripts: from `code/`, with `PYTHONPATH=.` (PowerShell `$env:PYTHONPATH = "."`, bash `export PYTHONPATH=.`).
- Revision scripts: from `revision/code/` (they put `../../code` on `sys.path` themselves through `revprob.py`).
- Second reading (`revision/code/blind/`) and port checks: from the repository root with `PYTHONPATH=code`.
- PowerShell launchers use `$env:FEDO_PYTHON` as interpreter if set, else `python`; the bash chains use `$PY`,
  else `python`.

The read-outs read the stored records and rewrite the read-out files listed below; two of them also run the
optimiser: `code/experiments/app_readout.py` (linked experiment and behavioural-parameter sensitivity of the
submission) and `revision/code/prop1_positions.py`. The campaign runners (`run_bench.py`, `revrun.py`,
`exact_runs.py`, `e15_exact.py`, `run_blind_compare.py`) recompute runs and skip every cell whose record file already exists
(move a record away to recompute it).

## 5. Reproducing the paper

"S:" = run from `code/`; "R:" = run from `revision/code/`. Read-outs are written to `results/summary/` (S) and
`revision/results/summary/` (R); the stored copies of all read-outs are in the repository.

### 5.1 Tables

| Table | Command | Read-out | Raw results |
|---|---|---|---|
| 1 (published DO variants) | none (literature) | - | - |
| 2 (origin sensitivity, 13 algorithms and six variants) | R: `python analyse_rev.py origin`; R: `python derived/table2_variant_medians.py` (medians of the other five variants to 3 significant digits, prints); M+H: R: `python analyse_r5_runs.py` | `report_rev_origin.md`, `facts_rev_origin.json`; M+H: `report_rev_r5_runs.md` (section 1), `facts_rev_r5_runs.json` | `results/diag_shift/*`, `revision/results/E2a/*`, `revision/results/E2b/*`; M+H: `revision/results/E13a/*`, `revision/results/E13b/*` |
| 3 (parameter settings) | none (defaults in `code/fedo/algorithms/*.py`) | - | - |
| 4 (parameter sensitivity ranks) | S: `python experiments/analyze.py`, then `python experiments/facts.py` | `sensitivity.json`, `tables.json["sensitivity"]` | `results/sensitivity/*`, `results/cec2017/fedo_final` |
| 5 (16-variant factorial ablation) | R: `python analyse_rev.py fac origin e3`; R: `python derived/C_friedman16_precise.py`, `python derived/C_factorial_extra.py` (print) | `report_rev_fac_origin_e3.md` (E1), `facts_rev_fac_origin_e3.json` | `results/cec2017/{fedo_final,do}`, `results/ablation/*`, `revision/results/E1/*` |
| 6 (Friedman ranks and mean run time, FEDO and nine swarm algorithms) | S: `python experiments/analyze.py`, `python experiments/facts.py` | `main.json`, `tables.json["friedman_main"]` | `results/cec2017/<10 algorithms>`; run time = stored `seconds` |
| 7 (signed-rank, Holm, effect sizes vs the swarm algorithms) | R: `python analyse_rev.py tables` | `report_rev_tables.md` ("Table 6 set"), `facts_rev_tables.json` | `results/cec2017/<10 algorithms>` |
| 8 (evolutionary baselines and DO variants) | as Table 7 | "Table 9 set" of the same report | `results/cec2017/{fedo_final,do,mdo,rwdo,lshade,jso,cmaes}` |
| 9 (full budget, twelve algorithms, 30 runs) | R: `python analyse_r5_runs.py` (the eleven algorithms without M+H: as Table 7) | `report_rev_r5_runs.md` (section 3, Table 9 with M+H as the twelfth algorithm), `facts_rev_r5_runs.json`; without M+H: "Full budget" of `report_rev_tables.md` | `results/fullbudget/*` (runs 1-10), `revision/results/E5/*`; M+H: `revision/results/E13e/*` |
| 10 (DPS activities) | none (constants in `code/fedo/problems/dps.py`) | - | - |
| 11 (DPS instances) | S: `python experiments/facts.py` | `tables.json["dps_instances"]` | generated from seeds 101-104 |
| 12 (DPS, 14 optimisers and references) | R: `python analyse_rev.py apps`; R: `python derived/E_ranks.py` (mean ranks, prints) | `report_rev_apps.md`, `facts_rev_apps.json` | `results/apps/*`, `revision/results/E4a/*`, `revision/results/exact/named/*` |
| 13 (VGPM instances) | S: `python experiments/facts.py` | `tables.json["vgpm_instances"]` | generated from seeds 201-204 |
| 14 (VGPM, cold start) | as Table 12 | as Table 12 | as Table 12 |
| 15 (VGPM, warm start) | R: `python analyse_rev.py apps` (warm-start section) | `report_rev_apps.md` | `results/apps_seeded/*`, `revision/results/E4b/*` |
| 16 (menus, lists, random instances, weights) | R: `python analyse_rev.py menus random`; R: `python derived/f1_compute.py`, `python derived/f1_compute2.py` | `report_rev_menus_random.md`, `facts_rev_menus_random.json`, `summary/derived/f1_compute*.txt` | `revision/results/{E6,E7a,E7b}/*`, `revision/results/exact/{menus,random,weights}/*` |
| 17 (linked assessment, six cohorts) | R: `python analyse_rev.py link`; R: `python derived/f2_compute.py`; SBOA and CPO: R: `python analyse_r5_runs.py` | `report_rev_link.md`, `facts_rev_link.json`, `summary/derived/f2_compute.txt`; SBOA and CPO: `report_rev_r5_runs.md` (section 5, Table 17 with all six optimisers), `facts_rev_r5_runs.json` | `revision/results/E8/*` (scheduling runs of FEDO, L-SHADE, jSO and CMA-ES), `revision/results/E8_link/link_records.json`; SBOA and CPO: `revision/results/E8x/*`, `revision/results/E8_link/link_records_x.json` |

The tables of the paper give the values of these read-outs, rounded.

### 5.2 Figures

Submission figure scripts: S: `python figs/fig_cec.py <job>` and `python figs/fig_apps.py <job>` write
`figures/<name>.{png,pdf,svg}`; the output names keep the numbering of the submitted manuscript.

| Figure | Command | Output name | Data |
|---|---|---|---|
| 1, 4, 11 | none (concept drawings, not in the repository) | - | - |
| 2 (origin dependence) | `fig_cec.py shift` | `Fig02_origin_dependence` | `results/diag_shift/*` |
| 3 (instrumented flight) | `fig_cec.py instrument` | `Fig03_instrumentation` | `results/diag_instr/*` |
| 5 (parameter sensitivity) | `fig_cec.py sensitivity` | `Fig05_sensitivity` | `results/summary/sensitivity.json` |
| 6 (factorial ablation) | R: `python ../figures/make_fig6.py` | `revision/figures/fig6_factorial.{png,svg}` | `revision/results/summary/{report,facts}_rev_fac_origin_e3.*` |
| 7, 8 (convergence, D = 30 and 100) | `fig_cec.py conv30`, `fig_cec.py conv100` | `Fig07_convergence_D30`, `Fig08_convergence_D100` | `results/cec2017/<10 algorithms>` (curves) |
| 9 (Friedman and Nemenyi) | `fig_cec.py cd` | `Fig11_friedman_cd` | `results/summary/main.json` |
| 10 (search behaviour) | `fig_cec.py diversity` | `Fig13_search_behaviour` | `results/diag_instr/*` |
| 12 (DPS) | `fig_apps.py dps` | `Fig15_dps` | `results/apps/*`, `results/summary/apps_readout.json` |
| 13 (VGPM) | `fig_apps.py vgpm` | `Fig16_vgpm` | `results/apps/*`, `results/apps_seeded/*`, `apps_readout.json` |
| S5 figures (former Figures 9, 10, 12 of the submission) | `fig_cec.py box100`, `fig_cec.py heat`, `fig_cec.py wtl` | `Fig09_boxplots_D100`, `Fig10_rank_heatmaps`, `Fig12_wilcoxon` | `results/cec2017/*`, `results/summary/main.json` |

`fig_cec.py ablation` (the submission's ablation figure) and `fig_apps.py linked` (the submission's linked
experiment, read-out `app_readout.py`) belong to the submitted version. The figure scripts run with or without
the figure-QA helpers described in section 6.3.

### 5.3 Numbers quoted in the text

| Section | Source |
|---|---|
| 3.1 | `report_rev_origin.md`, `report_rev_fac_origin_e3.md` (E2), `revision/results/summary/prop1_positions.md` (R: `python prop1_positions.py`) |
| 3.2, 3.3, 5.5 | `results/diag_instr/*` via `fig_cec.py`, and `results/summary/facts.md` (S: `facts.py`) |
| 5.2 | `results/summary/tables.json["sensitivity"]` |
| 5.3 | `report_rev_fac_origin_e3.md`, R: `derived/C_friedman16_precise.py`, `derived/C_factorial_extra.py` |
| 5.4 | `tables.json`, `report_rev_tables.md`, `results/summary/readoffs.md` (S: `python experiments/readoffs.py`) |
| 5.6, 5.7 | `report_rev_tables.md`, `results/summary/fb_stagnation.md` (S: `python experiments/fb_stagnation.py`), `revision/results/summary/derived/stagnation_D.md` (R: `python derived/stagnation_D.py`) |
| 6.1, 6.2 | `report_rev_apps.md`, `results/summary/apps_readout.json` (S: `python experiments/app_readout.py`), `facts.md` |
| 6.3 | `report_rev_menus_random.md`, `revision/results/summary/derived/f1_compute*.txt`, `report_rev_r7.md` (E15, R: `python analyse_r7.py`) |
| 6.4 | `report_rev_link.md`, `revision/results/summary/derived/f2_compute.txt` |
| 7, 8 | numbers of Sections 3-6, `report_rev_e12.md` and `report_rev_r7.md` (E15) |

`report_rev_r7a.md` (R: `python analyse_r7a.py`) checks numbers of Sections 5.3, 5.7 and 6 and of Tables S14, S15, S28
and S34 against the stored records (section 5.5).

### 5.4 Supplementary Materials

| Section | Commands | Records |
|---|---|---|
| S1.1 CEC2017 implementation | first, from the root: `python tools/fetch_cec2017_official.py` (section 3; both checks need it: `test_cec2017.py` parses the official `cec17_test_func.cpp` for its table check, `validate_official_dll.py` loads `cec17.dll`; `--no-build` is enough for the first); then S: `python tests/test_cec2017.py --json ../results/cec2017_validation.json --official-dir "../third_party/cec2017/x/codes/C version/input_data"` (its printed output is stored as `results/cec2017_validation.txt`); S: `python tests/validate_official_dll.py` | `results/cec2017_validation.{json,txt}`, `results/cec2017_official_check.json` |
| S1.2 port checks | root, `PYTHONPATH=code`: `python revision/code/portcheck/run_portcheck.py --algs do rbmo` and `python revision/code/portcheck/run_portcheck.py --algs cpo` (they write `out/results_do_rbmo.json` and `out/results_cpo.json`, the two files `summarize.py` reads; their printed output is stored as `out/log_do_rbmo.txt` and `out/log_cpo.txt`), then `mutants.py`, `draw_stats.py`, `demo_cpo_nmin120.py`, `summarize.py` in the same folder; S: `python tests/check_literal_gwo_woa_hho.py`, `python tests/equivalence_coa_sboa_bka.py` | `revision/code/portcheck/out/*` (the two S checks print their results; no stored output) |
| S1.3 second reading of mDO and RWDO | root, `PYTHONPATH=code`: `python revision/code/blind/run_blind_compare.py --group main` (also `sens`, `paper`, `rwsoft`, `full`); `python revision/code/blind/analyse_blind.py > revision/results/blind/summary.md`; `python revision/code/blind/check_rwdo_identity.py` | `revision/results/blind/**`, `results/cec2017/*` |
| S2 development runs, CEC2014 | S: `python tests/dev_cec2014.py D runs spec ...`, `python tests/dev_apps.py runs spec ...`; R (after `tools/fetch_cec2014_official.py`, section 3): `python tests_rev/validate_cec2014.py`; R: `python derived/H2_cec14_summary.py` (reads the stored check); R (after the fetch script): `launch_e12.ps1`, then `python analyse_rev.py e12`; R: `python analyse_r6.py` (item 3: exact Friedman p-values of Table S7) | `results/dev/*` (summaries per function, not per run), `revision/results/cec2014_check/*`, `revision/results/E12/*`, `report_rev_e12.md` |
| S3 origin tests | R: `python analyse_rev.py origin`, `python prop1_positions.py` | `E2a`, `E2b`, `results/diag_shift` |
| S4 factorial ablation, FEDO vs HTG-only | R: `python analyse_rev.py fac origin e3`, `derived/C_*.py`; R: `python analyse_r7a.py` (item 2: FEDO vs HTG-only at D = 100, Tables S14 and S15) | `E1`, `results/ablation`, `results/cec2017`, `E5`, `E4a` |
| S5 further benchmark results | S: `python experiments/facts.py` (`tables.json["appendix_errors"]`, `["group_ranks_main"]`, `["fullbudget"]`); S: `fig_cec.py box100 heat wtl`; R: `python analyse_rev.py tables`; S: `python experiments/fb_stagnation.py`; R: `python derived/stagnation_D.py`; R: `python analyse_r6.py` (item 2: M+H rows of Tables S28 and S29); R: `python analyse_r7a.py` (item 1: exact medians of Table S28) | `results/cec2017`, `results/fullbudget`, `revision/results/E5`; M+H: `revision/results/E1`, `E13e` |
| S6 applications | R: `launch_exact.ps1` (`exact_runs.py --set named`, `--set menus random weights`); R: `python analyse_rev.py apps`, `python analyse_rev.py menus random`; S: `python experiments/app_readout.py`, `python experiments/facts.py`; E15 (section 5.5): R: `launch_e15.ps1`, `python e15_identity.py`, `python analyse_r7.py`; R: `python analyse_r7a.py` (items 3-5: Table S34, warm start with E14, DPS-3 all-pathways MILP) | `revision/results/exact/**`, `E4a`, `E4b`, `E6`, `E7a`, `E7b`, `E15`, `results/apps*`, `results/dev` |
| S7 run times in a single process | R: `python timing_rev.py` (started by `launch_after.ps1`), then `python analyse_rev.py e10 time`; R: `python derived/r4D_e10_numbers.py`, `derived/r4D_apps_order.py`, `derived/e10_repro.py`, `derived/r4D_threads_exact.py default` (and `one`), `derived/r4D_threads_tiny.py default` (and `one`) | `revision/results/E10/` (`times.jsonl`, `exact_named.json`), `report_rev_e10_time.md`, `summary/derived/r4D_*` |

### 5.5 Last checks of the revision (E13, E14, E8x, E15) and analyses of stored records

Four blocks were added at the end of the revision. They change no parameter of FEDO and are reported whatever
their outcome (`revision/code/blocks.py`). The first three use the existing code and the seeds of the matching
earlier blocks:

- E13a-E13e: the factorial variant M+H (`fedo_rev` with the rewrite off, mask and HTG on, IDS off; folder
  `fedo_rev_rewrite-False_mask-True_htg-True_ids-False`) through the protocols used for HTG-only: fixed-box
  shift test (E2a seeds), co-translated test (E2b), the eight named application instances from a cold start
  (E4a) and warm-started (E4b), and the full CEC2017 budget, runs 1-30 (E5).
- E14: FEDO with the best site found so far admitted to the hub pool (`fedo_final` with `elite_hub=True`, folder
  `fedo_final_elite_hub-True`) on VGPM-1 to VGPM-4, cold (E4a seeds) and warm-started (E4b seeds), 30 runs.
- E8x: SBOA and CPO in the scheduling stage of the linked assessment (six cohorts, 30 runs, E8 seeds).
  `link_rev_x.py` matches their plans as `link_rev.py` does, with plan indices from 1000, so its matching seeds
  differ from those of `link_records.json`, which is unchanged.

E15 varies generator parameters and model coefficients that the other experiments keep at their defaults, one at
a time and at two levels each, on the three size-3 random instances of E7b (DPSr3-1301 to 1303, 80 students;
VGPMr3-2301 to 2303, 120 graduates in 12 regions), with the six optimisers of E7b (FEDO, DO, HTG-only, L-SHADE,
jSO, CMA-ES), 10 runs of 30,000 FEs per optimiser and cell, and the seeds `app_seed(cell, r)`. A cell is the
instance name, `_`, the argument and its value (for example `DPSr3-1301_rho_rep0.35`). The levels are half and
double the default; where doubling leaves the valid range, 1.5 times the default, capped at the bound of the
range; a share within a mix stays inside (0, 1) and the other shares keep their ratios; seats per graduate are
the one exception (1.0 and 1.3). The design was written before any E15 run.

| Problem | Quantity (argument of `e15prob.py`) | Default | Levels |
|---|---|---|---|
| DPS | repetition factor (`rho_rep`) | 0.70 | 0.35, 1.0 |
| DPS | prerequisite a_min (`pk_min`) | 0.45 | 0.225, 0.90 |
| DPS | factor of the laboratory-research gain below a_min (`lr_pen`) | 0.5 | 0.25, 1.0 |
| DPS | gains g_k as a whole (`g_scale`) | x1 | x0.5, x1.5 |
| DPS | half-width of the learning efficiencies U(1 - h, 1 + h) (`u_half`) | 0.3 | 0.15, 0.6 |
| DPS | share of non-forestry entrants (`cross_p`) | 0.30 | 0.15, 0.60 |
| DPS | destination share of public agency or forest farm (`goal_ag`) | 0.50 | 0.25, 0.75 |
| DPS | seat shares of LR, FP, TE, IE and II as a whole (`seat_scale`) | x1 | x0.5, x2 |
| DPS | requirement growth above 0.40, r - 0.40, capped at 1 (`req_c`) | x1 | x0.5, x1.5 |
| VGPM | b0, b1, b2, b4 (`b0`, `b1`, `b2`, `b4`) | -0.5, 2.0, 1.0, 3.0 | half and double each |
| VGPM | premium of county and remote posts in the public-value weights (`v_prem`) | x1 | x0.5, x2 |
| VGPM | public-post bonus of the sector preferences (`pub_bonus`) | 0.15 | 0.075, 0.30 |
| VGPM | seats per graduate (`seats_pg`) | 1.15 | 1.0, 1.3 |
| VGPM | share of public-agency or forest-farm posts (`post_ag`) | 0.50 | 0.25, 0.75 |
| VGPM | remote regions of the 12 (`remote_x`, factor of 4) | 4 | 2, 8 |

Not varied: the social values and the public-value weights as a whole (scaling either equals scaling lam_v or
w_v, menus and lists included, which E7b covers); zeta, b3, b5, the weights and the lengths (varied elsewhere);
the Dirichlet concentration of the sector preferences (a change would shift every later random draw); and the
remaining constants of the generators. `e15prob.py` builds the instances with two subclasses of the study classes
that repeat their constructors with the same random-number calls in the same order and take the hard-coded
constants as arguments (for seats per graduate, seats are removed from the default positions or positions are
appended with a separate generator, so the graduates and the default positions keep their draws). With every
argument at its default the instance equals the study instance bit for bit, and each setting changes only the
intended quantity and what follows from it by the model's rules (`e15_identity.py`, output
`revision/results/E15/identity_check.txt`). References per cell (`e15_exact.py`): DPS, the four rules (the two
that plan use the cell's gains and prerequisite factor) and the MILP over the menus (600 s, as E7b); VGPM, the three rules, the local search
started from the hardship-premium placement and the simple upper bound (the VGPM MILP was not run).

One deviation from the design: on `DPSr3-1303_goal_ag0.25` the solver behind the menu MILP (HiGHS in
`scipy.optimize.milp`) stopped the process with Windows error 0xc0000374 (heap corruption) twice, in the pool and
when the cell was re-run alone (`derived/r7_ref_one.py`; its error output is
`revision/results/summary/derived/r7_ref_one_log.txt.err`). The launcher was then stopped by hand, so
`done_e15.txt` was not written (`log_e15_steps.txt`, last line), and the record of that cell holds the four rules
only (`python e15_exact.py --rules_only DPSr3-1303_goal_ag0.25 --note "..."`); its reference is the best rule. The
record, the steps log and the read-out give the working-copy path of the error output
(`rev1/draft/tmp/r7_ref_one_log.txt`; section 1).

| Step | Command (R) | Output |
|---|---|---|
| Runs | `powershell -File launch_r5.ps1` (`revrun.py --blocks E13a E13b E13c E13d E14 E8x E13e --workers 10`, then `link_rev_x.py --workers 8`) | `revision/results/{E13a,...,E13e,E14,E8x}/`, `E8_link/link_records_x.json`, `log_r5.txt`, `log_r5_steps.txt`, `log_link_x.txt`, `done_r5.txt` |
| Read-out of the runs | `python analyse_r5_runs.py` (sections `integrity origin apps fb e14 link`) | `report_rev_r5_runs.md`, `facts_rev_r5_runs.json` |
| Analyses of stored records (no optimiser run; items a-m) | `python analyse_r5.py` | `report_rev_r5_stored.md`, `facts_rev_r5_stored.json` |
| Further analyses of stored records (no optimiser run; items 1-3) | `python analyse_r6.py` | `report_rev_r6.md`, `facts_rev_r6.json` |
| Best runs of M+H and E14 | `python derived/r5E_mh_best.py` | `summary/derived/r5E_mh_best.txt` |
| E15 instances checked (no optimiser run) | `python e15_identity.py` | `revision/results/E15/identity_check.{txt,json}` |
| E15 runs and references | `powershell -File launch_e15.ps1` (`revrun.py --blocks E15 --workers 6 --low`, then `e15_exact.py --workers 6`) | `revision/results/E15/<optimiser>/`, `E15/reference/`, `log_e15.txt`, `log_e15_ref.txt`, `log_e15_steps.txt` |
| E15 spot check (four runs repeated in one process) | `python derived/r7_repro_check.py` | printed |
| Read-out of E15 | `python analyse_r7.py` | `report_rev_r7.md`, `facts_rev_r7.json` |
| Checks of quoted numbers on stored records (no optimiser run; items 1-5) | `python analyse_r7a.py` | `report_rev_r7a.md`, `facts_rev_r7a.json` |

The stored `report_rev_r5_stored.md` was written after `link_records_x.json` existed, so item h (bootstrap of
the deployed plans of the linked assessment) covers all six optimisers: FEDO, L-SHADE, jSO, CMA-ES, SBOA and CPO.
`analyse_r6.py` (functions of `derived/stagnation_D.py` for item 2) gives: (1) a check that this re-run of
`analyse_r5.py` changed item h only; (2) the M+H rows of Tables S28 and S29, after reproducing every other row of
both tables from the stored records; (3) the exact Friedman p-values of Table S7. Items 2 and 3 compare with the
table rows stored in `revision/results/summary/derived/analyse_r6_table_rows.json` (the rows as they stood when the
read-out was written, without the values it adds). The inputs of the comparisons of item 1 (the read-out written
before `link_records_x.json` existed and a separate computation of item h) are not included, so a re-run from this
repository reports the six-optimiser counts of item 1 without the comparison and reproduces items 2 and 3 apart
from the lines that print source paths.

`analyse_r7.py` gives, per E15 cell, the six means and SDs, FEDO's rank and the references; per setting, the
means over the three instances; the counts of cells in which FEDO has the highest mean; the same for the base
instances (E7a); and the plan quantities of the plan tables of Section S6 for FEDO's best run and the reference
plan (the read-out names them Tables S49 and S50, their numbers when it was written). It is
descriptive (no test; three instances per setting). `analyse_r7a.py` checks numbers quoted in the paper with the
code of the read-outs that produced them: (1) the exact medians of Table S28 (multiples of 1/200; three lie
half-way between two printed values) and the algorithms whose median stagnant share stays at 0.02 or less;
(2) FEDO against HTG-only at D = 100 at both budgets, unadjusted and after Holm in every family used; (3) the
cold-start comparisons with M+H and with the 13 other optimisers (Table S34); (4) the warm-start gap closed with
the best site in the hub pool (E14); (5) status, bound and gap of the DPS-3 all-pathways MILP. Items 1-3 compare
with the table rows stored in `revision/results/summary/derived/analyse_r7a_table_rows.json` (the rows as they
stood when the read-out was written; two Table S28 cells were changed afterwards to the round-half-up print that
item 1 gives). Re-run from a copy of this repository, `e15_identity.py` and `analyse_r7.py` rewrite their outputs
byte for byte, and `analyse_r7a.py` reproduces its read-out apart from the lines that print source paths.

## 6. Recomputing the runs

The complete run order (campaign commands, launch scripts and read-outs) is in `docs/REPRODUCE.md`.
Self-tests: S: `python tests/repro_check_env.py` re-runs stored cells and compares the errors;
R: `python tests_rev/selftest.py` checks that `fedo_rev.py` reproduces the stored runs of `fedo_final` and of the
ablation variants bit for bit and that the revision runner reproduces stored application and full-budget runs.

### 6.1 Run times

Wall-clock times of the reported campaigns, from the logs in `results/` and `revision/results/` (Ryzen 5 5600,
parallel worker processes; the worker count is the one in the stored command where a command is stored):

| Campaign | Cells / runs | Workers | Time |
|---|---|---|---|
| Nine swarm algorithms, CEC2017, 4 dimensions, 30 runs (`log_main_competitors.txt`) | 1,044 / 31,320 | not stored | about 3.3 h |
| FEDO, CEC2017 (`log_fedo_main.txt`) | 116 / 3,480 | `chain_fedo.sh` default `W=8` | about 11 min |
| Ablation, 6 variants (`log_ablation.txt`) | 696 / 20,880 | `chain_fedo.sh` default `W=8` | about 54 min |
| Sensitivity, 6 settings (`log_sensitivity.txt`) | 348 / 10,440 | `chain_fedo.sh` default `W=8` | about 31 min |
| L-SHADE, jSO, CMA-ES, mDO, RWDO (`log_evo_variants.txt`) | 580 / 17,400 | 8 | about 54 min |
| Full budget D = 10, 30 (`log_fullbudget.txt`) | 464 / 4,640 | 10 | about 1.7 h |
| Full budget D = 50, 100, second machine (`log_fullbudget_hd.txt`) | 464 / 4,640 | 10 | about 7.3 h |
| Revision blocks E1, E2a, E2b, E4a, E4b, E6, E7a, E7b, E8 (`revision/results/log_main.txt`) | 2,056 / 44,440 | not logged | about 3.3 h |
| E5, full budget runs 11-30 and new algorithms (`log_fullbudget.txt`) | 1,276 / 29,000 | not logged | about 33 h |
| E12, official CEC2014 (`log_e12.txt`) | 600 / 18,000 | 5 | about 2.6 h |
| Exact methods, named instances (`log_exact_named3.txt`) | 8 instances | 6 | about 32 min |
| Exact methods, menus, random instances, weights (`log_exact_more3.txt`, last pass) | 98 instances | 6 | about 1.5 h |
| E8 linked assessment (`log_link.txt`) | 756 plans | 5 | about 5 min |
| E10, single-process timing (`log_after.txt`, `log_e10.txt`) | 3,288 timed runs and the exact methods on the named instances | 1 process | about 1.7 h |
| E13a-E13e, E14, E8x (`log_r5.txt`, `log_r5_steps.txt`) | 184 / 5,160 | 10 | about 1.4 h |
| E8x linked assessment (`log_link_x.txt`) | 360 plans | 8 | about 2 min |
| E15 (`log_e15.txt`, `log_e15_steps.txt`) | 648 / 6,480 | 6 | about 57 min |
| E15 references (`log_e15_ref.txt`) | 108 cells | 6 | 7.0 min for 107 cells; one cell crashed (section 5.5) |
| Second reading of mDO and RWDO, group `full` (`revision/results/blind/log_full.txt`) | 10,440 runs | - | about 50 min |

Single runs: the mean time per CEC2017 run (30,000 FEs, campaign conditions) is between 0.31 s (jSO) and
6.52 s (CPO); FEDO 0.92 s, DO 0.69 s (`results/summary/facts.md`). `tests/equivalence_coa_sboa_bka.py` takes
about 7 min (its docstring).

### 6.2 Seeds

As stated in the Data Availability Statement of the paper:
- CEC2017 runs, 30 per function and dimension at both budgets: 100,000 x dimension + 1000 x function number + run number.
- Shift tests of Section 3.1: 500,000 + 1000 x (r/20) + 100 x function index + run number in the fixed box, and
  600,000 + 100 x function index + run number in the co-translated test (function index 0 to 3 in the column
  order of Table 2).
- Application runs: 7,000,000 + 1000 x (CRC-32 of the instance or setting label modulo 1000) + run number.
- Synthetic instances: DPS-1 to DPS-4: 101-104; VGPM-1 to VGPM-4: 201-204; random DPS instances, five per
  size: 1101-1105, 1201-1205, 1301-1305 and 1401-1405; random VGPM instances: 2101-2105, 2201-2205, 2301-2305
  and 2401-2405; weight settings and E15: DPS 1301-1303 and VGPM 2301-2303 (for 1.0 and 1.3 seats per graduate,
  E15 removes seats or adds positions with `numpy.random.default_rng([seed, 15])`); linked experiment: 303 for the DPS-3
  cohort and 3301-3305 for the cohorts of DPS instances 1301-1305; development instances used only during
  design: DPS-dev 902 and VGPM-dev 903.
- The seeds of all other runs are set in the scripts (for example the rotations of the origin-test functions,
  `numpy.random.default_rng(2024 + D)` in `code/experiments/diag_shift.py` and `revision/code/revprob.py`).

In the code: `code/experiments/run_bench.py`, `revision/code/blocks.py` (`cec_seed`, `app_seed`, E2a/E2b,
random instances), `revision/code/link_rev.py`, `code/fedo/problems/{dps,vgpm}.py`.

### 6.3 Figures and the figure-QA helpers

The figure scripts use three optional quality-control helpers from `tools/figure_qa/` or from the folder named
by `FEDO_FIGURE_QA`: `check_text_occlusion.py` (legend placement below the axes and the text-over-data check),
`audit_panel_alignment.py` (panel alignment) and `audit_figure_collisions.py` (collision audit of the exported
PDF). These helpers are not part of this release (`tools/figure_qa/README.md`). Without them the scripts print
`figure QA helpers not installed; text-occlusion check skipped`, place the legends with
`code/figs/legend_layout.py` (the same placement), report the collision audit as "NOT RUN" and write every
figure. They also draw each figure twice before saving it, as the two checks do: constrained layout settles over
successive draws, and the extra draws keep the layout the same. Run from a copy of this repository without the
helpers, `fig_cec.py`, `fig_apps.py` and `make_fig6.py` wrote 15 PNG files that are identical byte for byte to
those written with the helpers installed. The plotted values do not depend on the helpers. Figures assume the
Arial font; another font changes the layout, not the data.

### 6.4 Reproducing the stored values bit for bit

Every run has a fixed seed, and the number of worker processes does not change any result. The number of BLAS
threads can: CMA-ES, L-SHADE and jSO use matrix operations whose floating-point sums depend on it at D = 100.
To reproduce a stored value bit for bit, use the thread setting of the run that produced it:

- 30,000-FE campaign of the submission (`results/cec2017`, `results/ablation`, `results/sensitivity`,
  `results/apps`, `results/apps_seeded`, `results/diag_*`) and full-budget runs 1-10 at D = 10 and 30: started by
  the bash chains and `run_bench.py`, which do not set the thread variables, so the default BLAS thread count
  of the installed NumPy was used (the count itself was not recorded). For the 30,000-FE campaign this was
  confirmed by the re-runs described below, made on a machine with 12 logical processors.
- Full-budget runs 1-10 at D = 50 and 100 (`run_fullbudget_hd.ps1`) and every revision block (E1-E15, E8x,
  exact methods, linked assessments, E10): one BLAS thread, set by the scripts themselves.

The single-process timing experiment E10 (one BLAS thread) re-ran runs 1-3 of the 15 algorithms of Tables 6 and 8
and of HTG-only on the 29 functions at D = 30 and 100 with the campaign seeds (174 runs per algorithm). The
final errors equal the stored campaign errors bit for bit for 13 algorithms and for all 16 at D = 30. At D = 100
they differ for jSO (81 of 87 runs, all by less than a relative 1e-9), L-SHADE (81 runs; 2 by more) and CMA-ES
(84 runs; 50 by more, up to a relative 0.96, in both directions), and all 504 application runs of E10 give the
stored J (`revision/results/summary/derived/r4D_e10_numbers.txt`; `derived/e10_repro.py`). Re-running 12 of these
runs with the default thread count gives the stored campaign values bit for bit, and with one thread the E10
values (`derived/r4D_threads_exact.py` and `derived/r4D_threads_tiny.py`, argument `default` or `one`; stored
output `summary/derived/r4D_threads.txt`; repeated from this repository with identical output). On a machine
with another default thread count, the stored D = 100 values of these three algorithms from the 30,000-FE
campaign may differ in the same way; D = 10 and 50 were not re-run. The revision runners fix one thread, so
their records do not depend on the shell's setting. The smoke test of `docs/REPRODUCE.md` (FEDO) is unaffected.

## 7. Raw results: organisation and record format

Every campaign cell (algorithm, problem, dimension) is one NumPy `.npz` file of numeric arrays
(uncompressed `np.savez`; load with `numpy.load(path)`), written when all its runs are done:

| Key | Shape | Content |
|---|---|---|
| `runs` | (runs,) | run numbers |
| `seeds` | (runs,) | seed of each run (section 6.2) |
| `errors` | (runs,) | final best objective value minus the known optimum `f_opt` (CEC: f - f*; DPS and VGPM minimise f = -J with `f_opt` = 0, so J = -error) |
| `curves` | (runs, 100) | best-so-far error at 100 equally spaced FE checkpoints (k x budget/100) |
| `seconds` | (runs,) | wall-clock time of the run inside its worker process |
| `best_x` | (runs, D) | best solution of each run; application cells of the revision runner only |
| `fes` | (runs,) | FEs used; cells of the second reading (`revision/results/blind/`) only |

Paths:
- `results/cec2017/<algorithm>/F<f>_D<D>.npz`: 15 algorithms, F1 and F3-F30, D = 10, 30, 50, 100, 30 runs, 30,000 FEs.
- `results/ablation/fedo_final_prk-<b>_htg-<b>_ids-<b>/`, `results/sensitivity/fedo_final_<parameter>-<value>/`: same cells.
- `results/fullbudget/<algorithm>/F<f>_D<D>.npz`: 10,000 x D FEs, runs 1-10 (runs 11-30 in `revision/results/E5/`).
- `results/apps/<algorithm>/F<instance>_D0.npz` (cold start), `results/apps_seeded/<algorithm>/F<instance>_D0.npz` (warm start).
- `results/diag_shift/<algorithm>_D30.npz`: `errors` (4 functions, 5 radii, 20 runs), `funcs`, `radii`.
- `results/diag_instr/<DO|FEDO>_F<f>_D30.npy`: (30 runs, 9 series, 100 budget points): spread, radius, share of
  worse landings, origin share, P(success | success), P(success | failure), clear-weather share, P(success |
  clear), P(success | rainy); `..._raw.npz`: one array per run with the per-generation record (consumed budget
  fraction followed by the same nine series; `np.savez_compressed`).
- `results/dev/`: development runs of Section S2, stored as per-function summaries.
- `revision/results/<block>/<algorithm spec>/<cell>.npz`: blocks E1, E2a, E2b, E4a, E4b, E5, E6, E7a, E7b, E8,
  E12, E13a-E13e, E14, E8x, E15 (`revision/code/blocks.py` defines every cell); specs with parameters are written as
  `fedo_rev_rewrite-<b>_mask-<b>_htg-<b>_ids-<b>` (HTG-only is `rewrite-False_mask-False_htg-True_ids-False`,
  M+H `rewrite-False_mask-True_htg-True_ids-False`) or `fedo_final_elite_hub-True` (E14); warm-started cells
  end in `-seeded`.
- `revision/results/exact/{named,menus,random,weights}/<instance>.json`: one JSON record per instance from
  `exact_runs.py`; `revision/results/E8_link/link_records.json` and `link_records_x.json`: one record per plan
  from `link_rev.py` and `link_rev_x.py`.
- `revision/results/E15/reference/<cell>.json`: one JSON record per E15 cell from `e15_exact.py` (rules; DPS menu
  MILP; VGPM local search and simple upper bound; plans); `E15/identity_check.{txt,json}`: output of
  `e15_identity.py`.
- `revision/results/E10/times.jsonl`: one JSON line per timed run or item of E10 (`timing_rev.py`);
  `E10/exact_named.json`: the exact and problem-specific methods on the named instances, timed in one process.
- `revision/results/blind/<group>/<configuration>/F<f>_D<D>.npz`, `summary.{md,json}`.
- `revision/code/portcheck/out/`: JSON results and logs of the port check.
- `log_*.txt`: campaign logs (progress, elapsed time). Local paths in eight logs and one error output were
  replaced by `<repo>`, `<python>`, `<venv>`, `<opfunu>` and `<download>` (`docs/RELEASE_CHANGES.md`).

## 8. Citation

Please cite the article (`CITATION.cff`):

Pan, J.; Ren, P.; Cai, X. Diagnosing and Repairing the Flight of the Dandelion Optimizer, with Synthetic
Planning Models for Forestry Postgraduates. *Biomimetics* **2026**. DOI: to be added on publication.

## 9. Status of this release

- The release was refreshed on 2026-12-07 with the records and read-out of the single-process timing
  experiment E10, the last checks E13a-E13e, E14 and E8x (section 5.5), their read-outs and the helpers that
  compute numbers from them (`docs/RELEASE_CHANGES.md`, section 6). A second refresh on the same day added the
  read-out of `analyse_r5.py` with all six optimisers in item h, `analyse_r6.py` with its read-out, and figure
  scripts that run without the figure-QA helpers (`docs/RELEASE_CHANGES.md`, section 7).
- Re-running `analyse_r5.py` from this repository reproduces `report_rev_r5_stored.md` apart from the folder
  names in three lines that print source paths and the text probe of item e, which needs the submitted
  manuscript (not included); `facts_rev_r5_stored.json` is reproduced exactly.
- Concept figures (Figures 1, 4 and 11) are drawings and are not included.
- The figure-QA helpers of section 6.3 are not included; the figure scripts run without them.
- The official CEC C code and data are not included (section 3); the NumPy port and the literal
  transliteration of the CEC2017 C code used for the checks are included (`THIRD_PARTY_NOTICES.md`).
- The DO port follows DO.m as read from a GitHub mirror. DO.m and initialization.m of the File Exchange
  release 1.0.5 (#114680) are identical to the mirror copies apart from line endings
  (`revision/code/portcheck/compare_do_release.py`, result in `revision/code/portcheck/out/do_release_compare.txt`);
  the MATLAB files themselves are not included.
- Release v1.0.0 (2026-12-07) added the licence files, `.zenodo.json` and the DO comparison
  (`docs/RELEASE_CHANGES.md`, section 8).
- Release v1.1.0 (2026-12-07), the version used for the paper, adds E15 (section 5.5: the records, the references,
  the logs, the instance wrapper `e15prob.py` with its check `e15_identity.py`, the launcher and the read-out
  `analyse_r7.py`) and the checks of quoted numbers `analyse_r7a.py` (`docs/RELEASE_CHANGES.md`, section 9). One
  E15 reference cell, `DPSr3-1303_goal_ag0.25`, has the rules only, because the MILP solver stopped the process
  (section 5.5). Re-running `e15_identity.py` and `analyse_r7.py` from this repository reproduces their outputs byte
  for byte; `analyse_r7a.py` reproduces its read-out apart from the lines that print source paths.

## 10. Licence

- Code, scripts and documentation: MIT licence (`LICENSE`).
- Results in `results/` and `revision/results/` (per-run records, read-outs, campaign logs): Creative Commons
  Attribution 4.0 International, CC BY 4.0 (`LICENSE-DATA.md`).

Third-party material and its status are listed in `THIRD_PARTY_NOTICES.md`.
