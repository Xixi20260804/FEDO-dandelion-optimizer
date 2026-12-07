# Derived helpers: what each one computes

Small scripts that compute numbers quoted in the paper or in the Supplementary Materials from the stored
records and read-outs. Run them from this folder (`python <name>.py`). They find their inputs relative to the
script (no absolute paths). Helpers that write a file put it in `revision/results/summary/derived/`, where the
stored copy is; the others only print. Only the three thread checks and `r7_repro_check.py` run an optimiser;
`r7_ref_one.py` runs the reference methods of one E15 cell. Docstrings keep the
folder names of the working copies (README, section 1); the release changes are listed in
`docs/RELEASE_CHANGES.md`.

| Helper | Computes | Reads | Output |
|---|---|---|---|
| `table2_variant_medians.py` | Table 2: fixed-box medians at r = 0 and 80 of the five FEDO variants, three significant digits | E2a records, `report_rev_origin.md`, `facts_rev_origin.json` | printed |
| `C_friedman16_precise.py` | Table 5: Friedman chi2 and Iman-Davenport F of the 16 factorial variants with more decimals | E1 and ablation records (through `analyse_rev.py`) | printed |
| `C_factorial_extra.py` | Section 5.3: Friedman, Iman-Davenport and Nemenyi CD per dimension; unrounded mean ranks of FEDO, R+H+I and M+H; FEDO against M+H (signed-rank over functions) | as above | printed |
| `r3A_ids_conditional.py`, `r3BCH_ids_cond.py`, `G_r3_ids_cond.py` | effect of IDS on the mean rank with and without the coordinate rewrite (I + RxI and I - RxI), per dimension and pooled; the first two also recompute it from the two-decimal ranks of Table 5 (three versions of one computation) | `facts_rev_fac_origin_e3.json`, `report_rev_fac_origin_e3.md` | printed; `r3BCH_ids_cond.txt` is the stored printout of `r3BCH_ids_cond.py` |
| `r4D_ids_shares.py` | instrumented runs (Sections 3.2 and 5.5): clear-weather share against the share of worse landings | `results/diag_instr` | printed |
| `stagnation_D.py` | Sections 5.6 and 5.7: stagnant share and budget gain with all 30 runs at both budgets | `results/cec2017`, `results/fullbudget`, `results/ablation`, E5 | `stagnation_D.md` |
| `E_ranks.py` | Tables 12 and 14: mean ranks of the 14 optimisers over the named instances; warm-start bold check | `facts_rev_apps.json` | printed |
| `r3_vgpm_intervals.py` | Table 14 note and Section S6: initial fill-rate intervals (width 0.02) of the VGPM MILP on VGPM-1 to VGPM-4 next to the stored number of MILP solves | instances from `blocks.py`, `exact/named/VGPM-*.json` | `r3_vgpm_intervals.txt` |
| `f12fix_remote.py` | VGPM-3 and VGPM-4: remote seats filled and remote retention of the rules, the local search, the MILP and the preference-first rule | `exact/named/VGPM-3.json`, `VGPM-4.json`, instances | printed |
| `f12fix_exact_dump.py` | Section S6: solve records (seconds, number of MILP solves, all_optimal, bounds) of every exact run, for the time-limit statements | `exact/{named,menus,random,weights}/*.json` | printed |
| `f1_compute.py`, `f1_compute2.py` | Table 16 and Section 6.3 | `facts_rev_menus_random.json`, `facts_rev_apps.json` | `f1_compute.txt`, `f1_compute2.txt` |
| `f2_compute.py` | Table 17 and Section 6.4 | `facts_rev_link.json` | `f2_compute.txt` |
| `r3_link_signed.py` | Section 6.4: signed-rank tests on run-matched plans, FEDO against L-SHADE, jSO and CMA-ES per cohort and matching method (Holm over the three), rank-sum check, spread of the four optimiser means and margin over the uniform curriculum (SBOA and CPO of E8x: `analyse_r5_runs.py link`) | `E8_link/link_records.json`, E8 records | `r3_link_signed.txt` |
| `r5E_mh_best.py` | best run, mean and SD per instance of M+H (E13c cold, E13d warm) and of FEDO with the best site in the hub pool (E14) | E13c, E13d, E14 records (through `analyse_r5_runs.py`) | `r5E_mh_best.txt` |
| `r4D_e10_numbers.py` | time columns of Tables 6 and 9 and Section S7: single-process time per run (E10), equality with the campaign errors (exact and within a relative 1e-9), application times, exact-method times next to the campaign values | E10 records, `facts_rev_e10_time.json`, stored campaign records, `exact/named` | `r4D_e10_numbers.txt`, `r4D_e10_numbers.json` |
| `r4D_apps_order.py` | Section S7: CPO, BKA, CMA-ES and HHO are the four slowest optimisers in every application cell | `r4D_e10_numbers.json` | printed |
| `r4_e10_compute.py` | Section 6 and Table 15: warm-start gain in J per second with the single-process times, FEDO's times per run, ratios of exact-method time to FEDO time | `facts_rev_e10_time.json`, `facts_rev_apps.json` | printed (stored as `r4_e10_compute.txt`) and `r4_e10_values.json` |
| `e10_repro.py` | Section S7: E10 re-runs against the stored 30,000-FE errors (same seeds): runs differing by more than a relative 1e-9, size and direction of the differences | E10 records, `results/cec2017` | printed |
| `e10_threads.py` | BLAS thread count as the cause of those differences (relative 1e-9): six CMA-ES and L-SHADE cells re-run with the default thread count or with one thread; runs the optimiser | `python e10_threads.py default` or `one` | printed |
| `r4D_threads_exact.py`, `r4D_threads_tiny.py` | the same at bit level: the six cells of `e10_threads.py`, and two D = 100 runs each of jSO, L-SHADE and CMA-ES whose E10 error differs by less than a relative 1e-9; run the optimiser | `python <name>.py default` or `one` | `r4D_threads.txt` (stored printout of both scripts in both modes) |
| `H2_cec14_summary.py` | Section S2: summary of the CEC2014 implementation check | `cec2014_check/validate_cec2014.json` | printed |
| `H2_opt_check.py` | Section S2: largest difference between 100 f and the value at the opfunu optimum, for opfunu and the official CEC2014 code | as above | printed |
| `r7_repro_check.py` | E15: four runs (FEDO, CMA-ES and L-SHADE on DPS and VGPM cells) repeated in one process with one BLAS thread and compared with the stored records (final value and best solution); runs the optimiser | E15 records, `blocks.py`, `revrun.py` | printed |
| `r7_ref_one.py` | E15: one reference cell of `e15_exact.py` re-run alone in one process with `faulthandler` on (`python r7_ref_one.py <cell>`; the cell is skipped while its record exists). Run on `DPSr3-1303_goal_ag0.25`, whose menu MILP had stopped a pool worker: the solver stopped this process too | instance from `blocks.py` | printed; the stored output of that run is `r7_ref_one_log.txt` (printed output, empty) and `r7_ref_one_log.txt.err` (error output: Windows fatal exception 0xc0000374 inside `scipy.optimize.milp`) |

Not included: scripts that only edited the working specifications or the manuscript, word counters, and
independent checkers that recompute numbers already printed by the read-outs.
