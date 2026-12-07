# Changes made for this release

The files of this repository are copies of the working copies used for the paper. 10,004 files were copied
(8,997 when the release was assembled, 229 when it was refreshed on 2026-12-07, section 6, 3 in a second
refresh on the same day, section 7, and 775 for release v1.1.0, section 9); 9,927 of them are byte-identical to
their working copy. The other 77 were changed only to make the repository relocatable (folder names, interpreter
selection, absolute paths, docstrings, build notes and the local paths printed in eight logs and one error
output), to let the figure scripts run without the optional figure-QA helpers (section 7), or to remove pointers
to internal notes, workflow labels, working-specification names and review-correspondence item numbers from
docstrings, comments, report headings and report lines (section 2, last table, and sections 6, 7 and 9). No
algorithm, problem, seed, budget, statistic or stored result was changed, and no run was repeated for the
release. The stored records (`.npz`, `.npy`, `.json`, `.jsonl`) are the original files; the read-outs are the
original files except one heading line of `revision/results/summary/report_rev_e12.md`, three lines of
`report_rev_r5_stored.md`, nine lines of `report_rev_r6.md`, two source descriptions in `facts_rev_r6.json`, two
lines of `report_rev_r7.md`, nine lines of `report_rev_r7a.md` and three source descriptions in
`facts_rev_r7a.json`. Line endings and encodings of the changed files were kept.

## 1. Folder names

| Working copy | Repository |
|---|---|
| `_work/code/` | `code/` |
| `_work/results/` | `results/` |
| `rev1/code/` | `revision/code/` |
| `rev1/results/` | `revision/results/` |
| `rev1/draft/tmp/` (28 helpers that compute numbers quoted in the text or check runs; list in `revision/code/derived/INDEX.md`) | `revision/code/derived/` |
| stored outputs of these helpers (`f1_compute.txt`, `f1_compute2.txt`, `f2_compute.txt`, `stagnation_D.md`, the nine files of section 6 and the two files of section 9) | `revision/results/summary/derived/` |
| `rev1/figures/make_fig6.py` | `revision/figures/make_fig6.py` |

Module docstrings, comments and the headers that read-outs write into their outputs keep the old names
(for example `analyse_rev.py`, line 992, and `derived/stagnation_D.py`, line 69, write "rev1/..." into their
report headers). They were left unchanged so that re-running a read-out reproduces the stored output.

## 2. Changed files and lines

Line numbers are "working copy -> repository".

**Interpreter selection (bash chains).** The fixed path of a local virtual environment
(`../venv/Scripts/python.exe`) became `${PY:-python}`:

| File | Lines |
|---|---|
| `code/experiments/chain_after_competitors.sh` | 6-8 |
| `code/experiments/chain_extra.sh` | 5-6 |
| `code/experiments/chain_fedo.sh` | 8, 10, 11, 13, 14, 16, 20 |

**Interpreter selection (PowerShell launchers).** A fixed absolute interpreter path on the authors' machine
became `$py = if ($env:FEDO_PYTHON) { $env:FEDO_PYTHON } else { "python" }`:

| File | Line |
|---|---|
| `code/experiments/run_fullbudget_hd.ps1` | 7 |
| `revision/code/launch.ps1` | 5 |
| `revision/code/launch_after.ps1` | 3 |
| `revision/code/launch_e12.ps1` | 3 |
| `revision/code/launch_exact.ps1` | 3 |

**Paths between the two parts of the repository.**

| File | Lines | Change |
|---|---|---|
| `revision/code/revprob.py` | 10 | `STUDY` = `../../code` (was `../../_work/code`) |
| `revision/code/analyse_rev.py` | 24-25 | `ST` = `<repo>/results`, `RV` = `<repo>/revision/results` |
| `revision/code/tests_rev/selftest.py` | 16 | `STORED` = `../../../results` |
| `revision/code/blind/analyse_blind.py` | 17-18 | `OUT` = `revision/results/blind`, `CAMP` = `results/cec2017` |
| `revision/code/blind/run_blind_compare.py` | 38 | `OUT` = `revision/results/blind` |
| `revision/code/portcheck/run_portcheck.py` | 5-7 | docstring: usage with the repository folder names and `python` |

**Derived helpers** (`revision/code/derived/`). Absolute project paths became paths relative to the script;
the four helpers that write a file now write it to `revision/results/summary/derived/` (where their stored
outputs are) instead of `rev1/draft/tmp/`:

| File | Lines | Change |
|---|---|---|
| `C_factorial_extra.py` | 12 | `CODE` = `revision/code` relative to the script |
| `C_friedman16_precise.py` | 3 (added), 7 -> 8 | `import os`; `sys.path` entry relative to the script |
| `E_ranks.py` | 6 -> 6-7 | `import os`; path of `facts_rev_apps.json` relative to the script |
| `f1_compute.py` | 10-11, 116 | `import json, math, os`; `R` = `revision/`; output path |
| `f1_compute2.py` | 4 -> 4-5, 37 -> 38 | `import os`; `R` = `revision/`; output path |
| `f2_compute.py` | 4-5 -> 4-6, 122 -> 123 | `import os`; `ROOT` = repository root; `revision/results/...`; output path |
| `stagnation_D.py` | 17-19, 123 | `ROOT` = repository root, `ST`, `RV`; output path |
| `table2_variant_medians.py` | 14 | `RV` = `revision/results` |

`derived/H2_cec14_summary.py` is unchanged.

**Figure scripts.** The figure-QA helpers were read from folders of the authors' machine; they are now read
from `$FEDO_FIGURE_QA`, else `tools/figure_qa/` (README, section 6.3), and are optional (section 7). Plotting
code is unchanged. Line numbers below are those of the current repository files.

| File | Lines | Change |
|---|---|---|
| `code/figs/style.py` | 20-21 -> 20-24 | QA folder from `FEDO_FIGURE_QA` or `<repo>/tools/figure_qa` (2 comment lines added) |
| `code/figs/style.py` | 114 -> 126 | the collision audit runs with `sys.executable` instead of a fixed interpreter path |
| `code/figs/style.py` | 128-130 (added) | if `audit_figure_collisions.py` is absent, the audit is reported as "NOT RUN" after the PNG/PDF/SVG files have been written |
| `revision/figures/make_fig6.py` | 18 | docstring: `python make_fig6.py` |
| `revision/figures/make_fig6.py` | 41 | `SUMMARY` = `revision/results/summary` |
| `revision/figures/make_fig6.py` | 49-51 -> 49-52 | QA folder from `FEDO_FIGURE_QA` or `<repo>/tools/figure_qa` (2 comment lines added) |

**Build notes** (text only). They now say that the official files are not redistributed and name the fetch
script:

| File | Line |
|---|---|
| `code/tests/cec17_official_build/BUILD.txt` | 3 -> 3-5 |
| `revision/code/cec14_official_build/BUILD.txt` | 3 -> 3-5 |

**Logs.** Absolute local paths printed by the programs were replaced by placeholders: `<repo>\revision\` for the
project folder, `<python>\` for the Python installation, `<opfunu>` for the installed opfunu package and
`<download>` for a temporary download folder. Nothing else in these lines changed.

| File | Lines |
|---|---|
| `results/cec2017_validation.txt` | 1 (`<opfunu>`), 3 (`<download>`) |
| `revision/code/portcheck/out/log_cpo.txt` | 55 |
| `revision/code/portcheck/out/log_do_rbmo.txt` | 55 |
| `revision/results/log_exact_more.txt` | 17, 25, 28, 31, 33, 42, 45, 48 |
| `revision/results/log_exact_named.txt` | 3, 11, 14, 17, 19, 28, 31, 34 |
| `revision/results/log_exact_named2.txt` | 3, 11, 14, 17, 19, 21, 30, 33, 36 |
| `revision/results/log_exact_weights.txt` | 25, 33, 36, 39, 41, 50, 53, 56 |

**Pointers to internal notes and review correspondence** (text only). References to working notes that are
not part of the repository (`decisions_rev1.md`, `blind_reading.md`, `blind_comparison.md`, a planning note)
and item numbers of the review correspondence (for example "R1.3", "R2") were removed; the rest of each line
is unchanged. Line numbers are the same in the working copy and the repository.

| File | Lines |
|---|---|
| `revision/code/analyse_rev.py` | 1, 2 (docstring); 777 (E12 report heading) |
| `revision/results/summary/report_rev_e12.md` | 3 (E12 heading, the same text as `analyse_rev.py`, line 777) |
| `revision/code/blocks.py` | 1 (docstring), 267 (comment; line 224 before the refresh of section 6) |
| `revision/code/revstats.py` | 1 |
| `revision/code/revprob.py` | 87 (comment) |
| `revision/code/exact_dps.py` | 1 |
| `revision/code/vgpm_exact.py` | 1 |
| `revision/code/link_rev.py` | 1 |
| `revision/code/prop1_positions.py` | 1 |
| `revision/code/timing_rev.py` | 1 |
| `revision/code/revalgs/fedo_rev.py` | 1 |
| `revision/code/tests_rev/validate_cec2014.py` | 1 |
| `revision/code/blind/mdo_blind.py` | 11 |
| `revision/code/blind/rwdo_blind.py` | 8 |
| `revision/code/blind/run_blind_compare.py` | 1 |
| `revision/code/cec14_official_build/BUILD.txt` | 1 |
| `revision/code/derived/f1_compute.py` | 32 (comment) |

`analyse_rev.py`, line 777, and `report_rev_e12.md`, line 3, were changed together, so `python analyse_rev.py e12`
still reproduces the stored read-out.

## 3. Why the computations are unchanged

- The changed Python lines only set folder paths, add `import os`, choose the interpreter of a subprocess or
  skip an optional QA step; every input path resolves to the same files as in the working copies (checked by
  resolving the changed paths in the repository and by running `derived/table2_variant_medians.py` from the
  repository, which printed the stored values).
- The launchers and chains run the same commands with the same arguments; only the interpreter is chosen
  from `FEDO_PYTHON`/`PY` or the `PATH`.
- The stored outputs of the derived helpers were copied unchanged; only the folder they are written to moved.
- No `.npz`, `.npy` or `.json` record was changed; of the read-outs (`summary/`) only the lines named in the
  introduction were changed, each together with the line of the script that writes it, except the two source
  descriptions that name the working text of the Supplementary Materials (section 7).
- The figure scripts draw the same figures with or without the figure-QA helpers (checked byte for byte,
  section 7).
- The other text changes are in docstrings and comments only.

## 4. Not included

- Manuscript, submission and correspondence files; internal notes and working specifications (including the
  `specs/*.md` port notes cited in some docstrings); manuscript build tools; one-off source-patch scripts
  already applied to the figure scripts; two ad-hoc diagnostics with absolute paths that are behind no
  reported number; an unused alternative VGPM formulation; superseded read-out snapshots; completion flags;
  caches.
- Generated figure files and the concept figures (Figures 1, 4 and 11).
- The official CEC2017 and CEC2014 C code, their input data and the DLLs built from them
  (`THIRD_PARTY_NOTICES.md`; fetched and built by `tools/fetch_cec2017_official.py` and
  `tools/fetch_cec2014_official.py`).
- The figure-QA helpers (`tools/figure_qa/README.md`); the figure scripts run without them (section 7).
- The working text of the Supplementary Materials (the rows that `analyse_r6.py` compares with are in
  `revision/results/summary/derived/analyse_r6_table_rows.json`) and the working files that item 1 of
  `analyse_r6.py` compares with (section 7).
- Completion flags, except `revision/results/done_r5.txt` (added in section 6 because `analyse_r5_runs.py`
  reports whether it exists); `revision/results/E10/done.txt` is not included, and `done_e15.txt` was never
  written (README, section 5.5).
- For E15: the check made before the runs that compared the job lists of `blocks.py` with a copy taken before E15
  was added (that copy is not included; the same comparison with the `blocks.py` of release v1.0.0 is reported in
  section 9).
- The working-copy scripts that only edited the working specifications or the manuscript, word counters and
  the independent checkers that recompute numbers already printed by the read-outs.

## 5. Files added for the release

`README.md`, `LICENSE`, `CITATION.cff`, `THIRD_PARTY_NOTICES.md`, `SHA256SUMS.txt`, `requirements.txt`,
`requirements-optional.txt`, `.gitignore`, `.gitattributes`, `docs/REPRODUCE.md`, `docs/RELEASE_CHANGES.md`,
`figures/.gitkeep`, `third_party/README.md`, `tools/figure_qa/README.md`, `tools/fetch_common.py`,
`tools/fetch_cec2017_official.py`, `tools/fetch_cec2014_official.py`, `tools/cec2017_official_sha256.json`,
`tools/cec2014_official_sha256.json`, `revision/code/derived/INDEX.md` (section 6),
`revision/results/summary/derived/analyse_r6_table_rows.json` and `code/figs/legend_layout.py` (section 7),
`LICENSE-DATA.md`, `.zenodo.json`, `revision/code/portcheck/compare_do_release.py` and
`revision/code/portcheck/out/do_release_compare.txt` (section 8), and
`revision/results/summary/derived/analyse_r7a_table_rows.json` (section 9).

## 6. Refresh of 2026-12-07

The release was refreshed from the working copies after the single-process timing experiment E10 and the last
checks E13a-E13e, E14 and E8x had finished (README, sections 5.5 and 6.4). Of the files already in the
release, only the two code files below (their working copies had changed) and the documentation (`README.md`,
`docs/REPRODUCE.md`, this file, `SHA256SUMS.txt`) changed. No stored record or read-out was regenerated for the
release (the checks below wrote the read-outs to a scratch folder; the helpers rewrote their stored outputs
byte for byte).

**Added: 229 copies.**
- `revision/code/`: `link_rev_x.py`, `launch_r5.ps1`, `analyse_r5.py`, `analyse_r5_runs.py`.
- `revision/code/derived/`: `r3_link_signed.py`, `r3A_ids_conditional.py`, `r3BCH_ids_cond.py`,
  `G_r3_ids_cond.py`, `r3_vgpm_intervals.py`, `f12fix_remote.py`, `f12fix_exact_dump.py`, `e10_repro.py`,
  `e10_threads.py`, `r4D_threads_exact.py`, `r4D_threads_tiny.py`, `r4D_e10_numbers.py`, `r4D_apps_order.py`,
  `r4D_ids_shares.py`, `r4_e10_compute.py`, `r5E_mh_best.py`, `H2_opt_check.py` (17 helpers named as sources of
  numbers in the working notes of the revision; `INDEX.md`, written for the release, says what each computes).
- `revision/results/summary/derived/`: their stored outputs `r3_link_signed.txt`, `r3BCH_ids_cond.txt`,
  `r3_vgpm_intervals.txt`, `r4D_threads.txt`, `r4D_e10_numbers.txt`, `r4D_e10_numbers.json`,
  `r4_e10_compute.txt`, `r4_e10_values.json`, `r5E_mh_best.txt`.
- `revision/results/`: `E10/times.jsonl`, `E10/exact_named.json`; the record cells of E13a (20), E13b (16),
  E13c (8), E13d (4), E13e (116), E14 (8) and E8x (12); `E8_link/link_records_x.json`; the read-outs
  `summary/report_rev_e10_time.md`, `facts_rev_e10_time.json`, `report_rev_r5_runs.md`, `facts_rev_r5_runs.json`,
  `report_rev_r5_stored.md`, `facts_rev_r5_stored.json`; the logs `log_e10.txt`, `log_after.txt`, `log_r5.txt`,
  `log_r5_steps.txt`, `log_link_x.txt`; `done_r5.txt`.

**Replaced by the current working copy: 2 files.** `revision/code/analyse_rev.py`: the working copy now writes
a heading of the E10 read-out that states the measurement condition (line 928 -> 928-929; the stored
`report_rev_e10_time.md` was written by this version). `revision/code/blocks.py`: job lists of E13a-E13e, E14
and E8x added (lines 224-266). The changes of section 2 were applied again: `analyse_rev.py` lines 1-2, 24-25
and 777; `blocks.py` lines 1 and 267.

**Changes in the added files** (line numbers "working copy -> repository"):

| File | Lines | Change |
|---|---|---|
| `revision/code/launch_r5.ps1` | 1; 4 | comment without the pointer to internal notes; interpreter from `$env:FEDO_PYTHON`, else `python` (as in the other launchers) |
| `revision/code/link_rev_x.py`, `revision/code/analyse_r5_runs.py` | 1 | docstring without the pointer to internal notes |
| `revision/code/blocks.py` | 224 | new comment line without the pointer to internal notes |
| `revision/code/analyse_r5.py` | 1 | docstring without the pointer to the review correspondence |
| `revision/code/analyse_r5.py` | 221 | the submission read-out `facts.md` is found through `analyse_rev.ST` (same file; `_work/results` is `results`) |
| `revision/code/analyse_r5.py` | 286 -> 286-287, 339 -> 340 | the plain text of the submitted manuscript (not included) is read only if it exists; otherwise the text probe of item e reports "not checked (text not included)" |
| `revision/code/analyse_r5.py` | 334 -> 335, 338 -> 339 | comment and read-out text without the pointer to the review |
| `revision/code/analyse_r5.py` | 868 -> 869 | read-out text without the pointer to an internal note ("its recorded result is 36/36") |
| `revision/code/analyse_r5.py` | 880 -> 881 | read-out heading without the workflow label ("round R5") |
| `revision/results/summary/report_rev_r5_stored.md` | 1, 127, 386 | the same three text changes, so that the stored read-out and the script agree |
| `derived/r3A_ids_conditional.py` (7, 9), `r3BCH_ids_cond.py` (10, 12), `r4D_ids_shares.py` (15), `r4_e10_compute.py` (13 -> 13-14), `r5E_mh_best.py` (4 -> 3-5) | as listed | absolute local paths replaced by paths relative to the script (`import os` added where needed) |
| `derived/G_r3_ids_cond.py` | 15 | `rev1` -> `revision` |
| `derived/r3_link_signed.py` (113), `r3_vgpm_intervals.py` (27), `r4D_e10_numbers.py` (24-25), `r4_e10_compute.py` (80 -> 81), `r5E_mh_best.py` (22 -> 23); `r4D_apps_order.py` (6) | as listed | outputs written to `revision/results/summary/derived/`, where the stored copies are, instead of the drafting folder; `r4D_apps_order.py` reads its input there |
| `derived/`: `r3_link_signed.py`, `r3BCH_ids_cond.py`, `G_r3_ids_cond.py`, `r3_vgpm_intervals.py`, `r4D_apps_order.py`, `r4D_ids_shares.py`, `r4_e10_compute.py`, `r5E_mh_best.py`, `H2_opt_check.py` (line 1); `r3A_ids_conditional.py`, `f12fix_remote.py`, `r4D_e10_numbers.py`, `r4D_threads_exact.py`, `r4D_threads_tiny.py` (line 2) | 1 or 2 | docstring or comment without workflow labels, working-specification names, manuscript element indices and review items |

`e10_repro.py`, `e10_threads.py` and `f12fix_exact_dump.py` are unchanged; their inputs are found relative to
the script.

**Checks of the refresh** (run from the repository):
- All 118 Python files compile.
- `python analyse_rev.py e10 time` and `python analyse_r5_runs.py` reproduce their stored read-outs (`.md` and
  `.json`) byte for byte.
- `python analyse_r5.py` reproduces `report_rev_r5_stored.md` except lines 101 and 269 (folder names in the
  printed source paths), line 127 (text probe not checked) and item h (lines 219-255), which now includes SBOA
  and CPO because `link_records_x.json` is present (README, section 9). The stored read-out was replaced by
  the six-optimiser version in section 7.
- The 14 helpers that do not run an optimiser run without error; the 6 of them with a stored output reproduce
  it (written files byte-identical; printed output of `r3BCH_ids_cond.py` and `r4_e10_compute.py` identical to
  the stored printouts). `r4D_threads_exact.py` and `r4D_threads_tiny.py`, each with `default` and `one`, print
  the 24 result lines of `r4D_threads.txt`.
- The quick check of `docs/REPRODUCE.md` prints `True True`.

## 7. Second refresh of 2026-12-07

No optimiser run was added and no record changed. The refresh replaced one read-out by its re-run, added one
read-out script with its read-out, and made the figure-QA helpers optional.

**Replaced: 2 files.** `revision/results/summary/report_rev_r5_stored.md` and `facts_rev_r5_stored.json` are now
the read-out that `analyse_r5.py` (unchanged) wrote after `link_records_x.json` existed. Against the previous
copies only item h changed (report lines 219, 222-229, 231, 234-241, 243, 246-253 and 255; the key `link_boot`
of the facts): the bootstrap of the deployed plans now covers FEDO, L-SHADE, jSO, CMA-ES, SBOA and CPO. The three
text changes of section 6 (report lines 1, 127 and 386) were applied again; the facts file is byte-identical to
its working copy.

**Added: 3 copies and 2 files written for the release.**
- `revision/code/analyse_r6.py` and its read-out `revision/results/summary/report_rev_r6.md`, `facts_rev_r6.json`
  (README, section 5.5).
- `revision/results/summary/derived/analyse_r6_table_rows.json` (written for the release): the rows of Tables S7,
  S28 and S29 that `analyse_r6.py` compares with, taken from the working text of the Supplementary Materials as it
  stood when the read-out was written; the M+H rows and the exact p-value computed by `analyse_r6.py` are not in
  them.
- `code/figs/legend_layout.py` (written for the release): the legend placement that the figure scripts use when
  the figure-QA helpers are absent, the same placement as the helpers' functions of the same names (a figure
  legend centred below all panels, "outside lower center" under constrained layout; an axes legend centred
  below the x tick labels and x label).

**Changes in the added and replaced files** (line numbers "working copy -> repository"):

| File | Lines | Change |
|---|---|---|
| `revision/code/analyse_r6.py` | 1, 4-5, 6, 9 | docstring without the workflow labels and the working-specification names |
| `revision/code/analyse_r6.py` | 11 -> 11-15 | docstring: where the table rows come from in the repository; the inputs of item 1 are not included |
| `revision/code/analyse_r6.py` | 32 -> 36 | `TMP` = `revision/code/derived` (`rev1/draft/tmp`, where `stagnation_D.py` is) |
| `revision/code/analyse_r6.py` | 77 -> 81-82 | without the copy of `analyse_r5.py` taken before the re-run, the check reports "not checked (copy not included)" instead of False |
| `revision/code/analyse_r6.py` | 159 -> 164, 314 -> 319 | table rows read from `analyse_r6_table_rows.json` instead of the working specifications |
| `revision/code/analyse_r6.py` | 187 -> 192, 319 -> 324 | source text names the tables instead of the working-specification items |
| `revision/code/analyse_r6.py` | 190 -> 195, 234 -> 239, 236 -> 241, 261 -> 266, 280 -> 285, 313 -> 318, 392 -> 397, 394 -> 399 | read-out text without the workflow label and the working-specification names ("spec" became "table"); the stored read-out was changed identically |
| `revision/code/analyse_r6.py` | 199 -> 204, 315 -> 320, 317 -> 322 | `_work/results` -> `results` |
| `revision/results/summary/report_rev_r6.md` | 1, 3, 28, 30, 48, 57, 65 | the same text changes as `analyse_r6.py` |
| `revision/results/summary/report_rev_r6.md` (24, 66), `facts_rev_r6.json` (156, 494) | as listed | the path of a working specification replaced by "working text of the Supplementary Materials (rows of Table S7)" or "(rows of Tables S28 and S29)" |
| `revision/results/summary/report_rev_r5_stored.md` | 1, 127, 386 | as in section 6 |

The other lines of these read-outs, including the source lines that print working-copy file names, are
unchanged (README, section 1).

**Figure scripts.** The import of the figure-QA helpers is now optional. Without them, `code/figs/style.py` and
`revision/figures/make_fig6.py` print `figure QA helpers not installed; text-occlusion check skipped`, take the
legend placement from `code/figs/legend_layout.py`, skip the occlusion and alignment checks, report the collision
audit as "NOT RUN" and draw the figure twice before saving it. Each of the two checks draws the figure once, and
constrained layout settles over successive draws; without the two draws the six constrained-layout figures of
`fig_cec.py` and Figure 6 came out with a slightly different layout. With the helpers installed the scripts run as
before.

| File | Lines | Change |
|---|---|---|
| `code/figs/style.py` | 7 | docstring: the two audits are described as optional instead of naming the authors' tool set |
| `code/figs/style.py` | 25 -> 28-34 | helper import inside `try`; on `ImportError`, legends from `legend_layout.py`, `HAVE_FIGURE_QA = False` and the one-line notice |
| `code/figs/style.py` | 97 -> 106, 115-117 (added) | occlusion and alignment checks only with the helpers; otherwise two draws |
| `revision/figures/make_fig6.py` | 55 -> 56-63 | as `style.py`, lines 28-34 (`legend_layout.py` imported from `code/figs`) |
| `revision/figures/make_fig6.py` | 282-291 -> 290-303 | occlusion and alignment checks only with the helpers (otherwise unchanged); otherwise two draws |
| `revision/figures/make_fig6.py` | 318-320 (added) | collision audit reported as "NOT RUN" when `audit_figure_collisions.py` is absent (as in `style.py`) |

**Checks of the second refresh** (run from a copy of the repository unless stated):
- All 120 Python files compile.
- `python analyse_r5.py` reproduces `report_rev_r5_stored.md` except the folder names in the source paths of
  lines 101, 219 and 269 and the text probe of line 127 ("not checked (text not included)"), and
  `facts_rev_r5_stored.json` byte for byte.
- `python analyse_r6.py` reproduces items 2 and 3 of `report_rev_r6.md` except the two source lines (24 and 66);
  item 1 reports the six-optimiser counts without the comparisons whose inputs are not included.
- With no figure-QA helper on the path (`tools/figure_qa/` holding only its README), `python figs/fig_cec.py`
  (11 jobs), `python figs/fig_apps.py` (3 jobs) and `python ../figures/make_fig6.py` printed the notice once each,
  exited with code 0 and wrote 45 figure files (14 figures in PNG, PDF and SVG; Figure 6 in PNG, SVG and the PDF
  in `revision/figures/tmp/`). Their 15 PNG files are identical byte for byte to those written with the three
  helpers installed (no check failed; panel alignment and collision audit PASS for every figure) and to the
  figure files of the working copies.
- In the repository itself: the import smoke test and the quick check of `docs/REPRODUCE.md` (`True True`),
  `SHA256SUMS.txt` regenerated and verified, no file ignored by `.gitignore`.

## 8. Release v1.0.0 (2026-12-07)

No run was added and no stored record, read-out, algorithm or script of the paper was changed. The release
added the licence of the results, the archive metadata and a text comparison of the DO code.

**Added: 4 files written for the release.**
- `LICENSE-DATA.md`: the results in `results/` and `revision/results/` are licensed under CC BY 4.0; the code
  stays under the MIT licence (`LICENSE`, unchanged).
- `.zenodo.json`: title, creators, description, keywords and licence of the Zenodo archive of the release.
- `revision/code/portcheck/compare_do_release.py`: compares DO.m and initialization.m of the File Exchange release
  1.0.5 (#114680) with the GitHub mirror copies used by the port check (text only; the MATLAB files are not
  included).
- `revision/code/portcheck/out/do_release_compare.txt`: its output. Both files are identical to the mirror copies
  apart from line endings (DO.m 4,011 bytes CRLF against 3,890 LF; initialization.m 480 against 464).

**Changed:**

| File | Change |
|---|---|
| `CITATION.cff` | `date-released`, `repository-code` and the licence list (MIT, CC-BY-4.0) filled in; the article DOI is still to be added on publication |
| `README.md` | lines 3-5: repository address, archive and licences; contents tree: `LICENSE-DATA.md`, `.zenodo.json`; section 8: article DOI wording; section 9: two status items (DO comparison, this release); section 10: the two licences |
| `THIRD_PARTY_NOTICES.md` | introduction names both licences; DO row: File Exchange release 1.0.5 compared, licence BSD-3-Clause; new section 4 with the licence notice of the DO code |
| `SHA256SUMS.txt` | regenerated |

After the release was archived (Zenodo DOI 10.5281/zenodo.24910686), the default branch received the DOI in
`README.md` (lines 4-5) and `CITATION.cff` (`doi`, `identifiers`), this paragraph and a regenerated
`SHA256SUMS.txt`; no other file differs from the tag v1.0.0.

## 9. Release v1.1.0 (2026-12-07)

The release adds experiment E15 (generator parameters and model coefficients varied one at a time; README,
section 5.5) and the checks of quoted numbers of `analyse_r7a.py`. No earlier record or read-out changed. Three
code files were replaced by their working copies, which add E15 and change nothing else: the previous package
copies equal the working copies with the release changes once the E15 lines are removed, and the 18 earlier
blocks give the same job lists as with the `blocks.py` of release v1.0.0.

**Added: 775 copies and 1 file written for the release.**
- `revision/code/`: `e15prob.py` (E15 instances), `e15_identity.py` (their check), `e15_exact.py` (references),
  `launch_e15.ps1`, `analyse_r7.py` (read-out of E15) and `analyse_r7a.py` (checks of quoted numbers).
- `revision/code/derived/`: `r7_ref_one.py` (re-runs one E15 reference cell alone in one process) and
  `r7_repro_check.py` (repeats four E15 runs in one process); both are listed in `INDEX.md`.
- `revision/results/E15/`: 648 record cells (six optimisers, 108 setting-instance cells), `reference/` (108 JSON
  records), `identity_check.txt` and `identity_check.json` (758 files).
- `revision/results/`: `log_e15.txt`, `log_e15_ref.txt`, `log_e15_steps.txt`.
- `revision/results/summary/`: `report_rev_r7.md`, `facts_rev_r7.json`, `report_rev_r7a.md`, `facts_rev_r7a.json`.
- `revision/results/summary/derived/`: `r7_ref_one_log.txt` (printed output, empty) and `r7_ref_one_log.txt.err`
  (error output) of `r7_ref_one.py` on `DPSr3-1303_goal_ag0.25`, whose menu MILP stopped the process. The E15
  record of that cell, `log_e15_steps.txt` and the E15 read-out name the printed output by its working-copy path
  `rev1/draft/tmp/r7_ref_one_log.txt` (section 1).
- `revision/results/summary/derived/analyse_r7a_table_rows.json` (written for the release): the rows of Tables S14,
  S15, S28 and S34 that `analyse_r7a.py` compares with, taken from the working text of the Supplementary Materials
  as it stood when the read-out was written. Two Table S28 cells were changed afterwards to the round-half-up print
  that item 1 of the read-out gives (SBOA, D = 30, and CPO, D = 100, both at 10,000 D FEs); the file holds the rows
  before that change.

**Replaced by the current working copy: 3 files.**
- `revision/code/blocks.py`: the E15 job list added (lines 267-311: `E15_DPS`, `E15_VGPM`, `e15_tag`, `e15_cell`,
  `dps15_def`, `vgpm15_def`, `E15()`); the E12 comment moved from line 267 to line 312. The changes of section 2
  were applied again (lines 1, 224 and 312).
- `revision/code/revprob.py`: `make()` hands the problem families `dps_e15` and `vgpm_e15` to `e15prob.make`
  (lines 106-108). The changes of section 2 were applied again (lines 10 and 87).
- `revision/code/revrun.py`: line 103, the best solution of each run is also kept for the two E15 families
  (`keep_x`). Byte-identical to its working copy.

**Changes in the added and replaced files** (line numbers "working copy -> repository"):

| File | Lines | Change |
|---|---|---|
| `revision/code/blocks.py` | 268-269 | comment of the E15 job list without the pointer to internal notes and the review item (re-wrapped over the same two lines) |
| `revision/code/revprob.py` | 106 | comment without the review item |
| `revision/code/e15prob.py` | 1 | docstring without the review item |
| `revision/code/e15prob.py` | 40 | `STUDY` = `../../code` (was `../../_work/code`, as in `revprob.py`) |
| `revision/code/e15_exact.py` | 1 | docstring without the pointer to internal notes |
| `revision/code/launch_e15.ps1` | 1; 4 | comment without the pointer to internal notes; interpreter from `$env:FEDO_PYTHON`, else `python` (as the other launchers) |
| `revision/code/analyse_r7.py` | 1 | docstring without the pointer to internal notes |
| `revision/code/analyse_r7.py` | 306, 309 | read-out heading without the workflow label; "Design: written on 2026-12-07 at 08:00, before any E15 run." instead of the pointer to the internal note that holds the design; the stored read-out was changed identically |
| `revision/results/summary/report_rev_r7.md` | 1, 3 | the same text changes as `analyse_r7.py` |
| `revision/code/analyse_r7a.py` | 1, 3, 6, 11 | docstring without the workflow labels and the working-specification names |
| `revision/code/analyse_r7a.py` | 18 -> 18-20 | docstring: where the table rows come from in the repository |
| `revision/code/analyse_r7a.py` | 45 -> 47 | `TMP` = `revision/code/derived` (`rev1/draft/tmp`, where `stagnation_D.py` is; as in `analyse_r6.py`) |
| `revision/code/analyse_r7a.py` | 46 -> 48, 66 -> 68 | table rows read from `analyse_r7a_table_rows.json` instead of the working specifications |
| `revision/code/analyse_r7a.py` | 99 -> 101, 139 -> 141, 197 -> 199, 230 -> 232, 281-282 -> 283-284, 318 -> 320, 439 -> 441, 467 -> 469, 648 -> 650, 650 -> 652 | read-out text and source descriptions without the workflow labels and the working-specification names ("spec" became "table"); the stored read-outs were changed identically |
| `revision/results/summary/report_rev_r7a.md` | 1, 3, 5, 6, 10, 32, 39, 41, 57 | the same text changes as `analyse_r7a.py` |
| `revision/results/summary/facts_rev_r7a.json` | 6, 1571, 1792 | the same source descriptions as `report_rev_r7a.md` |
| `revision/results/log_e15_ref.txt` | 110; 120, 122, 124, 127, 138, 141, 153, 156, 168, 170, 172, 175, 187, 189, 191, 194 | local paths replaced by `<repo>\revision\` and `<python>\` (as in section 2) |
| `revision/results/summary/derived/r7_ref_one_log.txt.err` | 4-5; 6-10 | local paths replaced by `<venv>\` (the virtual environment) and `<repo>\revision\` (line 10: `<repo>\revision\code\derived\`, where `r7_ref_one.py` is) |

The other files are unchanged copies: `e15_identity.py`, `r7_ref_one.py`, `r7_repro_check.py`,
`facts_rev_r7.json`, `log_e15.txt`, `log_e15_steps.txt` and the 758 files of `revision/results/E15/`. The lines
of the read-outs that print working-copy file names are unchanged (README, section 1). `log_e15_ref.txt` ends
with the error output of the pool's worker processes after the launcher was stopped by hand; line 110 and the
five `PermissionError` lines keep the text that PowerShell and Windows printed in the machine's display language
(Chinese): the position of the error (in English "At ... char:1") and the message of WinError 5 ("Access is
denied"), which the console code page garbled.

**Checks of the release** (run from a copy of the repository unless stated):
- `python e15_identity.py` prints "ALL OK" and rewrites `identity_check.txt` and `identity_check.json` byte for
  byte.
- `python analyse_r7.py` reproduces `report_rev_r7.md` and `facts_rev_r7.json` byte for byte.
- `python analyse_r7a.py` reproduces `report_rev_r7a.md` except the two lines that print source paths (6 and 107)
  and `facts_rev_r7a.json` except one source description (line 4); the differences are the folder names.
- `python derived/r7_repro_check.py`: the four runs equal the stored records (final value and best solution).
- The job lists of the 18 earlier blocks equal those of the `blocks.py` of release v1.0.0; E15 has 6,480 jobs in
  648 cells with the seeds `app_seed(cell, r)`, and every record cell holds runs 1-10.
- In the repository itself: all 128 Python files compile, the import smoke test passes, `SHA256SUMS.txt` was
  regenerated and verified, and no file is ignored by `.gitignore`.

**Documentation changed:** `README.md` (lines 4-5: release v1.1.0 and the two archive DOIs; sections 1, 2, 4,
5.3-5.5, 6.1, 6.2, 6.4, 7 and 9: E15 and the checks of `analyse_r7a.py`), `docs/REPRODUCE.md` (steps 9 and 10),
this file (introduction, sections 1, 4 and 5, this section), `revision/code/derived/INDEX.md` (the two helpers),
`CITATION.cff` (`version` 1.1.0; the top-level `doi`, which named release v1.0.0, removed; both DOIs kept under
`identifiers`), `.zenodo.json` (`version` 1.1.0) and `SHA256SUMS.txt` (regenerated).

After the release was archived (Zenodo DOI 10.5281/zenodo.24913159), the default branch received the DOI in
`README.md` (lines 4-6) and `CITATION.cff` (`doi` and a first entry under `identifiers`), this paragraph and a
regenerated `SHA256SUMS.txt`; no other file differs from the tag v1.1.0. Later documentation corrections on the
default branch changed `README.md` and `docs/REPRODUCE.md` only (besides this sentence and a regenerated
`SHA256SUMS.txt`): the second reading of mDO and RWDO (Section S1.3) is no longer called blind, with a note on its
folder and file names (README, section 1; REPRODUCE, step 11), and the rows of Tables 2, 9 and 17 in section 5.1 give the six variants and twelve algorithms of the
paper and name the records and read-outs of M+H (E13a, E13b, E13e) and of SBOA and CPO in the linked assessment
(E8x, `link_records_x.json`), with `report_rev_r5_runs.md`; the archived release v1.1.0 keeps the earlier wording.