#!/usr/bin/env bash
# FEDO-dependent experiments (launched once the design is frozen).
cd "$(dirname "$0")/.."
export PYTHONPATH=.
W=${W:-8}
R=../results
# 1. main comparison
${PY:-python} experiments/run_bench.py --suite cec2017 --dims 10 30 50 100 --algs fedo_final --runs 30 --out $R/cec2017 --workers $W > $R/log_fedo_main.txt 2>&1
# 2. applications
${PY:-python} experiments/run_bench.py --suite dps --dims 0 --fids DPS-1 DPS-2 DPS-3 DPS-4 --algs fedo_final --runs 30 --out $R/apps --workers $W > $R/log_apps_dps_fedo.txt 2>&1
${PY:-python} experiments/run_bench.py --suite vgpm --dims 0 --fids VGPM-1 VGPM-2 VGPM-3 VGPM-4 --algs fedo_final --runs 30 --out $R/apps --workers $W > $R/log_apps_vgpm_fedo.txt 2>&1
# 3. diagnoses
${PY:-python} experiments/diag_instrument.py --fids 1 5 7 10 13 22 --dim 30 --runs 30 --out $R/diag_instr --workers $W > $R/log_diag_instr.txt 2>&1
${PY:-python} experiments/diag_shift.py --algs fedo_final do gwo woa hho coa sboa bka rbmo cpo lshade jso cmaes --dim 30 --runs 20 --out $R/diag_shift --workers $W > $R/log_diag_shift.txt 2>&1
# 4. factorial ablation (V1 = DO, V8 = fedo_final)
${PY:-python} experiments/run_bench.py --suite cec2017 --dims 10 30 50 100 --runs 30 --out $R/ablation --workers $W --algs \
  fedo_final:prk=True:htg=False:ids=False fedo_final:prk=False:htg=True:ids=False fedo_final:prk=False:htg=False:ids=True \
  fedo_final:prk=True:htg=True:ids=False fedo_final:prk=True:htg=False:ids=True fedo_final:prk=False:htg=True:ids=True > $R/log_ablation.txt 2>&1
# 5. parameter sensitivity (D = 30, 100)
${PY:-python} experiments/run_bench.py --suite cec2017 --dims 30 100 --runs 30 --out $R/sensitivity --workers $W --algs \
  fedo_final:p_hub=0.05 fedo_final:p_hub=0.2 fedo_final:p_hub=0.3 fedo_final:share=0.2 fedo_final:share=0.5 fedo_final:share=0.9 > $R/log_sensitivity.txt 2>&1
echo fedo-chain-done > $R/log_fedo_chain_done.txt
