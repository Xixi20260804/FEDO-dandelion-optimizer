#!/usr/bin/env bash
cd "$(dirname "$0")/.."
export PYTHONPATH=.
R=../results
${PY:-python} experiments/run_bench.py --suite vgpm_seeded --dims 0 --fids VGPM-1 VGPM-2 VGPM-3 VGPM-4 --algs fedo_final do gwo woa hho coa sboa bka rbmo cpo --runs 30 --out $R/apps_seeded --workers 10 > $R/log_apps_seeded.txt 2>&1
${PY:-python} experiments/run_bench.py --suite cec2017 --dims 10 30 --algs fedo_final do sboa rbmo cpo lshade jso cmaes --runs 10 --fes_rule standard --out $R/fullbudget --workers 10 > $R/log_fullbudget.txt 2>&1
echo extra-done > $R/log_extra_done.txt
