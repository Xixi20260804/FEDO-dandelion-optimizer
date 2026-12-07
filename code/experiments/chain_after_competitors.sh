#!/usr/bin/env bash
# Runs once the swarm-competitor CEC2017 batch has finished.
cd "$(dirname "$0")/.."
until grep -q "^finished" ../results/log_main_competitors.txt; do sleep 30; done
export PYTHONPATH=.
${PY:-python} experiments/run_bench.py --suite cec2017 --dims 10 30 50 100 --algs lshade jso cmaes mdo rwdo --runs 30 --out ../results/cec2017 --workers 8 > ../results/log_evo_variants.txt 2>&1
${PY:-python} experiments/run_bench.py --suite dps --dims 0 --fids DPS-1 DPS-2 DPS-3 DPS-4 --algs do gwo woa hho coa sboa bka rbmo cpo --runs 30 --out ../results/apps --workers 8 > ../results/log_apps_dps_comp.txt 2>&1
${PY:-python} experiments/run_bench.py --suite vgpm --dims 0 --fids VGPM-1 VGPM-2 VGPM-3 VGPM-4 --algs do gwo woa hho coa sboa bka rbmo cpo --runs 30 --out ../results/apps --workers 8 > ../results/log_apps_vgpm_comp.txt 2>&1
echo chain-done > ../results/log_chain_done.txt
