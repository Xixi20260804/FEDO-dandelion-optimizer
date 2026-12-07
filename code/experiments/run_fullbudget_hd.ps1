# Full CEC2017 budget (10,000*D FEs) at D = 50 and 100, same eight algorithms, seeds and protocol
# as the D = 10/30 batch of chain_extra.sh (10 runs per cell). Added 2026-10-14 on the Windows machine
# (bit-identical reproduction of stored cells checked first: tests/repro_check_env.py).
$code = Split-Path -Parent $PSScriptRoot
$env:PYTHONPATH = $code
$env:OMP_NUM_THREADS = "1"; $env:OPENBLAS_NUM_THREADS = "1"; $env:MKL_NUM_THREADS = "1"
$py = if ($env:FEDO_PYTHON) { $env:FEDO_PYTHON } else { "python" }
$R = Join-Path (Split-Path -Parent $code) "results"
& $py (Join-Path $code "experiments\run_bench.py") --suite cec2017 --dims 50 100 `
    --algs fedo_final do sboa rbmo cpo lshade jso cmaes --runs 10 --fes_rule standard `
    --out (Join-Path $R "fullbudget") --workers 10 *> (Join-Path $R "log_fullbudget_hd.txt")
"fullbudget-hd-done" | Out-File -Encoding utf8 (Join-Path $R "log_fullbudget_hd_done.txt")
