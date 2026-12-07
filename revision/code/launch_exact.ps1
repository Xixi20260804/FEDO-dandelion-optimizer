$code = $PSScriptRoot
$env:OMP_NUM_THREADS = "1"; $env:OPENBLAS_NUM_THREADS = "1"; $env:MKL_NUM_THREADS = "1"
$py = if ($env:FEDO_PYTHON) { $env:FEDO_PYTHON } else { "python" }
$res = Join-Path (Split-Path -Parent $code) "results"
Set-Location $code
& $py exact_runs.py --set named --workers 6 --tl_full 1800 --tl_vgpm 1800 *> (Join-Path $res "log_exact_named3.txt")
& $py exact_runs.py --set menus random weights --workers 6 --tl_full 900 --tl_vgpm 900 *> (Join-Path $res "log_exact_more3.txt")
"done $(Get-Date -Format s)" | Out-File -Encoding utf8 (Join-Path $res "done_exact3.txt")
