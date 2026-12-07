$code = $PSScriptRoot
$env:OMP_NUM_THREADS = "1"; $env:OPENBLAS_NUM_THREADS = "1"; $env:MKL_NUM_THREADS = "1"
$py = if ($env:FEDO_PYTHON) { $env:FEDO_PYTHON } else { "python" }
$res = Join-Path (Split-Path -Parent $code) "results"
Set-Location $code
& $py revrun.py --blocks E12 --workers 5 --low *> (Join-Path $res "log_e12.txt")
"done $(Get-Date -Format s)" | Out-File -Encoding utf8 (Join-Path $res "done_e12.txt")
