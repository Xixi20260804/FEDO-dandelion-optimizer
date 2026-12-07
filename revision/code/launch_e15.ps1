# E15: optimiser runs (6 workers, below-normal priority), then the references.
$code = $PSScriptRoot
$env:OMP_NUM_THREADS = "1"; $env:OPENBLAS_NUM_THREADS = "1"; $env:MKL_NUM_THREADS = "1"
$py = if ($env:FEDO_PYTHON) { $env:FEDO_PYTHON } else { "python" }
$res = Join-Path (Split-Path -Parent $code) "results"
Set-Location $code
"E15 start $(Get-Date -Format s)" | Out-File -Encoding utf8 (Join-Path $res "log_e15_steps.txt")
& $py revrun.py --blocks E15 --workers 6 --low *> (Join-Path $res "log_e15.txt")
"runs done, references start $(Get-Date -Format s)" | Out-File -Append -Encoding utf8 (Join-Path $res "log_e15_steps.txt")
& $py e15_exact.py --workers 6 *> (Join-Path $res "log_e15_ref.txt")
"done $(Get-Date -Format s)" | Out-File -Append -Encoding utf8 (Join-Path $res "log_e15_steps.txt")
"done $(Get-Date -Format s)" | Out-File -Encoding utf8 (Join-Path $res "done_e15.txt")
