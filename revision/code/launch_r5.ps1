# Last checks: E13a-e (M+H), E14 (elite in hub pool), E8x (SBOA, CPO linked), then link_rev_x.
$code = $PSScriptRoot
$env:OMP_NUM_THREADS = "1"; $env:OPENBLAS_NUM_THREADS = "1"; $env:MKL_NUM_THREADS = "1"
$py = if ($env:FEDO_PYTHON) { $env:FEDO_PYTHON } else { "python" }
$res = Join-Path (Split-Path -Parent $code) "results"
Set-Location $code
"r5 start $(Get-Date -Format s)" | Out-File -Encoding utf8 (Join-Path $res "log_r5_steps.txt")
& $py revrun.py --blocks E13a E13b E13c E13d E14 E8x E13e --workers 10 --low *> (Join-Path $res "log_r5.txt")
"runs done, link_x start $(Get-Date -Format s)" | Out-File -Append -Encoding utf8 (Join-Path $res "log_r5_steps.txt")
& $py link_rev_x.py --workers 8 *> (Join-Path $res "log_link_x.txt")
"done $(Get-Date -Format s)" | Out-File -Append -Encoding utf8 (Join-Path $res "log_r5_steps.txt")
"done $(Get-Date -Format s)" | Out-File -Encoding utf8 (Join-Path $res "done_r5.txt")
