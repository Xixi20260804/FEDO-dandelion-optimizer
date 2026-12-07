$code = $PSScriptRoot
$env:OMP_NUM_THREADS = "1"; $env:OPENBLAS_NUM_THREADS = "1"; $env:MKL_NUM_THREADS = "1"
$py = if ($env:FEDO_PYTHON) { $env:FEDO_PYTHON } else { "python" }
$res = Join-Path (Split-Path -Parent $code) "results"
Set-Location $code
while (-not ((Test-Path (Join-Path $res "done_e12.txt")) -and (Test-Path (Join-Path $res "done_exact3.txt")))) {
    Start-Sleep -Seconds 60
}
"link start $(Get-Date -Format s)" | Out-File -Encoding utf8 (Join-Path $res "log_after.txt")
& $py link_rev.py --workers 5 *> (Join-Path $res "log_link.txt")
"link done, E10 start $(Get-Date -Format s)" | Out-File -Append -Encoding utf8 (Join-Path $res "log_after.txt")
& $py timing_rev.py *> (Join-Path $res "log_e10.txt")
"E10 done $(Get-Date -Format s)" | Out-File -Append -Encoding utf8 (Join-Path $res "log_after.txt")
"done $(Get-Date -Format s)" | Out-File -Encoding utf8 (Join-Path $res "done_after.txt")
