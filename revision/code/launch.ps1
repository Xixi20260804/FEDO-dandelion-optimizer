# Revision campaign launcher.  usage: powershell -File launch.ps1 -Blocks "E1 E2a" -Workers 6 -Tag main [-Low]
param([string]$Blocks, [int]$Workers = 6, [string]$Tag = "main", [switch]$Low)
$code = $PSScriptRoot
$env:OMP_NUM_THREADS = "1"; $env:OPENBLAS_NUM_THREADS = "1"; $env:MKL_NUM_THREADS = "1"
$py = if ($env:FEDO_PYTHON) { $env:FEDO_PYTHON } else { "python" }
$res = Join-Path (Split-Path -Parent $code) "results"
New-Item -ItemType Directory -Force $res | Out-Null
$log = Join-Path $res "log_$Tag.txt"
$args_ = @((Join-Path $code "revrun.py"), "--blocks") + ($Blocks -split " ") + @("--workers", "$Workers")
if ($Low) { $args_ += "--low" }
Set-Location $code
& $py @args_ *> $log
"done $(Get-Date -Format s)" | Out-File -Encoding utf8 (Join-Path $res "done_$Tag.txt")
