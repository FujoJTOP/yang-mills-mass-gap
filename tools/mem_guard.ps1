param(
  [Parameter(Mandatory=$true)][string]$Script,
  [int]$MaxMB = 2048,
  [int]$TimeoutSec = 280,
  [int]$PollMs = 200
)
$ErrorActionPreference = "Stop"
$pyexe = (Get-Content (Join-Path $PSScriptRoot "python_path.txt") -Raw).Trim()
$out = [System.IO.Path]::GetTempFileName()
$err = [System.IO.Path]::GetTempFileName()
$p = Start-Process -FilePath $pyexe -ArgumentList "-I",$Script `
      -PassThru -NoNewWindow -RedirectStandardOutput $out -RedirectStandardError $err
$sw = [System.Diagnostics.Stopwatch]::StartNew()
$peak = 0; $verdict = "OK"
while (-not $p.HasExited) {
  Start-Sleep -Milliseconds $PollMs
  $mb = 0
  try { $g = Get-Process -Id $p.Id -ErrorAction Stop; $mb = [int]($g.WorkingSet64 / 1MB); $g.Dispose() } catch { $mb = 0 }
  if ($mb -gt $peak) { $peak = $mb }
  if ($mb -gt $MaxMB) { $verdict = "MEMORY-KILL($mb MB > $MaxMB MB)"; try { Stop-Process -Id $p.Id -Force -ErrorAction Stop } catch {}; break }
  if ($sw.Elapsed.TotalSeconds -gt $TimeoutSec) { $verdict = "TIMEOUT-KILL($([int]$sw.Elapsed.TotalSeconds)s > ${TimeoutSec}s)"; try { Stop-Process -Id $p.Id -Force -ErrorAction Stop } catch {}; break }
}
try { $p.WaitForExit(5000) | Out-Null } catch {}
$sw.Stop()
Get-Content $out -ErrorAction SilentlyContinue
$e = Get-Content $err -ErrorAction SilentlyContinue
if ($e) { "--- STDERR ---"; $e }
"--- MEM-GUARD: peak=${peak}MB  limit=${MaxMB}MB  elapsed=$([math]::Round($sw.Elapsed.TotalSeconds,1))s  verdict=$verdict ---"
Remove-Item $out,$err -ErrorAction SilentlyContinue
if ($verdict -ne "OK") { exit 9 } else { exit 0 }
