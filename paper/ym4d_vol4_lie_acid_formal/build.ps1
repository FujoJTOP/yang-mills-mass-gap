# Build script for the Complete General Compact Simple Group G Clay Monograph
$ErrorActionPreference = "Stop"
Set-Location $PSScriptRoot

Write-Host "[1/4] pdflatex pass 1..."
pdflatex --disable-installer -interaction=nonstopmode -halt-on-error main.tex | Out-Null

Write-Host "[2/4] bibtex..."
bibtex main

Write-Host "[3/4] pdflatex pass 2..."
pdflatex --disable-installer -interaction=nonstopmode -halt-on-error main.tex | Out-Null

Write-Host "[4/4] pdflatex pass 3 (final cross-references & longtable)..."
pdflatex --disable-installer -interaction=nonstopmode -halt-on-error main.tex | Out-Null

$log = Get-Content main.log
$undefRef = ($log | Select-String "Warning: Reference .* undefined").Count
$undefCite = ($log | Select-String "Warning: Citation .* undefined").Count
$overfull = $log | Select-String "Overfull \\hbox"
$pages = ($log | Select-String "Output written on main.pdf").Line

Write-Host "=========================================="
Write-Host "BUILD COMPLETE: $pages"
Write-Host "Undefined references : $undefRef"
Write-Host "Undefined citations  : $undefCite"
Write-Host "Overfull hboxes      : $($overfull.Count)"
if ($overfull.Count -gt 0) {
  $overfull | ForEach-Object { Write-Host "  $_" }
}
Write-Host "=========================================="
