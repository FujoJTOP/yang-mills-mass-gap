# Unified Lean 4 verifier for C-3b (4D pure SU(2) continuum limit)
# Uses vendored Mathlib oleans built for leanprover/lean4:v4.33.0-rc1
$ErrorActionPreference = "Stop"

$ROOT = "D:/Dev/math/vendor/OSforGFF/.lake/packages"
$MP = "$ROOT/mathlib/.lake/build.badcache/lib/lean"
$DEPS = ""
foreach ($p in @("batteries","aesop","Qq","proofwidgets","LeanSearchClient","importGraph","plausible")) {
    $DP = "$ROOT/$p/.lake/build/lib/lean"
    if (Test-Path $DP) { $DEPS += ";$DP" }
}
$env:LEAN_PATH = "$MP$DEPS"
$ELAN = "$env:USERPROFILE\.elan\bin\elan.exe"

$FILES = @(
    "D:/Dev/math/lean/C3B/GD1ToMoments.lean",
    "D:/Dev/math/lean/C3B/O4Restoration.lean",
    "D:/Dev/math/lean/C3B/SubsequenceOS.lean",
    "D:/Dev/math/lean/C3B/ContinuumGapTransfer.lean"
)

$tStart = Get-Date
foreach ($f in $FILES) {
    $t0 = Get-Date
    Write-Host "=== Checking $f ==="
    & $ELAN run leanprover/lean4:v4.33.0-rc1 lean $f
    if ($LASTEXITCODE -ne 0) {
        Write-Error "FAILED on $f (exit code $LASTEXITCODE)"
        exit $LASTEXITCODE
    }
    $dt = ((Get-Date) - $t0).TotalSeconds
    Write-Host ("PASS $f ({0:N1}s)" -f $dt)
}
$dtAll = ((Get-Date) - $tStart).TotalSeconds
Write-Host ("`nALL 4 C-3b LEAN 4 MODULES VERIFIED CLEANLY ({0:N1}s total)." -f $dtAll)
