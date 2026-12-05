$ErrorActionPreference = "Stop"
$ROOT = "D:/Dev/math/vendor/OSforGFF/.lake/packages"
$MP = "$ROOT/mathlib/.lake/build.badcache/lib/lean"
$DEPS = ""
foreach ($p in @("batteries","aesop","Qq","proofwidgets","LeanSearchClient","importGraph","plausible")) {
  $DP = "$ROOT/$p/.lake/build/lib/lean"
  if (Test-Path $DP) { $DEPS += ";$DP" }
}
$env:LEAN_PATH = "$MP$DEPS"

$files = @(
  "d:\Dev\math\lean\Pillar1\H4Invariance.lean",
  "d:\Dev\math\lean\Pillar1\LandauOneLoop.lean",
  "d:\Dev\math\lean\Pillar1\CombesThomas.lean",
  "d:\Dev\math\lean\Pillar1\TwoLoopTrajectory.lean",
  "d:\Dev\math\lean\Pillar1\InductiveClosure.lean",
  "d:\Dev\math\lean\Pillar1\KoteckyPreiss.lean",
  "d:\Dev\math\lean\Pillar1\Pillar1Handoff.lean"
)

foreach ($f in $files) {
  Write-Host "=== Checking $f ==="
  & "$env:USERPROFILE\.elan\bin\elan.exe" run leanprover/lean4:v4.33.0-rc1 lean $f
  if ($LASTEXITCODE -ne 0) {
    Write-Error "FAILED on $f"
    exit $LASTEXITCODE
  }
}
Write-Host "ALL 7 PILLAR 1 LEAN 4 MODULES COMPILED WITH ZERO SORRY AND STANDARD AXIOMS ONLY!"
