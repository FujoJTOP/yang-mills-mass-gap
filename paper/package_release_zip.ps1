# Package the complete Clay Yang-Mills Four-Volume Monograph Suite + 94-Module Lean 4 Stack + Interval CAP Certificates into a SHA-256 verified ZIP archive
$ErrorActionPreference = "Stop"

$repoRoot = Split-Path -Parent (Split-Path -Parent $MyInvocation.MyCommand.Path)
$releaseDir = Join-Path $repoRoot "release"
$stageDir = Join-Path $releaseDir "Clay_YangMills_FourVolume_Monograph_Suite_v2.0"
$zipPath = Join-Path $releaseDir "Clay_YangMills_FourVolume_Monograph_Suite_v2.0.zip"

if (Test-Path $stageDir) { Remove-Item -Recurse -Force $stageDir }
if (Test-Path $zipPath)  { Remove-Item -Force $zipPath }
New-Item -ItemType Directory -Force -Path $stageDir | Out-Null

# 1. Monographs (01_Monographs)
$mDir = Join-Path $stageDir "01_Monographs"
New-Item -ItemType Directory -Force -Path $mDir | Out-Null
Copy-Item (Join-Path $repoRoot "paper\ym4d_clay_general_g\main.pdf")        (Join-Path $mDir "Vol1_Clay_YM_GeneralG.pdf")
Copy-Item (Join-Path $repoRoot "paper\ym4d_vol2_uv_bkar_wall_ab\main.pdf")  (Join-Path $mDir "Vol2_UV_BF_Banach_WallAB.pdf")
Copy-Item (Join-Path $repoRoot "paper\ym4d_su2_continuum\main.pdf")         (Join-Path $mDir "Vol3_Continuum_OS_Nontriviality.pdf")
Copy-Item (Join-Path $repoRoot "paper\ym4d_vol4_lie_acid_formal\main.pdf")  (Join-Path $mDir "Vol4_Lie_Acid_Lean4_Frontiers.pdf")
if (Test-Path (Join-Path $repoRoot "paper\ym4d_su2_mass_gap\main.pdf")) {
    Copy-Item (Join-Path $repoRoot "paper\ym4d_su2_mass_gap\main.pdf")      (Join-Path $mDir "Companion_SU2_Overview.pdf")
}
Copy-Item (Join-Path $repoRoot "paper\CLAY_MONOGRAPH_SUITE_README.md")      (Join-Path $mDir "CLAY_MONOGRAPH_SUITE_README.md")
Copy-Item (Join-Path $repoRoot "paper\CMP_SUBMISSION_COVER_LETTER.txt")      (Join-Path $mDir "CMP_SUBMISSION_COVER_LETTER.txt")
Copy-Item (Join-Path $repoRoot "paper\build_all_volumes.ps1")               (Join-Path $mDir "build_all_volumes.ps1")

# 2. Clean LaTeX Sources (02_LaTeX_Sources)
$texRoot = Join-Path $stageDir "02_LaTeX_Sources"
foreach ($vol in @("ym4d_clay_general_g", "ym4d_vol2_uv_bkar_wall_ab", "ym4d_su2_continuum", "ym4d_vol4_lie_acid_formal")) {
    $srcV = Join-Path $repoRoot "paper\$vol"
    $dstV = Join-Path $texRoot $vol
    New-Item -ItemType Directory -Force -Path $dstV | Out-Null
    Get-ChildItem -Path $srcV -File | Where-Object { $_.Extension -in @('.tex', '.bib', '.ps1', '.cls', '.sty') } | ForEach-Object {
        Copy-Item $_.FullName (Join-Path $dstV $_.Name)
    }
    $secSrc = Join-Path $srcV "sections"
    if (Test-Path $secSrc) {
        $secDst = Join-Path $dstV "sections"
        New-Item -ItemType Directory -Force -Path $secDst | Out-Null
        Get-ChildItem -Path $secSrc -Filter "*.tex" | ForEach-Object {
            Copy-Item $_.FullName (Join-Path $secDst $_.Name)
        }
    }
    $figSrc = Join-Path $srcV "figures"
    if (Test-Path $figSrc) {
        Copy-Item -Recurse -Force $figSrc (Join-Path $dstV "figures")
    }
}

# 3. Complete 94-Module Active Lean 4 Proof Stack (03_Lean4_Formal_Proofs)
$leanRoot = Join-Path $stageDir "03_Lean4_Formal_Proofs"
New-Item -ItemType Directory -Force -Path $leanRoot | Out-Null
foreach ($sub in @("Pillar1", "C3B", "Pillar2")) {
    $srcS = Join-Path $repoRoot "lean\$sub"
    $dstS = Join-Path $leanRoot $sub
    New-Item -ItemType Directory -Force -Path $dstS | Out-Null
    Get-ChildItem -Path $srcS -Filter "*.lean" | ForEach-Object {
        Copy-Item $_.FullName (Join-Path $dstS $_.Name)
    }
}
foreach ($cfg in @("lakefile.lean", "lakefile.toml", "lean-toolchain", "lake-manifest.json", "check-c3b.ps1")) {
    $p = Join-Path $repoRoot "lean\$cfg"
    if (Test-Path $p) { Copy-Item $p (Join-Path $leanRoot $cfg) }
}

# 4. Verified-Interval CAP & Deterministic Zero-MC Certificates (04_Deterministic_and_Interval_Certificates)
$certRoot = Join-Path $stageDir "04_Deterministic_and_Interval_Certificates"
New-Item -ItemType Directory -Force -Path $certRoot | Out-Null
$certFiles = @(
    "research\c2attack\p2_r486_2bb_frontier_probe.py",
    "research\c2attack\p2_r486_tdec_exact_3d_knabe_audit.py",
    "research\c2attack\p2_r486_three_mechanisms_exact_test.py",
    "research\c2attack\p2_r486_exact_13link_b1_rigorous_cert.py",
    "research\c2attack\p2_r485_6color_markov_coarse_cert.py",
    "research\c2attack\p2_r484_referee_peierls_audit.py",
    "research\c2attack\p2_r484_test_6orient_march.py",
    "research\c2attack\p2_r482_verified_interval_cap_cert.py",
    "research\c2attack\r482_verified_interval_certificate.json",
    "research\c2attack\p2_r479_unconditional_obs12345_master_cert.py",
    "research\c2attack\p2_generalg_gaps123_cert.py",
    "research\c2attack\p2_interfaces_34_direct_verify.py",
    "research\c2attack\p2_interfaces_234_master_cert.py",
    "research\c2attack\p2_c2_clay_unified_master_cert.py",
    "tools\mem_guard.ps1"
)
foreach ($cf in $certFiles) {
    $full = Join-Path $repoRoot $cf
    if (Test-Path $full) {
        Copy-Item $full (Join-Path $certRoot (Split-Path -Leaf $full))
    }
}

# 5. Root Metadata
foreach ($mf in @("README.md", "CITATION.cff", "LICENSE")) {
    $full = Join-Path $repoRoot $mf
    if (Test-Path $full) { Copy-Item $full (Join-Path $stageDir $mf) }
}

# 6. Generate SHA256SUMS.txt covering every file in the release bundle
$allFiles = Get-ChildItem -Path $stageDir -Recurse -File | Sort-Object FullName
$hashLines = @()
foreach ($f in $allFiles) {
    $h = (Get-FileHash -Path $f.FullName -Algorithm SHA256).Hash.ToLowerInvariant()
    $rel = $f.FullName.Substring($stageDir.Length + 1) -replace '\\', '/'
    $hashLines += "$h  $rel"
}
Set-Content -Path (Join-Path $stageDir "SHA256SUMS.txt") -Value ($hashLines -join "`n") -Encoding UTF8

# 7. Compress to ZIP using System.IO.Compression for maximum reliability
Add-Type -AssemblyName System.IO.Compression.FileSystem
[System.IO.Compression.ZipFile]::CreateFromDirectory($stageDir, $zipPath, [System.IO.Compression.CompressionLevel]::Optimal, $true)

$zipInfo = Get-Item $zipPath
$zipSha = (Get-FileHash -Path $zipPath -Algorithm SHA256).Hash.ToLowerInvariant()
$leanCount = (Get-ChildItem -Path $leanRoot -Recurse -Filter "*.lean").Count
Write-Host "============================================================" -ForegroundColor Green
Write-Host "RELEASE ZIP CREATED : $($zipInfo.FullName)" -ForegroundColor Green
Write-Host ("ZIP SIZE            : {0:N0} bytes ({1:N2} MB)" -f $zipInfo.Length, ($zipInfo.Length / 1MB)) -ForegroundColor Green
Write-Host "FILES PACKAGED      : $($allFiles.Count + 1) (incl. SHA256SUMS.txt; Lean4=$leanCount modules)" -ForegroundColor Green
Write-Host "ZIP SHA-256         : $zipSha" -ForegroundColor Green
Write-Host "============================================================" -ForegroundColor Green
