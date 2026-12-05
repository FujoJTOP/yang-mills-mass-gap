# Build and verify all four volumes of the Clay Yang-Mills Constructive Monograph Suite
$ErrorActionPreference = "Stop"

$suiteRoot = Split-Path -Parent $MyInvocation.MyCommand.Path
$volumes = @(
    @{ Name = "Volume I (Master General-G)";       Dir = "ym4d_clay_general_g" },
    @{ Name = "Volume II (UV, BF, Banach, WallAB)"; Dir = "ym4d_vol2_uv_bkar_wall_ab" },
    @{ Name = "Volume III (Continuum, OS, GD, NT)"; Dir = "ym4d_su2_continuum" },
    @{ Name = "Volume IV (Lie, Acid, Lean4, Open)"; Dir = "ym4d_vol4_lie_acid_formal" }
)

$totalPages = 0
$allOk = $true
$summary = @()

foreach ($v in $volumes) {
    $dirPath = Join-Path $suiteRoot $v.Dir
    Write-Host "============================================================" -ForegroundColor Cyan
    Write-Host "Building $($v.Name) [$($v.Dir)]..." -ForegroundColor Cyan
    Push-Location $dirPath
    try {
        & pwsh -NoProfile -File .\build.ps1 | Out-Host
        $log = Get-Content "main.log" -Raw
        $undefRef  = ([regex]::Matches($log, 'Reference .* undefined')).Count
        $undefCite = ([regex]::Matches($log, 'Citation .* undefined')).Count
        $overfull  = ([regex]::Matches($log, 'Overfull \\hbox[^\r\n]*')).Count
        $pm = [regex]::Match($log, 'Output written on main\.pdf \((\d+) pages, (\d+) bytes\)')
        if (-not $pm.Success) {
            throw "PDF output line missing in $dirPath\main.log"
        }
        $pages = [int]$pm.Groups[1].Value
        $bytes = [int]$pm.Groups[2].Value
        $totalPages += $pages
        $ok = ($undefRef -eq 0) -and ($undefCite -eq 0) -and ($overfull -eq 0)
        if (-not $ok) { $allOk = $false }
        $summary += [PSCustomObject]@{
            Volume     = $v.Name
            Pages      = $pages
            Bytes      = $bytes
            UndefRef   = $undefRef
            UndefCite  = $undefCite
            Overfull   = $overfull
            Status     = if ($ok) { "PASS" } else { "CHECK" }
        }
    } finally {
        Pop-Location
    }
}

Write-Host ""
Write-Host "================ SUITE VERIFICATION SUMMARY ================" -ForegroundColor Green
$summary | Format-Table -AutoSize
Write-Host ("TOTAL FOUR-VOLUME MONOGRAPH PAGES: {0}" -f $totalPages) -ForegroundColor Green
if (-not $allOk) {
    Write-Error "One or more volumes had undefined references/citations or overfull hboxes!"
    exit 1
}
Write-Host "ALL FOUR VOLUMES PASSED WITH 0 ERRORS, 0 UNDEF REFS/CITES, 0 OVERFULL HBOXES!" -ForegroundColor Green
