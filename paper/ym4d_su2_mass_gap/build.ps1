# Clean 3-pass pdflatex + bibtex build script for the 4D Pure SU(2) Yang-Mills Monograph
$ErrorActionPreference = "Stop"
Push-Location "d:\Dev\math\paper\ym4d_su2_mass_gap"
try {
    pdflatex --disable-installer -interaction=nonstopmode -halt-on-error main.tex
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    bibtex main
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    pdflatex --disable-installer -interaction=nonstopmode -halt-on-error main.tex
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    pdflatex --disable-installer -interaction=nonstopmode -halt-on-error main.tex
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    Write-Host "`nPDF BUILD SUCCEEDED: main.pdf"
    Get-Item main.pdf | Select-Object Name, Length, LastWriteTime
} finally {
    Pop-Location
}
