$p = "D:\Dev\math\research\c2attack\c2attack47_smallbeta.py"
$s = Get-Content -Raw -Path $p
$s = $s -replace 'np\.conj\(np\.roll\(U\[mu\], -1, axis=nu\)\)','dag(np.roll(U[mu], -1, axis=nu))'
$s = $s -replace 'np\.conj\(U\[nu\]\)','dag(U[nu])'
$s = $s -replace 'np\.conj\(fB\)','dag(fB)'
$s = $s -replace 'def total_S','function_placeholder'
$s = $s -replace 'def haar','def dag(X):`n    return np.conj(np.swapaxes(X, -1, -2))`n`ndef haar'
$s = $s -replace 'function_placeholder','def total_S'
Set-Content -Path $p -Value $s -NoNewline
Select-String -Path $p -Pattern 'dag|conj' | ForEach-Object { $_.LineNumber.ToString() + ": " + $_.Line }
