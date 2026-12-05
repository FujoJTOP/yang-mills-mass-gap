# -*- coding: utf-8 -*-
"""
_c2blk3_arith_1.py  (辅助证明bot1, 数值执手)  -- W52: 复跑 docs/C2BLK-3-ABSOLUTE.md §3/§4 的算术
输入 (逐字): beta1 = 1e-4 ; Bmax = 1.2e-8 (NTA-14 命题 2.3 在 beta=1e-4 的 B(beta)) ; c0 符号保留
定义: t12 = 12*beta1 ; eps = t12 + 12*Bmax ; lhs = 9*(Bmax+eps) ; cons = 1/2 - 9*Bmax - 9*eps
预期值取 docs/C2BLK-3-ABSOLUTE.md §3.1/§3.2/§4.1/§6 所给数; 判据 = 能否四舍五入到所给期望值.
纯算术, 无格点/转移矩阵对象.
"""
import math
import time

t0 = time.time()
OUT = "research/cf/_c2blk3_arith_1.out"
_f = open(OUT, "w", encoding="utf-8")


def out(s):
    print(s, flush=True)
    _f.write(s + "\n")


out("DIMCHECK: N/A (pure arithmetic, no lattice/transfer-matrix operator)")
peak = 1.0e5
out("EST PEAK: %.4f GB" % (peak / 1e9))
assert peak < 3e9, "PEAK TOO LARGE"

TAGS = []


def row(name, val, exp, dp, src):
    if exp is None:
        out("%-30s | %-24.15g | %-14s | %s" % (name, val, "-", "n/a"))
        return
    diff = abs(val - exp)
    unit = 0.5 * 10.0 ** (-dp)
    tag = "MATCH" if diff <= unit else "DIFF"
    TAGS.append(tag == "MATCH")
    out("%-30s | %-24.15g | %-14.15g | %s  (|diff|=%.2e, half-ulp=%.1e, %s)"
        % (name, val, exp, tag, diff, unit, src))


beta1 = 1.0e-4
Bmax = 1.2e-8
c0 = 1.0  # 符号保留, 数值取 1

out("\n=== 1-4. window / margin arithmetic ===")
t12 = 12.0 * beta1
row("t12 = 12*beta1", t12, 1.2e-3, 4, "doc sec6 table '12e-4=1.2e-3'")
eps = t12 + 12.0 * Bmax
row("eps = t12 + 12*Bmax", eps, t12 + 12.0 * Bmax, 15, "identity")
row("Bmax + eps  [id: t12+13*Bmax]", Bmax + eps, t12 + 13.0 * Bmax, 15, "identity (doc sec3.1 uses 13*Bmax)")
lhs = 9.0 * (Bmax + eps)
row("lhs = 9*(Bmax+eps)", lhs, 1.0801404e-2, 9, "doc sec3.1 / sec6 table")
margin1 = 1.0 - lhs
row("margin1 = 1 - lhs", margin1, 0.9891986, 7, "doc sec6 table '1-1.0801404e-2'")
cons = 0.5 - 9.0 * Bmax - 9.0 * eps
row("cons = 1/2 - 9Bmax - 9eps", cons, 0.489199, 6, "doc sec4.1 '0.489199 c0'")

out("\n=== 5-6. sufficient couplings ===")
beta_suff = 1.0 / 108.0
row("beta_suff = 1/108", beta_suff, 9.2593e-3, 7, "doc sec6 table '1/108=9.2593e-3'")
beta_suff2 = (1.0 - 117.0 * Bmax) / 108.0
row("beta_suff2 = (1-117Bmax)/108", beta_suff2, beta_suff - 117.0 * Bmax / 108.0, 15, "identity")
sq = math.sqrt(1.0 / (9.0 * 1.0))
row("sqrt(1/(9*C)) , C=1", sq, 1.0 / 3.0, 15, "identity")

out("\n=== extra (doc-quoted) ===")
row("1/lhs (doc sec3.2 '余量 approx 92.6x')", 1.0 / lhs, 92.6, 1, "doc sec3.2")
row("m_L lower coeff = margin1", margin1, 0.989199, 6, "doc sec4.1 '0.989199 c0'")

out("\n=== 7. self-checks ===")
Bchk = 1.2e-8 * (1.0e-4 / 1.0e-4) ** 5
out("B(1e-4) = 1.2e-8*(1e-4/1e-4)^5 = %.15g ; residual vs 1.2e-8 = %.3e" % (Bchk, abs(Bchk - 1.2e-8)))
out("lhs < 1  : %s   (lhs = %.15g)" % (lhs < 1.0, lhs))
out("margin1 > 0 : %s   (margin1 = %.15g)" % (margin1 > 0.0, margin1))
out("eps - (12*beta1+12*Bmax) = %.3e" % (eps - (12.0 * beta1 + 12.0 * Bmax)))
out("cons - (0.5 - 9*(Bmax+eps)) = %.3e" % (cons - (0.5 - 9.0 * (Bmax + eps))))
out("lhs - 9*(13*Bmax + t12) = %.3e" % (lhs - 9.0 * (13.0 * Bmax + t12)))

out("\n=== summary ===")
out("DIMCHECK: N/A (pure arithmetic, no lattice/transfer-matrix operator)")
out("EST PEAK: %.4f GB" % (peak / 1e9))
out("elapsed = %.2f s" % (time.time() - t0))
out("verdict = %s" % ("OK" if all(TAGS) else "MISMATCH"))
out("items = %d ; MISMATCH = %d" % (len(TAGS), sum(1 for x in TAGS if not x)))
out("TOOL-FAIL: 0")
_f.close()
