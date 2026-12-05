# -*- coding: utf-8 -*-
"""
_c2blk4_arith_1.py  (辅助证明bot1, 数值执手)  -- W54: 复跑 docs/C2BLK-4-WIDE-WINDOW.md §3.2/§4 的算术
输入: beta1 = 1e-4 ; Bmax = 1.2e-8 ; kappa = 9 (引理 A'), 12 (一步块化不放大)
定义: c(S_b) <= 9*12*beta = 108*beta ; 给 m_L>=c0/2 的窗 = 1/216
预期值取 docs/C2BLK-4-WIDE-WINDOW.md §3.2 表 / §4 / §7 表所给数; 判据 = 能否四舍五入到所给期望值.
纯算术, 无格点/转移矩阵对象.
"""
import math
import time

t0 = time.time()
OUT = "research/cf/_c2blk4_arith_1.out"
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
        out("%-40s | %-24.15g | %-14s | %s" % (name, val, "-", "n/a"))
        return
    diff = abs(val - exp)
    unit = 0.5 * 10.0 ** (-dp)
    tag = "MATCH" if diff <= unit else "DIFF"
    TAGS.append(tag == "MATCH")
    out("%-40s | %-24.15g | %-14.15g | %s  (|diff|=%.2e, half-ulp=%.1e, %s)"
        % (name, val, exp, tag, diff, unit, src))


beta1 = 1.0e-4
Bmax = 1.2e-8

out("\n=== 1. kappa*12 and the 1e-4 point ===")
row("9*12", 9.0 * 12.0, 108.0, 0, "doc sec3.1/sec7 '9*12=108'")
row("108*1e-4", 108.0 * beta1, 1.08e-2, 4, "doc sec7 '108e-4=1.08e-2'")
row("1 - 108*1e-4", 1.0 - 108.0 * beta1, 0.9892, 4, "doc sec3.2 (at beta=1e-4, 108beta=1.08e-2)")

out("\n=== 2. window endpoints ===")
row("1/108", 1.0 / 108.0, 9.259259e-3, 9, "doc sec3.2 '1/108=9.259259e-3'")
row("1/216", 1.0 / 216.0, 4.629630e-3, 9, "doc sec3.2 '1/216=4.629630e-3'")
row("108*(1/216)", 108.0 * (1.0 / 216.0), 0.5, 1, "doc sec3.2 '108beta<=1/2'")

out("\n=== 3. window ratio ===")
row("(1/108)/1e-4", (1.0 / 108.0) / beta1, 92.59, 2, "doc sec3.2 '92.59x'")

out("\n=== 4. absolute difference vs 108*1e-4 ===")
lhs3 = 1.0801404e-2
diff4 = abs(lhs3 - 108.0 * beta1)
row("|1.0801404e-2 - 108*1e-4|", diff4, 9.0 * 13.0 * Bmax, 15, "identity 9*13*Bmax")
row("  same, vs 1.4e-6 (2 sf)", diff4, 1.4e-6, 7, "doc/sec4 order 1.4e-6")

out("\n=== 5. re-run of C2BLK-3 sec3.1 ===")
lhs5 = 9.0 * (Bmax + (1.2e-3 + 12.0 * Bmax))
row("9*(Bmax+(1.2e-3+12Bmax))", lhs5, 1.0801404e-2, 9, "doc sec4 '1.0801404e-2'")
row("  1 - that (c0 coeff)", 1.0 - lhs5, 0.9891986, 7, "doc sec4 '0.9891986 c0'")

out("\n=== 6. beta endpoint for m_L >= c0/2 ===")
row("0.5/(9*12)", 0.5 / (9.0 * 12.0), 1.0 / 216.0, 15, "identity 1/216")

out("\n=== 7. self-checks ===")
out("108*(1/108) - 1        = %.3e" % (108.0 * (1.0 / 108.0) - 1.0))
out("1 - 108*(1/216) - 0.5  = %.3e" % (1.0 - 108.0 * (1.0 / 216.0) - 0.5))
out("108*(1/108)            = %.15g" % (108.0 * (1.0 / 108.0)))
out("1 - 108*(1/216)        = %.15g" % (1.0 - 108.0 * (1.0 / 216.0)))
out("108*1e-4 - 9*12*1e-4        = %.3e" % (108.0 * beta1 - 9.0 * 12.0 * beta1))
out("92.5925925925926*1e-4 - 1/108 = %.3e" % (((1.0 / 108.0) / beta1) * beta1 - 1.0 / 108.0))

out("\n=== summary ===")
out("DIMCHECK: N/A (pure arithmetic, no lattice/transfer-matrix operator)")
out("EST PEAK: %.4f GB" % (peak / 1e9))
out("elapsed = %.2f s" % (time.time() - t0))
out("verdict = %s" % ("OK" if all(TAGS) else "MISMATCH"))
out("items = %d ; MISMATCH = %d" % (len(TAGS), sum(1 for x in TAGS if not x)))
out("TOOL-FAIL: 0")
_f.close()
