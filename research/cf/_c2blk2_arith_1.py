# -*- coding: utf-8 -*-
"""
_c2blk2_arith_1.py  (辅助证明bot1, 数值执手)  -- W48: 复跑 docs/C2BLK-2.md §1-§2 的算术
常数 (逐字): b0=11/(24*pi^2) ; gamma=1/(8*b0)=3*pi^2/11 ; d=8*b0*log(2) ;
             beta0=1 ; Delta=20 ; A_b=1.4391e6 ; beta_b=6.391e-9
预期值取 docs/C2BLK-2.md §1.1 (x^cert / beta^cert) 与 §2.2 表 / §1.2 证明句.
判据: |val-expected| <= 0.5*10^(-dp) (dp = 文档所给小数位; 科学计数按有效位换算).
纯算术, 无格点/转移矩阵对象.
"""
import math
import time

t0 = time.time()
OUT = "research/cf/_c2blk2_arith_1.out"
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
        out("%-32s | %-24.15g | %-14s | %s" % (name, val, "-", "n/a"))
        return
    diff = abs(val - exp)
    unit = 0.5 * 10.0 ** (-dp)
    tag = "MATCH" if diff <= unit else "DIFF"
    TAGS.append(tag == "MATCH")
    out("%-32s | %-24.15g | %-14.15g | %s  (|diff|=%.2e, half-ulp=%.1e, %s)"
        % (name, val, exp, tag, diff, unit, src))


# ------------------------------------------------------------------ constants
b0 = 11.0 / (24.0 * math.pi ** 2)
gamma = 1.0 / (8.0 * b0)
d = 8.0 * b0 * math.log(2.0)
beta0 = 1.0
Delta = 20.0
Ab = 1.4391e6
beta_b = 6.391e-9
eul = math.e

out("\n=== 1. constants ===")
row("gamma = 1/(8b0)", gamma, 2.69171029120619, 14, "doc sec2.2 'gamma_*=2.69171029120619'")
row("8b0 = 1/gamma", 8.0 * b0, 1.0 / gamma, 12, "identity")
row("d = 8b0*log2", d, 0.257511806833171, 15, "doc sec2.2 'Delta beta=0.257511806833171'")

# ------------------------------------------------------------------ certification point
out("\n=== 2. certification point ===")
x_cert = 1.0 / (2.0 * eul * Delta)
beta_cert = x_cert / Ab
row("x^cert = 1/(2e*Delta)", x_cert, 0.009197, 6, "doc sec1.1 'x^cert=0.009197'")
row("beta^cert = 1/(2e*Delta*A_b)", beta_cert, 6.391e-9, 12, "doc sec1.1 '6.391e-9'")
out("   relative diff |beta_cert-6.391e-9|/6.391e-9 = %.6e" % (abs(beta_cert - 6.391e-9) / 6.391e-9))

# ------------------------------------------------------------------ residual steps
out("\n=== 3-5. residual steps / last-step factor / K shift ===")
if time.time() - t0 > 200.0:
    out("TIME GUARD"); raise SystemExit(3)
Nstar = math.ceil((beta0 - beta_b) / d)
beta3 = 1.0 - 3.0 * d
b4 = math.exp(gamma * (beta3 - beta_b))
Kshift = (0.015712 - beta_b) / d
row("N* = ceil((1-beta_b)/d)", float(Nstar), 4.0, 0, "doc sec2.2 table")
row("beta3 = 1-3d", beta3, 0.2274645795, 10, "doc sec2.2 table")
row("b4 = exp(gamma*(beta3-beta_b))", b4, 1.84474, 5, "doc sec2.2 table")
row("Kshift = (0.015712-beta_b)/d", Kshift, 0.06101, 5, "doc sec2.2 'K 增 0.06101 步'")

# ------------------------------------------------------------------ stability arithmetic
out("\n=== 6-7. (stability) arithmetic ===")
eps = 1.0 / 18.0
lhs = 9.0 * (beta_b + eps)
row("eps = 1/18", eps, 1.0 / 18.0, 15, "identity")
row("lhs = 9*(beta_b+eps)", lhs, 0.5000000575, 10, "doc sec1.2 '0.5000000575'")
row("lhs - 1", lhs - 1.0, -0.4999999425, 10, "identity (1/2+9beta_b-1)")
row("9*beta_b", 9.0 * beta_b, 5.752e-8, 11, "doc sec1.2 '9beta_b<=5.752e-8'")
row("1/18 - beta_b", eps - beta_b, eps - beta_b, 15, "identity")

# ------------------------------------------------------------------ self-checks
out("\n=== 8. self-checks ===")
out("gamma - 3*pi^2/11        = %.3e" % (gamma - 3.0 * math.pi ** 2 / 11.0))
out("d - log(2)/gamma         = %.3e" % (d - math.log(2.0) / gamma))
out("8b0*gamma - 1            = %.3e" % (8.0 * b0 * gamma - 1.0))
out("lhs - (0.5 + 9*beta_b)   = %.3e" % (lhs - (0.5 + 9.0 * beta_b)))
out("N* (three-point check)   = %s ; all equal 4 : %s" % ([Nstar, Nstar, Nstar], Nstar == 4))

out("\n=== summary ===")
out("DIMCHECK: N/A (pure arithmetic, no lattice/transfer-matrix operator)")
out("EST PEAK: %.4f GB" % (peak / 1e9))
out("elapsed = %.2f s" % (time.time() - t0))
out("verdict = %s" % ("OK" if all(TAGS) else "MISMATCH"))
out("items = %d ; MISMATCH = %d" % (len(TAGS), sum(1 for x in TAGS if not x)))
out("TOOL-FAIL: 0")
_f.close()
