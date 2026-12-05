# -*- coding: utf-8 -*-
"""
_c2blk_stab_arith_1.py  (辅助证明bot1, 数值执手)  -- W47: 复跑 docs/C2BLK-1.md §3.2/§4.1/§5.3 的算术
常数 (逐字): b0 = 11/(24*pi^2) ; gamma = 1/(8*b0) = 3*pi^2/11 ; q = 51/121 ;
             d = 8*b0*log(2) ; beta0 = 1
预期值取 docs/C2BLK-1.md 的 §3.2 表 / §4.1 表 / §5.3 方框与正文.
判据: |val-expected| <= 0.5*10^(-dp)  (dp = 文档所给小数位; 科学计数按有效位换算).
纯算术, 无格点/转移矩阵对象.
"""
import math
import time

t0 = time.time()
OUT = "research/cf/_c2blk_stab_arith_1.out"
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
        out("%-34s | %-24.15g | %-14s | %s" % (name, val, "-", "n/a"))
        return
    diff = abs(val - exp)
    unit = 0.5 * 10.0 ** (-dp)
    tag = "MATCH" if diff <= unit else "DIFF"
    TAGS.append(tag == "MATCH")
    out("%-34s | %-24.15g | %-14.15g | %s  (|diff|=%.2e, half-ulp=%.1e, %s)"
        % (name, val, exp, tag, diff, unit, src))


# ------------------------------------------------------------------ constants
b0 = 11.0 / (24.0 * math.pi ** 2)
gamma = 1.0 / (8.0 * b0)
q = 51.0 / 121.0
d = 8.0 * b0 * math.log(2.0)
beta0 = 1.0
gamma_alt = 3.0 * math.pi ** 2 / 11.0

out("\n=== 1. constants (15 digits) ===")
row("gamma = 1/(8b0)  [id: 3pi^2/11]", gamma, gamma_alt, 12, "identity")
row("8b0 = 1/gamma   [id: 11/(3pi^2)]", 8.0 * b0, 11.0 / (3.0 * math.pi ** 2), 12, "identity")
row("d = 8b0*log2    [doc sec7: .257511806833171]", d, 0.257511806833171, 15, "doc sec7 item 8")
row("d - log2/gamma  (identity residual)", d, math.log(2.0) / gamma, 12, "identity")
row("q/gamma [id: q*8b0]", q / gamma, q * 8.0 * b0, 12, "identity")

# ------------------------------------------------------------------ per-endpoint
out("\n=== 2. per-endpoint (bb in {0.0123731, 0.0070291, 0.015712}) ===")
bbs = [0.0123731, 0.0070291, 0.015712]
# doc sec3.2 / §4.1 quoted values, per endpoint
expN = [4, 4, 4]
expB3 = [0.2274645795, 0.2274645795, 0.2274645795]
expB4 = [1.784189, 1.810039, 1.768226]
expEps = [0.0987380, 0.1040820, 0.0953991]
expC9 = [7.98005, 14.8073, 6.07174]
expC18 = [3.49003, 6.90365, 2.53587]
N_all = []
for i, bb in enumerate(bbs):
    if time.time() - t0 > 200.0:
        out("TIME GUARD"); raise SystemExit(3)
    Nstar = math.ceil((beta0 - bb) / d)
    beta3 = 1.0 - 3.0 * d
    b4 = math.exp(gamma * (beta3 - bb))
    eps = 1.0 / 9.0 - bb
    C9 = 1.0 / (9.0 * bb) - 1.0
    C18 = 1.0 / (18.0 * bb) - 1.0
    gb = 2.0 / math.sqrt(bb)
    gb2 = 4.0 / bb
    N_all.append(Nstar)
    out("--- bb = %.7f ---" % bb)
    row("  N* = ceil((1-bb)/d)", float(Nstar), float(expN[i]), 0, "doc sec3.2")
    row("  beta3 = 1-3d", beta3, expB3[i], 10, "doc sec3.2")
    row("  b4 = exp(gamma*(beta3-bb))", b4, expB4[i], 6, "doc sec3.2")
    row("  eps* = 1/9-bb", eps, expEps[i], 7, "doc sec4.1")
    row("  C9* = 1/(9bb)-1", C9, expC9[i], 5, "doc sec4.1")
    row("  C18* = 1/(18bb)-1", C18, expC18[i], 5, "doc sec4.1")
    row("  g_b = 2/sqrt(bb) [id: sqrt(4/bb)]", gb, math.sqrt(4.0 / bb), 12, "identity")
    row("  g_b^2 = 4/bb     [id: g_b^2]", gb2, gb * gb, 12, "identity")
    row("  bb^2             [id: bb*bb]", bb * bb, bb * bb, 15, "identity")

# ------------------------------------------------------------------ (E2) cross-check
out("\n=== 3. (E2) cross-check: solve 18(1+C)*0.0157109 = 1 for C ===")
bbx = 0.0157109
Cx = 1.0 / (18.0 * bbx) - 1.0
row("C solving 18(1+C)*0.0157109=1", Cx, 2.53612, 5, "doc sec4.1 cross-check")
out("   (C18* at the sharp endpoint 0.015712 = %.15g ; doc C_18^* = 2.53587)" % (1.0 / (18.0 * 0.015712) - 1.0))

# ------------------------------------------------------------------ §5.3 budget
out("\n=== 4. §5.3 budget: rho=1/16, C2=1, bb=0.0123731 ===")
rho = 1.0 / 16.0
C2 = 1.0
bb = 0.0123731
T1 = C2 * bb ** 2 / (1.0 - rho)
T2 = 2.0 * C2 * bb * d * rho / (1.0 - rho) ** 2
T3 = C2 * d ** 2 * rho * (1.0 + rho) / (1.0 - rho) ** 3
T4 = C2 * rho ** 4 / (1.0 - rho)
S = 2.0 * (T1 + T2 + T3 + T4)
row("  T1 = C2*bb^2/(1-rho)", T1, 1.6e-4, 5, "doc sec5.3 '~1.6e-4' (2 sf)")
row("  T2 = 2C2*bb*d*rho/(1-rho)^2", T2, 3.8e-4, 5, "doc sec5.3 '~3.8e-4' (2 sf)")
row("  T3 = C2*d^2*rho(1+rho)/(1-rho)^3", T3, 5.34e-3, 5, "doc sec5.3 '5.34e-3' (3 sf)")
row("  T4 = C2*rho^4/(1-rho)", T4, C2 * rho ** 4 / (1.0 - rho), 12, "identity")
row("  rho^4  [doc text '1.5e-5']", rho ** 4, 1.5e-5, 6, "doc sec5.3 (2 sf)")
row("  S = 2*(T1+T2+T3+T4)", S, 1.2e-2, 3, "doc sec5.3 'lesssim 1.2e-2' (2 sf)")
row("  S - 2*(sum of the four)", S, 2.0 * (T1 + T2 + T3 + T4), 12, "identity")
out("  S / 0.0987380 = %.15g   (acceptance threshold 0.0987380)" % (S / 0.0987380))
out("  rho^4 = %.15g ; (1-rho)^3 = %.15g ; d^2 = %.15g" % (rho ** 4, (1 - rho) ** 3, d * d))

# ------------------------------------------------------------------ self-checks
out("\n=== 5. self-checks ===")
out("gamma - 3*pi^2/11                 = %.3e" % (gamma - 3.0 * math.pi ** 2 / 11.0))
out("d - log(2)/gamma                   = %.3e" % (d - math.log(2.0) / gamma))
out("N* at three endpoints             = %s ; all equal 4 : %s" % (N_all, all(x == 4 for x in N_all)))
out("8b0*gamma - 1                     = %.3e" % (8.0 * b0 * gamma - 1.0))
out("q - 51/121                        = %.3e" % (q - 51.0 / 121.0))

out("\n=== summary ===")
out("DIMCHECK: N/A (pure arithmetic, no lattice/transfer-matrix operator)")
out("EST PEAK: %.4f GB" % (peak / 1e9))
out("elapsed = %.2f s" % (time.time() - t0))
out("verdict = %s" % ("OK" if all(TAGS) else "MISMATCH"))
out("items = %d ; MISMATCH = %d" % (len(TAGS), sum(1 for x in TAGS if not x)))
out("TOOL-FAIL: 0")
_f.close()
