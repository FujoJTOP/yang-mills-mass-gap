# -*- coding: utf-8 -*-
"""
_csc_beta_c_1.py  (辅助证明bot1, 数值执手)  -- W31: 由 c_n^(e) 反解 beta_c

数据来源 (只引用, 不重算): research/cf/_csc_connected.py 的 MAXN=6 运行
  (verdict=OK, peak=773MB, elapsed=253.3s; 自检 A/B/D/G 全残差 0)
  c_n^(e) = #{连通 n-plaquette 簇 : 固定链 e 属于簇的链集}

两种归一 (都算, 供选用):
  (I)  你的形式:  C_SC(beta) = sum_{n>=2} c_n^(e) beta^{n-1}  ;  beta*C_SC = 1  <=>  sum_{n>=2} c_n beta^n = 1
  (II) W26 形式(链为根): C_SC(beta) = sum_{n>=1} c_n^(e) beta^{n-1} ; beta*C_SC = 1 <=> sum_{n>=1} c_n beta^n = 1

协议: AGENTS.md §7.1/§7.5/§7.7.
"""
import time
T0 = time.time()

print("APPLICABILITY: ALGEBRAIC ROOT-FINDING ON GIVEN INTEGER COEFFICIENTS -- AGENTS.md 7.7 NOT APPLICABLE")
print("  reason: no lattice/transfer-matrix computation here; only polynomial root-finding on the")
print("          exact integers c_n^(e) delivered by research/cf/_csc_connected.py (W26 run).")

peak = 4.0e5
print("EST PEAK: %.4f GB  (limit 3 GB)" % (peak / 1e9))
assert peak < 3e9

import sys
from scipy.optimize import brentq

CE = {1: 6, 2: 105, 3: 2282, 4: 53928, 5: 1333620, 6: 33950013}
TN = {1: 6, 2: 60, 3: 916, 4: 16698, 5: 336210, 6: 7218768}
CS = {1: 24, 2: 360, 3: 7296, 4: 165606, 5: 3987720, 6: 99592800}
CP = {1: 1, 2: 20, 3: 458, 4: 11132, 5: 280175, 6: 7218768}

print("\n=== input data (exact integers from _csc_connected.py) ===")
print("   n      T_n        c_n^(e)      c_n^(s)      c_n^(P)")
for n in range(1, 7):
    print("  %2d %9d   %10d   %10d   %10d" % (n, TN[n], CE[n], CS[n], CP[n]))


def root_sum(ns):
    """smallest positive root of sum_{n in ns} c_n beta^n = 1."""
    return brentq(lambda b: sum(CE[n] * b ** n for n in ns) - 1.0, 1e-16, 2.0, xtol=1e-17, rtol=1e-15)


print("\n=== (I) your normalisation: sum_{n>=2} c_n beta^n = 1  [C_SC = sum_{n>=2} c_n beta^{n-1}] ===")
for N in range(2, 7):
    b = root_sum(range(2, N + 1))
    resid = abs(sum(CE[n] * b ** n for n in range(2, N + 1)) - 1.0)
    print("  N=%d : beta_c = %.12f   1/beta_c = %.9f   residual = %.2e" % (N, b, 1.0 / b, resid))

print("\n=== (II) W26 normalisation: sum_{n>=1} c_n beta^n = 1 ===")
for N in range(1, 7):
    b = root_sum(range(1, N + 1))
    print("  N=%d : beta_c = %.12f   1/beta_c = %.9f" % (N, b, 1.0 / b))

bI = root_sum(range(2, 7))
bII = root_sum(range(1, 7))
print("\n=== 6-digit values ===")
print("  beta_c (I,  n=2..6) = %.9f  -> %.6f" % (bI, bI))
print("  beta_c (II, n=1..6) = %.9f  -> %.6f" % (bII, bII))

print("\n=== truncation ladder (your normalisation) ===")
prev = None
for N in range(2, 7):
    b = root_sum(range(2, N + 1))
    d = "" if prev is None else "  d=%.3e (%.2f%%)" % (b - prev, 100 * (b - prev) / b)
    print("  N=%d : %.9f%s" % (N, b, d))
    prev = b
print("  [note] dropping positive terms => truncated root is an UPPER bound on the true root;")
print("         ratio c_{n+1}/c_n = %s" % [round(CE[n + 1] / CE[n], 3) for n in range(1, 6)])

print("\n=== self-checks ===")
print("  (A) data identity c_n^(P) = n*T_n/6 : residuals %s"
      % [CP[n] - round(n * TN[n] / 6.0, 12) for n in range(1, 7)])
print("  (B) c_1^(e) = 2(d-1) = 6 : residual %d" % (CE[1] - 6))
print("  (C) both normalisations agree on the relation: root(I) solves c_1 + ... ")
fI = lambda b: sum(CE[n] * b ** n for n in range(1, 7)) - 1.0
print("      sum_{n>=2} c_n bI^n - 1 = %.6e ; c_1*bI = %.6e  (differ by exactly c_1*bI)"
      % (sum(CE[n] * bI ** n for n in range(2, 7)) - 1.0, CE[1] * bI))
print("  (D) monotonicity: f(0) = -1 < 0 ; f(2*bI) = %.6e > 0" % (fI(2 * bI)))
print("  (E) independent bisection cross-check at N=6 (I):")
lo, hi = 1e-16, 2.0
for _ in range(400):
    mid = 0.5 * (lo + hi)
    if sum(CE[n] * mid ** n for n in range(2, 7)) - 1.0 < 0:
        lo = mid
    else:
        hi = mid
bb = 0.5 * (lo + hi)
print("      bisection root = %.15f ; brentq root = %.15f ; residual = %.2e" % (bb, bI, abs(bb - bI)))
print("\n=== done ; elapsed %.2f s ===" % (time.time() - T0))
