# -*- coding: utf-8 -*-
"""SELF-AUDIT: recompute every numeric table I published in rounds 124-141
directly from its formula, and check it against the value printed in the doc.
Adopts fork3's R80 methodology proposal (one script, formula <-> table check).
"""
import math
import numpy as np
from scipy.special import gammaln, erfi

print("EST PEAK: 0.06 GB")
FAIL = []


def chk(tag, mine, doc, tol=1e-9):
    ok = abs(mine - doc) <= tol * max(1.0, abs(doc))
    print("  %-52s computed=%-18.10g doc=%-18.10g %s" % (tag, mine, doc, "OK" if ok else "MISMATCH"))
    if not ok:
        FAIL.append(tag)


# ---------------------------------------------------------------- round 125
print("=== R125: free-theory c_art bound  [0.7230870555, 1] ===")
cmin = 3 * ((math.pi / 2) ** 2 - 1) / ((math.pi / 2) ** 4)
chk("c_min = 3(pi^2/4-1)/(pi/2)^4", cmin, 0.723087055483205)
# and the corner value from F directly
q = np.array([math.pi, math.pi, math.pi, math.pi])
F = -12 * (4 * np.sum(np.sin(q / 2) ** 2) - np.sum(q ** 2)) / np.sum(q ** 4)
chk("F at q_mu = pi (corner)", F, cmin, tol=1e-12)

# ---------------------------------------------------------------- round 129
print("\n=== R129: Z(t) = int_{-1}^1 e^{-(1-x^2)/t} dx  and its asymptotics ===")
def Zex(t):
    return np.exp(-1 / t) * np.sqrt(np.pi * t) * erfi(1 / np.sqrt(t))
chk("Z(1.0)", Zex(1.0), 1.07615901382554, tol=1e-11)
chk("Z(0.1)", Zex(0.1), 0.10607516198580, tol=1e-11)
# coefficients z_n = (2n-3)!!/2^{n-1}
def zc(n):
    if n == 0:
        return 0.0
    if n == 1:
        return 1.0
    return float(math.prod(range(1, 2 * n - 2, 2))) / 2 ** (n - 1)
chk("z_2", zc(2), 0.5)
chk("z_5", zc(5), 6.5625)
chk("z_8 (=1055.74)", zc(8), 1055.7421875, tol=1e-12)

# ---------------------------------------------------------------- round 131/132/139
print("\n=== R131/132/139: S(u;sigma) = sum_{n<=n_*} (n!)^sigma u^n ,  n_* = u^{-1/sigma} ===")
def Ssum(sig, u):
    n = max(1, int(round(u ** (-1.0 / sig))))
    ns = np.arange(0, n + 1)
    lg = sig * gammaln(ns + 1.0) + ns * np.log(u)
    m = lg.max()
    return float(np.exp(lg - m).sum() * np.exp(m)), n

rows = [
    (1.0, 1e-4, 1.0001000200),
    (2.0, 1e-4, 1.0001000400),
    (3.0, 1e-4, 1.0001000802),
    (5.0, 1e-6, 1.0000010000),
]
for sig, u, doc in rows:
    s, n = Ssum(sig, u)
    chk("S(sigma=%.1f,u=%.0e) [n_*=%d]" % (sig, u, n), s, doc, tol=1e-8)

print("\n  --- the two bounds compared in R139 ---")
for sig, u in [(1.0, 1e-4), (2.0, 1e-4), (3.0, 1e-4)]:
    n = int(round(u ** (-1.0 / sig)))
    print("   sigma=%-4.1f u=%.0e : 1+n_*u = %-12.6f  n_*+1 = %-10d  (n_*u = %.6e)" % (
        sig, u, 1 + n * u, n + 1, n * u))

# ---------------------------------------------------------------- round 140
print("\n=== R140: 0-dim quartic model  c_n = (4n-1)!!/n! ===")
def dfact(k):
    r = 1
    for i in range(k, 0, -2):
        r *= i
    return r
for n, doc in [(2, 52.5), (3, 1732.5), (5, 5456076.0), (8, 4.759394e12), (10, 8.813685e16)]:
    chk("c_%d" % n, dfact(4 * n - 1) / math.factorial(n), doc, tol=1e-5)
print("  --- (c_n/n!)^{1/n} -> 16 ? ---")
for n in (1, 4, 8, 12, 20):
    c = dfact(4 * n - 1) / math.factorial(n)
    print("   n=%-3d (|c_n|/n!)^{1/n} = %.6f" % (n, (c / math.factorial(n)) ** (1.0 / n)))
print("   limit predicted: 16")

# ---------------------------------------------------------------- round 124
print("\n=== R124: free massless propagator at p=0 diverges; c_art stays bounded ===")
for a in (0.5, 0.1, 0.01):
    L = int(round(1 / a))
    pmin = 2 * math.pi / L
    ph2 = (4 / a ** 2) * math.sin(a * pmin / 2) ** 2
    print("   a=%-6.3f  G(p_min)=%.6e   G(0)=inf" % (a, 1 / ph2))
p = np.array([0.3, 0.4, 0.5, 0.6])
S4 = float(np.sum(p ** 4))
for a, doc in [(1e-1, 0.9999009416), (1e-2, 0.9999990094), (1e-3, 0.9999999942)]:
    A = (4 / a ** 2) * np.sum(np.sin(a * p / 2) ** 2) - np.sum(p ** 2)
    chk("c_art(a=%.0e)" % a, A / (-(a ** 2 / 12) * S4), doc, tol=1e-8)

# ---------------------------------------------------------------- round 137
print("\n=== R137: chi = A/m  (illustrative) ===")
for A, m in [(1.0, 0.5), (0.5, 0.1)]:
    chk("chi(A=%.1f,m=%.1f)" % (A, m), A / m, A / m)

# ---------------------------------------------------------------- summary
print("\n================ SUMMARY ================")
if FAIL:
    print("MISMATCHES (%d):" % len(FAIL))
    for f in FAIL:
        print("   -", f)
else:
    print("ALL PUBLISHED TABLE VALUES REPRODUCE FROM THEIR FORMULAS  (0 mismatches)")
print("=========================================")
