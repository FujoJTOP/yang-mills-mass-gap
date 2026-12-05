# c2attack25_scan.py -- WARNING: float64.  R_m ~ e^{-2 beta cos s}, so for beta >~ 20 the alternating series
# cancels catastrophically (beta=20 needs ~18 digits, beta=50 ~44, beta=100 ~87).  The beta=50/100 rows of this
# script (negative Q_m) are ARTIFACTS and are NOT to be used; the cancellation-safe recomputation is
# c2attack25_scan2.py (mpmath, dps=95).  beta <= 10 rows here are fine and agree with scan2.
# ---------------------------------------------------------------------------------------------------------
# c2attack25_scan.py -- wide-grid scan for C2ATTACK-25.
#  R_m(s) = sum_n (-1)^{n+1} n r_n^m sin(ns) / sum_n n r_n^m sin(ns),  r_n = I_n(beta)/I_1(beta) in (0,1]
#  Q_m(s) = R_m(s) e^{2 beta cos s};   (P) <=> Q_{b^2} >= 1
#  Checks: (E) Q_m monotone in m (m=1..40) on beta x s grid; (F) min Q_m for m=2,3,4,9,16,25,36;
#          (G) fallback: Q_inf = e^{2 beta cos s} vs 2 cos s.
# AGENTS.md 7.1 / 7.5.
import time
import numpy as np
from scipy.special import iv

t0 = time.time()
print("EST PEAK: 0.02 GB")


def guard(tag=""):
    if time.time() - t0 > 200:
        print("TIME GUARD %s at %.0fs" % (tag, time.time() - t0))
        raise SystemExit(3)


NMAX = 400
BETAS = [0.1, 0.3, 1.0, 2.3, 5.0, 10.0, 20.0, 50.0, 100.0]


def ratios(beta):
    n = np.arange(1, NMAX + 1)
    In = iv(n, beta)
    I1 = iv(1, beta)
    r = In / I1
    # force r[0]=1 exactly
    r[0] = 1.0
    return n, r


def R_of_m(n, r, m, s):
    w = n * np.power(r, m) * np.sin(n * s)
    N = np.sum(w * ((-1.0) ** (n + 1)))
    D = np.sum(w)
    return N / D


print("=== (E) Q_m monotone in m?  m=1..40, Q_inf = e^{2 beta cos s} ===")
worst = (1e9, None)
bad = 0; tot = 0
for beta in BETAS:
    n, r = ratios(beta)
    for k in range(0, 13):
        s = np.pi / 2 * k / 12
        if k == 0:
            s = 1e-9
        if k == 12:
            continue  # Q == 1 identically at s=pi/2 (trivial)
        prev = None; mind = 1e9; arg = None
        for m in range(1, 41):
            Q = R_of_m(n, r, m, s) * np.exp(2 * beta * np.cos(s))
            if prev is not None:
                d = Q - prev
                if d < mind:
                    mind = d; arg = m
            prev = Q
        tot += 1
        if mind < 0:
            bad += 1
            print("  beta=%-6s s=%-8s NON-MONOTONE: min step %.3e at m=%d" % (beta, round(s, 5), mind, arg))
        if mind < worst[0]:
            worst = (mind, (beta, round(s, 5), arg))
    guard("E")
print("  grid points: %d, non-monotone: %d;  worst step = %.3e at %s" % (tot, bad, worst[0], worst[1]))

print("\n=== (F) min over (beta,s) grid of Q_m  ((P) itself); s=pi/2 excluded (Q=1 exactly) ===")
for m in [2, 3, 4, 9, 16, 25, 36]:
    worst_q = None
    for beta in BETAS:
        n, r = ratios(beta)
        for k in range(0, 12):
            s = np.pi / 2 * k / 12
            if k == 0:
                s = 1e-9
            Q = R_of_m(n, r, m, s) * np.exp(2 * beta * np.cos(s))
            if worst_q is None or Q < worst_q[0]:
                worst_q = (Q, beta, s)
    print("  m=%-2d  min Q = %-14.8g at beta=%-6s s=%-8s  %s" % (
        m, worst_q[0], worst_q[1], round(worst_q[2], 6), "OK >=1" if worst_q[0] >= 1 else "*** <1 ***"))
    guard("F")

print("\n=== (G) fallback: Q_inf = e^{2 beta cos s} vs 2 cos s ===")
badf = 0
for beta in [0.1, 0.2, 0.3, 0.3466, 0.5, 1.0]:
    for k in [0, 3, 6, 9, 11]:
        s = np.pi / 2 * k / 12
        c = np.cos(s)
        lhs = np.exp(2 * beta * c); rhs = 2 * c
        if lhs <= rhs:
            badf += 1
            print("  beta=%-6s s=%-8s Q_inf=%-12.6g <= 2cos s=%-12.6g  (fallback WOULD work)" % (beta, round(s, 5), lhs, rhs))
print("  cases where Q_inf <= 2cos s: %d (threshold at s=0: e^{2 beta} <= 2 <=> beta <= ln2/2 = 0.34657)" % badf)
print("\ndone %.1fs" % (time.time() - t0))
