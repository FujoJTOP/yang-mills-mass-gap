# -*- coding: utf-8 -*-
# C2D: arithmetic for (E2)/(SC) from W26 counts (pure arithmetic, no arrays)
# counts c_n^(e) for n<=5 from research/cf/_csc_connected.py; n=6 exact [U], upper bound 19*T6/4.
import sys, time
sys.stdout.reconfigure(line_buffering=True)
T0 = time.time()
def guard():
    if time.time() - T0 > 50:
        print("TIME GUARD"); raise SystemExit(3)
print("EST PEAK: <1 MB (pure arithmetic)")
ce = {1: 6, 2: 105, 3: 2282, 4: 53928, 5: 1333620}
T6 = 7218768
c6ub = 19 * T6 / 4.0  # max links per 6-cluster <= 3*6+1=19; c_e = c_l/4
print("c_e(n<=5) =", [ce[n] for n in range(1, 6)])
print("T6 =", T6, " c6_upper =", c6ub)

def bisect(f, lo, hi, tol=1e-15):
    flo, fhi = f(lo), f(hi)
    if flo * fhi > 0:
        raise SystemExit("no sign change: %r %r" % (flo, fhi))
    for _ in range(200):
        mid = (lo + hi) / 2.0
        fm = f(mid)
        if abs(hi - lo) < tol:
            return mid
        if flo * fm <= 0:
            hi, fhi = mid, fm
        else:
            lo, flo = mid, fm
    return (lo + hi) / 2.0

def series(b, N, c6, start=1):
    s = 0.0
    for n in range(start, N + 1):
        c = ce[n] if n < 6 else c6
        s += c * b ** n
    return s

# (1) full series (n>=1) root of beta*C_SC = 1  <=> sum c_n b^n = 1
for N, c6, lab in [(5, 0.0, "n<=5"), (6, c6ub, "n<=6 c6=UB")]:
    b = bisect(lambda x: series(x, N, c6, 1) - 1.0, 1e-12, 0.5)
    print("full root %-12s beta=% .15f  1/beta=% .10f" % (lab, b, 1 / b))
    guard()

# (2) non-Wilson series (n>=2) root of beta*C_rel = 1 <=> sum_{n>=2} c_n b^n = 1
for N, c6, lab in [(5, 0.0, "n<=5"), (6, c6ub, "n<=6 c6=UB")]:
    b = bisect(lambda x: series(x, N, c6, 2) - 1.0, 1e-12, 0.5)
    print("rel  root %-12s beta=% .15f  1/beta=% .10f" % (lab, b, 1 / b))
    guard()

def Crel(b, N, c6):
    return series(b, N, c6, 2) / b

# (3) E2 fixed point 18(1+C_rel(b))*b = 1
for N, c6, lab in [(5, 0.0, "n<=5"), (6, c6ub, "n<=6 c6=UB")]:
    f = lambda x: 18.0 * (1.0 + Crel(x, N, c6)) * x - 1.0
    b = bisect(f, 1e-12, 0.5)
    print("E2  fixed %-12s beta_c=% .15f  1/beta=% .10f  C_rel=%.10f" % (lab, b, 1 / b, Crel(b, N, c6)))
    guard()

# (4) values at reference couplings
print("beta        C_rel(n<=6 UB)   18(1+C_rel)beta")
for bb in [1/36, 1/48, 1/60, 0.02, 1/72]:
    c = Crel(bb, 6, c6ub)
    print("% .10f  % .10f   % .10f" % (bb, c, 18 * (1 + c) * bb))
print("elapsed %.3fs" % (time.time() - T0))
