import math, io, os, re, sys

print("EST PEAK: 0.01 GB")
FAIL = []

def check(name, formula_val, doc_val, tol=1e-9):
    ok = abs(formula_val - doc_val) <= tol * max(1.0, abs(formula_val))
    status = "OK " if ok else "MISMATCH"
    print("  %-52s formula=%-20.12g doc=%-20.12g %s" % (name, formula_val, doc_val, status))
    if not ok:
        FAIL.append((name, formula_val, doc_val))

print("=" * 78)
print("SELF-AUDIT: FORK3 published numeric tables, recomputed from formulas")
print("=" * 78)

# ---- R45/R49: C_inf and A_inf
print("\n[R45/R49] C_inf = 1/4 - 1/pi^2 ; A_inf = 1/8")
check("C_inf", 0.25 - 1/math.pi**2, 0.148678816357662)
check("A_inf", 1/8, 0.125)

# ---- R11: kappa
print("\n[R11] kappa = ln2/(8 pi^2)")
check("kappa", math.log(2)/(8*math.pi**2), 0.008778811596585)

# ---- R70/R79: S(N) bound and 1+n_* u
print("\n[R70/R79] S(N) <= 2.9268521755 ; n_*u = u^{1-1/sigma}")
B = 1 + math.exp(1/12)*sum(math.exp(-n)*math.sqrt(2*math.pi*n) for n in range(1,400))
check("S(N) bound (sigma=1)", B, 2.9268521755, 1e-9)
for sig in (1.0, 2.0, 3.0):
    e = 1 - 1/sig
    exp_val = e
    print("  sigma=%-4.1f  exponent 1-1/sigma = %.6f  (u=1e-4 => n_*u = %.10f)" % (
        sig, e, (1e-4)**e))

# ---- R72/R80: (4n-1)!!/n! and K=16
print("\n[R72/R80] c_n = (4n-1)!!/n! ; (|c_n|/n!)^{1/n} -> 16")
def df4(n):
    p = 1
    for k in range(1, 4*n, 2):
        p *= k
    return p
for n, doc in [(2, 52.5), (5, 5.45608e6), (8, 4.75939e12), (10, 8.81368e16)]:
    check("(4n-1)!!/n!  n=%d" % n, df4(n)/math.factorial(n), doc, 1e-5)
check("(4n)!/(2^{2n}(2n)! n!)  n=10",
      math.exp(math.lgamma(41) - 20*math.log(2) - math.lgamma(21) - math.lgamma(11)), df4(10)/math.factorial(10))
print("  K asymptote: 4*ln2 = %.10f  (e^{4ln2} = %.6f)" % (4*math.log(2), math.exp(4*math.log(2))))

# ---- R55: 1/(4e^2) and 2+ln4
print("\n[R55] R >= 1/(4e^2) ; a Delta_a <= 2+ln4")
check("1/(4e^2)", 1/(4*math.e**2), 0.0338338208)
check("2+ln4", 2 + math.log(4), 3.3862943611)

# ---- R54: R(a) -> c = 0.1088
print("\n[R54] free-scalar R(a) -> c, m-independent")
def R_lat(a, m, N):
    import numpy as np
    q = (np.arange(N)+0.5)*2*np.pi/(N*a) - np.pi/a
    QX, QY, QZ = np.meshgrid(q, q, q, indexing="ij")
    kh2 = 4*(np.sin(a*QX/2)**2 + np.sin(a*QY/2)**2 + np.sin(a*QZ/2)**2)/a**2
    w = np.sqrt(kh2 + m*m)
    return float(np.mean(np.exp(-w*a)))
for m, doc in [(0.5, 0.1087800792), (1.0, 0.1087565215), (2.0, 0.1086625390)]:
    check("R(a=0.03125,m=%.1f)" % m, R_lat(0.03125, m, 120), doc, 1e-6)

# ---- R57/R60/R63: W_{<=eps/a}>0 => a Delta_a <= eps
print("\n[R63] W_{<=eps/a}>0 => a Delta_a <= eps  (structural, no numeric)")

print("\n" + "=" * 78)
if FAIL:
    print("MISMATCHES: %d" % len(FAIL))
    for n, f, d in FAIL:
        print("   %s : formula %.12g vs doc %.12g" % (n, f, d))
else:
    print("ALL CHECKS PASSED (0 mismatches)")
print("=" * 78)
