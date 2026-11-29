import numpy as np, io, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
print("EST PEAK: 0.05 GB")
print("=" * 78)
print("Self-dual background: extract the s^0 coefficient of the integrand")
print("  f(s) = (1/2) tr_glu(s) - tr_ghost(s) ;  Gamma_1 = int_eps^inf ds/s f(s)")
print("  ln(eps) coefficient = s^0 coefficient of f  ==>  B^2 ln B coefficient")
print("=" * 78)
print()
print("  target b0 = 11/(24 pi^2) = %.10f" % (11.0 / (24 * np.pi ** 2)))
print()


def f_s(s, B, q=2.0):
    n1 = np.arange(0, 80)
    n2 = np.arange(0, 80)
    N1, N2 = np.meshgrid(n1, n2, indexing='ij')
    orb = 4.0 * abs(q) * B
    base = orb * (N1 + N2 + 1)
    deg = (2.0 * abs(q) * B / (2 * np.pi)) ** 2 / (16 * np.pi ** 2)
    glu = 0.0
    for h, mult in ((-2, 1), (-1, 2), (0, 3), (1, 2), (2, 1)):
        w = base + 2.0 * q * B * h
        glu += mult * np.sum(np.exp(-s * w[np.isfinite(w)]))
    gho = np.sum(np.exp(-s * base))
    return deg * (0.5 * glu - gho)


print("  %-8s %-10s %-20s %-20s" % ("B", "s", "f(s)", "f(s)/B^2"))
rows = []
for B in (0.25, 0.5, 1.0):
    for s in (0.01, 0.02, 0.05, 0.1):
        v = f_s(s, B)
        rows.append((B, s, v, v / B ** 2))
        print("  %-8.3f %-10.3f %-20.10e %-20.10e" % (B, s, v, v / B ** 2))
    print()
print("  if f(s)/B^2 is B-independent, the s^0 coefficient is c*B^2 and the")
print("  B^2 ln B coefficient of Gamma_1 is that constant c.")
print()
print("  extrapolate s->0 :")
for B in (0.25, 0.5, 1.0):
    ss = np.array([0.01, 0.02, 0.05, 0.1])
    yy = np.array([f_s(s, B) / B ** 2 for s in ss])
    A = np.vstack([ss, np.ones_like(ss)]).T
    coef, _, _, _ = np.linalg.lstsq(A, yy, rcond=None)
    print("    B=%-6.3f  c(s->0) = %.10e   ratio to b0 = %.6f"
          % (B, coef[1], coef[1] / (11.0 / (24 * np.pi ** 2))))
