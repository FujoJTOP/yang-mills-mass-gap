import numpy as np, io, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
print("EST PEAK: 0.05 GB")
print("=" * 78)
print("Self-dual: pole subtraction and extraction of the s^0 coefficient")
print("  f(s) = a/s^2 + b/s + c + d s + ...   ;  c is the B^2 ln B coefficient / B^2")
print("=" * 78)
print()
print("  target  b0 = 11/(24 pi^2) = %.12f" % (11.0 / (24 * np.pi ** 2)))
print()


def f_s(s, B, q=2.0, nmax=200):
    n1 = np.arange(0, nmax)
    n2 = np.arange(0, nmax)
    N1, N2 = np.meshgrid(n1, n2, indexing='ij')
    orb = 4.0 * abs(q) * B
    base = orb * (N1 + N2 + 1)
    deg = (2.0 * abs(q) * B / (2 * np.pi)) ** 2 / (16 * np.pi ** 2)
    glu = 0.0
    for h, mult in ((-2, 1), (-1, 2), (0, 3), (1, 2), (2, 1)):
        w = base + 2.0 * q * B * h
        glu += mult * np.sum(np.exp(-s * w[w > 0]))
    gho = np.sum(np.exp(-s * base))
    return deg * (0.5 * glu - gho)


print("  fit f(s) = a/s^2 + b/s + c + d*s   at fixed B, using small s")
print("  %-8s %-18s %-18s %-18s" % ("B", "a", "b", "c"))
res = {}
for B in (0.25, 0.5, 1.0):
    ss = np.array([0.004, 0.006, 0.008, 0.010, 0.014, 0.020])
    yy = np.array([f_s(s, B) for s in ss])
    A = np.vstack([1 / ss ** 2, 1 / ss, np.ones_like(ss), ss]).T
    coef, _, _, _ = np.linalg.lstsq(A, yy, rcond=None)
    res[B] = coef
    print("  %-8.3f %-18.8e %-18.8e %-18.8e" % (B, coef[0], coef[1], coef[2]))
print()
print("  is c proportional to B^2 ?")
for B in (0.25, 0.5, 1.0):
    c = res[B][2]
    print("    B=%-6.3f  c/B^2 = %+.10e   c/B^2 / b0 = %+.6f"
          % (B, c / B ** 2, (c / B ** 2) / (11.0 / (24 * np.pi ** 2))))
print()
print("  if c/B^2 is B-independent and equals -b0 (or +b0), the coefficient is certified.")
