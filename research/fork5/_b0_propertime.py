import numpy as np, io, sys
from scipy.integrate import quad
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
print("EST PEAK: 0.05 GB")
print("=" * 78)
print("Proper-time one-loop effective action in a constant magnetic field, SU(2)")
print("  spin-1 heat kernel (charge q=2):")
print("    K_glu(s) = (qB/2pi)(1/4pi s) [ (qBs)/sinh(qBs) ] (1 + 2 cosh(2 qBs))")
print("    K_gho(s) = (qB/2pi)(1/4pi s) [ (qBs)/sinh(qBs) ]")
print("  Gamma_1(B) = (1/2) int_eps^inf ds/s [ K_glu(s) - 2 K_gho(s) ]   (per unit 4-volume)")
print("=" * 78)
print()
print("  target: coefficient of B^2 ln B  is  b0 = 11/(24 pi^2) = %.10f"
      % (11.0 / (24 * np.pi ** 2)))
print()


def integrand(s, B, q=2.0):
    x = q * B * s
    if x < 1e-8:
        orb = 1.0 - x * x / 6.0
        spin = 3.0 + 4.0 * x * x
    else:
        orb = x / np.sinh(x)
        spin = 1.0 + 2.0 * np.cosh(2.0 * x)
    pref = (q * B / (2 * np.pi)) * (1.0 / (4 * np.pi * s))
    K_glu = pref * orb * spin
    K_gho = pref * orb
    return 0.5 * (K_glu - 2.0 * K_gho)


def gamma1(B, eps, smax):
    val, err = quad(lambda s: integrand(s, B) / s, eps, smax, limit=400)
    return val


print("  eps=1e-3, smax=50")
print("  %-10s %-22s %-22s" % ("B", "Gamma_1(B)", "Gamma_1/B^2"))
Bs = [0.25, 0.5, 1.0, 2.0, 4.0]
rows = []
for B in Bs:
    g = gamma1(B, 1e-3, 50.0)
    rows.append((B, g, g / B ** 2))
    print("  %-10.4f %-22.10e %-22.10e" % (B, g, g / B ** 2))
print()
B = np.array([r[0] for r in rows])
Y = np.array([r[2] for r in rows])
A = np.vstack([np.log(B), np.ones_like(B)]).T
coef, _, _, _ = np.linalg.lstsq(A, Y, rcond=None)
print("  fit  Gamma_1/B^2 = c * ln B + d :")
print("    c = %.10e        <-- compare b0 = %.10e" % (coef[0], 11.0 / (24 * np.pi ** 2)))
print("    d = %.10e" % coef[1])
print()
print("  WARNING: the UV cutoff eps=1e-3 is NOT removed; the coefficient c")
print("  includes cutoff-dependent pieces. Only the eps-independence of c")
print("  would certify the result.")
