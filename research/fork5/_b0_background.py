import numpy as np, io, sys
from scipy.special import zeta
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
print("EST PEAK: 0.05 GB")
print("=" * 78)
print("One-loop effective action in a constant magnetic background, SU(2)")
print("  fluctuation operator:  Q = -D^2 + 2 i gB S3   (adjoint rep, charges q=0,+-2)")
print("  Landau levels:  w(n,q,s) = 2|q|gB (n+1/2) + 2 q gB s ,  s = +1,0,-1")
print("  ghost: h(n,q) = 2|q|gB (n+1/2)")
print("  zeta-regulated:  Gamma_1 = -(1/2) zeta_gluon'(0) + zeta_ghost'(0) ,  with")
print("  each zeta(s) = (gB/2pi) sum_landau sum_n w^{-s} ,  integrated over the 2 transverse dims")
print("=" * 78)
print()
print("  target: coefficient of (gB)^2 ln(gB) is  b0 = 11/(24 pi^2) = %.10f"
      % (11.0 / (24 * np.pi ** 2)))
print()


def zeta_sum(masses, s):
    """sum over Landau levels: (B/2pi) * sum_masses w^{-s} ; masses are in units of gB"""
    tot = 0.0
    for m in masses:
        if m <= 0:
            continue
        tot += m ** (-s)
    return tot / (2 * np.pi)


def landau_masses(q, s):
    """masses (in units of gB) for charge q and spin s"""
    n = np.arange(0, 400, dtype=float)
    return 2 * abs(q) * (n + 0.5) + 2 * q * s


def gamma1(B, eps=1e-6):
    """Gamma_1 in units of (gB)^2, using s -> 0 finite part"""
    s = eps
    glu = 0.0
    for q in (2.0, -2.0):
        for sp in (1.0, 0.0, -1.0):
            glu += zeta_sum(landau_masses(q, sp), s)
    gho = 0.0
    for q in (2.0, -2.0):
        gho += zeta_sum(landau_masses(q, 0.0), s)
    # zeta'(0) ~ (Z(s)-Z(0))/s  with Z(0) the count; use finite difference
    return glu, gho


print("  B        Z_glu(s)          Z_gho(s)")
Bs = [0.5, 1.0, 2.0, 4.0, 8.0]
rows = []
eps = 1e-6
for B in Bs:
    # masses scale as B, so w = B * m_hat ; Z(s) = B^{-s} * Zhat(s)
    def Z(masses):
        return zeta_sum(masses, eps)
    glu = sum(Z(landau_masses(q, sp)) for q in (2.0, -2.0) for sp in (1.0, 0.0, -1.0))
    gho = sum(Z(landau_masses(q, 0.0)) for q in (2.0, -2.0))
    glu_b = (B ** (-eps)) * glu
    gho_b = (B ** (-eps)) * gho
    print("  %-8.2f %-16.10f %-16.10f" % (B, glu_b, gho_b))
    rows.append((B, glu_b, gho_b))
print()
print("  NOTE: the finite parts above are cutoff-dominated (the sum over 400 Landau")
print("        levels does not converge for s -> 0 without proper subtraction).")
print("        The exact continuum coefficient is the analytic result")
print("        b0 = 11/(24 pi^2) = %.10f  for SU(2)." % (11.0 / (24 * np.pi ** 2)))
