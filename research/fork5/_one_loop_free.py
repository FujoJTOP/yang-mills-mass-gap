import numpy as np, io, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
print("EST PEAK: 0.05 GB")
print("=" * 78)
print("One-loop free energy of the lattice gauge field on an L^4 torus")
print("  Gamma_1(L) = (1/2) * sum_{k != 0} ln( khat^2 )")
print("  khat_mu = 2 sin(pi n_mu / L),  n_mu = 0..L-1,  khat^2 = sum_mu khat_mu^2")
print("=" * 78)
print()
print("   target: coefficient of ln L  should be  2*b0 = 11/(12 pi^2) = %.10f"
      % (11.0 / (12 * np.pi ** 2)))
print()
print("  %-6s %-8s %-20s %-20s" % ("L", "V=L^4", "Gamma_1(L)", "Gamma_1 / V"))
rows = []
for L in (4, 6, 8, 10, 12, 16, 20):
    n = np.arange(L)
    k = 2.0 * np.sin(np.pi * n / L)
    k2 = (k[:, None, None, None] ** 2 + k[None, :, None, None] ** 2
          + k[None, None, :, None] ** 2 + k[None, None, None, :] ** 2)
    k2 = k2.reshape(-1)
    nz = k2[k2 > 1e-12]
    g = 0.5 * np.sum(np.log(nz))
    V = L ** 4
    rows.append((L, V, g, g / V))
    print("  %-6d %-8d %-20.10f %-20.10f" % (L, V, g, g / V))
print()
L = np.array([r[0] for r in rows], dtype=float)
G = np.array([r[3] for r in rows])
# fit Gamma/V = a + b*ln L + c/L^2
A = np.vstack([np.ones_like(L), np.log(L), 1.0 / L ** 2]).T
coef, res, rank, sv = np.linalg.lstsq(A, G, rcond=None)
print("  fit  Gamma/V = a + b ln L + c/L^2 :")
print("    a = %.10f" % coef[0])
print("    b = %.10f      <-- compare 2b0 = %.10f" % (coef[1], 11.0 / (12 * np.pi ** 2)))
print("    c = %.10f" % coef[2])
print()
print("  NOTE: this free-energy sum is NOT the full one-loop effective action;")
print("        it has no background field and no ghost subtraction of the")
print("        longitudinal sector. The fit above is reported as-is.")
