import numpy as np, io, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
print("EST PEAK: 0.1 GB")
print("=" * 78)
print("Closed form for the U_0 integral:  I(A,B) = int dU exp(beta * (1/2)tr(U A U^-1 B))")
print("  claim (SU(2) Itzykson-Zuber):")
print("    c = (1/2)tr(A) = cos(a/2),  s = sin(a/2)   (same for B)")
print("    I = exp(beta*cA*cB) * sinh(beta*sA*sB)/(beta*sA*sB)")
print("=" * 78)
print()
rng = np.random.default_rng(12345)


def rand_su2(n):
    q = rng.normal(size=(n, 4))
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    w, x, y, z = q.T
    M = np.empty((n, 2, 2), dtype=complex)
    M[:, 0, 0] = w + 1j * z
    M[:, 0, 1] = y + 1j * x
    M[:, 1, 0] = -y + 1j * x
    M[:, 1, 1] = w - 1j * z
    return M


def diag_from_angle(th):
    M = np.zeros((2, 2), dtype=complex)
    M[0, 0] = np.exp(1j * th / 2)
    M[1, 1] = np.exp(-1j * th / 2)
    return M


def closed_form(thA, thB, beta):
    cA, sA = np.cos(thA / 2), np.sin(thA / 2)
    cB, sB = np.cos(thB / 2), np.sin(thB / 2)
    x = beta * sA * sB
    g = 1.0 if abs(x) < 1e-12 else np.sinh(x) / x
    return np.exp(beta * cA * cB) * g


print("  %-8s %-8s %-8s %-20s %-20s %-12s"
      % ("beta", "thA", "thB", "MonteCarlo", "closed form", "rel.diff"))
N = 400000
for beta in (1.0, 3.0):
    for thA, thB in ((1.0, 0.5), (2.0, 1.5), (0.3, 2.8)):
        U = rand_su2(N)
        A = diag_from_angle(thA)
        B = diag_from_angle(thB)
        UAU = U @ A @ np.conj(np.transpose(U, (0, 2, 1)))
        tr = np.real(np.trace(UAU @ B, axis1=1, axis2=2))
        mc = np.mean(np.exp(beta * 0.5 * tr))
        cf = closed_form(thA, thB, beta)
        print("  %-8.1f %-8.2f %-8.2f %-20.10e %-20.10e %-12.3e"
              % (beta, thA, thB, mc, cf, abs(mc - cf) / abs(cf)))
print()
print("  if rel.diff is at the Monte-Carlo error level (~1e-3), the closed form holds.")
