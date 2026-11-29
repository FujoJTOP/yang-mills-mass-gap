import numpy as np, io, sys
from scipy.integrate import quad
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
print("EST PEAK: 0.05 GB")
print("=" * 78)
print("Self-dual background F12 = F34 = B, SU(2) : does the proper-time")
print("integral CONVERGE (unlike the magnetic case, FORK5-R10)?")
print("=" * 78)
print()
print("  adjoint charges q = +-2 in each plane")
print("  orbital: -D^2 eigenvalues = 4|q|B (n1 + n2 + 1)   [self-dual: both planes equal]")
print("  spin-1 : helicity shift 2 q B h ,  h = s1 + s2 ,  s_i in {-1,0,1}")
print("  ghost  : no spin shift")
print()


def trace_spin1(s, B, q=2.0):
    """tr exp(-s Q) per unit 4-volume, spin-1 in a self-dual background"""
    orb = 4.0 * abs(q) * B
    tot = 0.0
    n1 = np.arange(0, 60)
    n2 = np.arange(0, 60)
    N1, N2 = np.meshgrid(n1, n2, indexing='ij')
    base = orb * (N1 + N2 + 1)
    deg = (2.0 * abs(q) * B / (2 * np.pi)) ** 2
    for h in (-2, -1, 0, 1, 2):
        w = base + 2.0 * q * B * h
        if np.any(w <= 0):
            continue
        # multiplicity of h in {s1+s2}: h=-2:1, -1:2, 0:3, 1:2, 2:1
        mult = {2: 1, -2: 1}.get(h, {1: 2, -1: 2}.get(h, 3))
        tot += mult * np.sum(np.exp(-s * w))
    return deg * tot * (1.0 / (16 * np.pi ** 2))


def trace_ghost(s, B, q=2.0):
    orb = 4.0 * abs(q) * B
    n1 = np.arange(0, 60)
    n2 = np.arange(0, 60)
    N1, N2 = np.meshgrid(n1, n2, indexing='ij')
    w = orb * (N1 + N2 + 1)
    deg = (2.0 * abs(q) * B / (2 * np.pi)) ** 2
    return deg * np.sum(np.exp(-s * w)) * (1.0 / (16 * np.pi ** 2))


def integrand(s, B):
    return (0.5 * trace_spin1(s, B) - trace_ghost(s, B)) / s


print("  check: integrand at large s must DECAY (convergence)")
print("  %-8s %-6s %-18s %-18s" % ("B", "s", "integrand", "decaying?"))
for B in (0.5, 1.0):
    prev = None
    for s in (1.0, 2.0, 4.0, 8.0, 16.0, 32.0):
        v = integrand(s, B)
        flag = "" if prev is None else ("yes" if abs(v) < abs(prev) else "NO")
        print("  %-8.2f %-6.1f %-18.6e %-18s" % (B, s, v, flag))
        prev = v
    print()
print("  if the last column says 'yes' throughout, the integral converges.")
print("  the B^2 ln B coefficient of Gamma_1 would then be extractable.")
