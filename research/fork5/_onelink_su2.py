import numpy as np, io, sys
from scipy.integrate import quad
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
print("EST PEAK: 0.02 GB")
print("=" * 78)
print("SU(2) one-link kernel in the j <= 1/2 truncation  (building block of the")
print("exact-K construction on spatial (2,2,1), 6287 gauge-invariant states)")
print("=" * 78)
print()
print("  class function k(g) = exp(beta * c(g)),  c = (1/2) tr g = cos(theta/2)")
print("  Peter-Weyl:  <jmn|k|j'm'n'> = lambda_j delta_jj' delta_mm' delta_nn'")
print("  lambda_j = (1/d_j) int k(g) chi_j(g) dg ,  d_j = 2j+1")
print("  chi_j(theta) = sin((2j+1)theta/2)/sin(theta/2)")
print("  Haar:  int f dg = (2/pi) int_0^pi f(theta) sin^2(theta/2) dtheta")
print()


def chi(j, th):
    s = np.sin(th / 2)
    if abs(s) < 1e-14:
        return 2 * j + 1
    return np.sin((2 * j + 1) * th / 2) / s


def lam(j, beta):
    d = 2 * j + 1

    def f(th):
        s = np.sin(th / 2)
        return np.exp(beta * np.cos(th / 2)) * chi(j, th) * s * s

    val, _ = quad(f, 0, np.pi, limit=400)
    return (2.0 / np.pi) * val / d


print("  %-8s %-20s %-20s %-18s %-18s"
      % ("beta", "lambda_0", "lambda_1/2", "ratio", "1-ratio"))
for beta in (1.0, 2.0, 4.0, 8.0, 16.0):
    l0 = lam(0.0, beta)
    lh = lam(0.5, beta)
    r = lh / l0
    print("  %-8.1f %-20.10e %-20.10e %-18.10f %-18.10e"
          % (beta, l0, lh, r, 1 - r))
print()
print("  R198 [T]:  m_{1/2} = -ln(lambda_1/2 / lambda_0) = 3/(2 beta) + O(1/beta^2)")
print("  %-8s %-20s %-20s" % ("beta", "beta*m", "3/2"))
for beta in (8.0, 16.0, 32.0):
    l0 = lam(0.0, beta)
    lh = lam(0.5, beta)
    m = -np.log(lh / l0)
    print("  %-8.1f %-20.10f %-20.10f" % (beta, beta * m, 1.5))
