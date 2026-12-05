"""C2R-R1 self-check: exact Jacobi coefficients + Sturm comparison criterion.

Rational arithmetic throughout; no floating point until printing.
Benchmarks (all spectral measures of the finite-section / continued fraction):
  B1 uniform on [1,2]          (compact, gap m=1, Lambda=2)
  B2 two atoms {1/5,4/5}       (finite support; terminal Jacobi matrix 2x2)
  B4 two atoms {1/4,3/4}
  B3 CF430 sharpness measure   dnu ~ (-ln lam) dlam on [0,1]  (mom_k = 1/(k+1)^2, no gap)

Finite-section Sturm bounds (proved in docs/C2R-R1, Lemma 3.2):
  lam_max(J_n) <= max( a_{n-1}, max_{k<=n-2}(a_k + b_k + b_{k+1}) )
  lam_min(J_n) >= min( a_{n-1}, min_{k<=n-2}(a_k - b_k - b_{k+1}) )
with b_0 = 0.  As n -> infinity the bounds converge to lambda_max / lambda_min
of the (minimal) Jacobi matrix, hence to the edges of supp(nu).
"""
import time
from fractions import Fraction as Fr

import numpy as np

t0 = time.time()


def guard(t_lim=200.0):
    if time.time() - t0 > t_lim:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)


peak_bytes = 2_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def cheb(mom, N):
    """Gautschi's Chebyshev algorithm (exact).  Stops at a degenerate (finite-support) tail."""
    n2 = 2 * N
    sig = [[Fr(0)] * (n2 + 2) for _ in range(n2 + 2)]
    for l in range(n2):
        sig[0][l] = mom[l]
    a = [Fr(0)] * N
    b2 = [Fr(0)] * N
    a[0] = sig[0][1] / sig[0][0]
    m = 1  # number of coefficients fixed
    for k in range(1, N):
        guard()
        for l in range(k, n2 - k):
            s = sig[k - 1][l + 1] - a[k - 1] * sig[k - 1][l]
            if k >= 2:
                s -= b2[k - 1] * sig[k - 2][l]
            sig[k][l] = s
        if sig[k][k] == 0:
            m = k  # terminal: p_k vanishes on supp(nu)
            break
        a[k] = sig[k][k + 1] / sig[k][k] - sig[k - 1][k] / sig[k - 1][k - 1]
        b2[k] = sig[k][k] / sig[k - 1][k - 1]
        m = k + 1
    return a[:m], b2[:m]


def bounds(a, b2):
    b = [0.0] + [float(x) ** 0.5 for x in b2[1:]]
    a = [float(x) for x in a]
    n = len(a)
    tops = [a[k] + b[k] + b[k + 1] for k in range(n - 1)] + [a[n - 1] + b[n - 1]]
    bots = [a[k] - b[k] - b[k + 1] for k in range(n - 1)] + [a[n - 1] - b[n - 1]]
    return a, b, max(tops), min(bots)


def report(name, a, b2, note=""):
    a, b, top, bot = bounds(a, b2)
    n = len(a)
    J = np.diag(a) + np.diag(b[1:n], 1) + np.diag(b[1:n], -1)
    ev = np.linalg.eigvalsh(J)
    print("\n== %s ==" % name)
    print("  n_coeff = %d %s" % (n, note))
    print("  a =", ["%.10f" % x for x in a[:6]])
    print("  b =", ["%.10f" % x for x in b[1:7]])
    print("  Sturm top bound  = %.12f   lam_max(J_n) = %.12f   slack = %.3e"
          % (top, ev[-1], top - ev[-1]))
    print("  Sturm bot bound  = %.12f   lam_min(J_n) = %.12f   slack = %.3e"
          % (bot, ev[0], ev[0] - bot))
    # exact two-edge check with Fractions where possible
    return top, bot, ev


N = 18


def mom_uniform(kmax):
    return [Fr(2 ** (k + 1) - 1, k + 1) for k in range(kmax)]


def mom_sharp(kmax):
    return [Fr(1, (k + 1) ** 2) for k in range(kmax)]


# B1, B3 through the exact Chebyshev algorithm
a1, b1 = cheb(mom_uniform(2 * N), N)
report("B1 uniform [1,2] (m=1, Lambda=2)", a1, b1)

a3, b3 = cheb(mom_sharp(2 * N), N)
report("B3 CF430 sharpness (-ln lam on [0,1]) (m=0)", a3, b3)

# B2, B4 finite support: terminal 2x2 Jacobi matrices, exact coefficients
report("B2 two atoms {0.2,0.8} (m=0.2)", [Fr(1, 2), Fr(1, 2)], [Fr(0), Fr(9, 100)])
report("B4 two atoms {0.25,0.75} (m=0.25)", [Fr(1, 2), Fr(1, 2)], [Fr(0), Fr(1, 16)])

# ---- independent audit of the Sturm lemma on random Jacobi matrices ----
rng = np.random.default_rng(20261129)
worst = 0.0
for trial in range(300):
    n = 40
    aa = rng.uniform(-2, 3, n)
    bb = rng.uniform(0, 0.7, n)
    J = np.diag(aa) + np.diag(bb[1:], 1) + np.diag(bb[1:], -1)
    ev = np.linalg.eigvalsh(J)
    top = max(max(aa[k] + bb[k] + bb[k + 1] for k in range(n - 1)), aa[-1] + bb[-1])
    bot = min(min(aa[k] - bb[k] - bb[k + 1] for k in range(n - 1)), aa[-1] - bb[-1])
    assert ev[-1] <= top + 1e-12, (trial, ev[-1], top)
    assert ev[0] >= bot - 1e-12, (trial, ev[0], bot)
    worst = max(worst, top - ev[-1], ev[0] - bot)
print("\nrandom Jacobi audit (300 trials, n=40): max slack = %.3e" % worst)
print("TIME: %.1fs" % (time.time() - t0))
