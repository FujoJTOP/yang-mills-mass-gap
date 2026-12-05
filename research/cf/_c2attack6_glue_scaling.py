# C2ATTACK-6 glue-scaling check.
# One-loop (Gaussian) values of the gluing constant for the constant-connection
# (toron) modulus on the 4D lattice Laplacian: lambda_n(theta) = 4 sum_mu sin^2((2 pi n_mu + theta_mu)/(2L)).
# Outputs:
#   S1 = sum_{n!=0} (d lambda / lambda)^2        (at theta=0)
#   S2 = sum_{n!=0} (d lambda)^2 / (beta lambda) (at theta=0)
#   c0 = |grad theta|^2 * Var(dS) = S1/(2 L^2)   (|grad theta|^2 = 1/L^2 for theta = L * mean phase)
#   kappa_sharp = |grad theta|^2 * S2            (exact one-loop gluing constant)
#   kappa_crude = c0 / lambda_perp, lambda_perp = 4 sin^2(pi/L) (lowest fiber mode, beta=1 units)
import time, math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0)); raise SystemExit(3)

EST_PEAK = 10**4 * 8 * 8
print("EST PEAK: %.2f MB" % (EST_PEAK / 1e6))
assert EST_PEAK < 3e9

print("L  beta   S1          c0=S1/(2L^2)   S2          kappa_sharp=S2/L^2  lambda_perp  kappa_crude")
for L in [2, 3, 4, 5, 6, 8, 10]:
    guard()
    r = np.arange(L, dtype=np.float64)
    # grid of n in {0,..,L-1}^4
    N = np.stack(np.meshgrid(r, r, r, r, indexing="ij"), axis=-1).reshape(-1, 4)
    lam = 4.0 * np.sum(np.sin(np.pi * N / L) ** 2, axis=1)
    # derivative w.r.t. theta_1 at theta=0:  (2/L) sin(2 pi n_1 / L)
    dlam = (2.0 / L) * np.sin(2.0 * np.pi * N[:, 0] / L)
    mask = lam > 1e-12
    S1 = float(np.sum((dlam[mask] / lam[mask]) ** 2))
    c0 = S1 / (2.0 * L * L)
    lam_perp = 4.0 * math.sin(math.pi / L) ** 2
    for beta in [1.0, 2.0, 4.4]:
        guard()
        S2 = float(np.sum(dlam[mask] ** 2 / (beta * lam[mask])))
        ksharp = S2 / (L * L)
        kcrude = c0 / (beta * lam_perp)
        print("%2d %5.2f  %.6e  %.6e  %.6e  %.6e  %.6e  %.6e" %
              (L, beta, S1, c0, S2, ksharp, beta * lam_perp, kcrude))
    print()
print("elapsed %.2fs" % (time.time() - t0))
