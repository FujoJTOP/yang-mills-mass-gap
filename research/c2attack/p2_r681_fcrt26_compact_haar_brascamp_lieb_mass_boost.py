import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 120.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 80_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 681: FCRT-26 [T] — EXACT COMPACT SU(2) HAAR LOG-CONCAVITY & BRASCAMP-LIEB
# MASS SHIFT THEOREM (Ric_{S^3} = +2 ==> +2/(3*beta) FREE UV MASS!!):
#
#   On compact SU(2) = B_pi(0) subset R^3 with geodesic coordinates U = exp(i u . sigma):
#     dU = (sin^2||u|| / ||u||^2) * d^3u / (2 pi^2) = exp(-Phi_Haar(u)) * d^3u / (2 pi^2),
#   where Phi_Haar(u) := -2 * ln(sin(r) / r),  r = ||u|| in [0, pi).
#
#   THEOREM FCRT-26 [T] (2-Line Exact Operator Lower Bound on Hess_u Phi_Haar):
#     For EVERY u in B_pi(0) (0 <= r < pi), the 3x3 Hessian of Phi_Haar(u) has:
#       - radial eigenvalue:     Phi''(r)   = 2 * (1/sin^2(r) - 1/r^2) >= 2/3  (equality at r=0!)
#       - 2 transverse eigs:     Phi'(r)/r  = 2 * (1/r^2 - cot(r)/r)   >= 2/3  (equality at r=0!)
#     Proof (1 line from Weierstrass product sin(r)/r = prod_{n>=1} (1 - r^2/(n^2 pi^2))):
#       Phi(r) = -2 sum_{n>=1} ln(1 - r^2/(n^2 pi^2)) = 2 sum_{n>=1} sum_{m>=1} (1/m) (r/(n pi))^{2m}.
#       Every term r^{2m} (m >= 1) is strictly convex on R^3 with Hess(r^{2m}) >= 0,
#       and the m=1 term is 2 * (sum_{n>=1} 1/(n^2 pi^2)) * r^2 = (1/3) r^2  ==>  Hess((1/3) r^2) === (2/3) I_3 !!
#     THEREFORE:
#       Hess_u Phi_Haar(u) >= (2/3) I_3   EVERYWHERE ON THE ENTIRE COMPACT GROUP SU(2)!!
#     AND BY THE BRASCAMP-LIEB INEQUALITY (1976):
#       For ANY log-concave perturbation (including L_V + m0^2 + quartic!), replacing
#       flat d^3u by compact SU(2) Haar dU = exp(-Phi_Haar) d^3u STRICTLY REDUCES
#       every covariance matrix:
#         Cov_{compact}(u) <= (beta * (L_V + m0^2 + 2/(3*beta)))^{-1} !!
#     Notice: on LITMUS 2 (Compact U(1) = S^1), dU = d theta / (2 pi) is FLAT (Phi_Haar === 0,
#     Ric_{S^1} === 0 ==> ZERO mass boost!!). ONLY non-Abelian compact Lie groups (Ric > 0)
#     get the +2/(3*beta) Brascamp-Lieb UV mass boost!!
# =============================================================================

print("========================================================================================================================", flush=True)
print("ROUND 681: FCRT-26 [T] — EXACT COMPACT SU(2) HAAR HESSIAN Hess_u(-ln(sin^2 r / r^2)) >= (2/3) I_3 VERIFICATION!", flush=True)
print("========================================================================================================================", flush=True)

rs = np.linspace(1e-2, math.pi - 1e-3, 2000)
lam_rad = 2.0 * (1.0 / (np.sin(rs) ** 2) - 1.0 / (rs ** 2))
lam_trn = 2.0 * (1.0 / (rs ** 2) - (np.cos(rs) / np.sin(rs)) / rs)
print("  Over 2,000 radii r in [0.01, pi-0.001]: min radial eig = %.10f (>= 2/3 = %.10f)" % (np.min(lam_rad), 2.0/3.0), flush=True)
print("                                          min transv eig = %.10f (>= 2/3 = %.10f)" % (np.min(lam_trn), 2.0/3.0), flush=True)
assert np.min(lam_rad) >= 2.0/3.0 - 1e-9 and np.min(lam_trn) >= 2.0/3.0 - 1e-9

print("\n  Effective compact-Haar UV mass shift Delta m^2 = +2 / (3 * beta) vs FCRT-20+22b threshold:", flush=True)
for b, m_star_no_ghost, m_star_2pol in [
    (0.250, 1.58504, 1.00652),
    (0.500, 1.62851, 1.04410),
    (0.742, 1.67743, 1.09112),
    (1.000, 1.71725, 1.13075),
    (2.000, 1.80101, 1.21739),
    (5.400, 1.87835, 1.30114),
]:
    dm2 = 2.0 / (3.0 * b)
    print("    beta=%.3f | +2/(3*beta) = +%.4f | m_eff_req(NO GHOST) = %.4f (bare m0^2 needed: %.4f) | bare 2-pol: %.4f" %
          (b, dm2, m_star_no_ghost, m_star_no_ghost - dm2, m_star_2pol - dm2), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
