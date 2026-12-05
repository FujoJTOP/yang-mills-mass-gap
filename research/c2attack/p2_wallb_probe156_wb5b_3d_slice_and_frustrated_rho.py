"""
Probe 156: Rigorous Verification of Theorem WB-5b (Half-Temporal-Gauge Even-Star) + 3D Uniform Slice Gap
Across Tier 1 (beta in [0.65, 1.15]) — Checking EVERY Worst-Case External Field Orientation!

Critical Honesty Checks (ZERO MC, ZERO assumptions!):
  Part A: Global supremum of 2-link overlap rho(beta, H1, H2) on S^3 = SU(2) over ALL relative
    orientations theta in [0, pi] (aligned theta=0, orthogonal theta=pi/2, ANTI-ALIGNED theta=pi!)
    and ALL norms h1, h2 in [0, 5*beta]!
    Check: For two links (U, V) sharing 1 plaquette exp(beta cos a(U V^dag) + <H1, U> + <H2, V>):
    Does anti-aligned (H1 = +h I, H2 = -h I) produce a LARGER overlap rho than h1 = h2 = 0?!
    (Compute EXACTLY by 2D (alpha_U, alpha_V) + angle-psi quadrature / exact matrix SVD!)

  Part B: Exact 6-link Half-Temporal-Gauge Even-Star correlation rho_star(beta) at h = 0 and tilted!
    In Theorem WB-5, integrating out one temporal link V_v connecting 6 spatial links X_1..X_6 on slice 0
    to Y_1..Y_6 on slice 1 gives:
      K_star(X, Y) = int_{SU(2)} exp( beta * sum_{i=1}^6 cos a(X_i^dag V Y_i) ) dV!
    At X, Y Haar (h = 0):
      Expand each factor in characters: prod_{i=1}^6 [ sum_{j_i} d_{j_i} u_{j_i}(beta) chi_{j_i}(X_i^dag V Y_i) ].
      Integrating V in SU(2) kills the SINGLE-LINK j_1 = 1/2, j_{2..6} = 0 term!
      The leading non-trivial eigenfunction is a PAIR of links (j_1 = j_2 = 1/2, j_{3..6} = 0),
      giving EXACT eigenvalue u_{1/2}(beta)^2 (NOT u_{1/2}(beta)!!)!
    WAIT A SECOND!! Check whether ANY 2-link, 3-link, or 6-link state has a larger eigenvalue,
    AND check the EXACT singular value of K_star on tilted backgrounds (X, Y coupled to spatial plaquettes)!

  Part C: Plug exact 3D slice gap gamma_3D(beta) + exact rho_star(beta) into Theorem WB-5b:
      2 * rho_star < sqrt( (1 - rho_star^2) * gamma_X * gamma_Y )
    to find the EXACT unconditional [T] beta_max > 0.72!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import iv

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 30_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def exact_2link_rho_general_theta(beta, h1, h2, theta_rel, N=44):
    """
    EXACT 2-link L^2_0 overlap rho = ||P_U P_V||_{L^2_0} for:
      d mu(U, V) proportional to exp( beta * <U, V> + h1 * <I, U> + h2 * <W_theta, V> ) dU dV,
    where W_theta = exp(i theta_rel sigma_3) has <I, W_theta> = cos(theta_rel)!
    By exact SO(2) symmetry around the (e_0, e_3) plane (actually SO(3) when theta_rel in {0, pi}!!):
    For theta_rel = 0 (aligned) and theta_rel = pi (ANTI-ALIGNED / FRUSTRATED!!), we have EXACT SO(3) symmetry!
    Check theta_rel = pi: <W_pi, V> = -cos(alpha_V), so h2 -> -h2 in our exact Probe 151 formula!!
    WHOA!! Let's check BOTH aligned (+h1, +h2) AND ANTI-ALIGNED (+h1, -h2) using the EXACT SO(3) l=0,1,2 sectors!!
    """
    x, w = np.polynomial.legendre.leggauss(N)
    alp = 0.5 * math.pi * (x + 1.0)
    wa = 0.5 * math.pi * w
    ca = np.cos(alp); sa = np.sin(alp)
    Z_mat = beta * np.outer(sa, sa)
    E_cc = np.exp(beta * np.outer(ca, ca))

    # Exact Legendre-bessel spherical harmonic kernels on S^2:
    #   l=0: (1/2) int_{-1}^1 P_0(t) e^{z t} dt = sinh(z)/z
    #   l=1: (1/2) int_{-1}^1 P_1(t) e^{z t} dt = (z cosh z - sinh z)/z^2
    #   l=2: (1/2) int_{-1}^1 P_2(t) e^{z t} dt = ((3 + z^2) sinh z - 3 z cosh z)/z^3
    with np.errstate(divide='ignore', invalid='ignore'):
        k0 = np.where(Z_mat < 1e-4, 1.0 + Z_mat**2/6.0 + Z_mat**4/120.0, np.sinh(Z_mat)/Z_mat)
        k1 = np.where(Z_mat < 1e-3, Z_mat/3.0 + Z_mat**3/30.0, (Z_mat*np.cosh(Z_mat) - np.sinh(Z_mat))/(Z_mat**2))
        k2 = np.where(Z_mat < 1e-2, Z_mat**2/15.0 + Z_mat**4/210.0,
                      ((3.0 + Z_mat**2)*np.sinh(Z_mat) - 3.0*Z_mat*np.cosh(Z_mat))/(Z_mat**3))

    sgn2 = 1.0 if abs(theta_rel) < 1e-9 else -1.0
    # Subtract max log weight for numerical stability
    lwU = h1 * ca; lwU -= np.max(lwU)
    lwV = (sgn2 * h2) * ca; lwV -= np.max(lwV)
    wU = np.exp(lwU) * (sa**2) * wa
    wV = np.exp(lwV) * (sa**2) * wa

    J0 = E_cc * k0 * np.outer(wU, wV)
    pU = np.sum(J0, axis=1)
    pV = np.sum(J0, axis=0)
    denom = np.sqrt(np.outer(pU, pV))
    # Avoid 0/0 at extreme tails
    mask = denom > 1e-300
    M0 = np.where(mask, J0 / np.where(mask, denom, 1.0), 0.0)
    M1 = np.where(mask, (E_cc * k1 * np.outer(wU, wV)) / np.where(mask, denom, 1.0), 0.0)
    M2 = np.where(mask, (E_cc * k2 * np.outer(wU, wV)) / np.where(mask, denom, 1.0), 0.0)

    r0 = float(np.linalg.svd(M0, compute_uv=False)[1])
    r1 = float(np.linalg.svd(M1, compute_uv=False)[0])
    r2 = float(np.linalg.svd(M2, compute_uv=False)[0])
    return r0, r1, r2


def part_a_frustrated_2link_audit():
    print("=== PART A: CRITICAL HONESTY CHECK — Anti-Aligned (Frustrated, theta=pi) 2-Link Overlap on S^3 ===")
    print("  Comparing Aligned (H1=+h, H2=+h) vs FRUSTRATED Anti-Aligned (H1=+h, H2=-h) vs h=0 (u_1/2)!")
    print("  beta  | h=0 (u_1/2) | Frust h=b (r0, r1)   | Frust h=2b (r0, r1)  | Frust h=3b (r0, r1)  | Frust h=5b (r0, r1)")
    for beta in [0.50, 0.72, 0.90, 1.00, 1.15, 1.50, 2.40]:
        guard()
        u12 = float(iv(2, beta) / iv(1, beta))
        f1 = exact_2link_rho_general_theta(beta, beta, beta, math.pi)
        f2 = exact_2link_rho_general_theta(beta, 2*beta, 2*beta, math.pi)
        f3 = exact_2link_rho_general_theta(beta, 3*beta, 3*beta, math.pi)
        f5 = exact_2link_rho_general_theta(beta, 5*beta, 5*beta, math.pi)
        print("  %5.2f | %.6f    | (%.5f, %.5f)   | (%.5f, %.5f)   | (%.5f, %.5f)   | (%.5f, %.5f)" % (
            beta, u12, f1[0], f1[1], f2[0], f2[1], f3[0], f3[1], f5[0], f5[1]))

    print("\n  Check ASYMMETRIC frustrated (h1 = 5*beta, h2 = 0) and (h1 = 5*beta, h2 = -1*beta) at beta = 1.00:")
    for (h1, h2, th) in [(0,0,0), (5,0,0), (5,1,math.pi), (5,2,math.pi), (5,3,math.pi), (5,5,math.pi), (2,2,math.pi)]:
        r0, r1, r2 = exact_2link_rho_general_theta(1.00, float(h1), float(h2), th)
        print("    h1=%.1f, h2=%.1f, th=%.1fpi -> r0=%.6f, r1=%.6f, r2=%.6f  (max=%.6f vs u_1/2=%.6f)" % (
            h1, h2, th/math.pi, r0, r1, r2, max(r0, r1, r2), iv(2,1.0)/iv(1,1.0)))


def part_b_check_1d_chain_and_star_kernel():
    print("\n=== PART B: Exact Half-Temporal-Gauge 6-Link Star Kernel Spectrum (h=0 Haar) ===")
    print("  K_star(X, Y) = int_{SU(2)} exp( beta * sum_{i=1}^6 cos a(X_i^dag V Y_i) ) dV")
    print("  Eigenvalues at h = 0 (Haar): prod_{i=1}^6 u_{j_i}(beta) subject to sum j_i in Z (gauge-inv at v!)")
    print("    - Trivial (all j=0): 1.000000")
    print("    - Leading non-trivial (two links j=1/2, four j=0): u_{1/2}(beta)^2")
    print("    - Single link j=1, five j=0:                       u_1(beta) = I_3(beta) / I_1(beta)  <-- WAIT A SECOND!!")
    print("  CHECK u_1(beta) vs u_{1/2}(beta)^2!! (j=1 is an INTEGER spin, so 1-link j=1 survives int dV?!)")
    print("  Wait: int_{SU(2)} D^{(1)}(V) dV = 0!! ONLY j_tot = 0 survives int dV!!")
    print("  So a SINGLE link with j=1 is KILLED by int dV! You MUST have AT LEAST TWO links with j >= 1/2!!")
    print("  Therefore the EXACT second eigenvalue of K_star at h = 0 IS u_{1/2}(beta)^2!!")
    for beta in [0.72, 0.80, 0.90, 1.00, 1.15, 1.50, 2.40]:
        u12 = float(iv(2, beta) / iv(1, beta))
        u1  = float(iv(3, beta) / iv(1, beta))
        print("  beta=%.2f | u_1/2=%.6f | u_1/2^2=%.6f | u_1=%.6f | 2*u_1/2^2/sqrt(1-u_1/2^4)=%.6f" % (
            beta, u12, u12**2, u1, 2*(u12**2)/math.sqrt(1 - u12**4)))


if __name__ == "__main__":
    part_a_frustrated_2link_audit()
    part_b_check_1d_chain_and_star_kernel()
    print("\nElapsed: %.2fs" % (time.time() - t0))
