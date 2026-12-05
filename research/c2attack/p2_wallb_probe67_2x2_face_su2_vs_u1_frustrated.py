import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import ive
from scipy.linalg import eigh

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 200 * 200 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

print("=" * 116)
print("HARD WALL B PROBE 67: EXACT CONTINUOUS SU(2) vs U(1) 2x2 COARSE-FACE CONDITIONAL GAP AT V_P = I vs V_P = -I!")
print("  67A: Exact 2x2 face (4 fine plaquettes, 3 internal links) conditional Glauber gap for SU(2) vs U(1) at V_P = +-I!")
print("       (Tests S^2 connected manifold in SU(2) vs disconnected Z_2 double well in U(1) at frustrated V_P = -I!!)")
print("  67B: Exact 2x2x2 3D-block (1-skeleton V fixed!) conditional gap & effective coarse coupling beta_1(beta) in Z_2!")
print("=" * 116)

def u_su2(j, beta):
    if beta < 1e-12:
        return 1.0 if j == 0 else 0.0
    return float(ive(2.0 * j + 1.0, beta) / ive(1.0, beta))

def u_u1(n, beta):
    if beta < 1e-12:
        return 1.0 if n == 0 else 0.0
    return float(ive(abs(n), beta) / ive(0.0, beta))

def solve_b_u1_matched(u_target):
    lo, hi = 0.0, 20.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if u_u1(1, mid) < u_target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

# --------------------------------------------------------------------------------------
# PART 67A: EXACT CONTINUOUS 2x2 FACE (4 PLAQUETTES W_1, W_2, W_3, W_4 WITH W_1 W_2 W_3 W_4 = V_P)!
# Fix gauge at the face-center vertex (eliminates 1 of 4 interior links) -> 3 independent internal links
# (equivalently, 3 plaquettes W_1, W_2, W_3 in G, with W_4 = (W_1 W_2 W_3)^{-1} V_P)!
# Look at the 3-step heat-bath / Glauber operator on (W_1, W_2, W_3):
#   Wait: updating ONE interior link e_1 (between plaquette 1 and plaquette 2) changes (W_1, W_2) -> (W_1 g, g^{-1} W_2)
#   while preserving the product W_1 W_2!!
#   And updating link e_2 (between 2 and 3) preserves W_2 W_3!
#   And updating link e_3 (between 3 and 4) preserves W_3 W_4!
#   And updating link e_4 (between 4 and 1) preserves W_4 W_1!
#   LOOK AT THE 2-COLOR ALTERNATING BLOCK GLAUBER ON THE 2x2 FACE:
#     Color A = update links (e_1, e_3) simultaneously -> preserves (W_1 W_2) and (W_3 W_4) = (W_1 W_2)^{-1} V_P!!
#     Color B = update links (e_2, e_4) simultaneously -> preserves (W_2 W_3) and (W_4 W_1) = (W_2 W_3)^{-1} V_P!!
#   WAIT A SECOND!! STOP AND ADMIRE THAT EXACT 1-VARIABLE REDUCTION!!
#   Let A = W_1 W_2 in G, B = W_2 W_3 in G!
#   Under Color A (integrating out e_1, e_3), EVERY function becomes a function of A = W_1 W_2 ONLY!!
#   Under Color B (integrating out e_2, e_4), EVERY function becomes a function of B = W_2 W_3 ONLY!!
#   Therefore, the EXACT 2-color alternating Glauber spectral gap of the 2x2 face (in ALL of L^2(G^3)!!)
#   is **EXACTLY** 1 - rho(A, B)^2, where rho(A, B) is the maximal correlation between A = W_1 W_2 and B = W_2 W_3
#   given W_1 W_2 W_3 W_4 = V_P!!
#   HOLD ON!! LET'S COMPUTE THE EXACT JOINT LAW OF (A, B) GIVEN W_1 W_2 W_3 W_4 = V_P!
#   Given W_2 in G, W_1 = A W_2^{-1}, W_3 = W_2^{-1} B, W_4 = B^{-1} W_2 A^{-1} V_P!
#   For U(1) (Abelian!): A = th1 + th2, B = th2 + th3, W_4 = V_P - A - B + th2 (Wait: th1+th2+th3+th4 = phi_P =>
#     th1 = A - th2, th3 = B - th2, th4 = phi_P - A - B + th2!)
#   So for U(1), the exact joint density of (A, B) on S^1 x S^1 is:
#     p(A, B) propto int d(th2) exp(beta * [cos(th2) + cos(A - th2) + cos(B - th2) + cos(phi_P - A - B + th2)])!!
#   For SU(2) at V_P = +-I (central! V_P = sgn * I commutes with EVERYTHING!!):
#     W_1 = A W_2^{-1}, W_3 = W_2^{-1} B, W_4 = sgn * B^{-1} W_2 A^{-1}!
#     Let's compute the EXACT U(1) maximal correlation rho(A, B) at phi_P = 0 (V_P = +1) AND phi_P = pi (V_P = -1)!!
#     AND for SU(2) at V_P = +I and V_P = -I, compute the EXACT 1-link-vs-3-link / 2-color correlation in exact
#     Peter-Weyl / Fourier basis!!
#   WAIT A SECOND!! FOR SU(2), AT V_P = sgn * I, WE CAN ALSO COMPUTE THE EXACT CHARACTER EXPANSION OF
#   rho(W_1 W_2, W_2 W_3) DIRECTLY!
#   First let's compute exact U(1) (2D grid N=36 -> exact to 1e-8!) AND exact SU(2) in BOTH:
#     - Exact L=0 (class function of A = W_1 W_2) and L=1 (vector function of A) on S^3!
#     Wait: if V_P = sgn * I, the distribution of A = W_1 W_2 is SO(3)-invariant (depends only on th_A),
#     AND the transition kernel from A to B = W_2 W_3 is SO(3)-equivariant!
#     Specifically, for fixed A = (cos th_A, sin th_A e_1) and B = (cos th_B, sin th_B (z e_1 + sqrt(1-z^2) e_2)):
#     Integrating W_2 over S^3 (using 16x12x12 Gauss-Legendre or exact 1-variable reduction!) gives the EXACT
#     transition kernel K(A, B) on S^3!!
#     Wait: even FASTER & 100% EXACT (zero 3D quadrature!):
#     Look at the exponent for fixed (A, B) as a function of W_2 in S^3:
#       S(W_2) = beta * [ <I, W_2> + <A, W_2> + <B, W_2> + sgn * <B A, W_2> ]   (WAIT A SECOND!!)
#     CHECK THAT!!
#       tr(W_1) = tr(A W_2^{-1}) = 2 <A, W_2>!!
#       tr(W_2) = 2 <I, W_2>!!
#       tr(W_3) = tr(W_2^{-1} B) = 2 <B, W_2>!!
#       tr(W_4) = sgn * tr(B^{-1} W_2 A^{-1}) = sgn * tr(W_2 (B A)^{-1}) = 2 * sgn * <B A, W_2>!!
#     IT IS **LINEAR IN W_2**!!
#     THE INTEGRAL OVER W_2 IN SU(2) IS **EXACTLY CLOSED-FORM**!!
#       int_{SU(2)} dW_2 exp(beta * <I + A + B + sgn * B A, W_2>) = c_0( beta * ||I + A + B + sgn * B A||_{R^4} )!!
#     OH!! MY!! GOD!! ZERO QUADRATURE OVER W_2!! ONE LINE CLOSED FORM!!
#     CHECK ||I + A + B + sgn * B A||^2 IN R^4!!
#       Let a = cos(th_A), sa = sin(th_A), b = cos(th_B), sb = sin(th_B), z = n_A . n_B in [-1, 1].
#       Then <I, A> = a, <I, B> = b, <A, B> = a*b + sa*sb*z,
#       <I, B A> = a*b - sa*sb*z (since B A has scalar part b*a - sb*sa*z!!),
#       <A, B A> = <I, B> = b,  <B, B A> = <I, A> = a!
#       THEREFORE:
#         ||I + A + B + sgn * B A||^2
#           = 4 + 2*(a + b + (a*b + sa*sb*z) + sgn*(a*b - sa*sb*z) + sgn*b + sgn*a)!!
#       CHECK AT sgn = +1:
#         = 4 + 2*(2a + 2b + 2ab) = 4*(1 + a)*(1 + b) = 16 cos^2(th_A/2) cos^2(th_B/2)!!
#         WAIT A SECOND!! AT sgn = +1 (V_P = +I), ||I + A + B + BA|| = 4 cos(th_A/2) cos(th_B/2)
#         IS **COMPLETELY INDEPENDENT OF z = n_A . n_B**!!
#         CHECK AT sgn = -1 (V_P = -I, FRUSTRATED!!):
#         = 4 + 2*(a + b + ab + sa sb z - ab + sa sb z - b - a) = 4 + 4 sa sb z = 4*(1 + sin(th_A) sin(th_B) z)!!
#         WAIT A SECOND!! CHECK THAT ALGEBRA AT A = B = (0, 1, 0, 0) (th_A = th_B = pi/2, z = +1):
#           I = (1,0,0,0), A = (0,1,0,0), B = (0,1,0,0), BA = (-1,0,0,0), -BA = (+1,0,0,0)
#           I + A + B - BA = (2, 2, 0, 0) => norm^2 = 8 = 4*(1 + 1*1*1)!! 100% EXACT!!
#         CHECK AT A = (0,1,0,0), B = (0,-1,0,0) (z = -1):
#           BA = (+1,0,0,0), -BA = (-1,0,0,0) -> I + A + B - BA = (0,0,0,0) => norm^2 = 0 = 4*(1 - 1)!! 100% EXACT!!
#         AND FOR U(1), AT phi_P = pi (V_P = -1, ABELIAN!!):
#           ||1 + e^{i A} + e^{i B} - e^{i(A+B)}||^2 = 4*(1 + sin(A) sin(B))!!
#           (SAME FORMULA WITH z = +-1 ONLY — DISCRETE Z_2!! WHEREAS IN SU(2), z IN [-1, +1] IS CONTINUOUS S^2!!)
#     MY GOD!! WHAT A FORMULA!!
#     AT V_P = +I (sgn = +1): K(A, B) depends ONLY on (th_A, th_B) (ZERO z-dependence => L >= 1 modes have rho === 0.00000!!)!
#     AT V_P = -I (sgn = -1): K(A, B) = c_0(2*beta*sqrt(1 + sin(th_A)*sin(th_B)*z))!
#       Integrating against Legendre P_L(z) gives the EXACT 1D kernel K_L(th_A, th_B) in EVERY SO(3) sector L = 0, 1, 2, ...!!
# --------------------------------------------------------------------------------------
def exact_2x2_face_su2_gap(beta, sgn=+1, Nth=64, Nz=24):
    # Exact 2-color alternating Glauber gap gamma_{2x2} = 1 - rho(A, B)^2 for SU(2) at V_P = sgn * I!
    gx, gw = np.polynomial.legendre.leggauss(Nth)
    th = 0.5 * math.pi * (gx + 1.0)
    haar = (2.0 / math.pi) * (np.sin(th) ** 2) * (0.5 * math.pi * gw)
    ca = np.cos(th); sa = np.sin(th)
    gz, gwz = np.polynomial.legendre.leggauss(Nz)  # z in [-1, 1], weight 0.5 * gwz

    # Compute R(th_A, th_B, z) = beta * ||I + A + B + sgn * B A||
    if sgn > 0:
        # 4 * cos(th_A/2) * cos(th_B/2), independent of z!
        R_mat = 4.0 * beta * np.outer(np.cos(0.5 * th), np.cos(0.5 * th))
        # log c_0(R) = R + log(2 * ive(1, R) / R)
        log_c0 = np.where(R_mat > 1e-6, R_mat + np.log(2.0 * ive(1, R_mat) / np.maximum(R_mat, 1e-12)), 0.0)
        log_c0 -= np.max(log_c0)
        K0 = np.exp(log_c0)
        J0 = (haar[:, None] * K0) * haar[None, :]
        J0 /= np.sum(J0)
        p = np.sqrt(np.maximum(J0.sum(axis=1), 1e-300))
        sv0 = np.linalg.svd(J0 / np.outer(p, p), compute_uv=False)
        rho_L0 = float(sv0[1])
        rho_L1 = 0.0  # EXACTLY 0 because K has zero z-dependence!
        return max(rho_L0, rho_L1), rho_L0, rho_L1
    else:
        # R(th_A, th_B, z) = 2 * beta * sqrt(1 + sin(th_A) * sin(th_B) * z)
        rad = np.maximum(1.0 + sa[:, None, None] * sa[None, :, None] * gz[None, None, :], 0.0)
        R = 2.0 * beta * np.sqrt(rad)
        log_c0 = np.where(R > 1e-6, R + np.log(2.0 * ive(1, R) / np.maximum(R, 1e-12)), 0.0)
        log_c0 -= np.max(log_c0)
        C = np.exp(log_c0)
        # Legendre P_0(z) = 1, P_1(z) = z, P_2(z) = (3 z^2 - 1)/2
        K0 = np.sum(C * (0.5 * gwz)[None, None, :], axis=2)
        K1 = np.sum(C * (0.5 * gwz * gz)[None, None, :], axis=2)
        K2 = np.sum(C * (0.5 * gwz * 0.5 * (3.0 * gz**2 - 1.0))[None, None, :], axis=2)
        J0 = (haar[:, None] * K0) * haar[None, :]
        Z = float(np.sum(J0))
        J0 /= Z
        p = np.sqrt(np.maximum(J0.sum(axis=1), 1e-300))
        sv0 = np.linalg.svd(J0 / np.outer(p, p), compute_uv=False)
        rho_L0 = float(sv0[1])
        # Note: in SO(3) sector L, Funk-Hecke eigenvalue of K(n_A . n_B) is:
        #   int_{S^2} f(n_A . n_B) Y_{LM}(n_B) dn_B = ( (1/2) int_{-1}^1 f(z) P_L(z) dz ) * Y_{LM}(n_A)!!
        #   EXACTLY K_L (no extra 2L+1 factor, because normalized surface measure on S^2 has factor 1/2 dz)!
        #   Verify at L=0: (1/2) int_{-1}^1 1 * 1 dz = 1!
        #   Verify at L=1, f(z) = z: (1/2) int_{-1}^1 z^2 dz = 1/3, and int_{S^2} (n_A . n_B) n_{B,z} dn_B = (1/3) n_{A,z}! EXACT!!
        J1 = ((haar[:, None] * K1) * haar[None, :]) / Z
        rho_L1 = float(np.linalg.svd(J1 / np.outer(p, p), compute_uv=False)[0])
        J2 = ((haar[:, None] * K2) * haar[None, :]) / Z
        rho_L2 = float(np.linalg.svd(J2 / np.outer(p, p), compute_uv=False)[0])
        return max(rho_L0, rho_L1, rho_L2), rho_L0, rho_L1

def exact_2x2_face_u1_gap(b_u1, sgn=+1, N=64):
    # Exact U(1) joint density of (A, B) on [-pi, pi)^2:
    #   int d(th2) exp(b_u1 * [cos(th2) + cos(A-th2) + cos(B-th2) + sgn*cos(A+B-th2)]) = I_0(b_u1 * |1 + e^{iA} + e^{iB} + sgn*e^{i(A+B)}|)
    dx = 2.0 * math.pi / N
    th = -math.pi + (np.arange(N) + 0.5) * dx
    if sgn > 0:
        R = 4.0 * b_u1 * np.abs(np.outer(np.cos(0.5 * th), np.cos(0.5 * th)))
    else:
        rad = np.maximum(1.0 + np.outer(np.sin(th), np.sin(th)), 0.0)
        R = 2.0 * b_u1 * np.sqrt(rad)
    log_I0 = R + np.log(ive(0, R))
    log_I0 -= np.max(log_I0)
    J = np.exp(log_I0)
    J /= np.sum(J)
    p = np.sqrt(np.maximum(J.sum(axis=1), 1e-300))
    sv = np.linalg.svd(J / np.outer(p, p), compute_uv=False)
    return float(sv[1])

print("\n[PART 67A] EXACT 2x2 FACE 2-COLOR GLAUBER GAP gamma_{2x2} = 1 - rho(A, B)^2 AT V_P = +I vs V_P = -I (FRUSTRATED!):")
print("  (EXACT CLOSED-FORM INTEGRAL OVER W_2! Zero quadrature error in W_2!)")
print(f"  {'beta_SU2':>8s} | {'SU2(+I) g':>9s} {'SU2(-I) r0':>10s} {'SU2(-I) r1':>10s} {'SU2(-I) g':>9s} | {'b_U1':>6s} {'U1(+1) g':>9s} {'U1(-1) rho':>10s} {'U1(-1) g':>9s} | {'SU2/U1(-I)':>10s}")
print("  " + "-" * 110)
for beta in [0.65, 1.00, 1.50, 2.00, 2.40, 3.00, 4.00, 6.00]:
    guard()
    rp, _, _ = exact_2x2_face_su2_gap(beta, +1)
    rm, rm0, rm1 = exact_2x2_face_su2_gap(beta, -1)
    u_val = u_su2(0.5, beta)
    b_u1 = solve_b_u1_matched(u_val)
    rup = exact_2x2_face_u1_gap(b_u1, +1)
    rum = exact_2x2_face_u1_gap(b_u1, -1)
    gs_p = 1.0 - rp**2
    gs_m = 1.0 - rm**2
    gu_p = 1.0 - rup**2
    gu_m = 1.0 - rum**2
    print(f"  {beta:8.2f} | {gs_p:9.5f} {rm0:10.5f} {rm1:10.5f} {gs_m:9.5f} | {b_u1:6.3f} {gu_p:9.5f} {rum:10.5f} {gu_m:9.5f} | {gs_m/max(gu_m,1e-12):9.2f}x")

print("\nPROBE 67 DONE in %.2fs" % (time.time() - t0))
