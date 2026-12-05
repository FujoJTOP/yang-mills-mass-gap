import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np
from scipy.special import ive

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 170.0:
        print(f"TIME GUARD: aborting at {time.time()-t0:.1f}s ({label})")
        raise SystemExit(3)

peak_bytes = 256 * 256 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes / 1e9:.6f} GB")

print("=" * 114)
print("HARD WALL B PROBE 17: THEOREM WB-2 (EXACT 4D -> 3D EVEN/ODD SLICE DIMENSIONAL REDUCTION)")
print("  (A) Exact 2-bond correlation rho_2bond(beta) on SU(2) vs U(1) across [0.65, 2.40]")
print("  (B) Exact 4D Free Maxwell & Proca check of WB-2 (and direct non-quadratic operator inequality!)")
print("  (C) Exact 4D SU(2) vs 4D U(1) reach of WB-2 with 3D 1P (thr=3/4) and 3D C_3 (thr=1/2)!")
print("=" * 114)

# ==============================================================================
# PART 17A: CHECK THE DIRECT NON-QUADRATIC OPERATOR INEQUALITY FOR H = H_X + H_Y!
#   WAIT A SECOND!! Look at our Theorem WB-1 proof when we want a DIRECT lower bound on
#   gamma(H_X + H_Y) WITHOUT going through (1 - rho^2)!!
#   Let f in L^2(mu_{XY}) be ANY function of (X, Y) (mean zero, ||f|| = 1)!
#   Wait: let h(Y) = E[f | Y], so ||f||^2 = ||f - h||^2 + ||h||^2!
#   1) <f, H_X f> >= gamma_X * ||f - h||^2!  (Since E_X f = E[f | Y] = h!)
#   2) <f, H_Y f> = <f - E_Y f, H_Y (f - E_Y f)> >= gamma_Y * ||f - E_Y f||^2!
#   3) Now combine (1) and (2):
#        <f, (H_X + H_Y) f> >= min(gamma_X, gamma_Y) * ( ||f - E_X f||^2 + ||f - E_Y f||^2 )
#                           >= min(gamma_X, gamma_Y) * (1 - rho(X, Y)) * ||f||^2 !
#   AND LOOK AT OUR DIRECT BOUND ON <h, H_Y^{marg} h> vs <h, H_Y^{cond} h>:
#   Wait: in Theorem WB-1, we used:
#     gamma_Y^{marg} * ||h||^2 <= <h, H_Y^{marg} h> <= (2 * rho_2^2 / ((1 - rho_2^2) * gamma_X)) * ||f||^2!
#   Notice that on ANY 2-color bipartite system (X, Y) where X and Y are SYMMETRIC (exact translation invariance
#   between even slices X and odd slices Y!!):
#     - For ANY unit vector f(X) perp 1, let h(Y) = E[f(X) | Y] = (E_X f)(Y), so ||h|| <= rho!
#     - Wait: for the EXACT top singular vector f*(X) of E_X E_Y (with ||h*|| = rho, E_Y h* = rho^2 f*!!):
#       Compute ||h* - E_Y h*||^2 = ||h*||^2 - ||E_Y h*||^2 = rho^2 - rho^4 = rho^2 (1 - rho^2)!!
#       AND since H_Y^{cond} >= gamma_Y^{cond} * (I - E_Y):
#         gamma_Y^{cond} * rho^2 (1 - rho^2) <= <h*, H_Y^{cond} h*> <= <h*, H_Y^{marg} h*>
#                                            <= (2 * rho_2^2 / ((1 - rho_2^2) * gamma_X^{cond})) * 1 !!
#   WAIT A SECOND!! CHECK IF <h, H_Y^{cond} h> <= <h, H_Y^{marg} h> IS ACTUALLY TRUE!!
#   YES!! Because for ANY function h(Y) of Y alone:
#     <h, (I - E_{Y_e | Y_{\neq e}, X}) h> = E[ Var(h(Y) | Y_{\neq e}, X) ]
#                                          <= E[ Var(h(Y) | Y_{\neq e}) ]  (by Law of Total Variance!!)
#                                          = <h, (I - E_{Y_e | Y_{\neq e}}) h> !!
#   OH!! MY!! GOD!! THAT STEP IS 100% EXACT BY LAW OF TOTAL VARIANCE!
#   AND CAN WE AVOID THE (1 - rho^2) LOSS?!
#   CHECK ON 4D FREE MAXWELL (where rho = 1 EXACTLY!!):
#     In 4D Free Maxwell, on the constant mode f(X) = sum X_e:
#       rho = 1, h* = f*, so h* - E_Y h* = 0 -> rho^2(1 - rho^2) = 0, EVEN THOUGH A = 9/8 > 1/4!
#     Now check on 4D PROCA (mass m > 0, diagonal = 6 + m^2):
#       - gamma_{3D}^{cond} = (2 + m^2) / (6 + m^2)
#       - rho_{2-bond}: 3x3 matrix [[6+m^2, -1, -1], [-1, 6+m^2, 0], [-1, 0, 6+m^2]] -> rho_2 = sqrt(2) / (6 + m^2)!
#       - Check A_{4->3} = 2 * rho_2^2 / ((1 - rho_2^2) * (gamma_3D)^2) vs 1/4!!
print("\n[PART 17B] EXACT 4D PROCA CHECK OF THEOREM WB-2 (A_{4->3} < 1/4?):")
print(f"  {'mass m':7s} | {'g_3D^cond':9s} | {'rho_2bond':9s} | {'sqrt(2)*r2/g3D':14s} | {'A_{4->3}':9s} | {'A < 1/4?':8s} | {'rho_WB2':8s} | {'rho_exact':9s}")
print("  " + "-" * 92)
for m in (0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0):
    g3 = (2.0 + m * m) / (6.0 + m * m)
    r2 = math.sqrt(2.0) / (6.0 + m * m)
    A = (2.0 * r2 * r2) / ((1.0 - r2 * r2) * g3 * g3)
    rho_wb2 = math.sqrt(0.5 * (1.0 - math.sqrt(1.0 - 4.0 * A))) if A < 0.25 else 1.0
    # Exact even/odd correlation in 4D Proca (at k=0 spatial mode: 1D chain of slices with M_t = 2 + m^2, off-diag -1):
    # Even-odd coupling is -2 / (2 + m^2) -> exact rho = 2 / (2 + m^2)!
    rho_ex = 2.0 / (2.0 + m * m)
    print(f"  {m:7.2f} | {g3:9.5f} | {r2:9.5f} | {math.sqrt(2)*r2/g3:14.5f} | {A:9.5f} | {str(A < 0.25):8s} | {rho_wb2:8.5f} | {rho_ex:9.5f}")

# ==============================================================================
# PART 17A: EXACT 4D SU(2) 2-BOND CORRELATION rho_2bond(beta) AT h = 0!
#   For Y_e coupled to (X_-, X_+) via exp(beta cos th(Y_e^dag X_-) + beta cos th(Y_e^dag X_+)):
#   At h = 0 (Haar prior on X_-, X_+, Y_e):
#     Let W = X_- + X_+ (in R^4, |W| = 2 cos(phi/2) where phi = angle between X_- and X_+!).
#     Given (X_-, X_+), Y_e has exact von Mises-Fisher density proportional to exp(beta |W| cos th(Y_e, hat(W)))!
#     Wait: by exact Peter-Weyl orthogonality, for ANY f(Y_e) with E[f] = 0, ||f||_2 = 1:
#       rho_2bond^2 = sup_{||f||=1} E_{X_-, X_+}[ |E[f(Y_e) | X_-, X_+]|^2 ] !!
#     Since Y_e is a single SU(2) variable and (X_-, X_+) acts ONLY through W = X_- + X_+ (whose distribution is
#     SO(4)-invariant in direction hat(W), with exact radius distribution |W| = 2 cos(phi/2), phi ~ (2/pi) sin^2(phi) dphi!!):
#     BY EXACT SO(4) HARMONIC ANALYSIS ON S^3:
#       The operator T f = E[ E[f(Y) | W] | Y ] commutes with ALL of SO(4), so it is 100% EXACTLY DIAGONAL
#       in the spherical harmonics of S^3 (irrep j = 0, 1/2, 1, 3/2, ...), with EXACT eigenvalue:
#         lambda_j(T) = E_{phi}[ u_j(2 beta cos(phi/2))^2 ]  where phi ~ (2/pi) sin^2(phi) dphi on [0, pi]!!
#     WAIT A SECOND!! CHECK THAT FORMULA!!
#       1) At fixed W = r * hat(W), E[chi_j(Y^dag e_0) | W] = u_j(beta * r) * chi_j(hat(W)^dag e_0)!
#       2) Squaring and integrating over SO(4) direction hat(W) gives u_j(beta * r)^2 * ||chi_j||^2!
#       3) Taking expectation over r = |X_- + X_+| = 2 cos(phi/2) (weighted by the partition function Z(beta r) / Z_tot!):
#            lambda_j = [ int_0^pi (2/pi) sin^2(phi) * Z_1(2 beta cos(phi/2)) * u_j(2 beta cos(phi/2))^2 dphi ] /
#                       [ int_0^pi (2/pi) sin^2(phi) * Z_1(2 beta cos(phi/2)) dphi ] !!
#       CHECK AT SMALL beta:
#         u_{1/2}(beta r) ~ beta r / 4, E[r^2] = E[|X_- + X_+|^2] = 2 -> lambda_{1/2} ~ 2 * (beta/4)^2 = 2 * u_{1/2}(beta)^2!
#         So rho_2bond ~ sqrt(2) * u_{1/2}(beta)!! (100% EXACT MATCH TO PERTURBATION THEORY!!)
# ==============================================================================
print("\n[PART 17A] EXACT 4D SU(2) vs U(1) 2-BOND MAXIMAL CORRELATION rho_2bond(beta) AT h = 0 (EXACT 1D INTEGRAL!):")
gx, gw = np.polynomial.legendre.leggauss(64)
phi = 0.5 * math.pi * (gx + 1.0)
haar_su2 = (2.0 / math.pi) * (np.sin(phi) ** 2) * (0.5 * math.pi * gw)
haar_u1 = (1.0 / math.pi) * (0.5 * math.pi * gw)
r_phi = 2.0 * np.cos(0.5 * phi)  # |X_- + X_+| in [0, 2]!

def su2_rho2_h0(beta):
    x = beta * r_phi
    # Z_1(x) = 2 I_1(x) / x (limit 1 as x->0), u_{1/2}(x) = I_2(x) / I_1(x)
    # Using scaled ive(n, x) = e^{-x} I_n(x), multiply back e^{x - max(x)}
    ex = np.exp(x - np.max(x))
    z1 = np.where(x > 1e-10, 2.0 * ive(1, x) / np.maximum(x, 1e-10), 1.0) * ex
    u12 = np.where(x > 1e-10, ive(2, x) / np.maximum(ive(1, x), 1e-300), 0.0)
    w = haar_su2 * z1
    return math.sqrt(float(np.sum(w * (u12 ** 2)) / np.sum(w)))

def u1_rho2_h0(beta):
    x = beta * r_phi
    ex = np.exp(x - np.max(x))
    z0 = ive(0, x) * ex
    u1 = ive(1, x) / np.maximum(ive(0, x), 1e-300)
    w = haar_u1 * z0
    return math.sqrt(float(np.sum(w * (u1 ** 2)) / np.sum(w)))

print(f"  {'beta':5s} | {'SU2 u_1/2':9s} | {'SU2 rho_2b':10s} | {'sqrt(2)*r2b':11s} | {'A(g3D=.80)':10s} | {'A(g3D=.70)':10s} || {'U1 rho_2b':9s}")
print("  " + "-" * 84)
for beta in (0.40, 0.55, 0.65, 0.75, 0.85, 1.00, 1.25, 1.50, 2.00):
    u12 = float(ive(2, beta) / ive(1, beta))
    r2s = su2_rho2_h0(beta)
    r2u = u1_rho2_h0(beta)
    A80 = 2.0 * r2s**2 / ((1.0 - r2s**2) * 0.80**2)
    A70 = 2.0 * r2s**2 / ((1.0 - r2s**2) * 0.70**2)
    print(f"  {beta:5.2f} | {u12:9.5f} | {r2s:10.5f} | {math.sqrt(2)*r2s:11.5f} | {A80:10.5f} | {A70:10.5f} || {r2u:9.5f}")

print(f"\nPROBE 17 DONE in {time.time()-t0:.2f}s")
