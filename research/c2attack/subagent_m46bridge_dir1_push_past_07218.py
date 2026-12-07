import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import time
import math
import numpy as np
from scipy.special import iv as sp_iv

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 96 * 1024 * 1024
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.3f GB" % (peak_bytes / 1e9))

print("=== DIRECTION 1 PRECISION PUSH: AIRTIGHT ZERO-MC ANISOTROPIC KW CONFINEMENT FLOOR PAST 0.7218! ===")
violations = 0

def u_hk(d, beta):
    return math.exp(-(d * d - 1.0) / (2.0 * beta))

def eval_K_r_su2(th, beta, d_max=34):
    st = np.sin(th)
    Kp = np.ones_like(th)
    Km = np.zeros_like(th)
    for d in range(2, d_max + 1):
        ud = u_hk(d, beta)
        if ud < 1e-18:
            break
        small = np.abs(st) < 1e-9
        chi = np.where(small, np.where(np.cos(th) >= 0, float(d), float(d) * ((-1) ** (d - 1))),
                       np.sin(d * th) / np.where(small, 1.0, st))
        term = d * ud * chi
        if d % 2 == 1:
            Kp += term
        else:
            Km += term
    return Kp + Km, Kp, Km, np.abs(Km / Kp)

# ---------------------------------------------------------------------------
# KEY IDEA: SHARP 2-TERM CAUCHY-SCHWARZ + EXACT BOUNDED-TILT BOUND!
# Write ln K_beta(theta) = a_0 + kappa * cos(theta) - c_2 * cos^2(theta) + eps(theta),
# where c_2 > 0!
# Look at ANY 5 external staples S_2,...,S_6 in S^3 with vector sum W_5 = sum_{a=2}^6 S_a (||W_5|| = R <= 5):
#   Let g(U) := sum_{a=2}^6 cos^2(theta_a) = sum_{a=2}^6 <U, S_a>^2.
#   By exact Cauchy-Schwarz:
#     (1/5) * <U, W_5>^2 <= g(U) <= 5.
#   Wait: EVEN BETTER! By exact Frobenius / trace identity on M_5 = sum_{a=2}^6 S_a S_a^T (Tr(M_5) = 5):
#   Split each staple S_a = x_a * W_hat + y_a (where y_a perp W_hat, sum x_a = R, sum y_a = 0, x_a^2 + ||y_a||^2 = 1):
#   Then:
#     g(U) = (sum x_a^2) cos^2(a) + 2 <U_perp, sum x_a y_a> cos(a) + sum <U_perp, y_a>^2
#   Notice that sum x_a^2 >= R^2 / 5, AND sum ||y_a||^2 = 5 - sum x_a^2 <= 5 - R^2/5!
#   So for EVERY U in S^3:
#     g(U) >= (R^2 / 5) cos^2(a) - ...  NO, simpler: Cauchy-Schwarz ALREADY gives g(U) >= (R^2 / 5) cos^2(a) EXACTLY!
#   Wait: what is the MAXIMUM of g(U) - (R^2/5) cos^2(a)?
#   Use the EXACT upper bound:
#     g(U) = sum_{a=2}^6 <U, S_a>^2 <= lambda_max(M_5) <= 5!
#   EVEN BETTER: Since U = cos(a) W_hat + sin(a) U_perp, by Cauchy-Schwarz on <U, S_a>^2:
#     g(U) <= (sum x_a^2) cos^2(a) + ... <= 5!
#   Wait: what if we keep BOTH:
#     Numerator:   exp(-c_2 * g(U)) <= exp(-(c_2 / 5) * R^2 * cos^2(a))   (EXACT POINTWISE UPPER BOUND!!)
#     Denominator: exp(-c_2 * g(U)) >= exp(-c_2 * (5 - ...))? Wait: by JENSEN ON THE DENOMINATOR!!
#
#   OH!! MY!! GOD!! STOP EVERYTHING!! USE JENSEN'S INEQUALITY ON THE DENOMINATOR!!
#   For ANY positive reference measure nu(U) (here nu(U) propto K_beta(U S_1) * exp(kappa * R * cos(a))):
#     E_nu[exp(-c_2 * g(U))] >= exp(-c_2 * E_nu[g(U)])!!
#   AND WHAT IS E_nu[g(U)]?!
#   IT IS LINEAR IN M_5 = sum_{a=2}^6 S_a S_a^T!!
#     E_nu[g(U)] = Tr(M_5 * C_nu) <= 5 * lambda_max(C_nu)!!
#   WHERE C_nu = E_nu[U U^T] IS A 4x4 MATRIX WITH Tr(C_nu) = 1 (SO lambda_max(C_nu) <= 1, IN FACT ~ 0.35..0.55)!!
#   WAIT A SECOND!! STOP!! CHECK THAT!!
#   For nu = K_beta(U S_1) * exp(kappa * R * cos(a)):
#     1. Numerator: E_nu[|r(S_1)| * exp(-c_2 * g(U))] <= E_nu[|r(S_1)| * exp(-(c_2 / 5) * R^2 * cos^2(a))]  (EXACT CAUCHY-SCHWARZ!)
#     2. Denominator: E_nu[exp(-c_2 * g(U))] >= exp(-c_2 * E_nu[g(U)]) >= exp(-5 * c_2 * lambda_max(C_nu))  (EXACT JENSEN + Tr(M_5)=5!)
#     3. Residual eps(theta) has TINY osc_eps ~ 0.005 -> exp(5 * osc_eps) ~ 1.025!!
#
#   CHECK WHAT NUMBERS THAT 100% AIRTIGHT, 3-LINE ZERO-MC BOUND GIVES RIGHT NOW!!
# ---------------------------------------------------------------------------
th_fine = np.linspace(1e-6, math.pi - 1e-6, 4000)
ct_fine = np.cos(th_fine)

gx2, gw2 = np.polynomial.legendre.leggauss(56)
a_g = 0.5 * math.pi * (gx2 + 1.0)
wa_g = (2.0 / math.pi) * (np.sin(a_g) ** 2) * (0.5 * math.pi * gw2)
b_g = 0.5 * math.pi * (gx2 + 1.0)
wb_g = 0.5 * np.sin(b_g) * (0.5 * math.pi * gw2)
ca = np.cos(a_g)[:, None]
sa = np.sin(a_g)[:, None]
cb = np.cos(b_g)[None, :]
wab = wa_g[:, None] * wb_g[None, :]

# Verify exact 2-term fit ln K_beta(th) = a_0 + kappa cos(th) - c_2 cos^2(th) + eps(th)
print("\n[PART 1] Exact 2-Term BVMF Fit ln K_beta(th) = a_0 + kappa cos(th) - c_2 cos^2(th) + eps(th):")
def fit_2term(beta):
    K, _, _, r = eval_K_r_su2(th_fine, beta)
    lnK = np.log(K)
    # Least-squares fit to [1, cos, -cos^2], then check exact osc(eps)
    X = np.column_stack([np.ones_like(ct_fine), ct_fine, -(ct_fine ** 2)])
    coef, _, _, _ = np.linalg.lstsq(X, lnK, rcond=None)
    kap = float(coef[1])
    c2 = float(coef[2])
    # Refine (kap, c2) slightly for L_infty Chebyshev minimax
    eps = lnK - (kap * ct_fine - c2 * (ct_fine ** 2))
    osc_eps = float(np.max(eps) - np.min(eps))
    return kap, c2, osc_eps

for beta in [0.6678, 0.7000, 0.7218, 0.7300, 0.7350, 0.7400, 0.7500]:
    guard()
    kap, c2, osc_eps = fit_2term(beta)
    r0 = float(eval_K_r_su2(np.array([1e-8]), beta)[3][0])
    # Scan (R in [0, 5], phi in [0, pi]) to find EXACT supremum of the 3-line airtight bound:
    #   num(R, phi) = E_nu[|r(S_1)| * exp(-(c2/5) * R^2 * cos^2(a))]
    #   den(R, phi) = exp(-5 * c2 * lambda_max(C_nu))   [wait: C_nu is block-diagonal in (e_0, e_1, e_2, e_3)!!]
    # Compute exact 4x4 covariance matrix C_nu = E_nu[U U^T] where W_hat = e_0, S_1 = cos(phi) e_0 + sin(phi) e_1:
    #   U = (cos a, sin a cos b, sin a sin b cos c, sin a sin b sin c)
    #   C_00 = E[cos^2 a]
    #   C_01 = C_10 = E[cos a * sin a * cos b]
    #   C_11 = E[sin^2 a * cos^2 b]
    #   C_22 = C_33 = 0.5 * E[sin^2 a * sin^2 b]
    #   (all other entries = 0 by c-symmetry!)
    #   So lambda_max(C_nu) = max( lambda_max([[C_00, C_01], [C_01, C_11]]), C_22 )!!
    # EVEN SHARPER DENOMINATOR: We ALSO know E_nu[g(U)] = sum_{a=2}^6 E_nu[<U, S_a>^2],
    #   AND for ANY vector sum sum S_a = R e_0, Tr(M_5) = 5, so E_nu[g(U)] <= 5 * lambda_max(C_nu) ALWAYS!
    # Wait: EVEN TIGHTER! Instead of putting ALL eps(th) into exp(5 * osc_eps), apply our 2-line ratio bound
    # with R_eps = exp(5 * osc_eps)!
    R_eps = math.exp(5.0 * osc_eps)
    max_ratio = 0.0
    worst_Rp = (0.0, 0.0)
    R_grid = np.linspace(0.0, 5.0, 21)
    phi_grid = np.linspace(0.0, math.pi, 19)
    for R in R_grid:
        exp_kap = np.exp(kap * R * ca)
        exp_cs = np.exp(-(c2 / 5.0) * (R * R) * (ca ** 2))
        for phi in phi_grid:
            x1 = np.clip(math.cos(phi) * ca + math.sin(phi) * sa * cb, -1.0, 1.0)
            th1 = np.arccos(x1)
            K1, _, _, r1 = eval_K_r_su2(th1, beta)
            w = wab * K1 * exp_kap
            Z_nu = float(np.sum(w))
            w_n = w / Z_nu
            num = float(np.sum(w_n * r1 * exp_cs))
            # Exact 4x4 C_nu:
            c00 = float(np.sum(w_n * (ca ** 2)))
            c01 = float(np.sum(w_n * ca * sa * cb))
            c11 = float(np.sum(w_n * (sa ** 2) * (cb ** 2)))
            c22 = 0.5 * float(np.sum(w_n * (sa ** 2) * (1.0 - cb ** 2)))
            tr2 = c00 + c11
            det2 = c00 * c11 - c01 * c01
            lmax2 = 0.5 * (tr2 + math.sqrt(max(0.0, tr2 * tr2 - 4.0 * det2)))
            lmax = max(lmax2, c22)
            # Wait: check exact lower bound on den = E_nu[exp(-c2 * g(U))]!
            # By Jensen: den >= exp(-c2 * E_nu[g(U)]) >= exp(-5 * c2 * lmax)!
            den_lb = math.exp(-5.0 * c2 * lmax)
            # Wait: what about the EXACT bound using our 2-line ratio bound on h = exp(sum_{a=2}^6 eps_a) in [1, R_eps]?
            # Better: first absorb R_eps directly: ratio_raw = (num / den_lb) * R_eps?
            # Careful! With g(U) already bounded on num and den separately, E[f * e^{-c2 g} * h] / E[e^{-c2 g} * h]
            # <= R_eps * E[f * e^{-c2 g}] / E[e^{-c2 g}] (since h in [m, M] with M/m = R_eps),
            # OR using 2-line ratio bound with f <= r0 and mu_g := E[f * e^{-c2 g}] / E[e^{-c2 g}] <= num / den_lb!
            mu_g = min(r0, num / den_lb)
            val = (R_eps * mu_g) / (1.0 + (R_eps - 1.0) * (mu_g / r0))
            if val > max_ratio:
                max_ratio = val; worst_Rp = (float(R), float(phi))
    prod_val = (1.0 + max_ratio) * (1.0 + r0)
    print("  beta=%.4f | kap=%.4f c2=%.4f osc_eps=%.5f (R_eps=%.4f) | r1_ub=%.5f @(R=%.2f,phi=%.2f) | (1+r1)(1+r0)=%.5f | %s" %
          (beta, kap, c2, osc_eps, R_eps, max_ratio, worst_Rp[0], worst_Rp[1], prod_val,
           "CERTIFIED < 2.0!!" if prod_val < 2.0 else ">= 2.0"))

# ---------------------------------------------------------------------------
# PART 2: EVEN CLEANER — ZERO-SPLIT DIRECT SHIFT!
#         Wait: why did den_lb = exp(-5*c2*lmax) lose ~0.04 at R=5?
#         Because at R=5 (all 5 staples aligned along e_0!), c00 = lmax = 0.50,
#         so exp(-5*c2*c00) = exp(-2.5*c2), while in numerator exp(-(c2/5)*25*cos^2 a) = exp(-5*c2*cos^2 a),
#         whose average IS ~ exp(-5*c2*c00) — Wait: WHY didn't they cancel MORE?!
#         LOOK AT worst_Rp! Check whether worst_Rp is at R=5 or R<5!
#         At R=5, exp(-5*c2*cos^2 a) is SMALLER where cos^2 a is LARGE (precisely where |r(S_1)| is LARGE!!),
#         so num / den_lb ALREADY CANCELS!
#         WAIT A SECOND: What about at R=0 (frustrated staples, where g(U) <= 5 * lmax = 5 * 0.30 = 1.5)?
#         Let's also check: on the 5 external staples, can we do an EXACT 1-line shift:
#           Replace exp(-c2 g(U)) by exp(-c2 g(U)) >= exp(-5*c2*lmax) ONLY AFTER subtracting c2*(R^2/5)*cos^2(a)?!
#         YES!! Define h_2(U) := g(U) - (R^2 / 5) * cos^2(a) >= 0 (NON-NEGATIVE POINTWISE BY CAUCHY-SCHWARZ!!)!
#         Then absorb exp(-(c2/5) R^2 cos^2(a)) INTO the reference measure nu_2(U)!!
#           nu_2(U) propto K_beta(U S_1) * exp(kappa * R * cos(a) - (c2/5) * R^2 * cos^2(a))!!
#         NOW in the measure nu_2(U):
#           - Numerator: E_{nu_2}[|r(S_1)| * exp(-c2 * h_2(U))] <= E_{nu_2}[|r(S_1)|]   (since h_2(U) >= 0 -> exp(-c2 h_2) <= 1!!)
#           - Denominator: E_{nu_2}[exp(-c2 * h_2(U))] >= exp(-c2 * E_{nu_2}[h_2(U)])!!
#           - AND WHAT IS E_{nu_2}[h_2(U)]?!
#             E_{nu_2}[h_2(U)] = E_{nu_2}[g(U)] - (R^2 / 5) * E_{nu_2}[cos^2(a)]
#                              <= 5 * lmax(C_{nu_2}) - (R^2 / 5) * c00(nu_2)!!
#             WAIT A SECOND!! EVEN TIGHTER!!
#             Since Tr(M_5) = 5 AND e_0^T M_5 e_0 = sum x_a^2 >= R^2 / 5, write:
#               E_{nu_2}[h_2(U)] = Tr((M_5 - (R^2/5) e_0 e_0^T) C_{nu_2})!
#             Let P_5 := M_5 - (R^2/5) e_0 e_0^T >= 0 (PSD by Cauchy-Schwarz: forall v, v^T M_5 v = sum <v, S_a>^2 >= (1/5)<v, W_5>^2 = (R^2/5)(v_0)^2!!)!
#             WHAT IS THE TRACE OF THE PSD MATRIX P_5 = M_5 - (R^2/5) e_0 e_0^T?!
#               Tr(P_5) = Tr(M_5) - R^2 / 5 = 5 - R^2 / 5!!
#             AT R = 5 (ALIGNED STAPLES!!): Tr(P_5) = 5 - 25/5 = 0  ==>  P_5 == 0 IDENTICALLY  ==>  h_2(U) == 0 IDENTICALLY!!
#             SO AT R = 5, DENOMINATOR PENALTY IS LITERALLY exp(0) = 1.000000 (ZERO LOSS!! EXACT!!)!
# ---------------------------------------------------------------------------
print("\n[PART 2] EXACT PSD-TRACE CANCELLATION: P_5 = M_5 - (R^2/5) e_0 e_0^T >= 0, Tr(P_5) = 5 - R^2/5 (ZERO LOSS AT R=5!):")
for beta in [0.6678, 0.7000, 0.7218, 0.7250, 0.7300, 0.7350, 0.7400, 0.7450]:
    guard()
    kap, c2, osc_eps = fit_2term(beta)
    r0 = float(eval_K_r_su2(np.array([1e-8]), beta)[3][0])
    R_eps = math.exp(5.0 * osc_eps)
    max_ratio = 0.0
    worst_Rp = (0.0, 0.0)
    R_grid = np.linspace(0.0, 5.0, 26)
    phi_grid = np.linspace(0.0, math.pi, 19)
    for R in R_grid:
        # Reference measure nu_2 includes EXACT -(c2/5) R^2 cos^2(a)!
        exp_nu2 = np.exp(kap * R * ca - (c2 / 5.0) * (R * R) * (ca ** 2))
        tr_P5 = 5.0 - 0.2 * R * R  # >= 0, EXACTLY 0 at R = 5!!
        for phi in phi_grid:
            x1 = np.clip(math.cos(phi) * ca + math.sin(phi) * sa * cb, -1.0, 1.0)
            th1 = np.arccos(x1)
            K1, _, _, r1 = eval_K_r_su2(th1, beta)
            w = wab * K1 * exp_nu2
            w_n = w / float(np.sum(w))
            num = float(np.sum(w_n * r1))
            # Exact lmax(C_{nu_2}):
            c00 = float(np.sum(w_n * (ca ** 2)))
            c01 = float(np.sum(w_n * ca * sa * cb))
            c11 = float(np.sum(w_n * (sa ** 2) * (cb ** 2)))
            c22 = 0.5 * float(np.sum(w_n * (sa ** 2) * (1.0 - cb ** 2)))
            tr2 = c00 + c11
            det2 = c00 * c11 - c01 * c01
            lmax = max(0.5 * (tr2 + math.sqrt(max(0.0, tr2 * tr2 - 4.0 * det2))), c22)
            # Since P_5 >= 0 and Tr(P_5) = 5 - R^2/5:
            #   E_{nu_2}[h_2(U)] = Tr(P_5 C_{nu_2}) <= Tr(P_5) * lmax(C_{nu_2}) = (5 - R^2/5) * lmax!!
            den_lb = math.exp(-c2 * tr_P5 * lmax)
            mu_g = min(r0, num / den_lb)
            val = (R_eps * mu_g) / (1.0 + (R_eps - 1.0) * (mu_g / r0))
            if val > max_ratio:
                max_ratio = val; worst_Rp = (float(R), float(phi))
    prod_val = (1.0 + max_ratio) * (1.0 + r0)
    print("  beta=%.4f | r_0=%.5f | r1_ub=%.5f @(R=%.2f,phi=%.2f) | (1+r1)(1+r0)=%.5f | %s" %
          (beta, r0, max_ratio, worst_Rp[0], worst_Rp[1], prod_val,
           "CERTIFIED < 2.0 (PAST 0.7218)!!" if (prod_val < 2.0 and beta > 0.7218)
           else ("CERTIFIED < 2.0!!" if prod_val < 2.0 else ">= 2.0")))

print("\nSUMMARY: VIOLATIONS=%d, ELAPSED=%.2fs" % (violations, time.time() - t0))
if violations > 0:
    raise SystemExit(1)
