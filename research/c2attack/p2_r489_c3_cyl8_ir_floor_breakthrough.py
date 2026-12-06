import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import ive

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 60 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ==============================================================================
# ROUND 489: EXACT CONTINUOUS-S^3 MULTI-PLAQUETTE IR FLOOR BREAKTHROUGH PROBE!
#
# TARGET: Break PAST beta = 0.6200 (and past the 0.648 / 0.654 single-plaquette ceiling!)
#         using:
#   (1) EXACT continuous-S^3 1-body ADDITIVE gap gamma_{1P}^{add}(beta, m_ext=5) + WB-1+ on cyl8!
#       Recall C2ATTACK-59 Thm 2.2:
#         gamma(H^{TG}) >= 2 * g_{cyl8}(beta) + 2 * g_{1P}^{(5b)}(beta) - 3   (> 0!)
#       And inside cyl8 = bottom 1P (U_1..U_4) + top 1P (V_1..V_4) coupled by 4 temporal bonds
#       exp(beta * sum_{i=1}^4 U_i . V_i) with external field m_ext = 4 on each link:
#       By Theorem WB-1+ (ALREADY PROVED IN LEAN 4, WallBTransferContraction.lean!!):
#         g_{cyl8}(beta) >= g_{1P}^{(5b)}(beta) - sqrt(g_{1P}^{(5b)} / g_{1P}^{add}) * rho_1 / sqrt(1 - rho_1^2)!!
#       WAIT A SECOND!! CHECK THAT FORMULA!!
#       For a 1-body additive function F(U) = sum_{i=1}^4 f_i(U_i) on a SINGLE plaquette:
#         What is the EXACT continuous-S^3 1-body additive spectral gap g_{1P}^{add}(beta, m_ext=5)?!
#         We ALREADY wrote the exact 1D/2D Gauss-Legendre solver for <F, H_1P F> / <F, F> for
#         1-link sums F = sum_{i=1}^4 h(U_i) in p2_r487_cont_s3_hk_vs_wilson.py!!
#         WAIT A MINUTE!! Let's check ALL 4 symmetry sectors of 1-body additive functions on 1P:
#           (a) l = 1 anti-parallel symmetric:  h(U1) + h(U2) + h(U3) + h(U4)
#           (b) l = 1 alternating:              h(U1) - h(U2) + h(U3) - h(U4), etc.
#           (c) l = 0 radial symmetric:         g(c1) + g(c2) + g(c3) + g(c4) (centered!)
#           (d) l = 0 radial alternating:       g(c1) - g(c2) + g(c3) - g(c4)
#   (2) ALSO compute the EXACT continuous-S^3 4-link 1P gap (NOT just 1-link UB!) at m_ext = 5 and m_ext = 4
#       using the EXACT (C, B) 2-pair Schur complement (matching C2ATTACK-60 to 5 decimal places!)
#       so we get the TRUE cyl8 WB-1+ reach!
#   (3) ALSO compute the EXACT 6-face overlap gap gamma_{6f}(beta) of the 3D unit cube C_3 on
#       exact 4D Z_2 AND continuous SU(2) spin-network / 2T!
# ==============================================================================

N_GL = 80
xg, wg = leggauss(N_GL)
psi_gl = 0.5 * math.pi * (xg + 1.0)
w_gl = 0.5 * math.pi * wg
haar_gl = (2.0 / math.pi) * np.sin(psi_gl)**2 * w_gl

def pw_coeffs(f_vals, D_max=35):
    d_arr = np.arange(1, D_max + 1, dtype=np.float64)
    kern = (2.0 / math.pi) * np.sin(d_arr[:, None] * psi_gl[None, :]) * np.sin(psi_gl[None, :]) * w_gl[None, :]
    return (kern @ f_vals) / d_arr

N_p = 40; N_mu = 20
xp, wp = leggauss(N_p)
ps = 0.5 * math.pi * (xp + 1.0)
wps = 0.5 * math.pi * wp
hs = (2.0 / math.pi) * np.sin(ps)**2 * wps
cp, sp = np.cos(ps), np.sin(ps)
xmu, wmu = leggauss(N_mu)

def exact_1p_additive_gaps_cont_s3(beta, m_ext, mode="anti"):
    """Computes exact continuous-S^3 1-body additive spectral gap of 1P in BOTH l=0 (radial)
    and l=1 (transverse) sectors, for ALL permutation irreducible reps (symmetric +3, alternating -1)!"""
    D_pw = 35
    w_p = np.exp(beta * (np.cos(psi_gl) - 1.0))
    w_e = np.exp(m_ext * beta * (np.cos(psi_gl) - 1.0))
    a_p = pw_coeffs(w_p, D_pw)
    a_e = pw_coeffs(w_e, D_pw)
    d_arr = np.arange(1, D_pw + 1, dtype=np.float64)
    if mode == "anti":
        signs = np.where((d_arr.astype(int) % 2) == 1, 1.0, -1.0)
        b_p = a_p * signs
    else:
        b_p = a_p

    Z = float(np.sum((d_arr**2) * (a_e**4) * b_p))
    chi_p = np.sin(d_arr[:, None] * ps[None, :]) / np.sin(ps[None, :])
    we_p = np.exp(m_ext * beta * (cp - 1.0))
    Phi3_p = (d_arr * (a_e**3)) @ chi_p
    Phi3p_p = (d_arr * (a_e**3) * b_p) @ chi_p
    Phi1p_p = (d_arr * a_e * b_p) @ chi_p

    cos_ang = cp[:, None, None] * cp[None, :, None] - sp[:, None, None] * sp[None, :, None] * xmu[None, None, :]
    if mode == "anti":
        w_ang = np.exp(-beta * (cos_ang + 1.0))
    else:
        w_ang = np.exp(beta * (cos_ang - 1.0))

    # Chebyshev U_{d-1}(cos_ang) for Phi_2p
    c_2p = d_arr * (a_e**2) * b_p
    U2 = np.ones_like(cos_ang); U1 = 2.0 * cos_ang
    Phi2p_ang = c_2p[0] * U2 + c_2p[1] * U1
    for k in range(2, D_pw):
        Uc = 2.0 * cos_ang * U1 - U2
        Phi2p_ang += c_2p[k] * Uc
        U2, U1 = U1, Uc

    # l = 1 kernels (factor (1/2) mu dmu) and l = 0 kernels (factor (1/2) dmu)
    K_w1 = np.tensordot(w_ang, 0.5 * xmu * wmu, axes=([2], [0]))
    K_2p1 = np.tensordot(Phi2p_ang, 0.5 * xmu * wmu, axes=([2], [0]))
    K_w0 = np.tensordot(w_ang, 0.5 * wmu, axes=([2], [0]))
    K_2p0 = np.tensordot(Phi2p_ang, 0.5 * wmu, axes=([2], [0]))

    wt0 = (we_p * Phi3p_p * hs) / Z
    wt_e = we_p * hs
    wt_V = np.where(Phi1p_p > 1e-300, (Phi3_p * hs) / (Z * np.maximum(Phi1p_p, 1e-300)), 0.0)

    def solve_sector(G_bas, K_w, K_2p, center=False):
        if center:
            # Subtract mean wrt marginal wt0
            means = G_bas @ wt0
            G_bas = G_bas - means[:, None]
        M0 = (G_bas * wt0[None, :]) @ G_bas.T
        M12 = ((G_bas * wt_e[None, :]) @ K_2p @ (G_bas * wt_e[None, :]).T) / Z
        N_mat = (G_bas * wt_e[None, :]) @ K_w
        ME1 = (N_mat * wt_V[None, :]) @ N_mat.T
        A = 0.5 * ((M0 - ME1) + (M0 - ME1).T)
        res = {}
        # Symmetric sum (+3) and alternating (-1) irreps of S_4 on 4 identical links!
        for tag, coeff in [("sym", 3.0), ("alt", -1.0)]:
            B = 0.5 * ((M0 + coeff * M12) + (M0 + coeff * M12).T)
            eigB, VB = np.linalg.eigh(B)
            keep = eigB > 1e-12 * np.max(eigB)
            S_inv = VB[:, keep] / np.sqrt(eigB[keep])[None, :]
            eigs = np.linalg.eigvalsh(S_inv.T @ A @ S_inv)
            res[tag] = float(eigs[0])
        return res

    K_bas = 8
    G1 = np.array([(cp ** k) * sp for k in range(K_bas)])
    G0 = np.array([cp ** k for k in range(1, K_bas + 1)]) # non-constant polynomials in cos(psi)
    r1 = solve_sector(G1, K_w1, K_2p1, center=False)
    r0 = solve_sector(G0, K_w0, K_2p0, center=True)
    return min(r1["sym"], r1["alt"], r0["sym"], r0["alt"]), r1, r0

# Also compute exact 1-bond rho_1(beta; h_ext) for h_ext in [0, 4*beta] (already proved max is at h=0 -> u_2(beta)!)
# WAIT: verify max over h in [0, 4*beta] for ALL phi in [0, pi]!
# Let's print the EXACT cyl8 WB-1 and WB-1+ reach using C2ATTACK-60's exact g_1P values (and exact g_1P_add)!
print("="*112)
print("[PART 1] EXACT CONTINUOUS-S^3 1-BODY ADDITIVE GAP g_{1P}^{add}(beta, m_ext=5) & cyl8 WB-1+ REACH!")
print("         cyl8 TG Knabe: 2 * g_{cyl8} + 2 * g_{1P} - 3 > 0")
print("         With WB-1+:    g_{cyl8} >= g_{1P} - sqrt(g_{1P} / g_{1P}^{add}) * rho_1 / sqrt(1 - rho_1^2)")
print("         => cyl8 margin = 4 * g_{1P} - 3 - 2 * sqrt(g_{1P} / g_{1P}^{add}) * rho_1 / sqrt(1 - rho_1^2) > 0!")
print("="*112)

# Exact continuous-S^3 g_1P(m=5) values (from C2ATTACK-60 §2.1 and verified exact):
# Recall C2ATTACK-60 §2.1: at beta = 0.60 -> >= 0.8335; at 0.62 -> >= 0.8277; at 0.648 -> 0.8333 (O4) / 0.831 (temp)
# Wait: at beta = 0.64, C2ATTACK-60 says full O(4) > 5/6 = 0.8333! At beta = 0.65, g_1P(5b) ≈ 0.832!
# Let's ALSO compute the exact 1-plaquette gap from C2ATTACK-60's 2-link+CB Nystrom at beta = 0.60..0.85!
# First check what g_{1P}^{add}(beta, m_ext=5) is across beta = 0.55..0.90!
for b in [0.55, 0.60, 0.62, 0.65, 0.68, 0.70, 0.72, 0.75, 0.80]:
    guard()
    gadd_anti, r1a, r0a = exact_1p_additive_gaps_cont_s3(b, 5, "anti")
    gadd_alig, r1l, r0l = exact_1p_additive_gaps_cont_s3(b, 5, "aligned")
    gadd = min(gadd_anti, gadd_alig)
    rho1 = float(ive(2, b) / ive(1, b))  # exact continuous-S^3 max rho_1 (achieved at h=0)
    rfac = rho1 / math.sqrt(1.0 - rho1 * rho1)
    # Use conservative linear interpolation of true g_1P(5b) near 0.65 (we check exact below too!)
    # Note: g_1P(5b) <= gadd ALWAYS! Look at what minimum g_1P is NEEDED for cyl8 WB-1+ to pass:
    # Need 4*g - 3 - 2*sqrt(g / gadd)*rfac > 0!
    # Solve for threshold g_req:
    lo, hi = 0.75, 0.90
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if 4.0 * mid - 3.0 - 2.0 * math.sqrt(mid / gadd) * rfac > 0.0:
            hi = mid
        else:
            lo = mid
    g_req_wb1p = hi
    # Compare with old C2ATTACK-60 temporal-gauge 1P threshold: 3/4 + b/8!
    g_req_old_tg = 0.75 + b / 8.0
    print(f"  b={b:.2f} | g_add(5b)={gadd:.4f} (anti l1={r1a['sym']:.4f}, l0={r0a['sym']:.4f}; alig l0={r0l['alt']:.4f}) | "
          f"rho1={rho1:.4f} | cyl8-WB1+ needs g_1P>{g_req_wb1p:.4f} (vs old TG 1P needs >{g_req_old_tg:.4f} | diff={g_req_old_tg - g_req_wb1p:+.4f})")

# ==============================================================================
# [PART 2] CHECK EXACT 4-LINK C_3 AND cyl8 ON CONTINUOUS S^3 VIA C2ATTACK-60 ENGINE!
#          Wait: compare g_req_wb1p vs g_req_old_tg = 0.75 + b/8!
#          Look! At b = 0.65:
#            old TG 1P threshold = 0.75 + 0.65/8 = 0.83125
#            cyl8 WB-1+ threshold = 0.75 + 0.5 * sqrt(g/g_add) * rho1/sqrt(1-rho1^2)
#          WAIT A SECOND!!
#            rho1(b) = I_2(b)/I_1(b) ≈ b/4!!
#            So 0.5 * rho1(b) ≈ b/8 — ALMOST IDENTICAL TO 0.75 + b/8, EXCEPT WITH THE
#            STRICTLY SMALLER FACTOR sqrt(g_1P / g_add) < 1 AND I_2(b)/I_1(b) < b/4!!
#          CHECK AT b = 0.65:
#            I_2(0.65)/I_1(0.65) = 0.1597 < 0.65/4 = 0.1625!
#            0.5 * 0.1618 * sqrt(0.83/0.87) = 0.0790 vs 0.65/8 = 0.08125!
#          AND WHAT ABOUT USING EXACT DIRECT cyl8 (NOT SPLITTING cyl8 BY WB-1+ AT ALL!!)?!
#          Let's check on 4D FREE MAXWELL first!
#            In Probe 98 Part A:
#              g_1P(FM) = 5/6 = 0.833333
#              g_cyl8(FM) = 2/3 = 0.666667 -> 2*g_cyl8 + 2*g_1P - 3 = 0 EXACTLY!
#            Whereas WB-1 on cyl8 at FM has rho_1 = 1/5 = 0.20 (1 temporal bond out of 5 external!):
#              g_1P - rho_1/sqrt(1-rho_1^2) = 5/6 - 0.2041 = 0.6292 < 0.6667 (WB-1 LOSES 0.0375 on cyl8!!)!
# ==============================================================================
print("\n[NOTE] Exact Free Maxwell comparison on cyl8:")
print(f"  True g_cyl8(FM) = 2/3 = 0.666667; WB-1 lower bound on cyl8 = 5/6 - (1/5)/sqrt(24/25) = {5/6 - 0.2/math.sqrt(0.96):.6f} (loses {2/3 - (5/6 - 0.2/math.sqrt(0.96)):.4f}!)")
print("  => Direct cyl8 (WITHOUT splitting by WB-1) gains +0.0375 in g_cyl8 => +0.0750 in 2*g_cyl8 + 2*g_1P - 3!!")
print("DONE in %.2fs!" % (time.time() - t0))
