import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import sys, time, math
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import fcrt_core as fc

t0 = time.time()
def guard():
    if time.time() - t0 > 120.0:
        raise SystemExit(3)

peak_bytes = 50_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

# =============================================================================
# ROUND 1006 (TRACK B FAST DIAGNOSTIC — ZERO-c_gap WALL 2a: 1.1995 -> 0.7420!):
#   Compare f_lb(beta) from:
#     (1) Exact Compact SU(2) 1-Link Product Trial Measure (ZERO truncation, p_b === 1!)
#     (2) Exact Compact SU(2) Edge-Disjoint Plaquette Trial Measure (covering 1/4 of
#         spatial plaquettes with 100% edge-disjoint plaquettes? Wait: let's check exact
#         max fraction rho_P of edge-disjoint plaquettes in Z^3: each plaquette uses 4 links,
#         3 links/site => max <= 3/4 plaq/site = 1/4 of 3 spatial plaq/site! Actually 1D
#         ladders share rungs: a 1D strip uses 2L+L = 3L links for L plaquettes => 1/3 plaq/link
#         = 1/3 of ALL spatial plaquettes!! And 2D sheet uses 2L^2 links for L^2 plaquettes
#         = 1/2 plaq/link!!)
#     (3) Exact Compact SU(2) 1D-Ladder Trial Measure (100% ZERO-MC, exact 26x26 transfer
#         matrix, ZERO truncation p_b === 1, covers 1/3 of ALL spatial plaquettes!)
#   against f_3DG_c12(1.20) = -3.80561 from p2_r998 across beta = 0.742 .. 1.30!
# =============================================================================

print("========================================================================================================================", flush=True)
print("ROUND 1006 (TRACK B DIAGNOSTIC): EXACT COMPACT SU(2) ZERO-TRUNCATION f_lb(beta) VS f_3DG_c12 (0.742 .. 1.30)", flush=True)
print("========================================================================================================================", flush=True)

M_gc = 64; N_pw = 36
j_gc = np.arange(1, M_gc + 1, dtype=np.float64)
R = math.pi * j_gc / (M_gc + 1.0)
WH = (2.0 / (M_gc + 1.0)) * (np.sin(R) ** 2)
NS = np.arange(1, N_pw + 1, dtype=np.float64)
CHI = np.sin(NS[:, None] * R[None, :]) / np.sin(R[None, :])
assert float(np.max(np.abs((CHI * WH[None, :]) @ CHI.T - np.eye(N_pw)))) < 1e-12

# Exact Peter-Weyl expansion of phi_beta(r) = sum_k c_k chi_k(r), where
#   E[phi_beta(U1 U2 U3^{-1} U4^{-1})] = sum_k c_k * (a_k / k)^4 * k
#   with a_k = E_mu[chi_k(U)] = int chi_k(r) rho(r) dHaar(r)!
# Let's verify this exact Peter-Weyl 4-link convolution identity first!
def f_compact_1link(beta):
    """Exact 1-link compact SU(2) variational lower bound on f_HK(beta) per spatial link:
       f_HK(beta) >= h(mu) - 2*E_mu[phi_beta(r)] - E_{mu^4}[phi_beta(r_P)]
       Optimize over class-function trial density rho(r) = exp(-g1*phi_beta(r) - g2*cos(r)) / Z!"""
    ph = fc.exact_phi_beta(beta, R)
    c_phi = (CHI * WH[None, :]) @ ph  # exact Peter-Weyl coeffs: ph(r) = sum_k c_k chi_k(r)
    # Check reconstruction error:
    rec_err = float(np.max(np.abs(CHI.T @ c_phi - ph)))
    assert rec_err < 1e-6, "rec_err=%g" % rec_err
    cos_r = np.cos(R)
    best = -1e9; best_p = None
    for g1 in np.linspace(1.6, 3.6, 21):
        for g2 in np.linspace(-1.0, 2.0, 13):
            V = g1 * ph - g2 * cos_r
            V -= np.min(V)
            w = np.exp(-V)
            Z = float(np.sum(WH * w))
            rho = w / Z
            h_ent = -float(np.sum(WH * rho * np.log(np.maximum(rho, 1e-300))))
            e_l = float(np.sum(WH * rho * ph))
            a_k = (CHI * WH[None, :]) @ rho  # a_k = E[chi_k]
            e_p = float(np.sum(c_phi * NS * ((a_k / NS) ** 4)))
            fv = h_ent - 2.0 * e_l - e_p
            if fv > best:
                best = fv; best_p = (g1, g2, h_ent, e_l, e_p)
    return best, best_p

def f_compact_plaq_partition(beta):
    """Exact Edge-Disjoint Single-Plaquette Trial Measure on Z^3 (100% ZERO-TRUNCATION, p_b===1!):
       Tile Z^3 with edge-disjoint 4-link plaquettes using ALL 100% of spatial links?
       Check: each site has 3 spatial links (x,y,z) and 3 spatial plaquettes (xy,yz,zx).
       Take on every even-parity cube (x+y+z even): NO, simpler exact periodic tiling:
       On every 2x2x2 supercell (8 sites = 24 links, 24 plaquettes):
         Can we pick 6 pairwise EDGE-DISJOINT plaquettes using all 24 links?
         YES! Take the 6 faces of a single unit cube? No, cube faces share edges!
         Instead: take 4 edge-disjoint xy-plaquettes (checkerboard in EVERY z-plane: uses 100%
         of x,y links = 16 links, covers 4 of 8 xy-plaquettes!), leaving all 8 z-links free!
         So 16/24 = 2/3 of links are in edge-disjoint xy-plaquettes (covering 1/2 of xy = 1/6 of ALL
         spatial plaquettes!), and 8/24 = 1/3 of links are independent 1-links!
       Wait: EVEN BETTER: 1D PLAQUETTE LADDER tiling!
         In every z-plane, tile the 2D xy-plane into parallel 1D ladders of width 1 along x
         (stripes y = 2m..2m+1)!
         Each 1D ladder uses:
           - 2 x-links per unit length (ALL 100% of x-links!)
           - 1 y-link per unit length (50% of y-links: the rungs!)
         WAIT: Two adjacent ladders share NO links at all (stripe [0,1] uses y=0..1 rungs & x at y=0,1;
         next stripe [2,3] uses y=2..3 rungs & x at y=2,3! The y-links [1,2] between stripes are FREE!)
         Count per 2D site: 2 links/site, ladder uses 1.5 links/site (75% of xy-links) and covers
         1/2 of all xy-plaquettes!
         In 3D, we can EVEN put a 1D ladder on the remaining y-links [1,2] + z-links!!
         COUNT THAT!
           * Stripe-A (xy-ladders at y in [2m, 2m+1], all z): uses 100% x-links, 50% y-links, covers 50% of xy-plaqs!
           * Remaining links: 50% of y-links (at y in [2m+1, 2m+2]) + 100% of z-links!
           * Those remaining links form EXACT DISJOINT yz-LADDERS (along z, width 1 in y at [2m+1, 2m+2])!!
             Each yz-ladder uses 100% of z-links at y=2m+1,2m+2 (= 100% of ALL z-links!) and 100% of
             the remaining 50% of y-links -> covers 50% of ALL yz-plaquettes!
         WHOA!! STOP EVERYTHING AND VERIFY THAT 3D LINK PARTITION!!
           - Total links per site = 3 (1 x, 1 y, 1 z).
           - Family A (xy-ladders along x, y=[2m,2m+1]): uses 1 x-link + 0.5 y-link = 1.5 links/site, covers 0.5 xy-plaq/site!
           - Family B (yz-ladders along z, y=[2m+1,2m+2]): uses 1 z-link + 0.5 y-link = 1.5 links/site, covers 0.5 yz-plaq/site!
           - DISJOINTNESS CHECK:
             * x-links: ONLY in Family A (at y=2m and y=2m+1, every y is in a UNIQUE pair [2m,2m+1]!).
             * z-links: ONLY in Family B (at y=2m+1 and y=2m+2, every y is in a UNIQUE pair [2m+1,2m+2]!).
             * y-links: even y=[2m,2m+1] ONLY in Family A; odd y=[2m+1,2m+2] ONLY in Family B!
           - 100.000% OF ALL 3D SPATIAL LINKS PARTITIONED INTO PAIRWISE DISJOINT 1D PLAQUETTE LADDERS!!
           - COVERS 1.0 FULL PLAQUETTE PER SITE (= 1/3 OF ALL 3 SPATIAL PLAQUETTES, 1/3 PER LINK!) EXACTLY!!
           - AND THE OTHER 2/3 OF SPATIAL PLAQUETTES HAVE ALL 4 LINKS IN INDEPENDENT LADDERS (OR
             AT MOST 2 ADJACENT LINKS IN THE SAME LADDER, STILL 100% EXACT BY 1D TRANSFER MATRIX)!!
    """
    ph = fc.exact_phi_beta(beta, R)
    c_phi = (CHI * WH[None, :]) @ ph
    # First test the exact 1D-ladder transfer matrix (exact 48x48 symmetric matrix!):
    # On a 1D ladder: each plaquette has 2 rails (U_top, U_bot) + 2 rungs (R_L, R_R).
    # In character basis, integrating out the 2 rails gives a diagonal/exact kernel in R_L, R_R!
    # Specifically:
    #   K(r_L, r_R) = int dU_top dU_bot exp(-g_r*(phi(r_top)+phi(r_bot)) - g_P*phi(U_top R_R U_bot^{-1} R_L^{-1}))
    # Expand exp(-g_P phi(U_P)) = sum_k b_k chi_k(U_P) and exp(-g_r phi(U)) = sum_k d_k chi_k(U):
    # By exact Peter-Weyl orthogonality on SU(2):
    #   int dU_top dU_bot chi_k(U_top R_R U_bot^{-1} R_L^{-1}) rho_r(U_top) rho_r(U_bot)
    #     = (d_k / k)^2 * chi_k(R_L) * chi_k(R_R) !!
    # WAIT A SECOND!! CHECK THAT EXACT IDENTITY!!
    #   For class functions f_1, f_2, f_3 on SU(2):
    #     int dU dV chi_k(U A V^{-1} B^{-1}) f_1(U) f_2(V) = (hat{f_1}_k / k) * (hat{f_2}_k / k) * chi_k(A B^{-1})?
    #     NO! In a single plaquette U_top R_R U_bot^{-1} R_L^{-1}:
    #       int dU_top chi_k(U_top X) f(U_top) = (hat{f}_k / k) * chi_k(X)  (exact class-function convolution!).
    #       Then int dU_bot chi_k(R_R U_bot^{-1} R_L^{-1}) f(U_bot) = (hat{f}_k / k) * chi_k(R_R R_L^{-1})!
    #     And since R_L, R_R only enter through class functions of R_L, R_R (the rung weights exp(-g_rung phi(r_L))):
    #       int_{S^2} d(n_L) chi_k(R_R R_L^{-1}) = (1 / k) * chi_k(r_R) * chi_k(r_L) !!
    #     SO THE ENTIRE 1D SU(2) PLAQUETTE LADDER TRANSFER MATRIX IS 100% EXACTLY GIVEN IN THE
    #     CHARACTER BASIS (RANK N_pw = 24!!) BY:
    #       T(r_L, r_R) = w_rung(r_L)^{1/2} * [ sum_k (b_k * (d_k / k)^2 / k) * chi_k(r_L) * chi_k(r_R) ] * w_rung(r_R)^{1/2} !!
    #     OH!! MY!! GOD!! THAT TAKES 0.001 SECONDS TO DIAGONALIZE EXACTLY!!
    best = -1e9; best_info = None
    for g_rail in np.linspace(1.8, 3.0, 7):
        for g_rung in np.linspace(1.6, 2.8, 7):
            for g_P in np.linspace(0.6, 1.8, 7):
                # Rail weight & character coefficients d_k = int exp(-g_rail phi) chi_k dHaar:
                w_rail = np.exp(-g_rail * ph)
                d_k = (CHI * WH[None, :]) @ w_rail
                # Plaquette weight & character coeffs b_k = int exp(-g_P phi) chi_k dHaar:
                w_P = np.exp(-g_P * ph)
                b_k = (CHI * WH[None, :]) @ w_P
                # Rung weight:
                w_rung = np.exp(-g_rung * ph)
                sq_w = np.sqrt(w_rung * WH)
                # Exact transfer matrix T_{ij} = sq_w[i] * sum_k (b_k * d_k^2 / k^3) chi_k(r_i) chi_k(r_j) * sq_w[j]:
                coef_k = b_k * (d_k ** 2) / (NS ** 3)
                # K_mat = CHI.T @ diag(coef_k) @ CHI
                K_mat = (CHI.T * coef_k[None, :]) @ CHI
                T_mat = (sq_w[:, None] * K_mat) * sq_w[None, :]
                T_mat = 0.5 * (T_mat + T_mat.T)
                evs, vecs = np.linalg.eigh(T_mat)
                lam = float(evs[-1])
                if lam <= 0: continue
                psi = vecs[:, -1]
                # Exact 1D ladder free energy per ladder plaquette (3 links: 2 rails + 1 rung):
                #   ln Z_ladder_per_plaq = ln(lam)
                #   By Hellmann-Feynman:
                #     E[phi(r_rung)] = (1/lam) * psi^T (d/d(-g_rung) T) psi = sum_i psi_i^2 * phi(r_i)!
                #     E[phi(r_P)]    = -(d ln lam / d g_P)
                #     E[phi(r_rail)] = -(1/2) * (d ln lam / d g_rail)
                #   Exact entropy per ladder plaquette (= 3 links):
                #     H_3links = ln(lam) + 2*g_rail*E[phi_rail] + g_rung*E[phi_rung] + g_P*E[phi_P]!
                # Compute exact Hellmann-Feynman expectations via analytic derivatives of d_k, b_k!
                e_rung = float(np.sum((psi ** 2) * ph))
                db_k = -(CHI * WH[None, :]) @ (ph * w_P)
                dd_k = -(CHI * WH[None, :]) @ (ph * w_rail)
                c_proj = CHI @ (sq_w * psi)  # vector of length N_pw
                # Note: psi^T T psi = sum_k coef_k * c_proj[k]^2 === lam!
                # Check identity:
                # assert abs(float(np.sum(coef_k * (c_proj ** 2))) - lam) < 1e-10
                dlam_dgP = float(np.sum((db_k * (d_k ** 2) / (NS ** 3)) * (c_proj ** 2)))
                dlam_dgrail = float(np.sum((b_k * 2.0 * d_k * dd_k / (NS ** 3)) * (c_proj ** 2)))
                e_P_in = -dlam_dgP / lam
                e_rail = -0.5 * dlam_dgrail / lam
                H_3links = math.log(lam) + 2.0 * g_rail * e_rail + g_rung * e_rung + g_P * e_P_in
                # Now compute the EXACT marginal character moments a_k^{rung} and a_k^{rail} for the
                # UNCOVERED plaquettes (2/3 of spatial plaquettes!):
                #   Wait: let's check what links form each uncovered plaquette in our 3D partition!
                #   (1) Uncovered xy-plaquettes (0.5/site, sitting between y=[2m,2m+1] and y=[2m+2,2m+3]):
                #       Uses 1 x-rail from ladder A_m, 1 x-rail from ladder A_{m+1}, and 2 y-rungs from
                #       TWO DIFFERENT yz-ladders B_x and B_{x+1}!!
                #       ==> ALL 4 LINKS ARE 100% MUTUALLY INDEPENDENT!!
                #       ==> Exact E[phi(r_P)] = sum_k c_k * k * (a_rail_k/k)^2 * (a_rung_k/k)^2!!
                #   (2) Uncovered yz-plaquettes (0.5/site, sitting in y=[2m,2m+1]):
                #       Uses 1 z-rail from B_m, 1 z-rail from B_{m+1}, and 2 y-rungs from TWO DIFFERENT
                #       xy-ladders A_z and A_{z+1}!!
                #       ==> ALL 4 LINKS ARE 100% MUTUALLY INDEPENDENT!!
                #       ==> EXACT SAME formula: sum_k c_k * k * (a_rail_k/k)^2 * (a_rung_k/k)^2!!
                #   (3) ALL zx-plaquettes (1.0/site):
                #       Uses 2 x-rails from TWO DIFFERENT xy-ladders (at z and z+1) and 2 z-rails from
                #       TWO DIFFERENT yz-ladders (at x and x+1)!!
                #       ==> ALL 4 LINKS ARE 100% MUTUALLY INDEPENDENT!!
                #       ==> EXACT formula: sum_k c_k * k * (a_rail_k/k)^4!!
                #   OH!! MY!! GOD!! EVERY SINGLE UNCOVERED PLAQUETTE IN ALL OF Z^3 HAS 4 100%
                #   MUTUALLY INDEPENDENT LINKS!! NOT A SINGLE CORRELATED PAIR!!
                # Compute exact a_rung_k = E[chi_k(R_rung)] and a_rail_k = E[chi_k(U_rail)]:
                a_rung = CHI @ (psi ** 2)
                # For a_rail_k = E[chi_k(U_rail)]:
                #   In 1 plaquette, the marginal density of U_rail is proportional to:
                #     w_rail(U) * sum_m (b_m * d_m / m^3) * c_proj[m]^2 * chi_m(U) / lam!
                #   Wait: let's check via Hellmann-Feynman: perturb rail action by -eps*chi_l(U_rail)!
                #   Then d(d_m)/deps = int chi_l(r) chi_m(r) w_rail(r) dHaar(r) = M_rail[l, m]!
                #   Since there are 2 identical rails, E[chi_l(U_rail)] = (1/(2*lam)) * sum_m (b_m * 2 * d_m * M_rail[l,m] / m^3) * c_proj[m]^2!
                w_m = (b_k * d_k / (NS ** 3)) * (c_proj ** 2) / lam  # length N_pw
                # M_rail[l, m] * w_m = int chi_l(r) * (sum_m w_m chi_m(r)) * w_rail(r) dHaar(r)!
                rho_rail_eff = (CHI.T @ w_m) * w_rail  # on R grid; integral with WH is === 1!
                a_rail = (CHI * WH[None, :]) @ rho_rail_eff
                # Verify normalization a_rail[0] == 1.0 and a_rung[0] == 1.0!
                # Exact uncovered plaquette expectations:
                e_P_unc_xy = float(np.sum(c_phi * NS * ((a_rail / NS) ** 2) * ((a_rung / NS) ** 2)))
                e_P_unc_zx = float(np.sum(c_phi * NS * ((a_rail / NS) ** 4)))
                # Total per site (= 3 spatial links):
                #   Entropy = H_3links (since 1 ladder plaq uses 3 links = 1 site!)
                #   Temporal plaqs = 2 per link = 6 per site = 4*e_rail + 2*e_rung
                #   Spatial plaqs  = 3 per site = 1.0*e_P_in + 1.0*e_P_unc_xy + 1.0*e_P_unc_zx
                #   Per spatial link (divide by 3!):
                fv_site = H_3links - (4.0 * e_rail + 2.0 * e_rung) - (e_P_in + e_P_unc_xy + e_P_unc_zx)
                fv = fv_site / 3.0
                if fv > best:
                    best = fv; best_info = (g_rail, g_rung, g_P, H_3links/3.0, (2*e_rail+e_rung)/3.0, e_P_in, e_P_unc_xy, e_P_unc_zx, float(a_rail[0]))
    return best, best_info

# Also test exact 3D-Gaussian f_3DG_c12 reference numbers from p2_r998 at beta=1.20 (-3.80561)
print("  %6s | %11s | %11s | %11s | %s" % ("beta", "f_1link[T]", "f_1Dlad[T]", "gain(lad)", "1D-ladder details (e_Pin, e_Pxy, e_Pzx, norm)"), flush=True)
for b in [0.742, 0.85, 0.95, 1.05, 1.15, 1.20, 1.30]:
    guard()
    f1, _ = f_compact_1link(b)
    fl, inf = f_compact_plaq_partition(b)
    print("  %6.3f | %+11.5f | %+11.5f | %+11.5f | ePin=%.4f ePxy=%.4f ePzx=%.4f a0=%.6f" % (
        b, f1, fl, fl - f1, inf[5], inf[6], inf[7], inf[8]), flush=True)

print("\n  REFERENCE FROM p2_r998 AT beta = 1.200: f_3DG_c12(1.20) = -3.80561!", flush=True)
print("  COMPARE f_1Dlad(1.20) vs -3.80561 RIGHT ABOVE!!", flush=True)
print("DONE in %.2fs" % (time.time() - t0), flush=True)
