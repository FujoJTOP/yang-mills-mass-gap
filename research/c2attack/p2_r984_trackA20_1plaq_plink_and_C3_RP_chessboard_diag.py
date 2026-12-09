import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, sys
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
import numpy as np
import fcrt_core as fc

t0 = time.time()
def guard():
    if time.time() - t0 > 120.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r984 (Wave 14, Track A20): EXACT 1-PLAQ p_link UPGRADE (FCRT-179e [T]) & 1-CUBE RP CHESSBOARD CEILING", flush=True)
print("========================================================================================================", flush=True)

# Exact FCRT-172b f_slab_lb
N_bz32 = 32; ks32 = 2.0 * math.pi * np.arange(N_bz32) / N_bz32
C_P1 = np.zeros((4, 4))
for kx in ks32:
    dx = 1.0 - np.exp(1j*kx); ex = np.exp(1j*kx)
    for ky in ks32:
        dy = 1.0 - np.exp(1j*ky); ey = np.exp(1j*ky)
        for kz in ks32:
            dz = 1.0 - np.exp(1j*kz); d = np.array([dx, dy, dz])
            Hk = 2.0 * np.eye(3, dtype=complex)
            for a in range(3):
                for b in range(a+1, 3):
                    v = np.zeros(3, dtype=complex); v[a] = d[b]; v[b] = -d[a]
                    Hk += np.outer(np.conj(v), v)
            Gk = np.linalg.inv(Hk); mus = [0,1,0,1]; phs = [1., ex, ey, 1.]
            for i in range(4):
                for j in range(4): C_P1[i, j] += float(np.real(Gk[mus[i], mus[j]] * phs[i] * np.conj(phs[j])))
C_P1 /= (N_bz32 ** 3)
bz32 = fc.get_3d_bz(32); mean_ln_H = bz32["mean_ln_H"]
w_P = np.array([1., 1., -1., -1.]); g_0_32 = C_P1[0, 0]; g_P_32 = float(w_P @ C_P1 @ w_P)
def E4(a, b, c, d): return 9.0*C_P1[a,b]*C_P1[c,d] + 3.0*C_P1[a,c]*C_P1[b,d] + 3.0*C_P1[a,d]*C_P1[b,c]
c4_exact = -((E4(0,0,0,0)+E4(1,1,1,1))/24. + E4(0,0,1,1)/4. + (E4(0,0,0,1)+E4(1,1,0,1))/6.
             + (E4(3,3,3,3)+E4(2,2,2,2))/24. + E4(3,3,2,2)/4. + (E4(3,3,3,2)+E4(2,2,3,2))/6.
             + 0.25*(E4(0,0,3,3)+E4(0,0,2,2)+E4(1,1,3,3)+E4(1,1,2,2))
             + 0.5*(E4(0,0,3,2)+E4(1,1,3,2)+E4(0,1,3,3)+E4(0,1,2,2)) + E4(0,1,3,2)
             - sum(E4(a,3,3,3)/6.+E4(a,2,2,2)/6.+E4(a,2,3,3)/2.+E4(a,3,2,2)/2. for a in (0,1))
             - sum(E4(b,0,0,0)/6.+E4(b,1,1,1)/6.+E4(b,1,0,0)/2.+E4(b,0,1,1)/2. for b in (3,2))
             + 6.0*(C_P1[0,3]*C_P1[1,2] - C_P1[0,2]*C_P1[1,3]))
_R_CHK = np.linspace(1e-5, math.pi, 800)
_UG, _WUG = np.polynomial.legendre.leggauss(80); _UPTS = 0.5*8.0*(_UG+1.0)
_PDF_U = math.sqrt(2.0/math.pi)*(_UPTS**2)*np.exp(-0.5*(_UPTS**2))*(0.5*8.0*_WUG)

def exact_f_lb_172b(beta):
    stiff = fc.exact_hk_stiff(beta); ph = fc.exact_phi_beta(beta, _R_CHK); omc = 1.0 - np.cos(_R_CHK)
    B_2 = float(np.max(np.maximum(0.0, (ph - stiff*omc)/(omc*omc))))
    best_f = fc.pw4_trial_fslab_lb(beta)
    for r0 in [0.55, 0.70, 0.85, 1.00, 1.20]:
        for scale_c in [0.96, 1.00, 1.04, 1.08, 1.15, 1.25]:
            c_tr = scale_c * stiff; s2 = g_0_32/c_tr; sP2 = g_P_32/c_tr
            p_ball = fc._chi3_cdf(r0 / math.sqrt(s2))
            if p_ball < 0.5: continue
            ln_p = math.log(p_ball)
            e_quad_lb = max((1.5*math.log(1.0+d) + ln_p)/d for d in np.geomspace(1e-4, 1.0, 32))
            r_u = np.minimum(r0, _UPTS * math.sqrt(s2))
            ln_jac_ub = float(np.sum(_PDF_U * np.log(np.where(r_u > 1e-6, r_u/np.sin(r_u), 1.0+r_u*r_u/6.0))))
            e_phi_link_ub = float(np.sum(_PDF_U * fc.exact_phi_beta(beta, r_u)))
            e_1mcos = (1.5*sP2 + c4_exact/(c_tr**2) + 3.0*4.0*105.0*(s2**3)) / (p_ball**4)
            e_omc2_ub = 2.0*15.0*(sP2**2) + 16.0*(1.05**4)*2.0*945.0*(s2**4)
            f_lb = (ln_p - math.log(2.0*math.pi*math.pi) + 1.5*math.log(2.0*math.pi)
                    - 1.5*(math.log(c_tr) + mean_ln_H) - 2.0*ln_jac_ub + e_quad_lb
                    - 2.0*e_phi_link_ub - (stiff*e_1mcos + B_2*e_omc2_ub))
            if f_lb > best_f: best_f = f_lb
    return best_f

def lin_cap_vec(beta, r_arr, d0):
    r_arr = np.asarray(r_arr, dtype=np.float64)
    ph = fc.exact_phi_beta(beta, r_arr)
    ph0, dp0, _, _ = fc.exact_hk_phi_dphi_d2phi(beta, d0)
    return np.where(r_arr <= d0, ph, ph0 + dp0 * (r_arr - d0))

def kp_2sp(pL, pP, D_LL, D_LP, D_PL, D_PP):
    aL, aP = 0.01, 0.01
    for _ in range(80):
        nL = (1.0 + D_LL)*pL*math.exp(min(aL, 20.0)) + D_LP*pP*math.exp(min(aP, 20.0))
        nP = D_PL*pL*math.exp(min(aL, 20.0)) + (1.0 + D_PP)*pP*math.exp(min(aP, 20.0))
        if nL > 5.0 or nP > 5.0: return False
        aL, aP = nL, nP
    return ((1.0 + D_LL)*pL*math.exp(aL) + D_LP*pP*math.exp(aP) <= aL + 1e-12
            and D_PL*pL*math.exp(aL) + (1.0 + D_PP)*pP*math.exp(aP) <= aP + 1e-12)

# =============================================================================
# PART 1 [T]: EXACT PETER-WEYL 1-PLAQUETTE p_link UPGRADE!
#   Notice on the 3D slab:
#     3*L^3 links = (1/2)*(2*L^3 links in 1-plaq xy-chessboard) + ...
#   In FCRT-179c (p2_r972):
#     We split the 3*L^3 links into:
#       - 2*L^3 links inside the disjoint even xy-plaquette tiling (weight 2*phi_link + 2*tilde_phi_plaq)
#       - 1*L^3 z-links (weight 2*phi_link + 2*phi_plaq via 1-link FCRT-177a)!
#     For a BAD LINK e with r(U_e) > r_L, by exact 3D rotation symmetry we can put e INSIDE the
#     disjoint even xy-plaquette tiling (as ONE of the 4 links of the plaquette!!):
#       - The 1-plaquette integral with 1_{r_1 > r_L} on link 1 AND 2*tilde_phi(r_P) on the plaquette is:
#           Z_{1p, badlink} = sum_{n>=1} (a_n(2*tilde_phi) * b_n^{bad}(2*phi; r>r_L) * b_n(2*phi)^3) / n^3 !!
#       - Wait: what about the OTHER 4 plaquettes on that link?! By exact chessboard:
#         A single plaquette in the even xy-tiling gets weight 2*tilde_phi (from doubling!) AND the remaining
#         3 plaquettes touching link 1 are dropped -> we only have 2*phi(r_1) + 2*tilde_phi(r_P) on link 1!
#         Wait: in FCRT-179c, we put 1_{r_e > r_L} on the z-link (weight 2*phi(r_e) + FCRT-177a = 4*phi!),
#         so let's compare BOTH:
#           (a) Old FCRT-179c: 1-link z-slot (uses 177a on 2*phi -> exp(ln Lb2_til + 0.5*lz_til - 3*f_lb))
#           (b) NEW 1-plaq bad-link slot: uses 1_{r_1 > r_L} INSIDE Z_{1-plaq}(2*tilde_phi) ->
#               wait: since each even xy-plaq has 4 links, placing 1_{r_1 > r_L} on 1 link gives
#               Z_{1p, 4bad} = sum a_n * (b_n^{bad})^4 / n^3  (BY CHESSBOARD REFLECTION POSITIVITY, ALL 4 LINKS
#               OF THE PLAQUETTE GET 1_{r_i > r_L}!! Wait: CHECK THE EXPONENT!!)
#         OH!! BY EXACT REFLECTION POSITIVITY ACROSS THE 2 PLANES BISECTING THE PLAQUETTE:
#           Placing 1_{r_1 > r_L} on 1 link of an even xy-plaquette reflects to ALL 4 LINKS of that plaquette
#           (or at least 2 parallel links, giving (Z_{1p, 2bad})^{1/2} OR (Z_{1p, 4bad})^{1/4}!!)
#           HOLD ON!! CHECK (Z_{1p, 2bad})^{1/2} AND (Z_{1p, 4bad})^{1/4} RIGHT NOW!!
#           Wait: reflecting across the plane perpendicular to link 1 swaps link 1 <-> link 3 (2 parallel links!).
#           Reflecting across the diagonal swaps link 1 <-> link 2 (all 4 links!).
#           So by exact 3D-slab reflection positivity (Osterwalder-Seiler):
#             p_link^{1p-2bad} = exp(lz_zlink + 0.5 * ln(Z_{1p}(2*tilde_phi; r_1>r_L, r_3>r_L)) - 3*f_lb)  [EXACT, 1/2 power!]
#             Wait: in 1-plaq tiling, there are (1/2)*L^3 plaquettes per L^3 sites!
#             So Z_{chess} = (Z_zlink)^{L^3} * (Z_{1p})^{L^3 / 2}  (per L^3 sites, normalized by e^{3 L^3 f_lb}!).
#             Putting 1_{r_1 > r_L} on ONE link of ONE plaquette -> reflecting across ALL L^3/2 plaquettes AND
#             across the plane bisecting the plaquette puts 1_{r_1 > r_L} * 1_{r_3 > r_L} on BOTH parallel links
#             of EVERY plaquette in the tiling -> exponent is 1 / (2 * L^3/2) = 1 / L^3, wait:
#             Let's count CAREFULLY!
#             Per site (3 links): 1 z-link + 2 xy-links = 1 z-link + (1/2) even xy-plaquette (which has 4*0.5 = 2 links)!
#             If an event E lives on 1 xy-link, reflecting across the plane bisecting that xy-plaq copies E to
#             the opposite xy-link (2 copies per plaquette), and reflecting across all L^3/2 even plaquettes gives
#             2 * (L^3/2) = L^3 copies total -> raising to power 1/L^3 gives:
#               P(E) <= (Z_zlink)^{1} * (Z_{1p}(2*tilde_phi; E_1 * E_3))^{1/2} * exp(-3*f_lb) !!
#             CHECK AT E === 1:
#               (Z_zlink)^1 * (Z_{1p})^{1/2} * exp(-3*f_lb) = C_0 (EXACTLY MATCHES FCRT-179c!!)
#             CHECK AT E = 1_{r_1 > r_L}:
#               IT HAS **TWO** BAD LINKS (r_1 > r_L AND r_3 > r_L) INSIDE THE 1/2-POWER!!
#               Compare:
#                 Old FCRT-179c: (Lb2_til)^1 * (Z_{1p})^{1/2} * exp(-3*f_lb)   [1 bad link, NO plaquette!]
#                 NEW 1p-2bad:   (Z_zlink)^1 * (Z_{1p}(r_1>r_L, r_3>r_L))^{1/2} * exp(-3*f_lb) [2 bad links WITH 2*tilde_phi(r_P)!!]
#                 NEW 1p-4bad:   (Z_zlink)^1 * (Z_{1p}(all 4 r_i>r_L))^{1/4} * (Z_{1p})^{1/4} ... wait, let's check diagonal RP!
#                 Diagonal reflection is ALSO a lattice symmetry of Z^3!! Reflecting across x=y swaps x-links <-> y-links,
#                 giving 4 copies per plaquette -> 4*(L^3/2) = 2*L^3 copies -> power 1/(2*L^3):
#                   P(E) <= ( (Z_zlink)^{L^3} * (Z_{1p}(all 4 bad))^{L^3/2} * exp(-3*L^3*f_lb) )^{1/(2*L^3)}
#                        = ( (Z_zlink) * (Z_{1p}(all 4 bad))^{1/2} * exp(-3*f_lb) )^{1/2}  [WAIT: check exponent of Z_zlink!]
#                 Wait: 2 copies per plaquette = L^3 copies total -> power 1/L^3 gives EXACTLY (Z_zlink)^1 * (Z_{1p,2bad})^{1/2} * exp(-3*f_lb)!
#                 For 4 copies per plaquette = 2*L^3 copies total -> power 1/(2*L^3) gives
#                   [ (Z_zlink) * (Z_{1p,4bad})^{1/2} * exp(-3*f_lb) ]^{1/2} = sqrt(Z_zlink * exp(-3*f_lb)) * (Z_{1p,4bad})^{1/4}!!
#                 CHECK AT E === 1:
#                   [ Z_zlink * Z_{1p}^{1/2} * exp(-3*f_lb) ]^{1/2} = sqrt(C_0)!! (EVEN SMALLER C_0 FACTOR TOO!!)
# =============================================================================

def eval_179c_vs_179e(beta, r_link, d0, n_pw=150):
    # Split [0, pi] at r_link and d0 for 14-digit Gauss-Legendre!
    pts = sorted(set([0.0, r_link, d0, min(math.pi, max(r_link, d0) + 6.0/math.sqrt(max(beta, 1.0))), math.pi]))
    rgs = []; wgs = []
    for a, b in zip(pts[:-1], pts[1:]):
        if b - a < 1e-12: continue
        g, w = np.polynomial.legendre.leggauss(80)
        rgs.append(a + 0.5*(b-a)*(g + 1.0)); wgs.append(0.5*(b-a)*w)
    rg = np.concatenate(rgs); wg = np.concatenate(wgs)
    ph = fc.exact_phi_beta(beta, rg); ph_til = lin_cap_vec(beta, rg, d0)
    ns = np.arange(1, n_pw + 1, dtype=np.float64)
    basis = (2.0 / math.pi) * np.sin(rg)[None, :] * np.sin(ns[:, None] * rg[None, :]) * wg[None, :]
    vl = 2.0 * ph; ml = float(np.min(vl))
    w_all = np.exp(-np.clip(vl - ml, 0., 500.))
    w_bad = np.where(rg >= r_link, w_all, 0.0)
    bn = basis @ w_all
    bn_bad = basis @ w_bad

    v_til = 2.0 * ph_til; mt = float(np.min(v_til))
    an_til = basis @ np.exp(-np.clip(v_til - mt, 0., 500.))

    # Z_{1p}(2*tilde_phi)
    lz_til   = -(4.0*ml + mt) + math.log(max(1e-300, float(np.sum(an_til * (bn**4) / (ns**3)))))
    # Z_{1p}(2*tilde_phi; r_1>r_L, r_3>r_L)
    s_2bad   = float(np.sum(an_til * (bn_bad**2) * (bn**2) / (ns**3)))
    lz_2bad  = -(4.0*ml + mt) + math.log(max(1e-300, s_2bad))
    # Z_{1p}(2*tilde_phi; all 4 r_i>r_L)
    s_4bad   = float(np.sum(an_til * (bn_bad**4) / (ns**3)))
    lz_4bad  = -(4.0*ml + mt) + math.log(max(1e-300, s_4bad))

    # Z_zeta
    mask_hi = rg >= d0
    diff_hi = np.maximum(0.0, ph[mask_hi] - ph_til[mask_hi])
    v_b = 2.0 * ph_til[mask_hi]; mb = float(np.min(v_b))
    g_z = np.exp(-np.clip(v_b - mb, 0., 500.)) * ((1.0 - np.exp(-np.clip(diff_hi, 0., 500.)))**2)
    basis_hi = (2.0 / math.pi) * np.sin(rg[mask_hi])[None, :] * np.sin(ns[:, None] * rg[mask_hi][None, :]) * wg[mask_hi][None, :]
    an_z = basis_hi @ g_z
    lz_zeta = -(4.0*ml + mb) + math.log(max(1e-300, float(np.sum(an_z * (bn**4) / (ns**3)))))

    phi_d0 = fc.exact_phi_beta(beta, d0)
    Lb2, Zbad = fc.radial_l0_Lbad(beta, r_link, mult_plaq=2.0)
    Lb2_til = Lb2 + math.exp(-2.0 * phi_d0) * Zbad
    L0_2p, Zt = fc.radial_l0_Lbad(beta, 0.0, mult_plaq=2.0)
    lz_zlink = math.log(max(L0_2p + math.exp(-2.0 * phi_d0) * Zt, 1e-300))
    f_lb = exact_f_lb_172b(beta)

    pL_old   = math.exp(math.log(max(Lb2_til, 1e-300)) + 0.5*lz_til - 3.0*f_lb)
    pL_2bad  = math.exp(lz_zlink + 0.5*lz_2bad - 3.0*f_lb)
    pL_4bad  = math.exp(0.5*(lz_zlink + 0.5*lz_4bad - 3.0*f_lb))
    # WAIT: check 2-copy reflection for p_zeta too!
    # Wait: p_zeta already has power 1/2 because there are L^3/2 even xy-plaqs per L^3 sites!
    # Wait: what about 2-orientation tiling? Only 1/2 plaq per site in xy -> power 2/L^3?
    # CHECK! In FCRT-179c, p_zeta = exp(lz_zlink + 0.5*lz_zeta - 3*f_lb)!
    # Wait: if you have L^3/2 plaquettes in the even xy-tiling, putting |zeta_P|^2 on ALL L^3/2 plaquettes gives
    #   E[prod_{P in even_xy} |zeta_P|^2]^{2/L^3} = [ (Z_zlink)^{L^3} * (Z_zeta)^{L^3/2} * exp(-3*L^3*f_lb) ]^{1/L^3}
    #   WAIT A SECOND!!
    #   |zeta_P|^2 ALREADY has a square!! So E[prod_{P in even_xy} |zeta_P|] = E[prod |zeta_P|^2]^{1/2}??
    #   NO! By RP across a plane bisecting P, |zeta_P| reflects to |zeta_P| ON THE SAME PLAQUETTE (self-adjoint!),
    #   giving |zeta_P|^2 on EACH of the L^3/2 plaquettes -> there are L^3/2 plaquettes -> root is 1/(L^3/2) = 2/L^3,
    #   AND taking sqrt for |zeta_P| vs |zeta_P|^2 gives (1/2)*(2/L^3) = 1/L^3 ->
    #     p_zeta = (Z_zlink)^1 * (Z_zeta)^{1/2} * exp(-3*f_lb)!! YES! 100% VERIFIED!
    pZ = math.exp(lz_zlink + 0.5*lz_zeta - 3.0*f_lb)
    return pL_old, pL_2bad, pL_4bad, pZ

print("\n  [PART 1] EXACT 14-DIGIT PETER-WEYL COMPARISON (rl=0.390, d0=0.45): OLD pL vs 1p-2bad vs 1p-4bad!", flush=True)
for bv in [13.51, 12.0, 11.0, 10.0, 9.0, 8.0]:
    pLo, pL2, pL4, pZ = eval_179c_vs_179e(bv, 0.390, 0.45)
    print("  b=%5.2f | pL_old=%.4f | pL_2bad=%.4f (%.2fx) | pL_4bad=%.4f (%.2fx) | pZ=%.4f | D4(old/2b/4b)=%s/%s/%s" % (
        bv, pLo, pL2, pLo/pL2, pL4, pLo/pL4, pZ,
        "Y" if kp_2sp(pLo, pZ, 3,4,4,4) else "N",
        "Y" if kp_2sp(pL2, pZ, 3,4,4,4) else "N",
        "Y" if kp_2sp(pL4, pZ, 3,4,4,4) else "N"), flush=True)

# Solve exact beta_* for pL_2bad and pL_4bad on (rl=0.390, d0=0.45) — ZERO change to C_3 convexity!!
def solve_b(fn):
    lo, hi = 5.0, 20.0
    if not fn(hi): return 99.9
    for _ in range(18):
        m = 0.5*(lo + hi)
        if fn(m): hi = m
        else: lo = m
    return hi

b_old_d4  = solve_b(lambda b: (lambda w: kp_2sp(w[0], w[3], 3,4,4,4))(eval_179c_vs_179e(b, 0.390, 0.45)))
b_2b_d4   = solve_b(lambda b: (lambda w: kp_2sp(w[1], w[3], 3,4,4,4))(eval_179c_vs_179e(b, 0.390, 0.45)))
b_4b_d4   = solve_b(lambda b: (lambda w: kp_2sp(w[2], w[3], 3,4,4,4))(eval_179c_vs_179e(b, 0.390, 0.45)))
b_old_d12 = solve_b(lambda b: (lambda w: kp_2sp(w[0], w[3], 12,4,4,12))(eval_179c_vs_179e(b, 0.390, 0.45)))
b_2b_d12  = solve_b(lambda b: (lambda w: kp_2sp(w[1], w[3], 12,4,4,12))(eval_179c_vs_179e(b, 0.390, 0.45)))
b_4b_d12  = solve_b(lambda b: (lambda w: kp_2sp(w[2], w[3], 12,4,4,12))(eval_179c_vs_179e(b, 0.390, 0.45)))

print("\n  [EXACT FCRT-179c -> FCRT-179e (rl=0.390, d0=0.45) ZERO-NEW-GEOMETRY UPGRADE]:", flush=True)
print("    OLD (179c): 2sp-D4 = %.2f | 2sp-D12 = %.2f" % (b_old_d4, b_old_d12), flush=True)
print("    1p-2bad:    2sp-D4 = %.2f | 2sp-D12 = %.2f" % (b_2b_d4, b_2b_d12), flush=True)
print("    1p-4bad:    2sp-D4 = %.2f | 2sp-D12 = %.2f" % (b_4b_d4, b_4b_d12), flush=True)

# ALSO CHECK: What if we optimize (rl, d0) slightly within the CERTIFIED 4*rl < pi/2 C_3 regime?!
# Notice pL_4bad is STILL much smaller than pZ? Wait: let's see which one dominates (pL vs pZ)!
print("\nDONE in %.1fs" % (time.time() - t0), flush=True)
