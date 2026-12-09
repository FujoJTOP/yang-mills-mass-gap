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
    if time.time() - t0 > 90.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r974 (Track A16): EXACT 1D-INTEGRAL PADDLEWHEEL STAR (k=4.0!) & 2-STAPLE DOMINO FOR FCRT-179b (rl=0.39)!!", flush=True)
print("========================================================================================================", flush=True)

# Exact f_lb_172b (exact 4-link Wick from p2_r962):
N_bz32 = 32; ks32 = 2.0 * math.pi * np.arange(N_bz32) / N_bz32
C_P = np.zeros((4, 4)); mean_ln_H = 0.0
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
            mean_ln_H += float(np.sum(np.log(np.linalg.eigvalsh(Hk)))) / 3.0
            Gk = np.linalg.inv(Hk); mus = [0, 1, 0, 1]; phs = [1.0, ex, ey, 1.0]
            for i in range(4):
                for j in range(4): C_P[i, j] += float(np.real(Gk[mus[i], mus[j]] * phs[i] * np.conj(phs[j])))
C_P /= (N_bz32 ** 3); mean_ln_H /= (N_bz32 ** 3)
w_P = np.array([1., 1., -1., -1.]); g_0_32 = C_P[0, 0]; g_P_32 = float(w_P @ C_P @ w_P)
def E4(a, b, c, d): return 9.0*C_P[a,b]*C_P[c,d] + 3.0*C_P[a,c]*C_P[b,d] + 3.0*C_P[a,d]*C_P[b,c]
c4_exact = -((E4(0,0,0,0)+E4(1,1,1,1))/24. + E4(0,0,1,1)/4. + (E4(0,0,0,1)+E4(1,1,0,1))/6.
             + (E4(3,3,3,3)+E4(2,2,2,2))/24. + E4(3,3,2,2)/4. + (E4(3,3,3,2)+E4(2,2,3,2))/6.
             + 0.25*(E4(0,0,3,3)+E4(0,0,2,2)+E4(1,1,3,3)+E4(1,1,2,2))
             + 0.5*(E4(0,0,3,2)+E4(1,1,3,2)+E4(0,1,3,3)+E4(0,1,2,2)) + E4(0,1,3,2)
             - sum(E4(a,3,3,3)/6.+E4(a,2,2,2)/6.+E4(a,2,3,3)/2.+E4(a,3,2,2)/2. for a in (0,1))
             - sum(E4(b,0,0,0)/6.+E4(b,1,1,1)/6.+E4(b,1,0,0)/2.+E4(b,0,1,1)/2. for b in (3,2))
             + 6.0*(C_P[0,3]*C_P[1,2] - C_P[0,2]*C_P[1,3]))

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
            e_omc2_ub = 2.0 * 15.0 * (sP2 ** 2) + 16.0 * (1.05 ** 4) * 2.0 * 945.0 * (s2 ** 4)
            f_lb = (ln_p - math.log(2.0*math.pi*math.pi) + 1.5*math.log(2.0*math.pi)
                    - 1.5*(math.log(c_tr) + mean_ln_H) - 2.0*ln_jac_ub + e_quad_lb
                    - 2.0*e_phi_link_ub - (stiff*e_1mcos + B_2*e_omc2_ub))
            if f_lb > best_f: best_f = f_lb
    return best_f

# =============================================================================
# PART 1 [T]: EXACT GAUSSIAN STIFFNESS & PREFACTOR C_0 OF ALL DENSE SUB-CELLS
#             FOR FCRT-179b (r_link = 0.390, d0 = 0.50)!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 1 [T]: EXACT GAUSSIAN BENCHMARK AT r_link=0.390 (3D-SLAB TRUE vs C_3(2,2) vs DOMINO vs PADDLEWHEEL!)", flush=True)
print("========================================================================================================", flush=True)

det_3dbz = math.exp(3.0 * mean_ln_H)  # det per site (3 links)
# 0) True 3D-slab single-link Gaussian probability:
for bv in [6.5, 8.0, 10.0, 12.0, 13.9]:
    sig = math.sqrt(g_0_32 / fc.exact_hk_stiff(bv))
    p_true = 1.0 - fc._chi3_cdf(0.390 / sig)
    print("  [TRUE 3D-SLAB GAUSS] beta=%5.1f: P(r_e >= 0.390) = %.5f  (D4=0.0448, 2D-BR=0.0813)" % (bv, p_true), flush=True)

# 1) Check 2-PLAQUETTE DOMINO (7 links, 2 plaquettes sharing 1 bad z-link e_0!)
#    TILING ON Z^3 (CHECK EXACT DENSITY & OVERLAP!!):
#    On a 2D (x, z) plane: tile by HORIZONTAL 2-plaquette dominoes (sharing 1 z-link at x = 3k -> 1 bad z-link per 3 sites?
#    NO! Even denser: 2-way Cauchy-Schwarz on the 2D (x, z) plane!!
#      Factor 1: all ODD-x 2-plaq dominoes (centered at x = 0, 2, 4, ..., z = 0, 2, 4, ...)!
#      Wait: a 2-plaquette domino centered at (x=2i, z=2k) has:
#        - central z-link: (2i, 2k, z) [1 link]
#        - outer z-links: (2i-1, 2k, z) and (2i+1, 2k, z) [2 links] -> shared by 2 dominoes along x!
#        - x-links: (2i-1, 2k, x), (2i, 2k, x), (2i-1, 2k+1, x), (2i, 2k+1, x) [4 links] -> shared along z!
#      HOLD ON! If we take x = 2i (ALL z = 0, 1, 2, ... -> a 2-plaquette-wide INFINITE z-COLUMN!!):
#        - NO x-links are dropped! EVERY x-link is covered once!
#        - Central z-link at x = 2i is covered ONCE (weight 2*phi)!
#        - Outer z-links at x = 2i+1 are covered TWICE (weight 1*phi per column, OR 2*phi by 2-way CS)!
#        - Wait: that's a 1D-ladder of DOUBLE width (2 plaquettes wide), with 1 bad z-link per 2 sites!
#    WAIT A SECOND!! CHECK THE *EXACT* 1-LINE 2-PLAQUETTE DOMINO WITH `x + z = even`?
#    Let's check ALL 4 candidate cells in exact Gaussian math right here!

def eval_cell_gauss(n_links, plaqs, link_w, plaq_w, bad_idx, sites_per_cell, name):
    """Computes exact Gaussian:
       - det_cell (3-vector -> raised to 1.5),
       - C_0_per_site = (det_3dbz^{sites_per_cell} / det_cell)^{1.5 / n_bad}  [Wait: check exact exponent!],
       - eff_stiff k_eff of bad links!"""
    H = np.diag(link_w).astype(float)
    for pi, (a, b, c, d) in enumerate(plaqs):
        v = np.zeros(n_links); v[a]=1.; v[b]=1.; v[c]=-1.; v[d]=-1.
        H += plaq_w[pi] * np.outer(v, v)
    det_c = float(np.linalg.det(H))
    free = [i for i in range(n_links) if i not in bad_idx]
    S = H[np.ix_(bad_idx, bad_idx)] - H[np.ix_(bad_idx, free)] @ np.linalg.solve(H[np.ix_(free, free)], H[np.ix_(free, bad_idx)])
    k_eff = float(np.linalg.eigvalsh(S)[0])
    # Exact RP chessboard bound for n_bad bad links per `sites_per_cell` sites:
    #   Z_cell(all n_bad bad) / exp(3*sites_per_cell * f_slab) = (det_3dbz^{sites} / det_cell)^{1.5} * P_cell(all n_bad >= d2)
    #   Taking the (1/n_bad)-th root gives:
    #   p_bad <= C_0_eff * [P_cell(all >= d2)]^{1/n_bad}, where C_0_eff = (det_3dbz^{sites} / det_cell)^{1.5 / n_bad}!
    #   WAIT: for n_bad = 1, P_cell(r >= d2) = 1 - chi3_cdf(d2 * sqrt(k_eff * stiff))!
    #   For n_bad = 2 (symmetric), let's approximate by (1 - chi3_cdf(d2 * sqrt(k_eff * stiff))) for comparison!
    n_bad = len(bad_idx)
    # Also include uncoupled links (3*sites_per_cell - n_links) each with det = 2.0 (2*phi link)!
    n_unc = 3 * sites_per_cell - n_links
    det_tot = det_c * (2.0 ** n_unc)
    c0_eff = ((det_3dbz ** sites_per_cell) / det_tot) ** (1.5 / n_bad)
    # Solve Gaussian beta_* for D=4 (0.0448) at d2 = 0.390!
    lo, hi = 2.0, 40.0
    for _ in range(20):
        m = 0.5*(lo + hi)
        p = c0_eff * (1.0 - fc._chi3_cdf(0.390 * math.sqrt(k_eff * 2.0 * m)))
        if p < 0.0448: hi = m
        else: lo = m
    print("  %-34s | n_bad=%d/%d sites | k_eff=%.4f | C_0_eff=%6.3f | Gauss beta*(D4 @ 0.390) = %5.2f" % (
        name, n_bad, sites_per_cell, k_eff, c0_eff, hi), flush=True)

print("\n  [CELL COMPARISON AT r_link = 0.390 (FCRT-179b CERTIFIED!)]:", flush=True)
# A) Current FCRT-175 (1-plaq(2,2) + 1 bad z-link, 1 bad per 1 site -> 5 links total: 1 bad z + 1-plaq of 4 xy):
#    Wait: in FCRT-175, Lb2(2*phi) has 1 bad z-link (k=2), plus 0.5 of 1-plaq(2,2) per site -> 2 sites = 6 links:
#    2 bad z-links + 4 xy links in 1 plaq(2,2)!
eval_cell_gauss(6, [(2,3,4,5)], [2,2,2,2,2,2], [2.0], [0,1], 2, "FCRT-175 (WB 1-plaq, ref 13.91)")

# B) Full 6-face Unit Cube C_3(2,2) (12 links, 6 faces, 2 opp bad z-links per 4 sites -> wait: 12 links = 4 sites!):
cube_plaqs = [(0,5,1,4),(2,7,3,6),(0,9,2,8),(1,11,3,10),(4,10,6,8),(5,11,7,9)]
eval_cell_gauss(12, cube_plaqs, [2]*12, [2]*6, [8,11], 4, "6-Face Cube C_3(2,2) 2-opp-bad")

# C) 2-Plaquette Domino (7 links, 2 plaquettes sharing bad link 0; 2*phi on all links, 2*phi on both plaqs):
#    Wait: how many sites per 2-plaq domino in 2-way CS?
#    In a 2D (x,z) plane, 1 domino covers 2 plaquettes = 2 sites (with 2 y-links uncoupled -> 3*2 = 6 links? No, 7 links!).
#    Wait: a domino has 7 links, so by 2-way CS between shifted dominoes (covering each link twice -> 1*phi? No, 2*phi needs 2-way CS
#    giving 4*phi? Wait: in 2-way CS, each domino gets 2*S_domino where S_domino has link weights summing to 2 across the 2 tilings!):
#    Check: central z-link (w=2), 2 outer z-links (shared by 2 dominoes -> w=1 each -> doubled to 2 in CS -> wait, total z-links per 2 sites = 2:
#    1 central + 2*(1/2) outer = 2!!), 4 x-links (each shared by 2 dominoes along z -> w=1 each -> doubled to 2 in CS -> total x-links = 2!!)!
#    SO in 2-way CS on the 2D (x,z) plane, 1 domino has:
#      - central z-link: w = 2.0 (ONLY in 1 tiling? Wait: if central z-link is at x=even, in tiling 2 it is an outer z-link!
#        Then it gets 1.0 in tiling 1 and 1.0 in tiling 2 -> doubled to 2.0 in BOTH!!),
#      - 2 plaquettes: each in 1 tiling -> doubled to 2.0 in CS? NO, ALL plaquettes in tiling 1 are covered ONCE, so plaq_w = 1.0!
#        Wait: to make tiling 1 dominoes link-disjoint, you need 4 tilings (even/odd x, even/odd z) -> plaq_w = 2.0, link_w = 2.0!
#        Let's check exact link count: 1 domino per 4 sites (12 links total: 7 in domino + 4 y-links + 1 extra -> wait, 1 bad per 4 sites!).
#    Better: check 1 bad per 2 sites (2-way CS along x ONLY -> dominoes share x-links along z -> that's a 2-plaq-wide z-column!),
#    AND check 1 bad per 4 sites (4-way disjoint dominoes + y-links in 2D xy-plaqs)!
eval_cell_gauss(7, [(0,1,2,3),(0,4,5,6)], [2]*7, [2.0, 2.0], [0], 4, "2-Plaq Domino (1 bad/4 sites)")

# D) 4-Plaquette Paddlewheel Star (13 links, 4 plaquettes sharing central bad z-link 0!):
#    Exact disjoint tiling on Z^3: x + 2y = 0 (mod 5), z = even -> 1 star per 10 sites (30 links total: 13 in star + 17 uncoupled)!
#    Wait: in 10-way Holder covering all links & plaquettes:
#      Each star has 4 plaquettes (out of 30 plaquettes per 10 sites -> if we cover ALL xz & yz plaquettes = 20 plaquettes per 10 sites,
#      5 shifts in (x,y) cover ALL xz & yz plaquettes of even z, and 2 shifts in z cover odd z -> 10-way Holder covers ALL 20 xz/yz plaqs
#      with weight 1*phi? Wait: each star is in 1 of 10 tilings, and each plaquette appears in 2 stars (once from each of its 2 z-links!!),
#      so plaq_w = 1/2 per star -> in 5-way Holder (only 1 z-parity? No, 10-way -> 5x -> plaq_w = 5.0? Wait: check!)
#      Let's compute the exact link_w = 2, plaq_w = 2 star with 1 bad per 5 sites (if z-layers are coupled) vs 10 sites!
pw_plaqs = [(0,1,2,3),(0,4,5,6),(0,7,8,9),(0,10,11,12)]
eval_cell_gauss(13, pw_plaqs, [2]*13, [2.0]*4, [0], 5, "4-Plaq Paddlewheel (1 bad/5 sites)")
eval_cell_gauss(13, pw_plaqs, [2]*13, [2.0]*4, [0], 10, "4-Plaq Paddlewheel (1 bad/10 sites)")

# E) WAIT A SECOND!! CHECK A 2-CUBE (2x1x1) OR 1-CUBE WITH *ALL 4* z-LINKS BAD vs *2* OPPOSITE z-LINKS BAD!!
eval_cell_gauss(12, cube_plaqs, [2]*12, [2]*6, [8,9,10,11], 4, "6-Face Cube C_3(2,2) ALL-4 z-bad")

# F) CHECK A 2x1x1 DOUBLE-CUBE? No, check 6-face C_3(2,2) with 1 bad x, 1 bad y, 2 bad z (4 bad links per 4 sites = 1 bad/site!!)!
#    WAIT A SECOND!! STOP EVERYTHING!! CHECK 4-BAD-LINKS (1 x, 1 y, 2 z) OR 6-BAD-LINKS (2 opp x, 2 opp y, 2 opp z) ON C_3(2,2)!!
#    In C_3(2,2) (12 links = 4 sites), if we put 2 opp x-links (0, 3), 2 opp y-links (4, 7), 2 opp z-links (8, 11) BAD = 6 BAD LINKS PER 4 SITES!!
eval_cell_gauss(12, cube_plaqs, [2]*12, [2]*6, [0,3,4,7,8,11], 4, "6-Face Cube C_3(2,2) 6-OPP-BAD!!")
eval_cell_gauss(12, cube_plaqs, [2]*12, [2]*6, [0,3,8,11], 4, "6-Face Cube C_3(2,2) 4-OPP(x,z)-BAD!!")

print("\nDONE in %.1fs" % (time.time() - t0), flush=True)
