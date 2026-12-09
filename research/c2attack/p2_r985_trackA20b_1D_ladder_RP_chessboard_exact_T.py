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
print("p2_r985 (Wave 14, Track A20b): EXACT 1D-LADDER RP CHESSBOARD (FCRT-182 [T]) vs 1-PLAQ FCRT-179c!", flush=True)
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

def eval_ladder_vs_1plaq(beta, r_link, d0, n_pw=100):
    pts = sorted(set([0.0, r_link, d0, min(math.pi, max(r_link, d0) + 6.0/math.sqrt(max(beta, 1.0))), math.pi]))
    rgs = []; wgs = []
    for a, b in zip(pts[:-1], pts[1:]):
        if b - a < 1e-12: continue
        g, w = np.polynomial.legendre.leggauss(70)
        rgs.append(a + 0.5*(b-a)*(g + 1.0)); wgs.append(0.5*(b-a)*w)
    rg = np.concatenate(rgs); wg = np.concatenate(wgs)
    ph = fc.exact_phi_beta(beta, rg); ph_til = lin_cap_vec(beta, rg, d0)
    ns = np.arange(1, n_pw + 1, dtype=np.float64)
    # Normalized orthonormal characters on [0, pi]: psi_n(r) = sqrt(2/pi) * sin(n*r) with weight dr!
    # Wait: Haar measure is (2/pi)*sin^2(r) dr, and chi_n(r) = sin(n*r)/sin(r), so:
    #   <chi_m, f * chi_n>_Haar = int (2/pi) sin(m*r) sin(n*r) f(r) dr !
    # Convolution on SU(2): int K(U V^-1) chi_n(V) dV = (k_n / n) chi_n(U), where k_n = int K(r) chi_n(r) dU_Haar!
    # For a single ladder cell (2 rails + 1 plaq):
    #   K_cell(U_L U_R^-1) = int e^{-2*phi(bot) - 2*phi(top) - 2*tilde_phi(U_L * bot * U_R^-1 * top^-1)} d(bot) d(top)
    #   has exact Peter-Weyl coefficient: c_n = a_n(2*tilde_phi) * b_n(2*phi)^2 / n^3  (i.e. eigenvalue c_n/n ?? CHECK!!)
    # CHECK AT phi=0, tilde_phi=0:
    #   b_1 = int (2/pi) sin^2(r) dr = 1, b_{n>1} = 0; a_1 = 1, a_{n>1} = 0.
    #   For K_cell = 1: int 1 * chi_1(V) dV = 1 = 1 * chi_1(U) -> eigenvalue = 1!
    #   Wait: check exact convolution theorem on SU(2)!!
    #   If f(U) = sum_n f_n chi_n(U) (with f_n = int f(U) chi_n(U) dU), then:
    #     (f * g)(U) = sum_n (f_n g_n / n) chi_n(U) !
    #   For 3-fold convolution (bot * top^-1 * plaq):
    #     K_cell(U) = sum_n (a_n b_n^2 / n^2) chi_n(U) !
    #   And acting as an integral operator on chi_n(V) dV gives eigenvalue (1/n) * (a_n b_n^2 / n^2) = a_n b_n^2 / n^3 !!
    #   Let's VERIFY by comparing Tr(M) with exact 1-plaq Z_1 (Wait: 1-cell periodic ladder has 1 rung U_L=U_R ->
    #   wait: Tr(M) = int K_cell(I) e^{-2*phi(r_rung)} dU_rung = Z_1(link) * sum_n (a_n b_n^2 / n^2) * n = Z_1 * sum a_n b_n^2 / n,
    #   whereas 2-cell periodic ladder Tr(M^2) has 2 rungs + 4 rails + 2 plaqs!
    #   EVEN BETTER: Check 1-cell open ladder (rung_1 = free, rung_2 = free -> 4 links + 1 plaq):
    #     int e^{-2phi(U1)} K_cell(U1 U2^-1) e^{-2phi(U2)} dU1 dU2 = sum_n (a_n b_n^2 / n^3) * b_n^2 = sum_n a_n b_n^4 / n^3 = Z_{1-plaq}!!
    #   100% EXACT!! Matches Z_{1-plaq} = sum_n a_n b_n^4 / n^3 IDENTICALLY!!

    sin_nr = np.sin(ns[:, None] * rg[None, :]) # shape (n_pw, N_r)
    basis = (2.0 / math.pi) * np.sin(rg)[None, :] * sin_nr * wg[None, :]

    vl = 2.0 * ph; ml = float(np.min(vl))
    w_l = np.exp(-np.clip(vl - ml, 0., 500.))
    bn = basis @ w_l

    v_til = 2.0 * ph_til; mt = float(np.min(v_til))
    an_til = basis @ np.exp(-np.clip(v_til - mt, 0., 500.))

    # 1-plaq baseline (exact FCRT-179c)
    lz_til = -(4.0*ml + mt) + math.log(max(1e-300, float(np.sum(an_til * (bn**4) / (ns**3)))))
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

    pL_179c = math.exp(math.log(max(Lb2_til, 1e-300)) + 0.5*lz_til - 3.0*f_lb)
    pZ_179c = math.exp(lz_zlink + 0.5*lz_zeta - 3.0*f_lb)

    # --- EXACT 1D-LADDER TRANSFER MATRIX M_{mn} ---
    # Rung matrix W_{mn} = int (2/pi) sin(m r) sin(n r) e^{-2*phi(r) + ml} dr
    # Wait: check W_{1,1} at phi=0: int (2/pi) sin^2(r) dr = 1!
    # Check W_{m,n} = (2/pi) * (sin_nr * (w_l * wg)[None, :]) @ sin_nr.T !
    W_all = (2.0 / math.pi) * (sin_nr * (w_l * wg)[None, :]) @ sin_nr.T
    w_bad = np.where(rg >= r_link, w_l, 0.0)
    W_bad = (2.0 / math.pi) * (sin_nr * (w_bad * wg)[None, :]) @ sin_nr.T

    # Cell diagonal weights d_n = a_n(2*tilde_phi) * b_n(2*phi)^2 / n^3  (note all > 0? Check sign of a_n!)
    d_til = an_til * (bn**2) / (ns**3)
    d_z   = an_z * (bn**2) / (ns**3)
    # Note: a_n can have tiny negative entries for large n on capped phi -> use full unsymmetrized D @ W (or |d|)!
    # Better: eigenvalue of diag(d_til) @ W_all (exact!)!
    M_til = d_til[:, None] * W_all
    lam_til = float(np.max(np.real(np.linalg.eigvals(M_til))))
    # Per ladder cell (1 rung + 2 rails + 1 plaq): log Z_cell = -(3*ml + mt) + log(lam_til) !
    # Wait: verify against Z_{1p}: b_n had ml (2 rails -> 2*ml), W_all had ml (1 rung -> 1*ml), a_n had mt -> 3*ml + mt!
    lz_cell = -(3.0*ml + mt) + math.log(max(1e-300, lam_til))

    # 1. Exact 1D-ladder C_0 check (at E === 1):
    #    Per site: (3/2) free links + (1/2) ladder cell -> C0_lad = exp(1.5*lz_zlink + 0.5*lz_cell - 3*f_lb)
    C0_179c = math.exp(lz_zlink + 0.5*lz_til - 3.0*f_lb)
    C0_lad  = math.exp(1.5*lz_zlink + 0.5*lz_cell - 3.0*f_lb)

    # 2. Exact 1D-ladder p_link (put 1_{r_rung > r_L} on EVERY rung of the even ladders -> 1/2 link per site!):
    #    WAIT A SECOND! Count the bad links!
    #    Each even ladder has L/2? No, L rungs! There are L^2/2 even ladders -> L^3/2 rungs total!
    #    Wait: putting 1_{r_rung > r_L} on ALL L^3/2 rungs gives exponent 1 / (L^3/2) = 2 / L^3!!
    #    CHECK AT E === 1: ( (Z_zlink)^{1.5 L^3} * (lam_til)^{0.5 L^3} * e^{-3 L^3 f_lb} )^{2 / L^3} = C0_lad^2 !
    #    WAIT: That's squared because only 1/2 of links are rungs!
    #    What if we reflect across EVERY rung (all L^3/2 rungs bad) -> pL_lad_rung = exp(3*lz_zlink + lz_cell_bad - 6*f_lb) = C0_lad^2 * (lam_bad/lam_til)!
    #    AND what about putting 1_{r_rail > r_L} on ALL 2*L^3/2 = L^3 rails?!
    #    Wait: ALL L^3 x-links are rails of the even ladders!! There are L^3 rails total -> exponent 1 / L^3!!
    #    So putting 1_{r_rail > r_L} on BOTH rails of EVERY cell -> exponent 1 / L^3 ->
    #      pL_lad_rail = exp(1.5*lz_zlink + 0.5*lz_cell_2badrail - 3*f_lb) = C0_lad * sqrt(lam_2badrail / lam_til)!!
    M_bad_rung = d_til[:, None] * W_bad
    lam_bad_rung = float(np.max(np.real(np.linalg.eigvals(M_bad_rung))))
    lz_cell_br = -(3.0*ml + mt) + math.log(max(1e-300, lam_bad_rung))
    pL_lad_rung = math.exp(3.0*lz_zlink + lz_cell_br - 6.0*f_lb)

    bn_bad = basis @ w_bad
    d_til_2br = an_til * (bn_bad**2) / (ns**3)
    lam_2br = float(np.max(np.real(np.linalg.eigvals(d_til_2br[:, None] * W_all))))
    lz_cell_2br = -(3.0*ml + mt) + math.log(max(1e-300, lam_2br))
    pL_lad_rail = math.exp(1.5*lz_zlink + 0.5*lz_cell_2br - 3.0*f_lb)

    # 3. Exact 1D-ladder p_zeta (put |zeta_P|^2 on EVERY plaquette of the even ladders -> L^3/2 plaqs, |zeta_P| is sqrt -> 1/L^3!):
    #    CHECK: there are L^3/2 plaquettes in even ladders; |zeta_P|^2 on each -> root is (1/2)*(2/L^3) = 1/L^3!
    #    So pZ_lad = exp(1.5*lz_zlink + 0.5*lz_cell_zeta - 3*f_lb) = C0_lad * sqrt(lam_zeta / lam_til)!!
    M_zeta = d_z[:, None] * W_all
    lam_zeta = float(np.max(np.real(np.linalg.eigvals(M_zeta))))
    lz_cell_z = -(3.0*ml + mb) + math.log(max(1e-300, lam_zeta))
    pZ_lad = math.exp(1.5*lz_zlink + 0.5*lz_cell_z - 3.0*f_lb)

    # Wait: ALSO check putting 1_{r_e > r_L} on the z-link slot WITH ladder background!
    pL_lad_zslot = math.exp(math.log(max(Lb2_til, 1e-300)) + 0.5*lz_zlink + 0.5*lz_cell - 3.0*f_lb)

    return C0_179c, C0_lad, pL_179c, pL_lad_zslot, pL_lad_rung, pL_lad_rail, pZ_179c, pZ_lad

print("\n  [PART 1] EXACT 1D-LADDER RP CHESSBOARD vs 1-PLAQ FCRT-179c (rl=0.390, d0=0.45):", flush=True)
for bv in [13.51, 12.0, 11.0, 10.0, 9.0, 8.0]:
    guard()
    c0o, c0l, pLo, pLz, pLr, pLra, pZo, pZl = eval_ladder_vs_1plaq(bv, 0.390, 0.45)
    pL_best = min(pLz, pLr, pLra)
    print("  b=%5.2f | C0: %.3f->%.3f | pL(179c=%.4f vs lad z=%.4f rung=%.4f rail=%.4f) | pZ: %.4f->%.4f | D4=%s" % (
        bv, c0o, c0l, pLo, pLz, pLr, pLra, pZo, pZl,
        "PASS!!" if kp_2sp(pL_best, pZl, 3,4,4,4) else "no"), flush=True)

def solve_b(fn):
    lo, hi = 5.0, 20.0
    if not fn(hi): return 99.9
    for _ in range(18):
        m = 0.5*(lo + hi)
        if fn(m): hi = m
        else: lo = m
    return hi

b_lad_d4  = solve_b(lambda b: (lambda w: kp_2sp(min(w[3],w[4],w[5]), w[7], 3,4,4,4))(eval_ladder_vs_1plaq(b, 0.390, 0.45)))
b_lad_d12 = solve_b(lambda b: (lambda w: kp_2sp(min(w[3],w[4],w[5]), w[7], 12,4,4,12))(eval_ladder_vs_1plaq(b, 0.390, 0.45)))
b_old_d4  = solve_b(lambda b: (lambda w: kp_2sp(w[2], w[6], 3,4,4,4))(eval_ladder_vs_1plaq(b, 0.390, 0.45)))
b_old_d12 = solve_b(lambda b: (lambda w: kp_2sp(w[2], w[6], 12,4,4,12))(eval_ladder_vs_1plaq(b, 0.390, 0.45)))

print("\n  [VERDICT FCRT-182 (1D-LADDER RP CHESSBOARD) vs FCRT-179c (rl=0.390, d0=0.45)]:", flush=True)
print("    OLD FCRT-179c: 2sp-D4 = %.2f | 2sp-D12 = %.2f" % (b_old_d4, b_old_d12), flush=True)
print("    NEW FCRT-182:  2sp-D4 = %.2f | 2sp-D12 = %.2f" % (b_lad_d4, b_lad_d12), flush=True)

print("\nDONE in %.1fs" % (time.time() - t0), flush=True)
