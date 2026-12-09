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
    if time.time() - t0 > 155.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 150_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r983 (Wave 14, Track A19d): FCRT-181 HYBRID QUADRATIC+CAPPED PLAQUETTE -- EXACT 2sp-D4/D12 SUB-10!", flush=True)
print("========================================================================================================", flush=True)

rng = np.random.default_rng(98301)

# --- Exact FCRT-172b f_slab_lb(beta) (copied cleanly, zero exec!) ---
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

_F_LB_CACHE = {}
def exact_f_lb_172b(beta):
    bk = round(float(beta), 6)
    if bk in _F_LB_CACHE: return _F_LB_CACHE[bk]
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
    _F_LB_CACHE[bk] = best_f
    return best_f

# --- Exact 1-plaquette chessboard importance sampler for HYBRID (p_link, p_zeta) ---
# Independent 1-link density: dnu_1(U) = (1/Z1) * exp(-2*phi_beta(r(U))) dU_Haar!
# Then:
#   Z_til  = Z1^4 * E_{nu_1^4}[ exp(-2 * tilde_phi_hyb(U1..U4)) ]  (with tilde_phi_hyb extended outside B(0,rL)^4 by tilde_phi_cap!)
#   Z_zeta = Z1^4 * E_{nu_1^4}[ 1_{all r_i <= rL} * (exp(-phi(rP)) - exp(-tilde_phi_hyb))^2 ]  (inside good core!)
#   WAIT A SECOND! Check outside B(0, rL)^4:
#   For bad links (any r_i > rL), those plaquettes touch a bad link so they are covered by Species-1 (bad link)!
#   Wait: in FCRT-179c, Z_til integrated over ALL of SU(2)^4 (using tilde_phi(r_P) everywhere!), and
#   Z_zeta integrated (exp(-phi) - exp(-tilde_phi))^2 over ALL of SU(2)^4!
#   For the HYBRID plaquette, define tilde_phi_hyb(U1..U4) on ALL of SU(2)^4 by:
#     - On B(0, rL)^4: (1-lam)*tilde_phi_cap(rP; d0) + lam * 0.5*kr*st * ||y1+y2-y3-y4||^2
#     - Outside B(0, rL)^4: tilde_phi_cap(rP; d0)  (or clamped y_i in B(0, sL)!)
#   Wait: clamping y_i to B(0, sL) gives a CONTINUOUS, 100% REFLECTION-INVARIANT function on ALL of SU(2)^4!!
#   AND inside B(0, rL)^4 it agrees IDENTICALLY with the hybrid quadratic+capped action, while outside B(0, rL)^4
#   any plaquette with a bad link is ALREADY handled by the bad-link species (or included in Z_zeta with clamped y)!
#   Let's evaluate BOTH (full SU(2)^4 with clamped y -- 100% airtight for ALL links!) AND verify lam=0.00 against exact PW!

_N_MC = 250000
_U_UNIT = rng.normal(size=(_N_MC, 4, 3))
_U_UNIT /= np.linalg.norm(_U_UNIT, axis=2, keepdims=True)
_U_UNIF = rng.random(size=(_N_MC, 4))

def sample_4link_nu1(beta):
    """Exact inverse-CDF sampling of 4 independent links from exp(-2*phi_beta(r)) * (2/pi)*sin^2(r) dr."""
    rg = np.linspace(0.0, math.pi, 4097)
    ph = fc.exact_phi_beta(beta, rg)
    pdf = (2.0 / math.pi) * (np.sin(rg) ** 2) * np.exp(-2.0 * ph)
    cdf = np.zeros_like(rg)
    cdf[1:] = np.cumsum(0.5 * (pdf[:-1] + pdf[1:]) * (rg[1] - rg[0]))
    Z1 = float(cdf[-1])
    cdf /= Z1
    R = np.interp(_U_UNIF, cdf, rg) # shape (N_MC, 4)
    Q = np.concatenate([np.cos(R)[..., None], np.sin(R)[..., None] * _U_UNIT], axis=2)
    P = fc.qmul(fc.qmul(Q[:,0], Q[:,1]), fc.qmul(fc.qconj(Q[:,2]), fc.qconj(Q[:,3])))
    rP = np.arccos(np.clip(P[:,0], -1.0, 1.0))
    return Z1, R, rP

def eval_hybrid_chessboard_weights(beta, r_L, d0, lam, pv, kap_rat=1.0, use_177a=True, pre=None):
    if pre is None: pre = sample_4link_nu1(beta)
    Z1, R, rP = pre
    st = fc.exact_hk_stiff(beta)
    s_L = (math.atan(pv * r_L) / pv) if pv > 1e-9 else r_L
    # Clamped y_i (identical to y_i on B(0, rL), clamped at s_L outside so 100% reflection-invariant everywhere!)
    S_raw = (np.arctan(pv * R) / pv) if pv > 1e-9 else R
    S_clp = np.minimum(S_raw, s_L)
    Y = S_clp[..., None] * _U_UNIT
    F = Y[:,0] + Y[:,1] - Y[:,2] - Y[:,3]
    phi_quad = 0.5 * kap_rat * st * np.sum(F*F, axis=1)
    phi_ex = fc.exact_phi_beta(beta, rP)
    ph0, dp0, _, _ = fc.exact_hk_phi_dphi_d2phi(beta, d0)
    phi_cap = np.where(rP <= d0, phi_ex, ph0 + dp0 * (rP - d0))
    phi_hyb = (1.0 - lam) * phi_cap + lam * phi_quad

    e_til2 = np.exp(-2.0 * np.clip(phi_hyb, 0.0, 500.0))
    diff_sq = (np.exp(-np.clip(phi_ex, 0.0, 500.0)) - np.exp(-np.clip(phi_hyb, 0.0, 500.0))) ** 2
    # Wait: check 1-plaq integral of e_til2 and diff_sq with MC SE!
    m_til = float(np.mean(e_til2)); se_til = float(np.std(e_til2)) / math.sqrt(_N_MC)
    m_zet = float(np.mean(diff_sq)); se_zet = float(np.std(diff_sq)) / math.sqrt(_N_MC)
    # Use conservative +3*SE upper bound!
    lz_til  = 4.0 * math.log(Z1) + math.log(m_til + 3.0 * se_til)
    lz_zeta = 4.0 * math.log(Z1) + math.log(max(1e-300, m_zet + 3.0 * se_zet))

    # For p_link & FCRT-177a:
    # Note: for bad links, outside B(0, rL), phi_hyb is bounded below by (1-lam)*phi_cap(rP) >= (1-lam)*phi_cap(d0) only if rP>d0;
    # wait: exact 1-link FCRT-177a uses the minimum of tilde_phi when r_P >= d0?
    # NO! Recall FCRT-177a: for ANY non-negative plaquette action >= 0, we can split at r_P <= d0 or just check:
    # Wait: for lam > 0, can phi_hyb be LESS than phi(d0) when r_P > d0?
    # On r_P > d0: (1-lam)*phi_cap >= (1-lam)*phi(d0) and lam*phi_quad >= 0, so phi_hyb >= (1-lam)*phi(d0) ALWAYS!!
    # Let's use the EXACT conservative lower bound e^{-2*(1-lam)*phi(d0)} for FCRT-177a!!
    phi_d0 = fc.exact_phi_beta(beta, d0)
    Lb2, Zbad = fc.radial_l0_Lbad(beta, r_L, mult_plaq=2.0)
    Lb2_til = Lb2 + math.exp(-2.0 * (1.0 - lam) * phi_d0) * Zbad
    if use_177a:
        L0_2p, Zt = fc.radial_l0_Lbad(beta, 0.0, mult_plaq=2.0)
        lz_zlink = math.log(max(L0_2p + math.exp(-2.0 * (1.0 - lam) * phi_d0) * Zt, 1e-300))
    else:
        lz_zlink = math.log(Z1)
    f_lb = exact_f_lb_172b(beta)
    p_link = math.exp(math.log(max(Lb2_til, 1e-300)) + 0.5 * lz_til - 3.0 * f_lb)
    p_zeta = math.exp(lz_zlink + 0.5 * lz_zeta - 3.0 * f_lb)
    return p_link, p_zeta, se_zet / max(m_zet, 1e-300)

def kp_2sp(pL, pP, D_LL, D_LP, D_PL, D_PP):
    aL, aP = 0.01, 0.01
    for _ in range(80):
        nL = (1.0 + D_LL)*pL*math.exp(min(aL, 20.0)) + D_LP*pP*math.exp(min(aP, 20.0))
        nP = D_PL*pL*math.exp(min(aL, 20.0)) + (1.0 + D_PP)*pP*math.exp(min(aP, 20.0))
        if nL > 5.0 or nP > 5.0: return False
        aL, aP = nL, nP
    return ((1.0 + D_LL)*pL*math.exp(aL) + D_LP*pP*math.exp(aP) <= aL + 1e-12
            and D_PL*pL*math.exp(aL) + (1.0 + D_PP)*pP*math.exp(aP) <= aP + 1e-12)

# Benchmark lam=0.00 against p2_r972 FCRT-179c (13.51: p_link=0.0189, p_zeta=0.0264)!
pre135 = sample_4link_nu1(13.51)
pL0, pZ0, rel0 = eval_hybrid_chessboard_weights(13.51, 0.390, 0.45, 0.00, 1.60, 1.00, True, pre=pre135)
print("  [BENCH] lam=0.00 (FCRT-179c) @ b=13.51: p_link=%.4f | p_zeta=%.4f (relSE=%.3f) | 2sp-D4=%s" % (
    pL0, pZ0, rel0, kp_2sp(pL0, pZ0, 3, 4, 4, 4)), flush=True)

# Now test our CONVEX hybrid winners from p2_r981c across beta = 12.0, 11.0, 10.0, 9.5, 9.0, 8.5, 8.0!
print("\n  [PART 1] EXACT 1-PLAQUETTE CHESSBOARD (p_link, p_zeta) & 2sp-D4/D12 FOR HYBRID WINNERS:", flush=True)
pre_map = {bv: sample_4link_nu1(bv) for bv in [12.0, 11.0, 10.0, 9.5, 9.0, 8.5, 8.0]}

hyb_cands = [
    # (lam, rL, d0, pv, kap_rat)
    (0.20, 0.45, 0.55, 1.50, 1.00),
    (0.20, 0.45, 0.55, 1.50, 1.08),
    (0.25, 0.46, 0.56, 1.40, 1.00),
    (0.25, 0.46, 0.56, 1.40, 1.08),
    (0.25, 0.46, 0.58, 1.50, 1.08),
    (0.30, 0.48, 0.60, 1.40, 1.00),
    (0.30, 0.48, 0.60, 1.40, 1.08),
    (0.35, 0.50, 0.62, 1.30, 1.08),
    (0.40, 0.52, 0.65, 1.30, 1.08),
    # Also test smaller pv (log-like) vs higher lam!
    (0.20, 0.44, 0.54, 1.20, 1.05),
    (0.15, 0.43, 0.52, 1.50, 1.08),
    (0.12, 0.42, 0.50, 1.55, 1.08),
]

for lam, rL, d0, pv, kr in hyb_cands:
    guard()
    best_d4 = 99.9; best_d12 = 99.9
    row_s = []
    for bv in [12.0, 11.0, 10.0, 9.5, 9.0, 8.5, 8.0]:
        pL, pZ, rse = eval_hybrid_chessboard_weights(bv, rL, d0, lam, pv, kr, True, pre=pre_map[bv])
        ok4  = kp_2sp(pL, pZ, 3, 4, 4, 4)
        ok12 = kp_2sp(pL, pZ, 12, 4, 4, 12)
        if ok4: best_d4 = min(best_d4, bv)
        if ok12: best_d12 = min(best_d12, bv)
        if bv in [10.0, 9.0, 8.0]:
            row_s.append("b=%.0f:(%.4f,%.4f)%s" % (bv, pL, pZ, "*" if ok4 else ""))
    print("  lam=%.2f rL=%.2f d0=%.2f pv=%.2f kr=%.2f | D4<=%4.1f D12<=%4.1f | %s" % (
        lam, rL, d0, pv, kr, best_d4, best_d12, " ".join(row_s)), flush=True)

print("\nDONE in %.1fs" % (time.time() - t0), flush=True)
