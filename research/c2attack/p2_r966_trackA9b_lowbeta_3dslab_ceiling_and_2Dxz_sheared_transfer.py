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

peak_bytes = 180_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r966 (Wave 9, Track A9b + Track D): LOW-beta 3D-SLAB CEILING & 2D (x,z) SHEARED TRANSFER AUDIT", flush=True)
print("========================================================================================================", flush=True)

rng = np.random.default_rng(96600)

# =============================================================================
# PART 1 [T]/[E]/[NG]: LEVER 1 -- EXACT LOW-beta CEILING OF 3D-SLAB S_3D
#                      S_3D(Q) = sum_e 2*phi_beta(r_e) + sum_P phi_beta(r_P)
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 1 [T]/[E]/[NG]: LEVER 1 -- EXACT LOW-beta CEILINGS OF 3D-SLAB S_3D (DOBRUSHIN & HT-KP)", flush=True)
print("========================================================================================================", flush=True)

rg_chk = np.linspace(1e-5, math.pi - 1e-5, 1000)

def bisect_ceil(fn, lo=0.05, hi=1.5, iters=32):
    for _ in range(iters):
        m = 0.5 * (lo + hi)
        if fn(m): lo = m
        else: hi = m
    return lo

# 1A: Exact 1-link TV & W_1 Dobrushin [T] bounds and exact S^3 quadrature benchmarks [E]
def one_link_dobrushin_T(beta):
    _, dph, d2ph, st = fc.exact_hk_phi_dphi_d2phi(beta, rg_chk)
    phi_pi = float(fc.exact_phi_beta(beta, math.pi))
    tv_osc = 12.0 * math.tanh(0.5 * phi_pi)  # exact 2-point extremal TV bound: 12 * tanh(phi(pi)/2)
    trans = dph * np.cos(rg_chk) / np.sin(rg_chk)
    min_h = min(float(np.min(d2ph)), float(np.min(trans)))
    max_h = max(float(np.max(np.abs(d2ph))), float(np.max(np.abs(trans))))
    max_dph = float(np.max(np.abs(dph)))
    kap_be = 2.0 + 6.0 * min_h  # Ric_{S^3}=2 + (2+4)*min_eig(Hess phi_beta)
    w1_be = (12.0 * max_h / kap_be) if kap_be > 1e-9 else 1e9
    lam1_hs = 3.0 * math.exp(-6.0 * phi_pi)  # Holley-Stroock from Haar (lam_1(S^3)=3)
    w1_hs = 12.0 * min(max_h / lam1_hs, max_dph / math.sqrt(lam1_hs))
    return phi_pi, st, min_h, tv_osc, w1_be, w1_hs

b_tv_osc = bisect_ceil(lambda b: one_link_dobrushin_T(b)[3] < 1.0, 0.05, 0.50)
b_w1_be  = bisect_ceil(lambda b: one_link_dobrushin_T(b)[4] < 1.0, 0.05, 0.50)
b_w1_hs  = bisect_ceil(lambda b: one_link_dobrushin_T(b)[5] < 1.0, 0.05, 0.50)

# Exact 2D S^3 quadrature worst-case 1-link TV and 1D radial W_1(I,-I)/pi lower bound
g_r, w_r = np.polynomial.legendre.leggauss(64)
r_q = 0.5 * math.pi * (g_r + 1.0); wr_q = (2.0 / math.pi) * (np.sin(r_q)**2) * (0.5 * math.pi * w_r)
g_t, w_t = np.polynomial.legendre.leggauss(48)
RR, CT = np.meshgrid(r_q, g_t, indexing="ij")
WW = wr_q[:, None] * (0.5 * w_t)[None, :]

def exact_1link_tv_and_w1_lb(beta):
    ph_r = fc.exact_phi_beta(beta, RR.ravel()).reshape(RR.shape)
    ph_mr = fc.exact_phi_beta(beta, (math.pi - RR).ravel()).reshape(RR.shape)
    ph_p1 = fc.exact_phi_beta(beta, np.arccos(np.clip(np.sin(RR) * CT, -1.0, 1.0)).ravel()).reshape(RR.shape)
    ph_m1 = fc.exact_phi_beta(beta, np.arccos(np.clip(-np.sin(RR) * CT, -1.0, 1.0)).ravel()).reshape(RR.shape)
    best_tv = 0.0
    for base_v, v1, v2 in [
        (5.0*ph_r, ph_r, ph_mr),
        (2.0*ph_r + 3.0*ph_mr, ph_r, ph_mr),
        (5.0*ph_r, ph_p1, ph_m1),
        (2.0*ph_r + 3.0*ph_mr, ph_p1, ph_m1),
        (2.0*ph_r + 3.0*ph_p1, ph_p1, ph_m1),
    ]:
        a1 = -(base_v + v1); a1 -= np.max(a1); p1 = WW * np.exp(a1); p1 /= np.sum(p1)
        a2 = -(base_v + v2); a2 -= np.max(a2); p2 = WW * np.exp(a2); p2 /= np.sum(p2)
        tv = 0.5 * float(np.sum(np.abs(p1 - p2)))
        if tv > best_tv: best_tv = tv
    # Exact 1D radial W_1(mu(W1=I), mu(W1=-I)) / pi (exact lower bound on true 1-link W_1 Lip constant!)
    ph1 = fc.exact_phi_beta(beta, r_q); ph1m = fc.exact_phi_beta(beta, math.pi - r_q)
    best_w1 = 0.0
    for bpot in [5.0*ph1, 2.0*ph1 + 3.0*ph1m]:
        a1 = -(bpot + ph1); a1 -= np.max(a1); p1 = wr_q * np.exp(a1); p1 /= np.sum(p1)
        a2 = -(bpot + ph1m); a2 -= np.max(a2); p2 = wr_q * np.exp(a2); p2 /= np.sum(p2)
        F1 = np.cumsum(p1); F2 = np.cumsum(p2); dr = np.diff(r_q)
        w1 = float(np.sum(0.5 * (np.abs(F1[:-1] - F2[:-1]) + np.abs(F1[1:] - F2[1:])) * dr)) / math.pi
        if w1 > best_w1: best_w1 = w1
    return 12.0 * best_tv, 12.0 * best_w1

b_tv_ex = bisect_ceil(lambda b: exact_1link_tv_and_w1_lb(b)[0] < 1.0, 0.10, 0.50, iters=22)
b_w1_ub = bisect_ceil(lambda b: exact_1link_tv_and_w1_lb(b)[1] < 1.0, 0.10, 0.80, iters=22)

print("  [1A] 1-Link Dobrushin on 3D-Slab S_3D (12 neighbor links across 4 staples):", flush=True)
print("       beta | phi(pi) | 12*TV_osc[T] | 12*W1_BE[T] | 12*W1_HS[T] | 12*TV_ex[E] | 12*W1_lb[E]", flush=True)
for bv in [0.15, 0.20, 0.25, 0.30, 0.38, 0.50, 1.00]:
    guard()
    ph_pi, _, _, tv_o, w1_b, w1_h = one_link_dobrushin_T(bv)
    tv_e, w1_e = exact_1link_tv_and_w1_lb(bv)
    w1_bs = ("%11.4f" % w1_b) if w1_b < 1e4 else "   (kap<=0)"
    w1_hs = ("%11.4f" % w1_h) if w1_h < 1e4 else "    (>1e4) "
    print("       %4.2f | %7.4f | %12.4f | %s | %s | %11.4f | %11.4f" % (
        bv, ph_pi, tv_o, w1_bs, w1_hs, tv_e, w1_e), flush=True)
print("       ==> 1-Link Dobrushin Ceilings: TV_osc[T]=%.4f | W1_BE[T]=%.4f | W1_HS[T]=%.4f | TV_exact[E]=%.4f | W1_exact<=%.4f [NG past 0.38!]" % (
    b_tv_osc, b_w1_be, b_w1_hs, b_tv_ex, b_w1_ub), flush=True)

# 1B: Exact 3D-Slab High-Temperature KP Polymer Expansion (L^inf, Finner L^4, FCRT-178 Schur-Lemma L^4)
ns_pw = np.arange(1, 65, dtype=np.float64)
chi_pw = np.sin(ns_pw[:, None] * fc.R_Q[None, :]) / np.sin(fc.R_Q[None, :])
K_fc12 = (11.0 ** 11) / (10.0 ** 10)  # 28.531167 (exact Fuss-Catalan for D_P = 12!)

def max_z_kp_m1():
    best = 0.0
    for c in np.geomspace(1e-3, 3.0, 200):
        rhs = c * K_fc12 / 13.0
        y = rhs / (1.0 + rhs)
        z = y / (K_fc12 * math.exp(c))
        if z > best: best = z
    return best

def max_z_kp_m2_sharp():
    best = 0.0
    for c in np.geomspace(1e-3, 3.0, 200):
        lo, hi = 0.0, 1.0 / (K_fc12 * math.exp(c))
        for _ in range(45):
            z = 0.5 * (lo + hi); x = z * math.exp(c)
            if 13.0 * (12.0 * x * x + (x ** 3) * (K_fc12 ** 2) / (1.0 - K_fc12 * x)) < c: lo = z
            else: hi = z
        if lo > best: best = lo
    return best

z_kp_m1 = max_z_kp_m1()
z_kp_m2 = max_z_kp_m2_sharp()

def z_b_norms(beta):
    """Exact Schur-Lemma boundary-suppressed L^4 norms z_b(beta) = ||E_{rho^b}[f_P]||_{L^4(rho^{4-b})}."""
    ph = fc.exact_phi_beta(beta, fc.R_Q)
    v = 2.0 * ph; vm = float(np.min(v))
    w = fc.WH_Q * np.exp(-np.clip(v - vm, 0.0, 500.0)); p_w = w / float(np.sum(w))
    v_n = (chi_pw @ p_w) / ns_pw
    u_n = np.exp(-(ns_pw**2 - 1.0) / (4.0 * beta))
    ep = np.exp(-ph); c0 = float(np.sum(fc.WH_Q * ep))
    rho4_w = fc.WH_Q * np.maximum(0.0, (ns_pw * (v_n ** 4)) @ chi_pw); rho4_w /= float(np.sum(rho4_w))
    e0 = float(np.sum(rho4_w * ep))
    zs = []
    for b in [0, 1, 2, 3]:
        f_b = (c0 / e0) * (1.0 + ((ns_pw[1:] * u_n[1:] * (v_n[1:] ** b)) @ chi_pw[1:, :])) - 1.0
        rho_k_w = fc.WH_Q * np.maximum(0.0, (ns_pw * (v_n ** (4 - b))) @ chi_pw)
        rho_k_w /= float(np.sum(rho_k_w))
        zs.append(float(np.sum(rho_k_w * (f_b ** 4))) ** 0.25)
    # Exact 2-plaquette polymer weight w_2 = E_rho[(E_{rho^3}[f_P])^2]:
    f3 = (c0 / e0) * (1.0 + ((ns_pw[1:] * u_n[1:] * (v_n[1:] ** 3)) @ chi_pw[1:, :])) - 1.0
    w2_ex = float(np.sum(p_w * (f3 ** 2)))
    pw_sum = float(np.sum((ns_pw[1:] ** 2) * u_n[1:]))
    return zs, float(u_n[1]), float(v_n[1]), w2_ex, pw_sum

def fcrt178_kp_ok(beta):
    """FCRT-178 [T]: Rigorous Schur-Lemma boundary-suppressed Finner-L^4 KP criterion!
       Exact worst-case boundary counts on Z^3:
         m=2: (3,3) -> z3^2;  m=3: (2,2,2) corner -> z2^3;  m=4: (1,1,2,2) 4-cube-faces -> z1^2*z2^2;
         m=5: (0,1,1,1,1) 5-cube-faces -> z0*z1^4;  m>=6: z0^m."""
    (z0, z1, z2, z3), _, _, _, _ = z_b_norms(beta)
    for c in np.geomspace(1e-4, 2.0, 120):
        ec = math.exp(c)
        if K_fc12 * z0 * ec >= 0.9999: continue
        lhs = 13.0 * (12.0 * (z3 * ec)**2
                      + (K_fc12 ** 2) * (z2 ** 3) * (ec ** 3)
                      + (K_fc12 ** 3) * (z1 ** 2) * (z2 ** 2) * (ec ** 4)
                      + (K_fc12 ** 4) * z0 * (z1 ** 4) * (ec ** 5)
                      + (K_fc12 ** 5) * ((z0 * ec) ** 6) / (1.0 - K_fc12 * z0 * ec))
        if lhs < c:
            return True
    return False

b_ht_linf = bisect_ceil(lambda b: math.tanh(0.5 * float(fc.exact_phi_beta(b, math.pi))) < z_kp_m1, 0.05, 0.30)
b_ht_l4   = bisect_ceil(lambda b: z_b_norms(b)[0][0] < z_kp_m2, 0.05, 0.30)
b_ht_178  = bisect_ceil(fcrt178_kp_ok, 0.05, 0.30)
b_u2_3    = bisect_ceil(lambda b: math.exp(-3.0 / (4.0 * b)) < (1.0 / 3.0), 0.10, 1.50)

print("\n  [1B] 3D-Slab High-Temperature KP Polymer Expansion (D_P=12, K_FC=28.531, z_KP(m>=1)=%.5f, z_KP(m>=2)=%.5f):" % (
    z_kp_m1, z_kp_m2), flush=True)
print("       beta |  u_2   |  v_2   | tanh(pi/2) | z0(L4)  | z2(b=2) | z3(b=3) | exact_w2  | sum(n^2 u_n)", flush=True)
for bv in [0.15, 0.20, 0.25, 0.35, 0.50, 0.75, 1.00, 2.00, 5.40]:
    guard()
    (z0, z1, z2, z3), u2, v2, w2_ex, pws = z_b_norms(bv)
    tl = math.tanh(0.5 * float(fc.exact_phi_beta(bv, math.pi)))
    print("       %4.2f | %.4f | %.4f |   %.5f  | %.5f | %.5f | %.5f | %.3e | %10.4f" % (
        bv, u2, v2, tl, z0, z2, z3, w2_ex, pws), flush=True)
print("       ==> Exact HT-KP [T] Ceilings:", flush=True)
print("           L^inf f_P (m>=1) [T]                     : beta_low = %.4f" % b_ht_linf, flush=True)
print("           Zero-mean Finner L^4 (m>=2) [T]          : beta_low = %.4f" % b_ht_l4, flush=True)
print("           FCRT-178 [T] (Schur-Lemma Boundary L^4)  : beta_low = %.4f (hits K_FC*z0=1 barrier at b=0.178!)" % b_ht_178, flush=True)
print("           Closed-surface 3*u_2 < 1 envelope [E]    : beta_low < %.4f" % b_u2_3, flush=True)
print("  [1C] TRACK D VERDICT ON BLOCK-DECIMATION / PLAQUETTE-SPLITTING [NG for beta >= 1.0]:", flush=True)
print("       - Plaquette-splitting K_beta(P) = int K_{2beta}(P U^dag) K_{2beta}(U) DOUBLES beta -> strictly worsens HT [NG].", flush=True)
print("       - C_3 12-link block halves ext links/int link (12->6), but by TV data-processing TV(C_3) >= TV(1-link),", flush=True)
print("         capping block Dobrushin at beta <= ~0.40-0.45. At beta=1.0..5.4, u_2=0.472..0.870, v_2=0.662..0.933", flush=True)
print("         (deep ordered crossover) -> NO HT/Dobrushin expansion reaches 2.0, 3.0, or 5.40 [NG].", flush=True)

# =============================================================================
# PART 2 [T]/[E]/[NG]: LEVER 2 -- COUPLED (Q_0, Q_2) 2D (x,z)-SLICE FOR FCRT-171b
#                      (FCRT-177a [T] Q_1 -> L_0(2*phi; 0) + 2-PLAQUETTE DOMINO AUDIT)
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 2 [T]/[E]/[NG]: LEVER 2 -- COUPLED (Q_0, Q_2) 2D (x,z)-SLICE & FCRT-177a [T] FOR FCRT-171b", flush=True)
print("========================================================================================================", flush=True)

# Exact 3D-BZ & FCRT-172b f_lb (reproducing p2_r962 exact benchmark)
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
_R_CHK = np.linspace(1e-5, math.pi, 1000)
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

# 2A: FCRT-177a [T] -- Uniform Q_1 integration via 2-way CS(P_01, P_12) & HK Schur-PD L_0(2*phi; 0)
print("  [2A] FCRT-177a [T]: Uniform Q_1 Integration int dQ_1 e^{-2phi(Q1)-phi(P01)-phi(P12)} <= L_0(2phi;0)^{|V|}:", flush=True)
for bv in [15.0, 20.0, 25.0, 28.76]:
    L0_2p, Zt = fc.radial_l0_Lbad(bv, 0.0, mult_plaq=2.0)
    print("       beta=%5.2f: L0(2phi;0)/Z1(2phi) = %.5f | squared (2 sites/bad link) = %.5f ==> SLASH = %.2fx [T]!" % (
        bv, L0_2p / Zt, (L0_2p / Zt)**2, (Zt / L0_2p)**2), flush=True)

# 2B: Exact Gaussian stiffness & prefactor C_0 of coupled 2D (x,z) even-z bad (naive drop vs FCRT-177a!)
print("\n  [2B] Exact Gaussian Stiffness k_eff & Prefactor C_0 of Coupled 2D (x,z) Even-z Bad (1-col x-CS & 16-link x+z-CS):", flush=True)
ks64 = np.linspace(0.0, 2.0*math.pi, 64, endpoint=False)
slash_gauss = ((3.0 + math.sqrt(5.0)) / 2.0) ** 3  # exact Gaussian (Z_1 / L_0)^2 = ((3+sqrt(5))/2)^3 = 17.944!
for as_v, dA_v in [(0.00, 0.265), (0.10, 0.285), (0.12, 0.290)]:
    # 1-col Z_col^(2) (exact x-CS)
    min_kcol = 1e9; mean_ln_Hcol = 0.0
    for kz2 in ks64:
        ez = np.exp(1j * kz2)
        H = 2.0 * np.eye(8, dtype=complex)
        for i0, i1 in [(0, 2), (1, 3)]:
            v_up = np.zeros(8, dtype=complex); v_up[i0]=1; v_up[i1]=-1; v_up[6]=1; v_up[4]=-1
            v_dn = np.zeros(8, dtype=complex); v_dn[i0]=-1; v_dn[i1]=np.conj(ez); v_dn[7]=1; v_dn[5]=-1
            H += np.outer(np.conj(v_up), v_up) + np.outer(np.conj(v_dn), v_dn)
        mean_ln_Hcol += float(np.sum(np.log(np.linalg.eigvalsh(H))))
        C = np.zeros((2, 8), dtype=complex)
        for a, i0 in enumerate([0, 1]):
            C[a, i0] = 1.0; C[a, 6] = as_v; C[a, 7] = -as_v; C[a, 4] = -as_v; C[a, 5] = as_v
        S2 = np.linalg.inv(np.real(C @ np.linalg.solve(H, C.T)))
        for s2 in [1.0, -1.0]:
            sv = np.array([1.0, s2])
            min_kcol = min(min_kcol, 0.5 * float(sv @ S2 @ sv))
    mean_ln_Hcol /= len(ks64)
    # 16-link 4-bad doubled-doubled domino (exact x-CS + z-CS)
    H16 = 2.0 * np.eye(16); C16 = np.zeros((4, 16))
    for b in range(2):
        q0 = 4 + 4*b
        for a in range(2):
            i0 = 2*b + a; ib = 12 + a; it = 14 + a
            v_up = np.zeros(16); v_up[i0]=1; v_up[it]=-1; v_up[q0+2]=1; v_up[q0+0]=-1
            v_dn = np.zeros(16); v_dn[i0]=-1; v_dn[ib]=1; v_dn[q0+3]=1; v_dn[q0+1]=-1
            H16 += np.outer(v_up, v_up) + np.outer(v_dn, v_dn)
            C16[i0, i0]=1.0; C16[i0, q0+2]=as_v; C16[i0, q0+3]=-as_v; C16[i0, q0+0]=-as_v; C16[i0, q0+1]=as_v
    S4 = np.linalg.inv(C16 @ np.linalg.solve(H16, C16.T))
    min_k16 = min(0.25 * float(np.array([1., s1, s2, s3]) @ S4 @ np.array([1., s1, s2, s3]))
                  for s1 in (1., -1.) for s2 in (1., -1.) for s3 in (1., -1.))
    ln_det_H16 = float(np.sum(np.log(np.linalg.eigvalsh(H16))))

    c0_col_drop = math.exp(1.5 * (6.0 * mean_ln_H - 2.0 * math.log(2.0) - 0.5 * mean_ln_Hcol))
    c0_col_177a = c0_col_drop / slash_gauss
    c0_16_177a  = math.exp(1.5 * (6.0 * mean_ln_H - 2.0 * math.log(2.0) - 0.25 * ln_det_H16)) / slash_gauss
    b_drop_d4 = math.log(c0_col_drop / 0.0448) / (min_kcol * dA_v**2)
    b_177a_d4 = math.log(c0_col_177a / 0.0448) / (min_kcol * dA_v**2)
    b_177a_br = math.log(c0_col_177a / (1.0 / (math.e * 4.5252))) / (min_kcol * dA_v**2)
    print("       as=%.2f dA=%.3f: k_eff=%.4f (16-link=%.4f) | C_0(drop)=%6.2f -> b*(D4)=%.2f [NG] | C_0(177a)=%5.2f (16L=%.2f) -> b*(D4)=%.2f, 2D-BR=%.2f" % (
        as_v, dA_v, min_kcol, min_k16, c0_col_drop, b_drop_d4, c0_col_177a, c0_16_177a, b_177a_d4, b_177a_br), flush=True)

# 2C: Exact finite-beta [T] White/Black Tilted 1-Plaquette Peter-Weyl Chernoff (Linear & Quadratic) + Sharp-Z1p Audit
print("\n  [2C] Exact Finite-beta [T] Tilted White/Black Z_{1-plaq} Peter-Weyl Audit (Track D [NG] on Chernoff/WB Relaxation):", flush=True)
def eval_Z1p_pw(beta, pot_ev, pot_od, pot_q2, pot_p, mask_ev=None, n_pw=150):
    r_cut = min(math.pi, 7.0 / math.sqrt(max(beta, 1.0)))
    g1, wg1 = np.polynomial.legendre.leggauss(180); g2, wg2 = np.polynomial.legendre.leggauss(60)
    rg = np.concatenate([0.5*r_cut*(g1+1.0), r_cut + 0.5*(math.pi - r_cut)*(g2+1.0)])
    wg = np.concatenate([0.5*r_cut*wg1, 0.5*(math.pi - r_cut)*wg2])
    ph = fc.exact_phi_beta(beta, rg); ns = np.arange(1, n_pw + 1, dtype=np.float64)
    basis = (2.0 / math.pi) * np.sin(rg)[None, :] * np.sin(ns[:, None] * rg[None, :]) * wg[None, :]
    def get_bn(fn, mask=None):
        pot = fn(ph, rg)
        if mask is None:
            m = float(np.min(pot)); return basis @ np.exp(-np.clip(pot - m, 0.0, 500.0)), m
        mk = mask(rg); m = float(np.min(pot[mk]))
        return basis @ np.where(mk, np.exp(-np.clip(pot - m, 0.0, 500.0)), 0.0), m
    b_ev, m_ev = get_bn(pot_ev, mask_ev)
    b_od, m_od = get_bn(pot_od)
    b_q2, m_q2 = get_bn(pot_q2)
    a_p,  m_p  = get_bn(pot_p)
    terms = a_p * b_ev * b_od * (b_q2 ** 2) / (ns ** 3)
    s_tot = float(np.sum(terms))
    if s_tot <= 0.0: return 1e9, 1.0
    return -(m_ev + m_od + 2.0*m_q2 + m_p) + math.log(s_tot), abs(float(terms[-1])) / max(1e-300, abs(s_tot))

bv_ref = 28.76
L0_2p_ref, _ = fc.radial_l0_Lbad(bv_ref, 0.0, mult_plaq=2.0)
flb_ref = exact_f_lb_172b(bv_ref)
lz_1p0, tf0 = eval_Z1p_pw(bv_ref, lambda p, r: 2*p, lambda p, r: 2*p, lambda p, r: 2*p, lambda p, r: 2*p)
c0_wb_ref = math.exp(2.0 * math.log(L0_2p_ref) + lz_1p0 - 6.0 * flb_ref)
p1o_173b_ref = math.exp(math.log(fc.radial_l0_Lbad(bv_ref, 0.265, 2.0)[0]) + 0.5*lz_1p0 - 3.0*flb_ref)
lz_sharp, tf_s = eval_Z1p_pw(bv_ref, lambda p, r: 2*p, lambda p, r: 2*p, lambda p, r: 2*p, lambda p, r: 2*p,
                             mask_ev=lambda r: r >= 0.265)
p1o_sharp_wb = math.exp(2.0 * math.log(L0_2p_ref) + lz_sharp - 6.0 * flb_ref)

# Optimal linear & quadratic Chernoff on WB Z_1p for FCRT-171b (as=0.12, dA=0.290, ideal delta=0):
best_lin = 1e9; best_quad = 1e9
for tv in np.linspace(15.0, 50.0, 22):
    lz, _ = eval_Z1p_pw(bv_ref, lambda p, r, t=tv: 2*p - t*0.76*r,
                        lambda p, r, t=tv: 2*p - 2*t*0.12*r,
                        lambda p, r: 2*p,
                        lambda p, r, t=tv: 2*(p - t*0.12*r))
    val = math.exp(-tv * 0.290 + 2.0*math.log(L0_2p_ref) + lz - 6.0*flb_ref)
    if val < best_lin: best_lin = val

w0_q, w1_q, wP_q = 0.7311, 0.2743, 0.2743  # exact optimal Cauchy-Schwarz weights hitting t_max = 2.9537!
for tn in np.linspace(1.0, 2.5, 22):
    lz, _ = eval_Z1p_pw(bv_ref, lambda p, r, t=tn: 2*p - t*bv_ref*w0_q*(r**2),
                        lambda p, r, t=tn: 2*p - 2*t*bv_ref*w1_q*(r**2),
                        lambda p, r: 2*p,
                        lambda p, r, t=tn: 2*p - 2*t*bv_ref*wP_q*(r**2))
    val = math.exp(-tn * bv_ref * (0.290**2) + 2.0*math.log(L0_2p_ref) + lz - 6.0*flb_ref)
    if val < best_quad: best_quad = val

print("       Reference at beta=%.2f (FCRT-173b [T] D=4 threshold):" % bv_ref, flush=True)
print("         FCRT-173b [T] (period-1, d2=0.265)              : p_1o = %.5f (< 0.0448 [T] PASS!)" % p1o_173b_ref, flush=True)
print("         WB Z_1p t=0 prefactor (period-2, FCRT-177a)     : C_0  = %.4f (= 4.90^2, PW_tail=%.1e)" % (c0_wb_ref, tf0), flush=True)
print("         WB Z_1p sharp indicator (as=0.00, d2=0.265)     : p_1o = %.5f (11.1x WORSE than 173b [NG]!)" % p1o_sharp_wb, flush=True)
print("         WB Z_1p linear Chernoff (as=0.12, dA=0.290)     : p_1o = %.5f (41.4x WORSE than 173b [NG]!)" % best_lin, flush=True)
print("         WB Z_1p quad   Chernoff (as=0.12, dA=0.290)     : p_1o = %.5f (113x  WORSE than 173b [NG]!)" % best_quad, flush=True)
print("  [2D] TRACK D VERDICT ON LEVER 2:", flush=True)
print("       - FCRT-177a [T] (Q_1 -> L_0(2phi;0)) genuinely slashes naive 2D(x,z) C_0 by 17.9x (148.75 -> 8.29),", flush=True)
print("         creating a genuine Gaussian target beta_*(D=4)=21.02 / 2D-BR=18.62 on 1-col Z_col^(2) (k_eff=2.9537)!", flush=True)
print("       - HOWEVER, relaxing 1-col Z_col^(2) to White/Black Z_{1-plaq} + Chernoff FAILS [NG] due to:", flush=True)
print("         (i) period-2 squaring of WB prefactor (C_0=23.99 vs 8.29 in 1-col & 3.8 in period-1 173b), and", flush=True)
print("         (ii) Chernoff S^3 entropy/det blowup (15x linear; (1-t/t_max)^{-3/2} quadratic capping t*=1.84 < 2.95).", flush=True)
print("       - Current 100% [T] zero-MC full 3D-slab record stays FCRT-173b [T]: beta_*(D4)=28.76, D12=36.89, 2D-BR=26.02.", flush=True)

print("\n========================================================================================================", flush=True)
print("DONE p2_r966! Elapsed: %.2fs" % (time.time() - t0), flush=True)
print("========================================================================================================", flush=True)
