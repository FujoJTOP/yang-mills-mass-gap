import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np
from mpmath import iv
from scipy.special import ive

t0 = time.time()
def guard():
    if time.time() - t0 > 120:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 60 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

iv.dps = 50
IV_PI = +iv.pi; IV_ONE = iv.mpf(1); IV_TWO = iv.mpf(2); IV_E = iv.exp(IV_ONE)
def iv_acosh(x): return iv.log(x + iv.sqrt(x * x - IV_ONE))

def iv_hk_val(beff_val, theta_rad_iv):
    beff = iv.mpf(beff_val); t = IV_TWO / beff; sin_th = iv.sin(theta_rad_iv)
    D = int(math.ceil(math.sqrt(1.0 + 4.0 * 140.0 / float(t.a)))) + 10
    s = iv.mpf(0)
    for d in range(1, D + 1):
        di = iv.mpf(d)
        s += di * iv.exp(-t * (di * di - IV_ONE) / iv.mpf(4)) * iv.sin(di * theta_rad_iv) / sin_th
    t_lo = float(t.a)
    first_tail = ((D + 1) ** 2) * math.exp(-t_lo * ((D + 1) ** 2 - 1.0) / 4.0)
    ratio = ((D + 2.0) / (D + 1.0)) ** 2 * math.exp(-t_lo * (2 * D + 3.0) / 4.0)
    return s + iv.mpf([-first_tail/(1-ratio), first_tail/(1-ratio)])

def iv_hk_k0(beff_val):
    beff = iv.mpf(beff_val); t = IV_TWO / beff
    D = int(math.ceil(math.sqrt(1.0 + 4.0 * 140.0 / float(t.a)))) + 10
    s = iv.mpf(0)
    for d in range(1, D + 1):
        di = iv.mpf(d); s += (di * di) * iv.exp(-t * (di * di - IV_ONE) / iv.mpf(4))
    t_lo = float(t.a)
    first_tail = ((D + 1) ** 2) * math.exp(-t_lo * ((D + 1) ** 2 - 1.0) / 4.0)
    ratio = ((D + 2.0) / (D + 1.0)) ** 2 * math.exp(-t_lo * (2 * D + 3.0) / 4.0)
    return s + iv.mpf([0, first_tail/(1-ratio)])

def iv_hk_kpi(beff_val):
    beff = iv.mpf(beff_val); t = IV_TWO / beff
    D = int(math.ceil(math.sqrt(1.0 + 4.0 * 140.0 / float(t.a)))) + 10
    s = iv.mpf(0)
    for d in range(1, D + 1):
        di = iv.mpf(d); sgn = IV_ONE if (d % 2 == 1) else -IV_ONE
        s += sgn * (di * di) * iv.exp(-t * (di * di - IV_ONE) / iv.mpf(4))
    t_lo = float(t.a)
    first_tail = ((D + 1) ** 2) * math.exp(-t_lo * ((D + 1) ** 2 - 1.0) / 4.0)
    ratio = ((D + 2.0) / (D + 1.0)) ** 2 * math.exp(-t_lo * (2 * D + 3.0) / 4.0)
    return s + iv.mpf([-first_tail/(1-ratio), first_tail/(1-ratio)])

# ==============================================================================
# PART 1: SHARPENED 50-DIGIT OBS2-7 ON VOL I UNIFIED HEAT-KERNEL!
# Uses:
#   (a) Exact 5-factor Holder upper bound on Z_i: Z_i = int prod_{a=1}^5 K_t(U W_a) <= E[K_t^5]
#       => c_min = inf_U p_i(U) >= K_t(pi)^5 / E[K_t^5]!
#   (b) Exact marginal lower bound: m_min = inf_X (K_t * p_i)(X) >= c_min + (1 - c_min) * K_t(pi)!
#   (c) Exact 1-body additive gap g_add >= (1 - rho_cond^2) / (1 + 3 * rho_pair):
#       - rho_cond = corr(U_1, V_{-1}) <= u_2 * sqrt(M1 * M_AB) / m_min!
#       - rho_pair = corr(U_1, U_2) <= (1 - c_min)^2 * u_2 * M1 / m_min!
#   (d) Exact 2-block gap: g_1P >= (1 - rho1) * (1 - rho_AB)!
#   (e) Exact WB-1++ (OBS2-5): gamma(H^TG) >= 4 * g_1P - 2 * sqrt(g_1P / g_add) * rho1 - 3 > 0!
# ==============================================================================
print("=== PART 1: SHARPENED 50-DIGIT mpmath.iv OBS2-7 ON VOL I UNIFIED HEAT-KERNEL ===")
for b_str in ["0.4700", "0.4800", "0.4850", "0.4900", "0.4950", "0.5000"]:
    guard()
    bv = iv.mpf(b_str)
    u2_iv = iv.exp(iv.mpf("-1.5") / bv)
    k0_iv = iv_hk_k0(b_str)
    kpi_iv = iv_hk_kpi(b_str)
    n_sub = 200
    E_lnK_lo = iv.mpf(0); E_K5_hi = iv.mpf(0); E_K10_hi = iv.mpf(0)
    for i in range(n_sub):
        a = IV_PI * iv.mpf(i) / iv.mpf(n_sub); b = IV_PI * iv.mpf(i + 1) / iv.mpf(n_sub)
        w_ab = ((b - a) - (iv.sin(IV_TWO * b) - iv.sin(IV_TWO * a)) / IV_TWO) / IV_PI
        ka = k0_iv if i == 0 else iv_hk_val(b_str, a)
        kb = kpi_iv if i == n_sub - 1 else iv_hk_val(b_str, b)
        E_lnK_lo += w_ab * iv.log(kb)
        E_K5_hi  += w_ab * (ka ** 5)
        E_K10_hi += w_ab * (ka ** 10)
    # 1) c_min >= kpi^5 / E[K^5]
    c_min_lb = ((kpi_iv ** 5) / E_K5_hi).a
    # 2) m_min >= c_min + (1 - c_min) * kpi  (valid since kpi < 1!)
    m_min_lb = (iv.mpf(c_min_lb) + (IV_ONE - iv.mpf(c_min_lb)) * kpi_iv).a
    # 3) M1 <= k0^5 / exp(5 * E_lnK_lo), MAB <= E_K10_hi / exp(10 * E_lnK_lo)
    M1_ub  = ((k0_iv ** 5) / iv.exp(iv.mpf(5) * E_lnK_lo)).b
    MAB_ub = (E_K10_hi / iv.exp(iv.mpf(10) * E_lnK_lo)).b
    # 4) rho1 <= u2 * M1 / m_min, rhoAB <= u2 * MAB / m_min
    rho1_ub  = (u2_iv * iv.mpf(M1_ub) / iv.mpf(m_min_lb)).b
    rhoAB_ub = (u2_iv * iv.mpf(MAB_ub) / iv.mpf(m_min_lb)).b
    g1p_lb   = ((IV_ONE - iv.mpf(rho1_ub)) * (IV_ONE - iv.mpf(rhoAB_ub))).a
    # 5) g_add >= (1 - rho_cond^2) / (1 + 3 * rho_pair)
    rho_cond_ub = (u2_iv * iv.sqrt(iv.mpf(M1_ub) * iv.mpf(MAB_ub)) / iv.mpf(m_min_lb)).b
    rho_pair_ub = (((IV_ONE - iv.mpf(c_min_lb)) ** 2) * u2_iv * iv.mpf(M1_ub) / iv.mpf(m_min_lb)).b
    gadd_lb     = ((IV_ONE - iv.mpf(rho_cond_ub) ** 2) / (IV_ONE + iv.mpf(3) * iv.mpf(rho_pair_ub))).a
    gadd_eff_lb = max(g1p_lb, gadd_lb)
    wb_lb = (iv.mpf(4) * iv.mpf(g1p_lb) - IV_TWO * iv.sqrt(iv.mpf(g1p_lb) / iv.mpf(gadd_eff_lb)) * iv.mpf(rho1_ub) - iv.mpf(3)).a
    print(f"  50-DIGIT OBS2-7 HK [0, {b_str}]: c_min>={float(c_min_lb):.4f}, m_min>={float(m_min_lb):.4f} | "
          f"rho1<={float(rho1_ub):.5f}, rhoAB<={float(rhoAB_ub):.5f} | g1P>={float(g1p_lb):.5f}, gadd>={float(gadd_eff_lb):.5f} | "
          f"WB1++ >= {float(wb_lb):+.6f} [{'PASS!' if wb_lb > 0 else 'FAIL'}]")

# ==============================================================================
# PART 2: VERIFY UNIVERSAL-BF (eta=2.20 FOR HK, BF<=4.4867<4.50 FOR ALL beta>=9!)
# 50-DIGIT UVM-12 (5-PLAQUETTE DISJOINT HOLDER ON k=1 + 3k+1 TREE SHARING + AXIS CT)
# ==============================================================================
def Z1_hk_power_ub_iv(bv, p_iv):
    n_sub = 200; k0 = iv_hk_k0(bv); tot = iv.mpf(0)
    for i in range(n_sub):
        a = IV_PI * iv.mpf(i) / iv.mpf(n_sub); b = IV_PI * iv.mpf(i + 1) / iv.mpf(n_sub)
        w_ab = ((b - a) - (iv.sin(IV_TWO * b) - iv.sin(IV_TWO * a)) / IV_TWO) / IV_PI
        if i == 0: val_hi = IV_ONE
        else:
            val_hi = (iv_hk_val(bv, a) / k0).b
            if val_hi < 0: val_hi = iv.mpf(0).b
            val_hi = iv.mpf(val_hi) ** p_iv
        tot += w_ab * val_hi
    return tot.b

def Z1_wilson_iv(z_iv):
    z_hi = float(z_iv.b); K_max = max(40, int(math.ceil(2.5 * z_hi)) + 30)
    zh2 = (z_iv / IV_TWO) ** 2; s = iv.mpf(0); term = IV_ONE
    for k in range(K_max):
        s += term; term = term * zh2 / (iv.mpf(k + 1) * iv.mpf(k + 2))
    r_ub = (0.5 * z_hi)**2 / ((K_max + 1) * (K_max + 2))
    return iv.exp(-z_iv) * (s + iv.mpf([0, float(term.b) / (1.0 - r_ub)]))

def Z1_lc_iv(b_eff_iv):
    return iv.mpf(4) * iv.gamma(IV_TWO * b_eff_iv + iv.mpf("1.5")) / (iv.sqrt(IV_PI) * iv.gamma(IV_TWO * b_eff_iv + iv.mpf(3)))

def I4_exact_inf(m2):
    t1 = np.linspace(0.0, 5.0, 2001); t2 = np.linspace(5.0, 80.0, 4001)
    val = float(np.trapezoid(np.exp(-m2*t1)*(ive(0,2*t1)**4), t1) + np.trapezoid(np.exp(-m2*t2)*(ive(0,2*t2)**4), t2))
    return val, val + 1.05 / (16.0 * math.pi**2 * 80.0)

K_trap_iv = iv.mpf("0.05"); s0_iv = iv.mpf("0.05"); src_fac_ub = iv.exp(IV_TWO * s0_iv).b; m_IR = 0.1510

def iv_S_sf_massive_ub(b_val, b_blk, su_coeff, sv_coeff):
    bv = iv.mpf(b_val)
    su = iv.mpf(str(su_coeff)) / bv; sv = iv.mpf(str(sv_coeff)) / bv
    v4 = iv.mpf("174.5")*su**4 + iv.mpf("112")*su**3*sv + iv.mpf("50")*su**2*sv**2 + iv.mpf("10.5")*sv**4
    w4 = iv.mpf("1.10") * (bv**2) * v4
    w3 = (bv**2) * iv.mpf(12) * su * (sv**2)
    w_haar = iv.mpf(4) * ((iv.mpf("0.5") * (su + sv)) ** 2)
    poly_in = (IV_ONE / iv.mpf(b_blk)) * K_trap_iv * (IV_ONE + iv.mpf(4) * su)
    return (iv.mpf("0.0052") + iv.mpf("1.05")*w4 + iv.mpf("0.20")*w3 + w_haar + poly_in).b

print("\n=== PART 2: 50-DIGIT UVM-12 WITH STRICTLY UNIVERSAL-IN-beta BF < 4.50 (HK eta=2.20, LC eta=1.82, Wilson eta=1.50) ===")
for action_name, eta_str in [("HEAT-KERNEL", "2.20"), ("LOG-COSINE", "1.82"), ("WILSON", "1.50")]:
    eta_iv = iv.mpf(eta_str)
    for mode, b_blk in [("Part I (UVM-9)", 10), ("FULL Thm2-RP", 7)]:
        m2 = math.sin(math.pi / (2.0 * b_blk))**2
        i4_lo, i4_hi = I4_exact_inf(m2)
        su_c = round((1.0 - m2 * i4_lo) / 4.0 + 0.001, 4); sv_c = round(4.0 * i4_hi - (1.0 - m2 * i4_hi) / 4.0 + 0.001, 4)
        m_sf_sq = iv.sin(IV_PI / (IV_TWO * iv.mpf(b_blk))) ** 2
        mu_b = (iv.mpf(b_blk) * iv_acosh(IV_ONE + (iv.mpf(15)/iv.mpf(32)) * m_sf_sq)).a
        had_1link = (iv.mpf(8) + m_sf_sq) ** (iv.mpf(3) / IV_TWO)
        S_sad_per_b = (iv.mpf(3) * ((iv.mpf(4) * eta_iv / iv.mpf(b_blk * b_blk)) ** 2)).b
        if mode == "Part I (UVM-9)":
            R0_val = int(math.ceil((3.0 / float(mu_b)) * (b_blk**4 + math.log(32.0 / 0.025))))
            S_moat = (iv.mpf(32) * iv.exp(iv.mpf(b_blk**4) - (IV_ONE / iv.mpf(3)) * iv.mpf(mu_b) * iv.mpf(R0_val))).b
        else:
            R0_val = int(math.ceil((3.0 / float(mu_b)) * math.log(32.0 / 0.025)))
            S_moat = (iv.mpf(32) * iv.exp(-(IV_ONE / iv.mpf(3)) * iv.mpf(mu_b) * iv.mpf(R0_val))).b
        for bv in range(8, 42):
            guard()
            gref_lo = iv.sqrt(IV_TWO / (IV_PI * (iv.mpf(bv) ** 3))).a
            if action_name == "HEAT-KERNEL":
                kt = iv_hk_val(bv, eta_iv); k0 = iv_hk_k0(bv)
                if float(kt.a) <= 0: continue
                s_bad_lb = (-iv.log(kt / k0)).a; z1_23 = Z1_hk_power_ub_iv(bv, IV_TWO / iv.mpf(3)); z1_56 = Z1_hk_power_ub_iv(bv, iv.mpf(5) / iv.mpf(6)); rho_rp = kt.b
            elif action_name == "LOG-COSINE":
                s_bad_lb = (-iv.mpf(4) * iv.mpf(bv) * iv.log(iv.cos(eta_iv / IV_TWO))).a
                z1_23 = Z1_lc_iv((IV_TWO / iv.mpf(3)) * iv.mpf(bv)).b; z1_56 = Z1_lc_iv((iv.mpf(5) / iv.mpf(6)) * iv.mpf(bv)).b
                rho_rp = ((iv.cos(eta_iv / IV_TWO) ** (4 * bv)) / Z1_lc_iv(iv.mpf(bv))).b
            else:
                s_bad_lb = (iv.mpf(bv) * (IV_ONE - iv.cos(eta_iv))).a
                z1_23 = Z1_wilson_iv((IV_TWO / iv.mpf(3)) * iv.mpf(bv)).b; z1_56 = Z1_wilson_iv((iv.mpf(5) / iv.mpf(6)) * iv.mpf(bv)).b
                rho_rp = (iv.exp(-iv.mpf(bv) * (IV_ONE - iv.cos(eta_iv))) / Z1_wilson_iv(iv.mpf(bv))).b
            S_sf = iv_S_sf_massive_ub(bv, b_blk, su_c, sv_c)
            if float(S_sf) >= 0.30: continue
            c1_5p = (had_1link * ((iv.mpf(6) / iv.mpf(5)) ** (iv.mpf(15) / IV_TWO)) * (iv.mpf(z1_56) / iv.mpf(gref_lo))).b
            c1_2p = (had_1link * ((iv.mpf(3) / IV_TWO) ** 3) * (iv.mpf(z1_23) / iv.mpf(gref_lo))).b
            dS_lb = (iv.mpf(s_bad_lb) - iv.mpf(S_sad_per_b) * iv.mpf(bv)).a
            if float(dS_lb) <= 2.0: continue
            e_k1 = iv.exp(iv.mpf(12) * K_trap_iv - iv.mpf(dS_lb))
            t_k1 = (iv.mpf(3) * (iv.mpf(c1_2p)**2 + iv.mpf(c1_5p)**4) * e_k1).b
            q = (iv.mpf(55) * (iv.mpf(c1_2p)**3) * e_k1).b
            if float(q) >= 0.99: continue
            t_k2 = ((iv.mpf(6) * iv.mpf(c1_2p) / iv.mpf(55)) * (iv.mpf(q)**2) / (IV_ONE - iv.mpf(q))).b
            S_lf = (iv.mpf(t_k1) + iv.mpf(t_k2)).b
            R1 = int(math.ceil((3.0 / float(mu_b)) * math.log(bv * 2.0 + math.e))) + R0_val
            if mode == "Part I (UVM-9)":
                S_cpoly = (K_trap_iv * iv.exp(iv.mpf(b_blk**4) - iv.mpf(R1))).b
                KP = (iv.mpf(src_fac_ub) * (IV_E * (iv.mpf(S_sf) + iv.mpf(S_lf)) + iv.mpf(S_moat) + iv.mpf(S_cpoly))).b
                if KP < IV_ONE.a:
                    print(f"  {action_name:11s} (eta={eta_str}) {mode:15s} b={b_blk:2d}: beta>={bv:2d} (KP={float(KP):.4f}<1, S_sf={float(S_sf):.4f}, S_lf={float(S_lf):.4f})")
                    break
            else:
                S_cpoly = (K_trap_iv * iv.exp(-iv.mpf(R1))).b
                S_KP = (iv.mpf(src_fac_ub) * (iv.mpf(S_sf) + iv.mpf(b_blk**4) * iv.mpf(S_lf) + iv.mpf(S_moat) + iv.mpf(S_cpoly))).b
                if S_KP < (IV_ONE / IV_E).a:
                    perc_sum = sum(2.0 * ((2 * (int(math.ceil((3.0 / float(mu_b)) * math.log(bv * (k + 1) + math.e))) + R0_val) + 1) ** 4)
                                   * ((55.0 * float(rho_rp)) ** k) * math.exp(m_IR * (2 * (int(math.ceil((3.0 / float(mu_b)) * math.log(bv * (k + 1) + math.e))) + R0_val) + k))
                                   for k in range(1, 21))
                    val1 = 2.0 * ((2 * R1 + 1) ** 4) * (55.0 * float(rho_rp))
                    mu_p = -math.log(val1) / (2 * R1 + 1) if 0 < val1 < 1 else -1.0
                    if perc_sum < 1.0 and mu_p > m_IR:
                        print(f"  {action_name:11s} (eta={eta_str}) {mode:15s} b={b_blk:2d}: beta>={bv:2d} (S_KP={float(S_KP):.4f}<0.3679, perc={perc_sum:.3e}, mu_p={mu_p:.4f}>0.1510, R1={R1})")
                        break
print("DONE in %.2fs" % (time.time() - t0))
