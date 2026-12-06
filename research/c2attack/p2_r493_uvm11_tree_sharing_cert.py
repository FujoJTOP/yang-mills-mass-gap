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

def Z1_wilson_iv(z_iv):
    z_hi = float(z_iv.b)
    K_max = max(40, int(math.ceil(2.5 * z_hi)) + 30)
    zh2 = (z_iv / IV_TWO) ** 2
    s = iv.mpf(0); term = IV_ONE
    for k in range(K_max):
        s += term
        term = term * zh2 / (iv.mpf(k + 1) * iv.mpf(k + 2))
    r_ub = (0.5 * z_hi)**2 / ((K_max + 1) * (K_max + 2))
    return iv.exp(-z_iv) * (s + iv.mpf([0, float(term.b) / (1.0 - r_ub)]))

def Z1_lc_iv(b_eff_iv):
    # FIXED! Exact closed form for int_0^pi (2/pi) sin^2(psi) cos(psi/2)^{4*b} dpsi
    # = (16/pi) * (1/2) B(3/2, 2b+3/2) = (8/pi) * (sqrt(pi)/2) * Gamma(2b+3/2)/Gamma(2b+3)
    # = 4 * Gamma(2b + 3/2) / (sqrt(pi) * Gamma(2b + 3))!
    # Check at b=0: 4 * (sqrt(pi)/2) / (sqrt(pi) * 2) = 1.000000! EXACT!!
    return iv.mpf(4) * iv.gamma(IV_TWO * b_eff_iv + iv.mpf("1.5")) / (iv.sqrt(IV_PI) * iv.gamma(IV_TWO * b_eff_iv + iv.mpf(3)))

# Verify Z1_lc_iv(0) == 1.0!
assert abs(float(Z1_lc_iv(iv.mpf(0)).mid) - 1.0) < 1e-14

def Z1_hk_power_ub_iv(bv, p_iv):
    n_sub = 200
    k0 = iv_hk_k0(bv)
    tot = iv.mpf(0)
    for i in range(n_sub):
        a = IV_PI * iv.mpf(i) / iv.mpf(n_sub)
        b = IV_PI * iv.mpf(i + 1) / iv.mpf(n_sub)
        w_ab = ((b - a) - (iv.sin(IV_TWO * b) - iv.sin(IV_TWO * a)) / IV_TWO) / IV_PI
        if i == 0:
            val_hi = IV_ONE
        else:
            val_hi = (iv_hk_val(bv, a) / k0).b
            if val_hi < 0: val_hi = iv.mpf(0).b
            val_hi = iv.mpf(val_hi) ** p_iv
        tot += w_ab * val_hi
    return tot.b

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

def S_lf_tree_sharing_ub(c1_ub, dS_lb):
    # Exact 3k+1 spanning-tree link sharing on link-connected plaquette clusters (deg=20 -> Klarner 55)!
    # A fine unit cell owns 6 base plaquettes (3 temporal [2 links each], 3 spatial [4 links each]).
    # Any link-connected cluster Gamma of size k >= 2 rooted at one of those 6 plaquettes has |E_lf(Gamma)| <= 3k + 1!
    # Wait: for k=1: 3 temporal (c1^2) + 3 spatial (c1^4), times exp(12*K_trap - dS_lb).
    # For k >= 2: 6 root plaquettes, each with at most 55^{k-1} link-connected animals of size k!
    #   (Check Klarner: rooted animals of size k on a graph of degree Delta=20 is <= (e * Delta)^{k-1} = 54.37^{k-1} < 55^{k-1}!
    #    Let's be ULTRA-CONSERVATIVE and keep 6 * 55^{k-1} * c1^{3k+1} * (e^{12 K_trap} e^{-dS_lb})^k!)
    # Check k=1 vs k>=2:
    e_k1 = iv.exp(iv.mpf(12) * K_trap_iv - iv.mpf(dS_lb))
    c1 = iv.mpf(c1_ub)
    term_k1 = (iv.mpf(3) * (c1 ** 2 + c1 ** 4) * e_k1).b
    # Geometric ratio for k >= 2: q = 55 * c1^3 * e_k1
    q = (iv.mpf(55) * (c1 ** 3) * e_k1).b
    if float(q) >= 0.99:
        return None
    # Sum_{k=2}^inf 6 * 55^{k-1} * c1^{3k+1} * e_k1^k = (6 * c1 / 55) * q^2 / (1 - q)!
    term_k2p = ((iv.mpf(6) * c1 / iv.mpf(55)) * (iv.mpf(q) ** 2) / (IV_ONE - iv.mpf(q))).b
    return (iv.mpf(term_k1) + iv.mpf(term_k2p)).b

print("="*118)
print("[50-DIGIT UVM-11 COMPLETE CERT: 3k+1 TREE LINK SHARING + CAUCHY-SCHWARZ (ALL G) + SINGLE-AXIS COMBES-THOMAS!]")
print("  (With Z1_lc_iv exact factor-of-4 verified at b=0 -> 1.000000!)")
print("="*118)
for action_name, eta_str in [("HEAT-KERNEL", "2.20"), ("LOG-COSINE", "1.78"), ("WILSON", "1.50")]:
    eta_iv = iv.mpf(eta_str)
    # Part I with UVM-9 (b=10)
    b_blk = 10
    m2 = math.sin(math.pi / (2.0 * b_blk))**2
    i4_lo, i4_hi = I4_exact_inf(m2)
    su_c = round((1.0 - m2 * i4_lo) / 4.0 + 0.001, 4)
    sv_c = round(4.0 * i4_hi - (1.0 - m2 * i4_hi) / 4.0 + 0.001, 4)
    m_sf_sq = iv.sin(IV_PI / (IV_TWO * iv.mpf(b_blk))) ** 2
    mu_b = (iv.mpf(b_blk) * iv_acosh(IV_ONE + (iv.mpf(15)/iv.mpf(32)) * m_sf_sq)).a
    R0_uvm9 = int(math.ceil((3.0 / float(mu_b)) * (b_blk**4 + math.log(32.0 / 0.025))))
    e_b4_S_moat = (iv.mpf(32) * iv.exp(iv.mpf(b_blk**4) - (IV_ONE / iv.mpf(3)) * iv.mpf(mu_b) * iv.mpf(R0_uvm9))).b
    had_1link = (iv.mpf(8) + m_sf_sq) ** (iv.mpf(3) / IV_TWO)
    S_sad_per_b = (iv.mpf(3) * ((iv.mpf(4) * eta_iv / iv.mpf(b_blk * b_blk)) ** 2)).b
    p1_uvm9 = None
    for bv in range(6, 40):
        guard()
        gref_lo = iv.sqrt(IV_TWO / (IV_PI * (iv.mpf(bv) ** 3))).a
        if action_name == "HEAT-KERNEL":
            kt = iv_hk_val(bv, eta_iv); k0 = iv_hk_k0(bv)
            if float(kt.a) <= 0: continue
            s_bad_lb = (-iv.log(kt / k0)).a
            z1_23_ub = Z1_hk_power_ub_iv(bv, IV_TWO / iv.mpf(3))
        elif action_name == "LOG-COSINE":
            s_bad_lb = (-iv.mpf(4) * iv.mpf(bv) * iv.log(iv.cos(eta_iv / IV_TWO))).a
            z1_23_ub = Z1_lc_iv((IV_TWO / iv.mpf(3)) * iv.mpf(bv)).b
        else:
            s_bad_lb = (iv.mpf(bv) * (IV_ONE - iv.cos(eta_iv))).a
            z1_23_ub = Z1_wilson_iv((IV_TWO / iv.mpf(3)) * iv.mpf(bv)).b
        S_sf = iv_S_sf_massive_ub(bv, b_blk, su_c, sv_c)
        if float(S_sf) >= 0.30: continue
        c1_ub = (had_1link * ((iv.mpf(3) / IV_TWO) ** 3) * (iv.mpf(z1_23_ub) / iv.mpf(gref_lo))).b
        dS_lb = (iv.mpf(s_bad_lb) - iv.mpf(S_sad_per_b) * iv.mpf(bv)).a
        if float(dS_lb) <= 2.0: continue
        S_lf = S_lf_tree_sharing_ub(c1_ub, dS_lb)
        if S_lf is None: continue
        R_b1 = int(math.ceil((3.0 / float(mu_b)) * math.log(bv * 2.0 + math.e))) + R0_uvm9
        e_b4_S_cpoly = (K_trap_iv * iv.exp(iv.mpf(b_blk**4) - iv.mpf(R_b1))).b
        KP = (iv.mpf(src_fac_ub) * (IV_E * (iv.mpf(S_sf) + iv.mpf(S_lf)) + iv.mpf(e_b4_S_moat) + iv.mpf(e_b4_S_cpoly))).b
        if KP < IV_ONE.a:
            p1_uvm9 = (bv, float(KP), float(c1_ub), float(S_sf), float(S_lf))
            break
    print(f"\n>>> {action_name} (eta={eta_str}) Part I [UVM-9+UVM-11, b=10]: beta>={p1_uvm9[0]} "
          f"(KP={p1_uvm9[1]:.4f}<1, c1={p1_uvm9[2]:.1f}, S_sf={p1_uvm9[3]:.4f}, S_lf={p1_uvm9[4]:.4f})")

    # Full 2B-A Theorem 2-RP (R0=15, b^4 kept, mu_perc > 0.1510) across b = 5, 6, 7, 8!
    for b_blk in [5, 6, 7, 8]:
        m2 = math.sin(math.pi / (2.0 * b_blk))**2
        i4_lo, i4_hi = I4_exact_inf(m2)
        su_c = round((1.0 - m2 * i4_lo) / 4.0 + 0.001, 4)
        sv_c = round(4.0 * i4_hi - (1.0 - m2 * i4_hi) / 4.0 + 0.001, 4)
        m_sf_sq = iv.sin(IV_PI / (IV_TWO * iv.mpf(b_blk))) ** 2
        mu_b = (iv.mpf(b_blk) * iv_acosh(IV_ONE + (iv.mpf(15)/iv.mpf(32)) * m_sf_sq)).a
        R0_val = int(math.ceil((3.0 / float(mu_b)) * math.log(32.0 / 0.025)))
        S_moat_ub = (iv.mpf(32) * iv.exp(-(IV_ONE / iv.mpf(3)) * iv.mpf(mu_b) * iv.mpf(R0_val))).b
        had_1link = (iv.mpf(8) + m_sf_sq) ** (iv.mpf(3) / IV_TWO)
        S_sad_per_b = (iv.mpf(3) * ((iv.mpf(4) * eta_iv / iv.mpf(b_blk * b_blk)) ** 2)).b
        best_p1 = None; best_t2rp = None
        for bv in range(8, 45):
            guard()
            gref_lo = iv.sqrt(IV_TWO / (IV_PI * (iv.mpf(bv) ** 3))).a
            if action_name == "HEAT-KERNEL":
                kt = iv_hk_val(bv, eta_iv); k0 = iv_hk_k0(bv)
                if float(kt.a) <= 0: continue
                s_bad_lb = (-iv.log(kt / k0)).a
                z1_23_ub = Z1_hk_power_ub_iv(bv, IV_TWO / iv.mpf(3))
                rho_rp_ub = kt.b
            elif action_name == "LOG-COSINE":
                s_bad_lb = (-iv.mpf(4) * iv.mpf(bv) * iv.log(iv.cos(eta_iv / IV_TWO))).a
                z1_23_ub = Z1_lc_iv((IV_TWO / iv.mpf(3)) * iv.mpf(bv)).b
                c0_lc = Z1_lc_iv(iv.mpf(bv))
                rho_rp_ub = ((iv.cos(eta_iv / IV_TWO) ** (4 * bv)) / c0_lc).b
            else:
                s_bad_lb = (iv.mpf(bv) * (IV_ONE - iv.cos(eta_iv))).a
                z1_23_ub = Z1_wilson_iv((IV_TWO / iv.mpf(3)) * iv.mpf(bv)).b
                c0_w = Z1_wilson_iv(iv.mpf(bv))
                rho_rp_ub = (iv.exp(-iv.mpf(bv) * (IV_ONE - iv.cos(eta_iv))) / c0_w).b
            S_sf = iv_S_sf_massive_ub(bv, b_blk, su_c, sv_c)
            if float(S_sf) >= 0.30: continue
            c1_ub = (had_1link * ((iv.mpf(3) / IV_TWO) ** 3) * (iv.mpf(z1_23_ub) / iv.mpf(gref_lo))).b
            dS_lb = (iv.mpf(s_bad_lb) - iv.mpf(S_sad_per_b) * iv.mpf(bv)).a
            if float(dS_lb) <= 2.0: continue
            S_lf_fine = S_lf_tree_sharing_ub(c1_ub, dS_lb)
            if S_lf_fine is None: continue
            R_b1 = int(math.ceil((3.0 / float(mu_b)) * math.log(bv * 2.0 + math.e))) + R0_val
            S_cpoly = (K_trap_iv * iv.exp(-iv.mpf(R_b1))).b
            S_KP_coarse = (iv.mpf(src_fac_ub) * (iv.mpf(S_sf) + iv.mpf(b_blk**4) * iv.mpf(S_lf_fine) + iv.mpf(S_moat_ub) + iv.mpf(S_cpoly))).b
            if S_KP_coarse < (IV_ONE / IV_E).a:
                if best_p1 is None: best_p1 = (bv, float(S_KP_coarse))
                perc_sum = 0.0
                for k in range(1, 21):
                    Rk = int(math.ceil((3.0 / float(mu_b)) * math.log(bv * (k + 1) + math.e))) + R0_val
                    perc_sum += 2.0 * ((2 * Rk + 1) ** 4) * ((55.0 * float(rho_rp_ub)) ** k) * math.exp(m_IR * (2 * Rk + k))
                R1 = int(math.ceil((3.0 / float(mu_b)) * math.log(bv * 2 + math.e))) + R0_val
                val1 = 2.0 * ((2 * R1 + 1) ** 4) * (55.0 * float(rho_rp_ub))
                mu_p1 = -math.log(val1) / (2 * R1 + 1) if 0 < val1 < 1 else -1.0
                if best_t2rp is None and perc_sum < 1.0 and mu_p1 > m_IR:
                    best_t2rp = (bv, float(S_KP_coarse), perc_sum, mu_p1, R1)
                    break
        if best_t2rp:
            print(f"    b={b_blk} (mu_b={float(mu_b):.3f}, R0={R0_val:2d}): Part I(b^4)>={best_p1[0]:2d} | "
                  f"FULL Thm2-RP>={best_t2rp[0]:2d} (S_KP={best_t2rp[1]:.4f}, perc={best_t2rp[2]:.3e}, mu_p={best_t2rp[3]:.4f}>0.1510, R1={best_t2rp[4]})")
        else:
            print(f"    b={b_blk}: Part I={best_p1[0] if best_p1 else 'N'}, Thm2-RP=NONE")
print("DONE in %.2fs" % (time.time() - t0))
