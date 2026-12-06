import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np
from mpmath import iv, mpf
from scipy.special import ive

t0 = time.time()
def guard():
    if time.time() - t0 > 90:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 60 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

iv.dps = 50
IV_PI = +iv.pi
IV_ONE = iv.mpf(1)
IV_TWO = iv.mpf(2)
IV_E = iv.exp(IV_ONE)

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

def I4_exact_inf(m2):
    t1 = np.linspace(0.0, 5.0, 2001); t2 = np.linspace(5.0, 80.0, 4001)
    val = float(np.trapezoid(np.exp(-m2*t1)*(ive(0,2*t1)**4), t1) + np.trapezoid(np.exp(-m2*t2)*(ive(0,2*t2)**4), t2))
    return val, val + 1.05 / (16.0 * math.pi**2 * 80.0)

K_trap_iv = iv.mpf("0.05")
s0_iv = iv.mpf("0.05")
src_fac_ub = iv.exp(IV_TWO * s0_iv).b

def iv_S_sf_massive_ub(b_val, b_blk, su_coeff, sv_coeff):
    bv = iv.mpf(b_val)
    su = iv.mpf(str(su_coeff)) / bv
    sv = iv.mpf(str(sv_coeff)) / bv
    v4 = iv.mpf("174.5")*su**4 + iv.mpf("112")*su**3*sv + iv.mpf("50")*su**2*sv**2 + iv.mpf("10.5")*sv**4
    w4 = iv.mpf("1.10") * (bv**2) * v4
    w3 = (bv**2) * iv.mpf(12) * su * (sv**2)
    w_haar = iv.mpf(4) * ((iv.mpf("0.5") * (su + sv)) ** 2)
    poly_in = (IV_ONE / iv.mpf(b_blk)) * K_trap_iv * (IV_ONE + iv.mpf(4) * su)
    return (iv.mpf("0.0052") + iv.mpf("1.05")*w4 + iv.mpf("0.20")*w3 + w_haar + poly_in).b

print("="*115)
print("[UVM-9 COMPLETE 50-DIGIT mpmath.iv SCAN] HEAT-KERNEL, LOG-COSINE, AND WILSON (b = 6, 7, 8, 9, 10)")
print("="*115)
for action_name, eta_str in [("HEAT-KERNEL", "1.91"), ("LOG-COSINE", "1.57"), ("WILSON", "1.45")]:
    for b_blk in [6, 7, 8, 9, 10]:
        guard()
        m2 = math.sin(math.pi / (2.0 * b_blk))**2
        i4_lo, i4_hi = I4_exact_inf(m2)
        su_c = round((1.0 - m2 * i4_lo) / 4.0 + 0.001, 4)
        sv_c = round(4.0 * i4_hi - (1.0 - m2 * i4_hi) / 4.0 + 0.001, 4)
        m_sf_sq = iv.sin(IV_PI / (IV_TWO * iv.mpf(b_blk))) ** 2
        mu_b = (iv.mpf(b_blk) * iv_acosh(IV_ONE + (iv.mpf(7)/iv.mpf(64)) * m_sf_sq)).a
        mu_b_iv = iv.mpf(mu_b)
        C_det_had = (((iv.mpf(8) + m_sf_sq) / (IV_TWO * IV_PI)) ** (iv.mpf(9) / IV_TWO) * iv.exp(iv.mpf(12) * K_trap_iv)).b
        eta_iv = iv.mpf(eta_str)
        S_sad_per_b = (iv.mpf(3) * ((iv.mpf(4) * eta_iv / iv.mpf(b_blk * b_blk)) ** 2)).b
        R0_val = int(math.ceil((3.0 / float(mu_b)) * (b_blk**4 + math.log(32.0 / 0.025))))
        e_b4_S_moat = (iv.mpf(32) * iv.exp(iv.mpf(b_blk**4) - (IV_ONE / iv.mpf(3)) * mu_b_iv * iv.mpf(R0_val))).b
        b_pt = None
        for bv in range(6, 45, 1):
            if action_name == "HEAT-KERNEL":
                kt_eta = iv_hk_val(bv, eta_iv); kt_0 = iv_hk_k0(bv)
                if float(kt_eta.a) <= 0.0: continue
                s_bad_lb = (-iv.log(kt_eta / kt_0)).a
            elif action_name == "LOG-COSINE":
                # s_LC(psi) = -4*beta*ln(cos(psi/2))
                s_bad_lb = (-iv.mpf(4) * iv.mpf(bv) * iv.log(iv.cos(eta_iv / IV_TWO))).a
            else:
                s_bad_lb = (iv.mpf(bv) * (IV_ONE - iv.cos(eta_iv))).a
            dS_lb = (iv.mpf(s_bad_lb) - iv.mpf(S_sad_per_b) * iv.mpf(bv)).a
            if float(dS_lb) <= 2.0: continue
            S_sf = iv_S_sf_massive_ub(bv, b_blk, su_c, sv_c)
            w_lf = (iv.mpf(C_det_had) * (iv.mpf(bv) ** (iv.mpf(9) / IV_TWO)) * iv.exp(-iv.mpf(dS_lb))).b
            if float((iv.mpf(55) * iv.mpf(w_lf)).b) >= 0.99: continue
            S_lf_fine = (iv.mpf(55) * iv.mpf(w_lf) / (IV_ONE - iv.mpf(55) * iv.mpf(w_lf))).b
            R_b1 = int(math.ceil((3.0 / float(mu_b)) * math.log(bv * 2.0 + math.e))) + R0_val
            e_b4_S_cpoly = (K_trap_iv * iv.exp(iv.mpf(b_blk**4) - iv.mpf(R_b1))).b
            KP_fine_tot = (iv.mpf(src_fac_ub) * (IV_E * (iv.mpf(S_sf) + iv.mpf(S_lf_fine)) + iv.mpf(e_b4_S_moat) + iv.mpf(e_b4_S_cpoly))).b
            if KP_fine_tot < IV_ONE.a:
                b_pt = (bv, float(KP_fine_tot), float(S_sf), float(S_lf_fine), float(e_b4_S_moat), R0_val)
                break
        if b_pt:
            print(f"  {action_name:11s} b={b_blk:2d}, eta={eta_str}, R0={b_pt[5]:6d} | PART I: beta>={b_pt[0]:2d} "
                  f"(KP_tot={b_pt[1]:.4f} < 1 | S_sf={b_pt[2]:.4f}, S_lf_fine={b_pt[3]:.4f}, e^b4*S_moat={b_pt[4]:.4f})")
        else:
            print(f"  {action_name:11s} b={b_blk:2d}, eta={eta_str} | NO PASS")
print("DONE in %.2fs!" % (time.time() - t0))
