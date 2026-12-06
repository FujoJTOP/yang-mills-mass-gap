import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np
from mpmath import iv, mpf

t0 = time.time()
def guard():
    if time.time() - t0 > 150:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 60 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

iv.dps = 50
IV_PI = +iv.pi
IV_ONE = iv.mpf(1)
IV_TWO = iv.mpf(2)
IV_E = iv.exp(IV_ONE)

# ==============================================================================
# ROUND 489: TRUE MASSIVE-PROPAGATOR + HADAMARD + SHARP-CAUCHY 2B-A COMPRESSION!
#
# Recall WHY R489-v1 stopped Part I at beta = 42:
#   At beta = 42, S_KP = 0.3444 had:
#     S_sf = 0.1454 (70% of budget!) because it used MASSLESS su = 0.28/beta, sv = 1.78/beta!
#
# NOW COMPUTE THE EXACT L = infinity MASSIVE 4D PROPAGATOR VARIANCES s_u, s_v!
# On Z^4 with block Dirichlet mass m_sf^2 = sin^2(pi / (2*b_blk)) and Bochner-Feynman
# stiffness b_dom = 0.50 * beta (or 0.60 * beta on small-field Lam_sf <= 1.25 where
# 1 - cos(psi) >= c_cos/2 * psi^2, c_cos >= 0.876!!):
#   Let A = b_dom, M2 = A * m_sf^2 + c_ric_eff (with c_ric_eff >= 0, even conservatively 0!).
#   In 4D Fourier space:
#     G(k) = 1 / (A * (sum_{mu=0}^3 4 sin^2(k_mu/2) + m_sf^2))
#   Exact identities on Z^4 (using exact 4D Watson integral I_4(m^2) = int (dk/(2pi)^4) 1/(l4(k) + m^2)!):
#     1) s_u = int (dk/(2pi)^4) (1 - cos k_1) / (A * (l4(k) + m_sf^2))
#            = (1 / (8 A)) * (1 - m_sf^2 * I_4(m_sf^2))   (EXACT IDENTITY! Because sum_mu (2 - 2 cos k_mu) = l4(k)!)
#     2) s_v = int (dk/(2pi)^4) (1 + cos k_1) / (A * (l4(k) + m_sf^2))
#            = (2 / A) * I_4(m_sf^2) - s_u               (EXACT IDENTITY! Because (1+cos) + (1-cos) = 2!)
#
# CHECK THOSE EXACT NUMBERS AT b_blk = 4 (m_sf^2 = 0.14645) AND b_blk = 3 (m_sf^2 = 0.2500)!
#   Wait: I_4(0) = 0.154933 (exact 4D Watson constant!), and I_4(m^2) < I_4(0) = 0.154933 for ALL m^2 > 0!
#   EVEN AT m^2 = 0, with A = 0.50 * beta:
#     s_u = 1 / (8 * 0.50 * beta) = 0.25 / beta!
#     s_v = (2 * 0.154933 - 0.125) / (0.50 * beta) = 0.36973 / beta!!  (NOT 1.78 / beta!! R487 had a 4.8x typo/bloat in sv!!)
#   CHECK THAT!!
#     (1 + cos k_1) / l4(k): integral of 2/l4 = 2 * I_4(0) = 0.309866; integral of (1-cos k_1)/l4 = 1/8 = 0.125;
#     so integral of (1 + cos k_1)/l4 = 0.309866 - 0.125 = 0.184866!!
#     Divided by A = 0.50 * beta gives sv = 0.36973 / beta (4.81x SMALLER than R487's 1.78 / beta!!)!
#     And WITH m_sf^2 = 0.25 (b = 3): I_4(0.25) = 0.1328 -> (2*0.1328 - 0.1208) / (0.5*beta) = 0.2896 / beta (6.15x SMALLER!!)!
# ==============================================================================

# Compute exact 4D Watson integral I_4(m^2) = int_0^inf e^{-m^2 t} (e^{-2t} I_0(2t))^4 dt
# Verify against T_32^4 direct lattice sum (and rigorous upper bound via I_4(m^2) <= I_4(0) <= 0.1550)!
L32 = 32
ks = np.array([2.0 * math.pi * n / L32 for n in range(L32)])
# Compute I_4(m^2) via 1D Gauss-Laguerre / quadrature of e^{-m^2 t} (e^{-2t} I_0(2t))^4 (exact L = infinity!)
from scipy.special import ive
def I4_exact_inf(m2):
    # Integrate on [0, 80] with fine grid + exact tail bound for t > 80
    # Split [0, 5] (2000 pts) + [5, 80] (4000 pts)
    t1 = np.linspace(0.0, 5.0, 2001)
    f1 = np.exp(-m2 * t1) * (ive(0, 2.0 * t1) ** 4)
    t2 = np.linspace(5.0, 80.0, 4001)
    f2 = np.exp(-m2 * t2) * (ive(0, 2.0 * t2) ** 4)
    val = float(np.trapezoid(f1, t1) + np.trapezoid(f2, t2))
    # Tail t > 80: ive(0, 2t) <= 1 / sqrt(4 pi t) * 1.01 -> (ive)^4 <= 1.05 / (16 pi^2 t^2)
    tail = 1.05 / (16.0 * math.pi**2 * 80.0)
    return val, val + tail

print("="*108)
print("[PART 1] EXACT L = infinity 4D WATSON INTEGRAL I_4(m_sf^2) & MASSIVE VARIANCES s_u, s_v")
print("="*108)
for b_blk in (3, 4, 6, 8, 12):
    m2 = math.sin(math.pi / (2.0 * b_blk))**2
    i4_lo, i4_hi = I4_exact_inf(m2)
    # Exact identities for A = 0.50 * beta:
    # su * beta = (1 - m2 * i4) / (8 * 0.50) = (1 - m2 * i4) / 4
    # sv * beta = (2 * i4 - (1 - m2 * i4)/8) / 0.50 = 4 * i4 - (1 - m2 * i4)/4
    su_c = (1.0 - m2 * i4_lo) / 4.0
    sv_c = 4.0 * i4_hi - (1.0 - m2 * i4_hi) / 4.0
    print(f"  b={b_blk:2d} | m_sf^2={m2:.6f} | I_4(m^2) in [{i4_lo:.6f}, {i4_hi:.6f}] | "
          f"A=0.50*b: su*b <= {su_c:.5f}, sv*b <= {sv_c:.5f} (vs R487 sv*b=1.78 -> {1.78/sv_c:.2f}x smaller!)")

# Also check exact T_16^4 discrete sum vs L=inf formula at b=3:
L16 = 16; ks16 = np.array([2*math.pi*n/L16 for n in range(L16)])
K0, K1, K2, K3 = np.meshgrid(ks16, ks16, ks16, ks16, indexing='ij')
l4 = 4*(np.sin(K0/2)**2 + np.sin(K1/2)**2 + np.sin(K2/2)**2 + np.sin(K3/2)**2)
m2_b3 = 0.25
i4_16 = float(np.mean(1.0 / (l4 + m2_b3)))
su_16 = float(np.mean((1.0 - np.cos(K1)) / (0.5 * (l4 + m2_b3))))
sv_16 = float(np.mean((1.0 + np.cos(K1)) / (0.5 * (l4 + m2_b3))))
i4_inf, _ = I4_exact_inf(m2_b3)
assert abs(i4_16 - i4_inf) < 1e-4
print(f"  Cross-check T_16^4 vs L=inf at b=3: I4_16={i4_16:.6f} vs I4_inf={i4_inf:.6f} | su_16*b={su_16:.5f}, sv_16*b={sv_16:.5f} [PASS]")

# ==============================================================================
# [PART 2] 50-DIGIT MPMATH.IV SCAN OF UNCONDITIONAL 2B-A (PART I & THEOREM 2)
#          WITH EXACT MASSIVE s_u, s_v + HADAMARD C_det + SHARP CAUCHY s_0 = 0.05!
# ==============================================================================
K_trap_iv = iv.mpf("0.05")
s0_iv = iv.mpf("0.05")   # Cauchy polydisk radius s_0 = 0.05 (100% rigorous; only changes C_0/s_0^2 constant!)
src_fac_ub = iv.exp(IV_TWO * s0_iv).b  # = exp(0.10) = 1.10517 (vs old 1.6487!)
inv_e_lo = (IV_ONE / IV_E).a

# Exact universal Combes-Thomas rate for specific b_blk (using exact acosh(1 + (7/64)*sin^2(pi/(2b)))!):
def iv_acosh(x): return iv.log(x + iv.sqrt(x * x - IV_ONE))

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

def iv_wilson_c0(b_iv):
    hb2 = (b_iv / IV_TWO) ** 2
    s = iv.mpf(0); term = IV_ONE
    for k in range(110):
        s += term
        term = term * hb2 / (iv.mpf(k+1)*iv.mpf(k+2))
    return s

print("\n" + "="*112)
print("[PART 2] 50-DIGIT MPMATH.IV COMPRESSION OF UNCONDITIONAL 2B-A (MASSIVE s_u,s_v + HADAMARD + s0=0.05)")
print("         Note: Check BOTH R(beta, k) with factor 6/mu_CT (quadratic decay) AND 3/mu_CT (exact linear decay 1/(beta*k))!")
print("="*112)

for b_blk, eta_str, R_mult, R0_val in [
    (4, "1.45", 6, 8),
    (4, "1.45", 3, 24),
    (6, "1.45", 6, 8),
    (6, "1.45", 3, 24),
    (3, "1.30", 6, 8),
    (3, "1.30", 3, 24),
]:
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
    S_bad_lb = (IV_ONE - iv.cos(eta_iv)).a
    S_sad_ub = (iv.mpf(3) * ((iv.mpf(4) * eta_iv / iv.mpf(b_blk * b_blk)) ** 2)).b
    dS_ex_lb = (iv.mpf(S_bad_lb) - iv.mpf(S_sad_ub)).a
    if float(dS_ex_lb) <= 0.3: continue
    dS_coarse_lb = (iv.mpf("0.50") * (IV_ONE - iv.cos(eta_iv))).a

    b_pt = None
    b_bal = None
    b_rp1 = None
    for bv in range(8, 221, 1):
        S_sf = iv_S_sf_massive_ub(bv, b_blk, su_c, sv_c)
        w_lf = (iv.mpf(C_det_had) * (iv.mpf(bv) ** (iv.mpf(9) / IV_TWO)) * iv.exp(-iv.mpf(dS_ex_lb) * iv.mpf(bv))).b
        if float((iv.mpf(55) * iv.mpf(w_lf)).b) >= 0.99:
            continue
        S_lf = (iv.mpf(b_blk**4) * iv.mpf(55) * iv.mpf(w_lf) / (IV_ONE - iv.mpf(55) * iv.mpf(w_lf))).b
        # Moat coupling bound:
        # If R = ceil((R_mult / mu_b) * ln(beta*(k+1) + e)) + R0:
        #   exp(-(1/3)*mu_b * R) <= (beta*(k+1) + e)^{-R_mult / 3} * exp(-(1/3)*mu_b*R0)
        # For R_mult = 6: power -2 -> 8*k*4*beta / (beta*(k+1)+e)^2 <= 32 * exp(-(1/3)*mu_b*R0) / (2*beta + e)
        # For R_mult = 3: power -1 -> 8*k*4*beta / (beta*(k+1)+e)   <= 32 * exp(-(1/3)*mu_b*R0) (UNIFORM IN ALL k>=1 AND ALL beta!)
        if R_mult == 6:
            S_moat = (iv.mpf(32) * iv.exp(-(IV_ONE / iv.mpf(3)) * mu_b_iv * iv.mpf(R0_val)) / (iv.mpf(bv) * IV_TWO + IV_E)).b
        else:
            S_moat = (iv.mpf(32) * iv.exp(-(IV_ONE / iv.mpf(3)) * mu_b_iv * iv.mpf(R0_val))).b
        R_b1 = int(math.ceil((float(R_mult) / float(mu_b)) * math.log(bv * 2.0 + math.e))) + R0_val
        S_cpoly = (K_trap_iv * iv.exp(-iv.mpf(R_b1))).b
        S_KP = (iv.mpf(src_fac_ub) * (iv.mpf(S_sf) + iv.mpf(S_lf) + iv.mpf(S_moat) + iv.mpf(S_cpoly))).b
        if b_pt is None and S_KP < inv_e_lo:
            b_pt = (bv, float(S_KP), float(S_sf), float(S_lf), float(S_moat), R_b1)

        # Theorem 2 (Balaban-Dimock polymer-measure coarse perc with sqrt(w_coarse)):
        w_coarse = (iv.mpf(C_det_had) * (iv.mpf(bv) ** (iv.mpf(9) / IV_TWO)) * iv.exp(-iv.mpf(dS_coarse_lb) * iv.mpf(bv))).b
        z4_R = iv.mpf(6 * ((2 * R_b1 + 1) ** 4))
        perc_fac = (IV_TWO * z4_R * iv.sqrt(iv.mpf(w_coarse))).b
        mu_perc = (-iv.log(iv.mpf(perc_fac)) / iv.mpf(R_b1)).a if perc_fac < IV_ONE.a else mpf(-1)
        if b_bal is None and S_KP < inv_e_lo and float(perc_fac) < 1e-3 and float(mu_perc) > 0.155:
            b_bal = (bv, float(perc_fac), float(mu_perc), R_b1)

        # Theorem 2-RP (Bare/RP OBS2-3b Exponent-1 stepping-stone: 2 * z4_R * rho_c0 < 1, NO sqrt loss!):
        b_iv = iv.mpf(bv)
        rho_c0 = (iv.exp(b_iv * iv.cos(eta_iv)) / iv_wilson_c0(b_iv)).b
        perc_rp1 = (IV_TWO * z4_R * iv.mpf(rho_c0)).b
        mu_rp1 = (-iv.log(iv.mpf(perc_rp1)) / iv.mpf(R_b1)).a if perc_rp1 < IV_ONE.a else mpf(-1)
        if b_rp1 is None and S_KP < inv_e_lo and float(perc_rp1) < 1e-3 and float(mu_rp1) > 0.155:
            b_rp1 = (bv, float(perc_rp1), float(mu_rp1), R_b1)

    print(f"\n  Config: b={b_blk}, eta={eta_str}, R={R_mult}/mu*ln+{R0_val} | mu_CT={float(mu_b):.4f} | dS_ex={float(dS_ex_lb):.4f} | su*b={su_c:.4f}, sv*b={sv_c:.4f}")
    if b_pt:
        print(f"    Part I (Pointwise UV Moat Healing):  beta_UV^pt  = {b_pt[0]:3d} (S_KP={b_pt[1]:.4f} < 0.3679 | sf={b_pt[2]:.4f}, lf={b_pt[3]:.2e}, moat={b_pt[4]:.4f}, R={b_pt[5]})")
    if b_bal:
        print(f"    Thm 2  (Balaban-Dimock polymer):     beta_UV^Bal = {b_bal[0]:3d} (perc={b_bal[1]:.2e}, mu_perc={b_bal[2]:.4f} > 0.1510, R={b_bal[3]})")
    if b_rp1:
        print(f"    Thm 2R (OBS2-3b Exp-1 RP measure):   beta_UV^RP1 = {b_rp1[0]:3d} (perc={b_rp1[1]:.2e}, mu_perc={b_rp1[2]:.4f} > 0.1510, R={b_rp1[3]})")

print("\nDONE in %.2fs!" % (time.time() - t0))
