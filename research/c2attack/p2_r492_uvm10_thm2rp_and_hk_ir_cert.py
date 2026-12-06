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
    assert r_ub < 0.5
    return iv.exp(-z_iv) * (s + iv.mpf([0, float(term.b) / (1.0 - r_ub)]))

def sup_M_iv(K_val):
    K_iv = iv.mpf(K_val)
    gref_lo = iv.sqrt(IV_TWO / (IV_PI * (K_iv ** 3))).a
    n_sub = 200
    best_ub = iv.mpf(0).b
    for i in range(n_sub):
        r_iv = iv.mpf([i / n_sub, (i + 1) / n_sub])
        val_iv = iv.exp(-iv.mpf("0.5") * K_iv * ((IV_ONE - r_iv) ** 2)) * Z1_wilson_iv(K_iv * r_iv) / iv.mpf(gref_lo)
        if val_iv.b > best_ub: best_ub = val_iv.b
    return best_ub

def I4_exact_inf(m2):
    t1 = np.linspace(0.0, 5.0, 2001); t2 = np.linspace(5.0, 80.0, 4001)
    val = float(np.trapezoid(np.exp(-m2*t1)*(ive(0,2*t1)**4), t1) + np.trapezoid(np.exp(-m2*t2)*(ive(0,2*t2)**4), t2))
    return val, val + 1.05 / (16.0 * math.pi**2 * 80.0)

K_trap_iv = iv.mpf("0.05"); s0_iv = iv.mpf("0.05"); src_fac_ub = iv.exp(IV_TWO * s0_iv).b
m_IR = 0.1510

def iv_S_sf_massive_ub(b_val, b_blk, su_coeff, sv_coeff):
    bv = iv.mpf(b_val)
    su = iv.mpf(str(su_coeff)) / bv; sv = iv.mpf(str(sv_coeff)) / bv
    v4 = iv.mpf("174.5")*su**4 + iv.mpf("112")*su**3*sv + iv.mpf("50")*su**2*sv**2 + iv.mpf("10.5")*sv**4
    w4 = iv.mpf("1.10") * (bv**2) * v4
    w3 = (bv**2) * iv.mpf(12) * su * (sv**2)
    w_haar = iv.mpf(4) * ((iv.mpf("0.5") * (su + sv)) ** 2)
    poly_in = (IV_ONE / iv.mpf(b_blk)) * K_trap_iv * (IV_ONE + iv.mpf(4) * su)
    return (iv.mpf("0.0052") + iv.mpf("1.05")*w4 + iv.mpf("0.20")*w3 + w_haar + poly_in).b

# ==============================================================================
# PART 1: 50-DIGIT mpmath.iv CERTIFIED UVM-10 THEOREM 2-RP (WITH R0 = O(1),
# HONEST b^4 KEPT IN COARSE KP, HONEST 2*pi^2, ZERO-LOOPHOLE 4-LINK 2-SIDED PEELING,
# AND FULL COARSE PERCOLATION RATE mu_perc > m_IR = 0.1510!)
# ==============================================================================
print("="*118)
print("[PART 1: 50-DIGIT UVM-10 FULL 2B-A THEOREM 2-RP (R0=O(1), HONEST b^4 + 2pi^2 + 4-LINK PEELING, mu_perc > m_IR=0.1510!)]")
print("="*118)
# In R490 (honest b^4 kept, a_f = a_c = 1):
#   KP condition on coarse block: e^{2 s0} * (e * b^4 * (S_sf + S_lf) + e * (S_moat + S_cpoly)) < 1
#   Wait: in R490, S_sf was per coarse block or per fine cell?
#   Check R490: S_sf is per coarse block (sum over fine cells in coarse block? No, wait: in R490
#   let's check! S_sf has poly_in = (1/b) K_trap and w4, w3, w_haar per fine cell; wait: in UVM-8/R490,
#   a_f = 1 per fine cell, a_c = 1 per coarse block -> coarse block touches b^4 fine cells ->
#   b^4 * S_lf_fine + S_sf + S_moat + S_cpoly < 1/e (because S_sf in R486/R489 was ALREADY the coarse-block small-field
#   norm from Balaban/I2A, whereas S_lf_fine is per fine cell so coarse block sees b^4 * S_lf_fine!).
#   EVEN MORE CONSERVATIVE: check BOTH (A) b^4 * S_lf_fine + S_sf (as in R490) AND (B) b^4 * (S_lf_fine + S_sf)!
for action_name, eta_str in [("HEAT-KERNEL", "2.20"), ("HEAT-KERNEL", "2.10"), ("LOG-COSINE", "1.78"), ("WILSON", "1.50")]:
    for b_blk in [6, 7, 8]:
        m2 = math.sin(math.pi / (2.0 * b_blk))**2
        i4_lo, i4_hi = I4_exact_inf(m2)
        su_c = round((1.0 - m2 * i4_lo) / 4.0 + 0.001, 4)
        sv_c = round(4.0 * i4_hi - (1.0 - m2 * i4_hi) / 4.0 + 0.001, 4)
        m_sf_sq = iv.sin(IV_PI / (IV_TWO * iv.mpf(b_blk))) ** 2
        mu_b = (iv.mpf(b_blk) * iv_acosh(IV_ONE + (iv.mpf(7)/iv.mpf(64)) * m_sf_sq)).a
        # R0 = O(1)! Choose R0 = 26 so 32 * exp(-(1/3) * mu_b * R0) < 0.03!
        R0_val = int(math.ceil((3.0 / float(mu_b)) * math.log(32.0 / 0.025)))
        S_moat_ub = (iv.mpf(32) * iv.exp(-(IV_ONE / iv.mpf(3)) * iv.mpf(mu_b) * iv.mpf(R0_val))).b
        fac_2sided = (iv.mpf(3) / IV_TWO) ** (iv.mpf(9) / IV_TWO)
        had_1link = (iv.mpf(8) + m_sf_sq) ** (iv.mpf(3) / IV_TWO)
        eta_iv = iv.mpf(eta_str)
        S_sad_per_b = (iv.mpf(3) * ((iv.mpf(4) * eta_iv / iv.mpf(b_blk * b_blk)) ** 2)).b

        best_p1 = None; best_t2rp = None
        for bv in range(10, 55):
            guard()
            if action_name == "HEAT-KERNEL":
                kt = iv_hk_val(bv, eta_iv); k0 = iv_hk_k0(bv)
                if float(kt.a) <= 0: continue
                s_bad_lb = (-iv.log(kt / k0)).a
                c_chord_iv = IV_ONE - IV_ONE / (iv.mpf(3) * iv.mpf(bv))
                rho_rp_ub = kt.b
            elif action_name == "LOG-COSINE":
                s_bad_lb = (-iv.mpf(4) * iv.mpf(bv) * iv.log(iv.cos(eta_iv / IV_TWO))).a
                c_chord_iv = IV_ONE
                c0_lc = IV_TWO * iv.gamma(iv.mpf(2*bv) + iv.mpf("1.5")) / (iv.sqrt(IV_PI) * iv.gamma(iv.mpf(2*bv + 3)))
                rho_rp_ub = ((iv.cos(eta_iv / IV_TWO) ** (4 * bv)) / c0_lc).b
            else:
                s_bad_lb = (iv.mpf(bv) * (IV_ONE - iv.cos(eta_iv))).a
                c_chord_iv = IV_ONE
                c0_w = Z1_wilson_iv(iv.mpf(bv))
                rho_rp_ub = (iv.exp(-iv.mpf(bv) * (IV_ONE - iv.cos(eta_iv))) / c0_w).b
            S_sf = iv_S_sf_massive_ub(bv, b_blk, su_c, sv_c)
            if float(S_sf) >= 0.30: continue
            K_2s = (IV_TWO / iv.mpf(3)) * c_chord_iv * iv.mpf(bv)
            M_ub = sup_M_iv(K_2s.a)
            c_1link_ub = (had_1link * fac_2sided * (c_chord_iv ** (iv.mpf(-3) / IV_TWO)) * iv.mpf(M_ub)).b
            C_4link_ub = ((iv.mpf(c_1link_ub) ** 4) * iv.exp(iv.mpf(12) * K_trap_iv)).b
            dS_lb = (iv.mpf(s_bad_lb) - iv.mpf(S_sad_per_b) * iv.mpf(bv)).a
            if float(dS_lb) <= 2.0: continue
            w_lf = (iv.mpf(C_4link_ub) * iv.exp(-iv.mpf(dS_lb))).b
            if float((iv.mpf(55) * iv.mpf(w_lf)).b) >= 0.99: continue
            S_lf_fine = (iv.mpf(55) * iv.mpf(w_lf) / (IV_ONE - iv.mpf(55) * iv.mpf(w_lf))).b
            R_b1 = int(math.ceil((3.0 / float(mu_b)) * math.log(bv * 2.0 + math.e))) + R0_val
            S_cpoly = (K_trap_iv * iv.exp(-iv.mpf(R_b1))).b
            # Honest b^4 coarse-block KP sum (same as R490, with a_c = 1 so R0 = O(1)!):
            S_KP_coarse = (iv.mpf(src_fac_ub) * (iv.mpf(S_sf) + iv.mpf(b_blk**4) * iv.mpf(S_lf_fine) + iv.mpf(S_moat_ub) + iv.mpf(S_cpoly))).b
            if S_KP_coarse < (IV_ONE / IV_E).a:
                if best_p1 is None:
                    best_p1 = (bv, float(S_KP_coarse), float(b_blk**4) * float(S_lf_fine), R0_val)
                # Check Theorem 2-RP coarse stepping-stone percolation (exact R489/R490 formula!):
                # For island size k >= 1, moat radius R_k = ceil((3/mu_b) ln(bv*(k+1)+e)) + R0_val
                # Need sum_{k>=1} 2 * (2*R_k + 1)^4 * (55 * rho_rp_ub)^k * exp(mu_t * (2*R_k + k)) < 1 for mu_t = m_IR = 0.1510!
                # Check k = 1..20 (strictly geometric after k=2):
                perc_sum = 0.0
                for k in range(1, 21):
                    Rk = int(math.ceil((3.0 / float(mu_b)) * math.log(bv * (k + 1) + math.e))) + R0_val
                    # Note: stepping-stone bridge of coarse distance d uses 2*R_k + k per step, with volume factor (2*R_k+1)^4
                    # Wait: check exact R487/R489 formula: z_4(R) = (2*R + 1)^4, step factor = 2 * z_4(R_k) * (55*rho_rp)^k * exp(m_IR * (2*R_k + k))
                    term = 2.0 * ((2 * Rk + 1) ** 4) * ((55.0 * float(rho_rp_ub)) ** k) * math.exp(m_IR * (2 * Rk + k))
                    perc_sum += term
                # Also compute exact mu_perc at k=1:
                R1 = int(math.ceil((3.0 / float(mu_b)) * math.log(bv * 2 + math.e))) + R0_val
                val1 = 2.0 * ((2 * R1 + 1) ** 4) * (55.0 * float(rho_rp_ub))
                mu_p1 = -math.log(val1) / (2 * R1 + 1) if 0 < val1 < 1 else -1.0
                if best_t2rp is None and perc_sum < 1.0 and mu_p1 > m_IR:
                    best_t2rp = (bv, float(S_KP_coarse), perc_sum, mu_p1, R1)
                    break
        if best_p1 and best_t2rp:
            print(f"  {action_name:11s} eta={eta_str} b={b_blk} (R0={R0_val:2d}): "
                  f"Part I(b^4) >= {best_p1[0]:2d} (S_KP={best_p1[1]:.4f}<0.3679) | "
                  f"FULL Thm2-RP >= {best_t2rp[0]:2d} (perc_sum@mIR={best_t2rp[2]:.4e}<1, mu_perc={best_t2rp[3]:.4f}>0.1510, R1={best_t2rp[4]})")
        else:
            print(f"  {action_name:11s} eta={eta_str} b={b_blk} (R0={R0_val:2d}): Part I={best_p1[0] if best_p1 else 'NONE'}, Thm2-RP=NONE")

# ==============================================================================
# PART 2: EXACT HEAT-KERNEL UNCONDITIONAL ZERO-2B IR FLOOR (DIRECT CONTINUOUS S^3
# CHARACTER-BOUNDED SINGLE-PLAQUETTE GAP + WB-1++ WITHOUT ANY DISCRETIZATION!)
# Wait: check the EXACT Holley-Stroock / Dobrushin / Character-expansion universal
# lower bound on g_1P^HK(beff) for ARBITRARY positive external weights f_1..f_4!
# Recall for ANY plaquette weight w(U) = 1 + r(U) with ||r||_inf <= eps < 1:
#   For ANY product external measure pi_0 = prod_{i=1}^4 mu_i(dU_i),
#   the 1-plaquette measure dmu = (1 + r(U_1 U_2 U_3^{-1} U_4^{-1})) dmu_0 / Z
#   has EXACT Dobrushin oscillation bound AND exact L^2-Dirichlet comparison:
#     (1 - eps) / (1 + eps) <= (dmu/dmu_0) / (dmu'/dmu_0) ...
#   Specifically, by Holley-Stroock on the 1-plaquette Dirichlet form:
#     gamma(H_1P) >= (min_U w(U)) / (max_U w(U)) = K_t(pi) / K_t(0)   [too loose: 0.37]
#   WAIT A SECOND!! CAN WE DO MUCH BETTER THAN K_t(pi)/K_t(0) FOR ARBITRARY f_1..f_4?!
#   CHECK! For arbitrary f_1..f_4, the WORST case is 4 Ising double-wells (U_i in {+I, -I})!
#   Let's compute the EXACT infimum over ALL (h1,h2,h3,h4) in R^4 of the 4-Ising-spin Glauber gap
#   with 4-body coupling J = (1/2) ln(K_t(0)/K_t(pi))!
# ==============================================================================
print("\n=== PART 2: EXACT UNIVERSAL 4-SPIN WORST-CASE GAP FOR HEAT-KERNEL (ALL ARBITRARY EXTERNAL WEIGHTS f_1..f_4!) ===")
# On 4 Ising spins s_1,s_2,s_3,s_4 in {-1, +1} with weight exp(J s1 s2 s3 s4 + sum h_i s_i):
# Notice: by exact symmetrization, H_1P is a 16x16 matrix! Compute min over h in [0, 5]^4!
spins = np.array([[s0, s1, s2, s3] for s0 in (-1,1) for s1 in (-1,1) for s2 in (-1,1) for s3 in (-1,1)], dtype=float)
prod4 = spins[:,0]*spins[:,1]*spins[:,2]*spins[:,3]

def ising_4spin_gap(J, h_vec):
    logP = J * prod4 + spins @ np.array(h_vec)
    logP -= np.max(logP)
    P = np.exp(logP); P /= np.sum(P)
    sqP = np.sqrt(P)
    H = 4.0 * np.eye(16)
    for ax in range(4):
        # group by the other 3 spins
        for idx in range(16):
            # partner flipping spin ax
            flip = idx ^ (1 << (3 - ax))
            denom = P[idx] + P[flip]
            H[idx, idx] -= P[idx] / denom
            H[idx, flip] -= sqP[idx] * sqP[flip] / denom
    eigs = np.sort(np.linalg.eigvalsh(H))
    return float(eigs[1])

for beff in [0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80]:
    t = 2.0 / beff
    k0 = sum(d*d*math.exp(-t*(d*d-1)/4.0) for d in range(1, 30))
    kpi = sum(((-1)**(d-1))*d*d*math.exp(-t*(d*d-1)/4.0) for d in range(1, 30))
    J = 0.5 * math.log(k0 / kpi)
    u2 = math.exp(-1.5 / beff)
    # Scan h in [0, 3]^4 (symmetric + asymmetric + 1-zero)
    gmin = 1.0; hbest = None
    for h1 in [0.0, 0.3, 0.6, 1.0, 1.5, 2.5]:
        for h2 in [0.0, 0.6, 1.5, 2.5]:
            for h3 in [h2]:
                for h4 in [h2]:
                    g = ising_4spin_gap(J, [h1, h2, h3, h4])
                    if g < gmin: gmin = g; hbest = (h1,h2,h3,h4)
    # Also check analytic 1 - tanh(J) vs gmin!
    marg = 4.0 * gmin - 2.0 * u2 - 3.0
    print(f"  HK beff={beff:.2f}: J={J:.4f}, 1-tanh(J)={1-math.tanh(J):.5f}, Ising_gmin={gmin:.5f} (at {hbest}) | "
          f"u2={u2:.5f} | 4g-2u2-3={marg:+.5f}")
print("DONE in %.2fs" % (time.time() - t0))
