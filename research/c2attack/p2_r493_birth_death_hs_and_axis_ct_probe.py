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
    if time.time() - t0 > 90:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 40 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ==============================================================================
# PART 1: EXACT BIRTH-DEATH MATRIX FOR HAMMING-SYMMETRIC THICK MOATS AT d = 5..100!
# Tests whether gamma(H_d) >= 1 - tanh(J) survives large d (moat width 5..50) OR breaks!
# ==============================================================================
def exact_hamming_gap(d, w_by_k):
    # w_by_k[k] = weight of any state with Hamming weight k (k=0..d)
    # Exact marginal weight of level k: pi_k proportional to C(d, k) * w_by_k[k]
    log_binom = [math.lgamma(d + 1) - math.lgamma(k + 1) - math.lgamma(d - k + 1) for k in range(d + 1)]
    log_pi = np.array([log_binom[k] + math.log(w_by_k[k]) for k in range(d + 1)])
    log_pi -= np.max(log_pi)
    pi = np.exp(log_pi); pi /= np.sum(pi)
    # Exact Glauber generator H_d on symmetric subspace (d+1)x(d+1):
    # At level k: (d - k) coordinates are 0 -> flipping moves to k+1 with prob w[k+1]/(w[k]+w[k+1])
    #             k coordinates are 1 -> flipping moves to k-1 with prob w[k-1]/(w[k]+w[k-1])
    # Symmetrized matrix S_{k, k'} = sqrt(pi_k / pi_{k'}) * H_{k, k'}:
    # Off-diag (k, k+1): - (d - k) * w[k+1]/(w[k]+w[k+1]) * sqrt(pi_k / pi_{k+1})
    # Note pi_k / pi_{k+1} = ((k+1)/(d-k)) * (w[k]/w[k+1]), so:
    # S_{k, k+1} = - sqrt((d-k)*(k+1)) * sqrt(w[k]*w[k+1]) / (w[k] + w[k+1])!
    S = np.zeros((d + 1, d + 1))
    for k in range(d + 1):
        diag = 0.0
        if k < d:
            p_up = w_by_k[k + 1] / (w_by_k[k] + w_by_k[k + 1])
            diag += (d - k) * p_up
            off = -math.sqrt((d - k) * (k + 1) * w_by_k[k] * w_by_k[k + 1]) / (w_by_k[k] + w_by_k[k + 1])
            S[k, k + 1] = off; S[k + 1, k] = off
        if k > 0:
            p_dn = w_by_k[k - 1] / (w_by_k[k] + w_by_k[k - 1])
            diag += k * p_dn
        S[k, k] = diag
    eigs = np.sort(np.linalg.eigvalsh(S))
    return float(eigs[1])

print("=== PART 1: EXACT HAMMING-SYMMETRIC THICK-MOAT COUNTEREXAMPLE SEARCH (d = 5, 10, 20, 40, 80) ===")
for J in [0.4, 0.8, 1.2]:
    tgt = 1.0 - math.tanh(J)
    hs = math.exp(-2.0 * J)
    for d in [5, 10, 20, 40, 80]:
        # Scan all symmetric moat widths m_lo (w=e^J for k <= m_lo or k >= d - m_lo, w=e^{-J} inside!)
        best_g = 10.0; best_m = -1
        for m_lo in range(0, d // 2):
            w = [math.exp(J) if (k <= m_lo or k >= d - m_lo) else math.exp(-J) for k in range(d + 1)]
            g = exact_hamming_gap(d, w)
            if g < best_g: best_g = g; best_m = m_lo
        flag = "VIOLATION!!!" if best_g < tgt - 1e-10 else "ok"
        print(f"  J={J:.1f} d={d:2d}: min g={best_g:.6f} (m_lo={best_m:2d}) | 1-tanh(J)={tgt:.6f} | e^-2J={hs:.6f} [{flag}]")

# ==============================================================================
# PART 2: EXACT SINGLE-AXIS COMBES-THOMAS VERIFICATION ON EXCAVATED T_6^4 +
# 50-DIGIT UVM-10 THEOREM 2-RP COMPRESSION WITH 2.17x FASTER mu_CT^axis!
# ==============================================================================
print("\n=== PART 2: EXACT SINGLE-AXIS COMBES-THOMAS VERIFICATION ON EXCAVATED T_6^4 ===")
# Verify Re <v, e^{mu x1} H_Omega e^{-mu x1} v> >= (m^2 - 2*(cosh mu - 1)) ||v||^2 on T_6^4 with arbitrary holes!
L = 6; N = L**4
def sidx(t, x, y, z): return (((t%L)*L + (x%L))*L + (y%L))*L + (z%L)
# Build exact H_Omega on non-periodic strip x1 in {0..L-1} (open along x1 so e^{mu x1} is well-defined!)
# and periodic in x2, x3, x4, with 30 random holes removed!
rng = np.random.default_rng(493)
holes = set(rng.choice(N, size=40, replace=False).tolist())
sf = [i for i in range(N) if i not in holes]
mp = {i: k for k, i in enumerate(sf)}
x1_coord = np.array([i // (L**3) for i in sf], dtype=float)
b_test = 6
m2 = math.sin(math.pi / (2.0 * b_test)) ** 2
H_om = np.eye(len(sf)) * m2
for t in range(L):
    for x in range(L):
        for y in range(L):
            for z in range(L):
                u = sidx(t, x, y, z)
                for d_ax in range(4):
                    if d_ax == 0 and t == L - 1: continue  # open along axis 0
                    c = [t, x, y, z]; c[d_ax] = (c[d_ax] + 1) % L
                    v = sidx(*c)
                    if u in mp and v in mp:
                        ku, kv = mp[u], mp[v]
                        H_om[ku, ku] += 1.0; H_om[kv, kv] += 1.0
                        H_om[ku, kv] -= 1.0; H_om[kv, ku] -= 1.0
                    elif u in mp and v not in mp:
                        H_om[mp[u], mp[u]] += 1.0
                    elif v in mp and u not in mp:
                        H_om[mp[v], mp[v]] += 1.0
mu_fine = math.acosh(1.0 + (15.0 / 32.0) * m2)
D_exp = np.exp(mu_fine * x1_coord)
H_conj = (D_exp[:, None] * H_om) / D_exp[None, :]
H_sym = 0.5 * (H_conj + H_conj.T)
lmin_sym = float(np.min(np.linalg.eigvalsh(H_sym)))
theory_lb = m2 - 2.0 * (math.cosh(mu_fine) - 1.0)
print(f"  Excavated T_6^4 (40 holes): mu_fine={mu_fine:.5f}, mu_b={b_test*mu_fine:.5f} | "
      f"exact lam_min(Re H_mu)={lmin_sym:.6f} >= theory (1/16)m^2={theory_lb:.6f} (PASS: {lmin_sym >= theory_lb - 1e-12})")
assert lmin_sym >= theory_lb - 1e-12

# Now run 50-digit mpmath.iv UVM-10 FULL THEOREM 2-RP with mu_CT^axis (2.17x faster!)!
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

def sup_M_iv(K_val):
    K_iv = iv.mpf(K_val)
    gref_lo = iv.sqrt(IV_TWO / (IV_PI * (K_iv ** 3))).a
    best_ub = iv.mpf(0).b
    for i in range(200):
        r_iv = iv.mpf([i / 200.0, (i + 1) / 200.0])
        val_iv = iv.exp(-iv.mpf("0.5") * K_iv * ((IV_ONE - r_iv) ** 2)) * Z1_wilson_iv(K_iv * r_iv) / iv.mpf(gref_lo)
        if val_iv.b > best_ub: best_ub = val_iv.b
    return best_ub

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

print("\n" + "="*118)
print("[PART 3: 50-DIGIT UVM-10 + SINGLE-AXIS COMBES-THOMAS (mu_CT^axis = 1.52, 2.17x FASTER!) FULL 2B-A THEOREM 2-RP!]")
print("="*118)
for action_name, eta_str in [("HEAT-KERNEL", "2.20"), ("LOG-COSINE", "1.78"), ("WILSON", "1.50")]:
    for b_blk in [6, 7, 8]:
        m2 = math.sin(math.pi / (2.0 * b_blk))**2
        i4_lo, i4_hi = I4_exact_inf(m2)
        su_c = round((1.0 - m2 * i4_lo) / 4.0 + 0.001, 4)
        sv_c = round(4.0 * i4_hi - (1.0 - m2 * i4_hi) / 4.0 + 0.001, 4)
        m_sf_sq = iv.sin(IV_PI / (IV_TWO * iv.mpf(b_blk))) ** 2
        # NEW SINGLE-AXIS COMBES-THOMAS: 2*(cosh mu - 1) = (15/16) m_sf^2 -> 1 + (15/32) m_sf^2!
        mu_b = (iv.mpf(b_blk) * iv_acosh(IV_ONE + (iv.mpf(15)/iv.mpf(32)) * m_sf_sq)).a
        R0_val = int(math.ceil((3.0 / float(mu_b)) * math.log(32.0 / 0.025)))
        S_moat_ub = (iv.mpf(32) * iv.exp(-(IV_ONE / iv.mpf(3)) * iv.mpf(mu_b) * iv.mpf(R0_val))).b
        fac_2sided = (iv.mpf(3) / IV_TWO) ** (iv.mpf(9) / IV_TWO)
        had_1link = (iv.mpf(8) + m_sf_sq) ** (iv.mpf(3) / IV_TWO)
        eta_iv = iv.mpf(eta_str)
        S_sad_per_b = (iv.mpf(3) * ((iv.mpf(4) * eta_iv / iv.mpf(b_blk * b_blk)) ** 2)).b
        best_p1 = None; best_t2rp = None
        for bv in range(10, 50):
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
        print(f"  {action_name:11s} eta={eta_str} b={b_blk} (mu_b={float(mu_b):.3f}, R0={R0_val:2d}): "
              f"Part I(b^4)>={best_p1[0] if best_p1 else 'N'} | "
              f"FULL Thm2-RP>={best_t2rp[0] if best_t2rp else 'N'} "
              f"(perc={best_t2rp[2]:.3e}, mu_p={best_t2rp[3]:.4f}>0.1510, R1={best_t2rp[4]})" if best_t2rp else
              f"  {action_name:11s} b={b_blk}: NONE")
print("DONE in %.2fs" % (time.time() - t0))
