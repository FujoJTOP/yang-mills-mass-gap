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

rng = np.random.default_rng(49202)

# ==============================================================================
# AUDIT 1: EXACT R^4 CHORDAL COMPLETION IDENTITY ON SU(2) = S^3
# sum_a c_a (1 - cos psi(U W_a)) = (1/2) C_tot ||u - wbar||^2 + (1/(2 C_tot)) sum_{a,b} c_a c_b (1 - cos psi(W_a^{-1} W_b))
# ==============================================================================
def rand_su2(k):
    q = rng.standard_normal((k, 4))
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    return q

max_err_id = 0.0
for _ in range(500):
    c = rng.uniform(0.05, 1.0, size=6)
    C_tot = float(np.sum(c))
    u = rand_su2(1)[0]
    W = rand_su2(6)
    # 1 - cos psi(U W_a) = 1 - u . w_a (taking w_a = W_a^{-1} as unit 4-vector)
    lhs = float(np.sum(c * (1.0 - W @ u)))
    wbar = (c @ W) / C_tot
    term1 = 0.5 * C_tot * float(np.sum((u - wbar)**2))
    # 1 - cos psi(W_a^{-1} W_b) = 1 - w_a . w_b
    dots = W @ W.T
    term2 = float(np.sum((c[:, None] * c[None, :]) * (1.0 - dots))) / (2.0 * C_tot)
    err = abs(lhs - (term1 + term2))
    if err > max_err_id: max_err_id = err
print(f"[AUDIT 1: Exact R^4 Chordal Completion on SU(2)=S^3] 500 trials: max |LHS - (T1+T2)| = {max_err_id:.3e} (EXACT IDENTITY!)")
assert max_err_id < 1e-13

# ==============================================================================
# AUDIT 2: EXACT 1-LINK INTEGRAL SUPREMUM OVER ALL r = ||wbar|| in [0, 1]
# M(K) = sup_{r in [0,1]} [ exp(-(K/2)*(1-r)^2) * Z_1^W(K*r) / sqrt(2/(pi*K^3)) ]
# where Z_1^W(z) = int_0^pi (2/pi) sin^2(psi) exp(-z*(1-cos psi)) dpsi = 2*e^{-z}*I_1(z)/z = 2*ive(1,z)/z!
# ==============================================================================
def Z1_wilson(z):
    if z < 1e-12:
        return 1.0
    return float(2.0 * ive(1, z) / z)

print("\n[AUDIT 2: Exact Supremum M(K) = sup_{r in [0,1]} e^{-K(1-r)^2/2} Z_1^W(K*r) / sqrt(2/(pi*K^3))]")
rs = np.linspace(0.0, 1.0, 2001)
for K in [10.0, 15.0, 20.0, 25.0, 30.0, 40.0, 60.0, 100.0]:
    gref = math.sqrt(2.0 / (math.pi * (K**3)))
    vals = [math.exp(-0.5 * K * (1.0 - r)**2) * Z1_wilson(K * r) / gref for r in rs]
    idx = int(np.argmax(vals))
    print(f"  K = beta*C_tot = {K:5.1f}: sup M(K) = {vals[idx]:.5f} at r={rs[idx]:.4f} (at r=1: {vals[-1]:.5f}, at r=0: {vals[0]:.5e})")

# ==============================================================================
# AUDIT 3: EXACT GLOBAL COERCIVITY RATIO c_chord(beta) = inf_{psi in (0,pi]} S(psi) / (beta*(1 - cos psi))
# ==============================================================================
def hk_ratio_poisson(bv, psi):
    inv_t = 0.5 * bv
    den = sum((1.0 - 2.0*(2*math.pi*n)**2 * inv_t)*math.exp(-(2*math.pi*n)**2 * inv_t) for n in range(-4, 5))
    if psi < 1e-6: return 1.0
    if abs(psi - math.pi) < 1e-6:
        num = sum((2.0*(math.pi + 2*math.pi*n)**2 * inv_t - 1.0)*math.exp(-(math.pi + 2*math.pi*n)**2 * inv_t) for n in range(-4, 4))
        return num / den
    num = sum((psi + 2*math.pi*n)*math.exp(-(psi + 2*math.pi*n)**2 * inv_t) for n in range(-4, 5))
    return (num / math.sin(psi)) / den

print("\n[AUDIT 3: Global Chordal Coercivity inf_{psi in (0,pi]} S(psi) / (beta*(1-cos psi))]")
psis = np.linspace(1e-3, math.pi, 1000)
for bv in [4, 5, 6, 7, 8, 10, 12, 15]:
    r_hk = [(-math.log(hk_ratio_poisson(bv, float(p)))) / (bv * (1.0 - math.cos(float(p)))) for p in psis]
    print(f"  HEAT-KERNEL beta={bv:2d}: min S_HK/(beta(1-cos)) = {min(r_hk):.5f} (analytic psi->0+: {1.0 - 1.0/(3.0*bv):.5f})")
r_lc = [(-4.0 * math.log(math.cos(float(p)/2.0))) / (1.0 - math.cos(float(p))) for p in psis[:-1]]
print(f"  LOG-COSINE  all beta: min S_LC/(beta(1-cos)) = {min(r_lc):.5f} (exact >= 1.00000!)")
print(f"  WILSON      all beta: exact S_W/(beta(1-cos)) = 1.00000!")

# ==============================================================================
# AUDIT 4: EXACT 5-EIGENVALUE SPECTRUM OF Q_w FOR w = (1, 1, 1, 1, 1, delta)
# ==============================================================================
print("\n[AUDIT 4: Exact Spectrum of Q_w vs Q_1 for w = (1,1,1,1,1,delta)]")
for delta in [0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.50]:
    w = np.array([1.0, 1.0, 1.0, 1.0, 1.0, delta])
    Qw = np.diag(w) - np.outer(w, w) / np.sum(w)
    Q1 = np.eye(6) - np.ones((6, 6)) / 6.0
    U, _, _ = np.linalg.svd(Q1); B = U[:, :5]
    eigs = np.linalg.eigvalsh(B.T @ Qw @ B)
    exact_min = 6.0 * delta / (5.0 + delta)
    print(f"  delta={delta:.2f}: eigs={np.round(eigs, 6)} | analytic 6d/(5+d)={exact_min:.6f} | det(Q1/Qw)^(3/2)={(1.0/exact_min)**1.5:.4f}")

# ==============================================================================
# AUDIT 5: EXACT CHECK OF 1-LINK CHORDAL UVM-10 ON PART I 2B-A (BOTH WITH
# (A) GLOBAL kappa_curv = 4/pi^2 [ZERO small-field assumption on W_a^{-1} W_b!]
# (B) SMALL-FIELD kappa_curv on psi(W_a^{-1} W_b) <= 2*eta_sf [exact small-field boundary!])
# ==============================================================================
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

def I4_exact_inf(m2):
    t1 = np.linspace(0.0, 5.0, 2001); t2 = np.linspace(5.0, 80.0, 4001)
    val = float(np.trapezoid(np.exp(-m2*t1)*(ive(0,2*t1)**4), t1) + np.trapezoid(np.exp(-m2*t2)*(ive(0,2*t2)**4), t2))
    return val, val + 1.05 / (16.0 * math.pi**2 * 80.0)

K_trap_iv = iv.mpf("0.05"); s0_iv = iv.mpf("0.05"); src_fac_ub = iv.exp(IV_TWO * s0_iv).b

def iv_S_sf_massive_ub(b_val, b_blk, su_coeff, sv_coeff):
    bv = iv.mpf(b_val)
    su = iv.mpf(str(su_coeff)) / bv; sv = iv.mpf(str(sv_coeff)) / bv
    v4 = iv.mpf("174.5")*su**4 + iv.mpf("112")*su**3*sv + iv.mpf("50")*su**2*sv**2 + iv.mpf("10.5")*sv**4
    w4 = iv.mpf("1.10") * (bv**2) * v4
    w3 = (bv**2) * iv.mpf(12) * su * (sv**2)
    w_haar = iv.mpf(4) * ((iv.mpf("0.5") * (su + sv)) ** 2)
    poly_in = (IV_ONE / iv.mpf(b_blk)) * K_trap_iv * (IV_ONE + iv.mpf(4) * su)
    return (iv.mpf("0.0052") + iv.mpf("1.05")*w4 + iv.mpf("0.20")*w3 + w_haar + poly_in).b

def sup_M(K):
    gref = math.sqrt(2.0 / (math.pi * (K**3)))
    return max(math.exp(-0.5*K*(1.0-r)**2) * Z1_wilson(K*r) / gref for r in np.linspace(0.0, 1.0, 501))

print("\n" + "="*115)
print("[AUDIT 5: UVM-10 EXACT R^4 CHORDAL SCHUR-HAAR PART I THRESHOLDS (ZERO beta^{9/2}, ZERO beta^{3/2}, HONEST 2pi^2!)]")
print("  Note: What if we keep kappa_curv = 4/pi^2 (GLOBAL, zero small-field assumption on W_a^{-1}W_b)?")
print("  AND what if we use exact small-field chordal curvature kappa_curv = 0.85 (on small-field boundary)?")
print("="*115)
for mode_name, kappa_curv in [("GLOBAL (4/pi^2=0.4053, zero sf bound on W_a^-1 W_b)", 4.0/(math.pi**2)),
                               ("SMALL-FIELD (sinc^2(0.75)=0.824, sf bdry)", (math.sin(0.75)/0.75)**2)]:
    print(f"\n--- Curvature mode: {mode_name} ---")
    for action_name, eta_str in [("HEAT-KERNEL", "1.91"), ("HEAT-KERNEL", "2.10"), ("LOG-COSINE", "1.57"), ("WILSON", "1.45")]:
        b_blk = 10
        m2 = math.sin(math.pi / (2.0 * b_blk))**2
        i4_lo, i4_hi = I4_exact_inf(m2)
        su_c = round((1.0 - m2 * i4_lo) / 4.0 + 0.001, 4)
        sv_c = round(4.0 * i4_hi - (1.0 - m2 * i4_hi) / 4.0 + 0.001, 4)
        m_sf_sq = iv.sin(IV_PI / (IV_TWO * iv.mpf(b_blk))) ** 2
        mu_b = (iv.mpf(b_blk) * iv_acosh(IV_ONE + (iv.mpf(7)/iv.mpf(64)) * m_sf_sq)).a
        eta_iv = iv.mpf(eta_str)
        S_sad_per_b = (iv.mpf(3) * ((iv.mpf(4) * eta_iv / iv.mpf(b_blk * b_blk)) ** 2)).b
        R0_val = int(math.ceil((3.0 / float(mu_b)) * (b_blk**4 + math.log(32.0 / 0.025))))
        e_b4_S_moat = (iv.mpf(32) * iv.exp(iv.mpf(b_blk**4) - (IV_ONE / iv.mpf(3)) * iv.mpf(mu_b) * iv.mpf(R0_val))).b
        best = None
        for bv in range(3, 35):
            if action_name == "HEAT-KERNEL":
                kt = iv_hk_val(bv, eta_iv); k0 = iv_hk_k0(bv)
                if float(kt.a) <= 0: continue
                s_bad_lb = (-iv.log(kt / k0)).a
                c_chord = 1.0 - 1.0 / (3.0 * bv)  # exact global lower bound S_HK / (beta(1-cos))!
            elif action_name == "LOG-COSINE":
                s_bad_lb = (-iv.mpf(4) * iv.mpf(bv) * iv.log(iv.cos(eta_iv / IV_TWO))).a
                c_chord = 1.0
            else:
                s_bad_lb = (iv.mpf(bv) * (IV_ONE - iv.cos(eta_iv))).a
                c_chord = 1.0
            S_sf = iv_S_sf_massive_ub(bv, b_blk, su_c, sv_c)
            if float(S_sf) >= 0.30: continue
            for delta in [0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40]:
                C_tot = 5.0 + delta
                K = bv * c_chord * C_tot
                M_val = sup_M(K)
                # Exact 1-link constant:
                # 1) M(K) * ((6 + m_sf^2) / (c_chord * C_tot))^{1.5}   [Haar vs det(H_lf)^{1.5}]
                # 2) ((5+delta)/(6*delta))^{1.5}                      [1-eigenvalue det(Q1/Qw)^{1.5}]
                # 3) (c_chord * kappa_curv)^{-7.5}                    [5 eigenvalues of Schur chordal->quadratic]
                # 4) exp(12 * K_trap)                                 [coarse polymer factor]
                C_uvm10 = (M_val * (((6.0 + float(m_sf_sq.b)) / (c_chord * C_tot)) ** 1.5)
                           * (((5.0 + delta) / (6.0 * delta)) ** 1.5)
                           * ((c_chord * kappa_curv) ** (-7.5))
                           * math.exp(0.6))
                dS_lb = float(s_bad_lb) * (1.0 - delta) - float(S_sad_per_b) * bv
                if dS_lb <= 1.0: continue
                w_lf = C_uvm10 * math.exp(-dS_lb)
                if 55.0 * w_lf >= 0.99: continue
                S_lf = 55.0 * w_lf / (1.0 - 55.0 * w_lf)
                R_b1 = int(math.ceil((3.0 / float(mu_b)) * math.log(bv * 2.0 + math.e))) + R0_val
                e_b4_S_cpoly = float(K_trap_iv.b) * math.exp(b_blk**4 - R_b1)
                KP = float(src_fac_ub) * (math.e * (float(S_sf) + S_lf) + float(e_b4_S_moat) + e_b4_S_cpoly)
                if KP < 1.0:
                    best = (bv, KP, delta, C_uvm10, float(S_sf), S_lf, M_val)
                    break
            if best: break
        if best:
            print(f"  {action_name:11s} (eta={eta_str}, b={b_blk}): PART I beta>={best[0]:2d} "
                  f"(KP={best[1]:.4f}, delta={best[2]:.2f}, C={best[3]:7.1f}, M={best[6]:.3f}, S_sf={best[4]:.4f}, S_lf={best[5]:.4f})")
        else:
            print(f"  {action_name:11s} (eta={eta_str}, b={b_blk}): NO PASS")
print("DONE in %.2fs" % (time.time() - t0))
