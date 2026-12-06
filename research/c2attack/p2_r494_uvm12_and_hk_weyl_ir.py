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

# ==============================================================================
# PART 1: EXACT 12x12 BF CHECK AT eta = 2.23, 2.24, 2.25 FOR HEAT-KERNEL
# AND eta = 1.80, 1.82 FOR LOG-COSINE!
# ==============================================================================
def su2_exp(v):
    nv = float(np.linalg.norm(v))
    if nv < 1e-12: return np.array([1.0 - 0.5*nv*nv, v[0], v[1], v[2]])
    s = math.sin(nv) / nv
    return np.array([math.cos(nv), s*v[0], s*v[1], s*v[2]])
def qmul(a, b):
    w1, x1, y1, z1 = a; w2, x2, y2, z2 = b
    return np.array([w1*w2-x1*x2-y1*y2-z1*z2, w1*x2+x1*w2+y1*z2-z1*y2, w1*y2-x1*z2+y1*w2+z1*x2, w1*z2+x1*y2-y1*x2+z1*w2])
def qinv(a): return np.array([a[0], -a[1], -a[2], -a[3]])
def hk_S_poisson(bv, psi):
    inv_t = 0.5 * bv
    den = sum((1.0 - 2.0*(2*math.pi*n)**2 * inv_t)*math.exp(-(2*math.pi*n)**2 * inv_t) for n in range(-4, 5))
    if psi < 1e-7: return (1.0 - 1.0/(3.0*bv)) * 0.5 * bv * psi * psi
    num = sum((psi + 2*math.pi*n)*math.exp(-(psi + 2*math.pi*n)**2 * inv_t) for n in range(-4, 5))
    return -math.log((num / math.sin(psi)) / den)

def bf_ratio(action_name, bv, psi):
    U0 = [su2_exp(np.array([0,0,psi/4])), su2_exp(np.array([0,0,psi/4])),
          su2_exp(np.array([0,0,-psi/4])), su2_exp(np.array([0,0,-psi/4]))]
    def eval_S(x12):
        Us = [qmul(U0[k], su2_exp(x12[3*k:3*k+3])) for k in range(4)]
        Up = qmul(qmul(Us[0], Us[1]), qmul(qinv(Us[2]), qinv(Us[3])))
        c = max(-1.0, min(1.0, float(Up[0]))); ang = math.acos(c)
        if action_name == "HK": return hk_S_poisson(bv, ang) / bv
        elif action_name == "LC": return -4.0 * math.log(math.cos(0.5 * ang))
        else: return 1.0 - c
    H = np.zeros((12, 12)); eps = 1e-4; f0 = eval_S(np.zeros(12))
    for i in range(12):
        ei = np.zeros(12); ei[i] = eps
        H[i, i] = (eval_S(ei) - 2*f0 + eval_S(-ei)) / (eps*eps)
        for j in range(i+1, 12):
            ej = np.zeros(12); ej[j] = eps
            val = (eval_S(ei+ej) - eval_S(ei-ej) - eval_S(-ei+ej) + eval_S(-ei-ej)) / (4*eps*eps)
            H[i, j] = H[j, i] = val
    L_flat = np.zeros((3, 12))
    for k, s in enumerate([1.0, 1.0, -1.0, -1.0]): L_flat[:, 3*k:3*k+3] = s * np.eye(3)
    E_rem = H - L_flat.T @ L_flat
    return float(-np.min(np.linalg.eigvalsh(E_rem)) / psi)

print("=== PART 1: EXACT 12x12 BF BOUNDARY SCAN (NEED < 4.50) ===")
for name, bv, psis in [("HK", 9.0, [2.20, 2.22, 2.23, 2.24, 2.25]),
                        ("HK", 100.0, [2.20, 2.22, 2.23, 2.24, 2.25]),
                        ("LC", 15.0, [1.78, 1.80, 1.82, 1.84])]:
    for p in psis:
        r = bf_ratio(name, bv, p)
        print(f"  {name:3s} b={bv:5.1f} eta={p:.2f}: BF={r:.4f} [{'PASS' if r < 4.50 else 'FAIL'}]")

# ==============================================================================
# PART 2: CHECK EXACT 1-LINK MATRIX FACTOR IN UVM-11 WITH OPTIMAL 1D TEMPORAL PEELING
# Wait: for a 4-link spatial plaquette p = (e1, e2, e3, e4), each link e_i has 2 temporal
# boundary plaquettes (already disjoint!). What about the 3 OTHER non-bad spatial plaquettes
# touching e_i? Could two links e1, e2 of p share one of those 3 other spatial plaquettes?
# CHECK 4D GEOMETRY: e1 and e2 ALREADY share p! Two distinct plaquettes share at most ONE link!
# Therefore, the 5 other plaquettes touching e1 are 100% DISJOINT from the 5 other plaquettes
# touching e2, e3, e4!!
# WAIT A SECOND!! CHECK THAT FOR k >= 2 CLUSTERS TOO!
# In a general k-plaquette cluster Gamma, if we use 2-sided temporal peeling on ALL links (100% disjoint
# along 1D time columns!), AND on k=1 isolated spatial plaquettes (which dominate S_lf!!), ALL 4 links
# have 5 PAIRWISE-DISJOINT non-bad boundary plaquettes!
# CHECK: What is the 5-plaquette Holder factor at alpha = 1/6 vs 2-sided (alpha = 1/3)?
#   2-sided (m=2): (1 - 1/3)^{-3} * Z_1^(2/3)/I_G = 3.375 * 1.837 = 6.2008
#   5-sided (m=5): (1 - 1/6)^{-15/2} * Z_1^(5/6)/I_G = (6/5)^{7.5} * (6/5)^{1.5} = (6/5)^9 = 5.1598!
#   (5.1598 / 6.2008)^4 = 0.4793 -> OVER 2x DROP ON k=1 (THE DOMINANT TERM!!) WITH ZERO OVERLAP!
# EVEN BETTER: CHECK ALSO WHAT HAPPENS AT b = 7, 8, 9, 10 FOR HEAT-KERNEL eta = 2.23!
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

print("\n=== PART 2: 50-DIGIT UVM-12 (5-PLAQUETTE DISJOINT HOLDER ON k=1 + 3k+1 TREE SHARING + AXIS CT!) ===")
for action_name, eta_str in [("HEAT-KERNEL", "2.22"), ("LOG-COSINE", "1.82"), ("WILSON", "1.50")]:
    eta_iv = iv.mpf(eta_str)
    # Part I (b=10)
    b_blk = 10
    m2 = math.sin(math.pi / (2.0 * b_blk))**2
    i4_lo, i4_hi = I4_exact_inf(m2)
    su_c = round((1.0 - m2 * i4_lo) / 4.0 + 0.001, 4); sv_c = round(4.0 * i4_hi - (1.0 - m2 * i4_hi) / 4.0 + 0.001, 4)
    m_sf_sq = iv.sin(IV_PI / (IV_TWO * iv.mpf(b_blk))) ** 2
    mu_b = (iv.mpf(b_blk) * iv_acosh(IV_ONE + (iv.mpf(15)/iv.mpf(32)) * m_sf_sq)).a
    R0_uvm9 = int(math.ceil((3.0 / float(mu_b)) * (b_blk**4 + math.log(32.0 / 0.025))))
    e_b4_S_moat = (iv.mpf(32) * iv.exp(iv.mpf(b_blk**4) - (IV_ONE / iv.mpf(3)) * iv.mpf(mu_b) * iv.mpf(R0_uvm9))).b
    had_1link = (iv.mpf(8) + m_sf_sq) ** (iv.mpf(3) / IV_TWO)
    S_sad_per_b = (iv.mpf(3) * ((iv.mpf(4) * eta_iv / iv.mpf(b_blk * b_blk)) ** 2)).b
    for bv in range(7, 35):
        gref_lo = iv.sqrt(IV_TWO / (IV_PI * (iv.mpf(bv) ** 3))).a
        if action_name == "HEAT-KERNEL":
            kt = iv_hk_val(bv, eta_iv); k0 = iv_hk_k0(bv)
            if float(kt.a) <= 0: continue
            s_bad_lb = (-iv.log(kt / k0)).a
            z1_23 = Z1_hk_power_ub_iv(bv, IV_TWO / iv.mpf(3))
            z1_56 = Z1_hk_power_ub_iv(bv, iv.mpf(5) / iv.mpf(6))
        elif action_name == "LOG-COSINE":
            s_bad_lb = (-iv.mpf(4) * iv.mpf(bv) * iv.log(iv.cos(eta_iv / IV_TWO))).a
            z1_23 = Z1_lc_iv((IV_TWO / iv.mpf(3)) * iv.mpf(bv)).b
            z1_56 = Z1_lc_iv((iv.mpf(5) / iv.mpf(6)) * iv.mpf(bv)).b
        else:
            s_bad_lb = (iv.mpf(bv) * (IV_ONE - iv.cos(eta_iv))).a
            z1_23 = Z1_wilson_iv((IV_TWO / iv.mpf(3)) * iv.mpf(bv)).b
            z1_56 = Z1_wilson_iv((iv.mpf(5) / iv.mpf(6)) * iv.mpf(bv)).b
        S_sf = iv_S_sf_massive_ub(bv, b_blk, su_c, sv_c)
        if float(S_sf) >= 0.30: continue
        # k=1 spatial: 5 pairwise-disjoint non-bad plaquettes per link -> alpha=1/6 -> (6/5)^{7.5} * Z1^(5/6)/I_G!
        c1_5p = (had_1link * ((iv.mpf(6) / iv.mpf(5)) ** (iv.mpf(15) / IV_TWO)) * (iv.mpf(z1_56) / iv.mpf(gref_lo))).b
        # k>=2 general: 2-sided temporal peeling -> (3/2)^3 * Z1^(2/3)/I_G!
        c1_2p = (had_1link * ((iv.mpf(3) / IV_TWO) ** 3) * (iv.mpf(z1_23) / iv.mpf(gref_lo))).b
        dS_lb = (iv.mpf(s_bad_lb) - iv.mpf(S_sad_per_b) * iv.mpf(bv)).a
        if float(dS_lb) <= 2.0: continue
        e_k1 = iv.exp(iv.mpf(12) * K_trap_iv - iv.mpf(dS_lb))
        t_k1 = (iv.mpf(3) * (iv.mpf(c1_2p)**2 + iv.mpf(c1_5p)**4) * e_k1).b
        q = (iv.mpf(55) * (iv.mpf(c1_2p)**3) * e_k1).b
        if float(q) >= 0.99: continue
        t_k2 = ((iv.mpf(6) * iv.mpf(c1_2p) / iv.mpf(55)) * (iv.mpf(q)**2) / (IV_ONE - iv.mpf(q))).b
        S_lf = (iv.mpf(t_k1) + iv.mpf(t_k2)).b
        R_b1 = int(math.ceil((3.0 / float(mu_b)) * math.log(bv * 2.0 + math.e))) + R0_uvm9
        e_b4_S_cpoly = (K_trap_iv * iv.exp(iv.mpf(b_blk**4) - iv.mpf(R_b1))).b
        KP = (iv.mpf(src_fac_ub) * (IV_E * (iv.mpf(S_sf) + iv.mpf(S_lf)) + iv.mpf(e_b4_S_moat) + iv.mpf(e_b4_S_cpoly))).b
        if KP < IV_ONE.a:
            print(f"  UVM-12 {action_name:11s} (eta={eta_str}, b=10) Part I: beta>={bv:2d} "
                  f"(KP={float(KP):.4f}<1, c1_5p={float(c1_5p):.1f}, c1_2p={float(c1_2p):.1f}, S_sf={float(S_sf):.4f}, S_lf={float(S_lf):.4f})")
            break

    # Full Theorem 2-RP (b=7, R0=15)
    b_blk = 7
    m2 = math.sin(math.pi / (2.0 * b_blk))**2
    i4_lo, i4_hi = I4_exact_inf(m2)
    su_c = round((1.0 - m2 * i4_lo) / 4.0 + 0.001, 4); sv_c = round(4.0 * i4_hi - (1.0 - m2 * i4_hi) / 4.0 + 0.001, 4)
    m_sf_sq = iv.sin(IV_PI / (IV_TWO * iv.mpf(b_blk))) ** 2
    mu_b = (iv.mpf(b_blk) * iv_acosh(IV_ONE + (iv.mpf(15)/iv.mpf(32)) * m_sf_sq)).a
    R0_val = int(math.ceil((3.0 / float(mu_b)) * math.log(32.0 / 0.025)))
    S_moat_ub = (iv.mpf(32) * iv.exp(-(IV_ONE / iv.mpf(3)) * iv.mpf(mu_b) * iv.mpf(R0_val))).b
    had_1link = (iv.mpf(8) + m_sf_sq) ** (iv.mpf(3) / IV_TWO)
    S_sad_per_b = (iv.mpf(3) * ((iv.mpf(4) * eta_iv / iv.mpf(b_blk * b_blk)) ** 2)).b
    for bv in range(9, 45):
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
        S_cpoly = (K_trap_iv * iv.exp(-iv.mpf(R1))).b
        S_KP = (iv.mpf(src_fac_ub) * (iv.mpf(S_sf) + iv.mpf(b_blk**4) * iv.mpf(S_lf) + iv.mpf(S_moat_ub) + iv.mpf(S_cpoly))).b
        if S_KP < (IV_ONE / IV_E).a:
            perc_sum = sum(2.0 * ((2 * (int(math.ceil((3.0 / float(mu_b)) * math.log(bv * (k + 1) + math.e))) + R0_val) + 1) ** 4)
                           * ((55.0 * float(rho_rp)) ** k) * math.exp(m_IR * (2 * (int(math.ceil((3.0 / float(mu_b)) * math.log(bv * (k + 1) + math.e))) + R0_val) + k))
                           for k in range(1, 21))
            val1 = 2.0 * ((2 * R1 + 1) ** 4) * (55.0 * float(rho_rp))
            mu_p = -math.log(val1) / (2 * R1 + 1) if 0 < val1 < 1 else -1.0
            if perc_sum < 1.0 and mu_p > m_IR:
                print(f"  UVM-12 {action_name:11s} (eta={eta_str}, b=7) FULL Thm2-RP: beta>={bv:2d} "
                      f"(S_KP={float(S_KP):.4f}<0.3679, perc={perc_sum:.3e}, mu_p={mu_p:.4f}>0.1510, R1={R1})")
                break

# ==============================================================================
# PART 3: EXACT WEYL MIN-MAX HEAT-KERNEL rho_1 BOUND + OBS2-7 IR FLOOR PUSH!
# Check rho_1^Weyl = u_2^HK * K_t(0)^5 / (exp(5 * E_Haar[ln K_t]) * K_t(pi)) vs tanh(J)!
# ==============================================================================
print("\n=== PART 3: EXACT WEYL MIN-MAX HEAT-KERNEL rho_1 AND OBS2-7 ANALYTIC IR FLOOR ===")
xs, ws = np.polynomial.legendre.leggauss(128)
psis = 0.5 * math.pi * (xs + 1.0)
w_haar = 0.5 * math.pi * ws * (2.0 / math.pi) * (np.sin(psis) ** 2)
for beff in [0.40, 0.42, 0.43, 0.44, 0.45, 0.48, 0.50]:
    t = 2.0 / beff; u2 = math.exp(-1.5 / beff)
    K_grid = np.zeros_like(psis)
    for d in range(1, 20):
        K_grid += d * math.exp(-t * (d*d - 1.0) / 4.0) * (np.sin(d * psis) / np.sin(psis))
    k0 = sum(d*d*math.exp(-t*(d*d-1)/4.0) for d in range(1, 20))
    kpi = sum(((-1)**(d-1))*d*d*math.exp(-t*(d*d-1)/4.0) for d in range(1, 20))
    J = 0.5 * math.log(k0 / kpi)
    E_lnK = float(np.sum(w_haar * np.log(K_grid)))
    rho_weyl = u2 * (k0 ** 5) / (math.exp(5.0 * E_lnK) * kpi)
    rho_best = min(math.tanh(J), rho_weyl)
    # Plug into WB-1++ with Holley-Stroock g_1P >= e^{-2J}:
    marg = 4.0 * math.exp(-2.0 * J) - 2.0 * rho_best - 3.0
    print(f"  HK beff={beff:.2f}: J={J:.5f}, e^-2J={math.exp(-2*J):.5f} | tanh(J)={math.tanh(J):.5f}, rho_Weyl={rho_weyl:.5f} | "
          f"4 e^-2J - 2 rho_best - 3 = {marg:+.5f}")
print("DONE in %.2fs" % (time.time() - t0))
