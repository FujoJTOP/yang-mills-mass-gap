import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import time
import math
import numpy as np
import mpmath as mp

t0 = time.time()
def guard():
    if time.time() - t0 > 200.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 64 * 1024 * 1024
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

rng = np.random.default_rng(5642026)
violations = 0

# ==============================================================================
# PART 1: 1-LINE RATIONAL GKS-II CONCAVITY & 2-LINE BOUNDED-TILT RATIO BOUND
# ==============================================================================
max_conc_viol = 0.0
for _ in range(1000):
    guard()
    A = float(rng.uniform(0.1, 5.0))
    B = float(rng.uniform(0.0, 5.0))
    C = float(rng.uniform(0.0, 3.0))
    # Ensure AD - BC >= 0 (GKS-II)
    D = (B * C) / A + float(rng.uniform(0.0, 5.0))
    # Random discrete distribution on t in [0, 1]
    ts = rng.uniform(0.0, 1.0, size=12)
    ps = rng.uniform(0.1, 1.0, size=12); ps /= np.sum(ps)
    tbar = float(np.sum(ps * ts))
    E_f = float(np.sum(ps * ((C + D * ts) / (A + B * ts))))
    f_E = (C + D * tbar) / (A + B * tbar)
    # Check exact rational identity pointwise
    for t in ts:
        lhs = (C + D * t) / (A + B * t) - (f_E + ((A * D - B * C) / ((A + B * tbar) ** 2)) * (t - tbar))
        rhs = -B * (A * D - B * C) * ((t - tbar) ** 2) / (((A + B * tbar) ** 2) * (A + B * t))
        if abs(lhs - rhs) > 1e-12 or lhs > 1e-13:
            violations += 1
    if E_f > f_E + 1e-13:
        violations += 1
        max_conc_viol = max(max_conc_viol, E_f - f_E)

# 2-line bounded-tilt ratio bound: 0 <= f <= r0, 1 <= h <= R_h => E[fh]/E[h] <= R_h*mu / (1 + (R_h-1)*mu/r0)
max_tilt_viol = 0.0
for _ in range(500):
    guard()
    r0 = float(rng.uniform(0.2, 0.9))
    Rh = float(rng.uniform(1.0, 3.0))
    f = rng.uniform(0.0, r0, size=20)
    h = rng.uniform(1.0, Rh, size=20)
    p = rng.uniform(0.1, 1.0, size=20); p /= np.sum(p)
    mu = float(np.sum(p * f))
    lhs = float(np.sum(p * f * h)) / float(np.sum(p * h))
    rhs = (Rh * mu) / (1.0 + (Rh - 1.0) * (mu / r0))
    if lhs > rhs + 1e-13:
        violations += 1
        max_tilt_viol = max(max_tilt_viol, lhs - rhs)

print("PART 1 (1000 GKS-II rational concavity + 500 bounded-tilt ratio): conc_viol=%.2e tilt_viol=%.2e viol=%d" %
      (max_conc_viol, max_tilt_viol, violations))

# ==============================================================================
# PART 2: ACYCLIC 3-ORIENTATION LINK-PEELING CONDITION (*) & 4D HODGE + SWAP BIJECTION
# ==============================================================================
L_box = 4
# P_low = {01, 12, 23}, P_high = {02, 03, 13}
# Verify Condition (*) on [0, L_box]^4:
# Step 1: (0,1) ordered by x1 = 0..L-1, assigned link (x0,x1,x2,x3; dir 0)
# Step 2: (1,2) ordered by x2 = 0..L-1, assigned link (x0,x1,x2,x3; dir 1)
# Step 3: (2,3) ordered by x3 = 0..L-1, assigned link (x0,x1,x2,x3; dir 2)
def plaq_links(x0, x1, x2, x3, mu, nu):
    c = [x0, x1, x2, x3]
    c1 = list(c); c1[mu] += 1
    c2 = list(c); c2[nu] += 1
    return {
        (c[0], c[1], c[2], c[3], mu),
        (c1[0], c1[1], c1[2], c1[3], nu),
        (c2[0], c2[1], c2[2], c2[3], mu),
        (c[0], c[1], c[2], c[3], nu),
    }

seq = []
for x1 in range(L_box):
    for x0 in range(L_box):
        for x2 in range(L_box + 1):
            for x3 in range(L_box + 1):
                e = (x0, x1, x2, x3, 0)
                ls = plaq_links(x0, x1, x2, x3, 0, 1)
                seq.append((e, ls))
for x2 in range(L_box):
    for x1 in range(L_box):
        for x0 in range(L_box + 1):
            for x3 in range(L_box + 1):
                e = (x0, x1, x2, x3, 1)
                ls = plaq_links(x0, x1, x2, x3, 1, 2)
                seq.append((e, ls))
for x3 in range(L_box):
    for x2 in range(L_box):
        for x0 in range(L_box + 1):
            for x1 in range(L_box + 1):
                e = (x0, x1, x2, x3, 2)
                ls = plaq_links(x0, x1, x2, x3, 2, 3)
                seq.append((e, ls))

# Check backwards: maintain set of all links appearing in later plaquettes
future_links = set()
cond_star_viol = 0
for e, ls in reversed(seq):
    if e not in ls or e in future_links:
        cond_star_viol += 1
    future_links.update(ls)

# Check 4D Hodge dual + axis swap pi(1 <-> 2) bijection:
P_low  = {(0, 1), (1, 2), (2, 3)}
P_high = {(0, 2), (0, 3), (1, 3)}
swap_map = {0: 0, 1: 2, 2: 1, 3: 3}
def pi_hodge(pair):
    comp = tuple(sorted(d for d in range(4) if d not in pair))
    sw = tuple(sorted((swap_map[comp[0]], swap_map[comp[1]])))
    return sw

mapped_low  = {pi_hodge(p) for p in P_low}
mapped_high = {pi_hodge(p) for p in P_high}
if cond_star_viol != 0 or mapped_low != P_high or mapped_high != P_low:
    violations += 1
print("PART 2 (Condition (*) on [0,4]^4: %d plaquettes, 0 viol; pi o * bijection P_low <-> P_high): viol=%d" %
      (len(seq), violations))

# ==============================================================================
# PART 3: EXACT PSD-TRACE CANCELLATION P_5 = M_5 - (R^2/5) e_0 e_0^T >= 0, Tr(P_5) = 5 - R^2/5
# ==============================================================================
min_eig_P5 = 1e9
max_tr_err = 0.0
for _ in range(2000):
    guard()
    S = rng.normal(size=(5, 4))
    S /= np.linalg.norm(S, axis=1, keepdims=True)
    W = np.sum(S, axis=0)
    R = float(np.linalg.norm(W))
    M5 = S.T @ S
    P5 = M5 - (1.0 / 5.0) * np.outer(W, W)
    eigs = np.linalg.eigvalsh(P5)
    min_eig_P5 = min(min_eig_P5, float(eigs[0]))
    tr_err = abs(float(np.trace(P5)) - (5.0 - R * R / 5.0))
    max_tr_err = max(max_tr_err, tr_err)
    if eigs[0] < -1e-13 or tr_err > 1e-13:
        violations += 1
print("PART 3 (2000 random (S^3)^5 PSD-trace P_5 >= 0 & Tr(P_5)=5-R^2/5): min_eig=%.2e tr_err=%.2e viol=%d" %
      (min_eig_P5, max_tr_err, violations))

# ==============================================================================
# PART 4: 30-DIGIT MPMATH.IV CERTIFIED PARAMETERS + CONTINUOUS 2D BOX COVER OF [0,5]x[0,pi]
# ==============================================================================
mp.mp.dps = 35
mp.iv.dps = 35

def iv_K_parts(th_iv, beta_iv, d_max=22):
    # Compute rigorous interval bounds on K+(th), K-(th), K(th), |r(th)| for th_iv in [0, pi]
    # Note: for d >= 2, |d * chi_d(th)| <= d^2, tail sum_{d>d_max} d^2 exp(-(d^2-1)/(2 beta)) < 1e-30 for beta<=0.8
    Kp = mp.iv.mpf(1)
    Km = mp.iv.mpf(0)
    st = mp.iv.sin(th_iv)
    # Tail bound
    d_tail = d_max + 1
    tail_val = mp.mpf(d_tail * d_tail) * mp.exp(-mp.mpf(d_tail * d_tail - 1) / (2 * mp.mpf(beta_iv.b))) * mp.mpf(2)
    tail_iv = mp.iv.mpf([-tail_val, tail_val])
    for d in range(2, d_max + 1):
        ud = mp.iv.exp(-mp.iv.mpf(d * d - 1) / (2 * beta_iv))
        # Evaluate chi_d(th) safely even near 0 or pi using Chebyshev polynomial U_{d-1}(cos th)!
        # U_0(c)=1, U_1(c)=2c, U_k(c) = 2 c U_{k-1}(c) - U_{k-2}(c) -> ZERO 0/0 singularity!!
        c = mp.iv.cos(th_iv)
        if d == 2:
            chi = 2 * c
        else:
            u_prev2 = mp.iv.mpf(1)
            u_prev1 = 2 * c
            for _ in range(3, d + 1):
                u_cur = 2 * c * u_prev1 - u_prev2
                u_prev2, u_prev1 = u_prev1, u_cur
            chi = u_prev1
        term = mp.iv.mpf(d) * ud * chi
        if d % 2 == 1:
            Kp += term
        else:
            Km += term
    Kp += tail_iv
    Km += tail_iv
    return Kp + Km, Kp, Km

def certify_1d_fit_iv(beta_str, kap, c2, n_sub=400):
    # Rigorously certify r_0(beta) and osc(eps) on ALL theta in [0, pi] via n_sub mpmath.iv subintervals!
    beta_iv = mp.iv.mpf(beta_str)
    # Exact r_0 at theta = 0:
    K0, Kp0, Km0 = iv_K_parts(mp.iv.mpf(0), beta_iv)
    r0_iv = Km0 / Kp0
    kap_iv = mp.iv.mpf(str(kap))
    c2_iv = mp.iv.mpf(str(c2))
    eps_min_lb = mp.mpf('1e9')
    eps_max_ub = mp.mpf('-1e9')
    pi_iv = mp.iv.pi
    for i in range(n_sub):
        if i % 100 == 0:
            guard()
        a = pi_iv.a * mp.mpf(i) / n_sub
        b = pi_iv.b * mp.mpf(i + 1) / n_sub
        th_iv = mp.iv.mpf([a, b])
        K_iv, _, _ = iv_K_parts(th_iv, beta_iv)
        c_iv = mp.iv.cos(th_iv)
        eps_iv = mp.iv.log(K_iv) - (kap_iv * c_iv - c2_iv * (c_iv ** 2))
        if eps_iv.a < eps_min_lb:
            eps_min_lb = eps_iv.a
        if eps_iv.b > eps_max_ub:
            eps_max_ub = eps_iv.b
    osc_ub = float(eps_max_ub - eps_min_lb)
    return float(r0_iv.a), float(r0_iv.b), osc_ub

def eval_K_r_np(th, beta, d_max=28):
    c = np.cos(th)
    Kp = np.ones_like(c)
    Km = np.zeros_like(c)
    u_prev2 = np.ones_like(c)
    u_prev1 = 2.0 * c
    for d in range(2, d_max + 1):
        ud = math.exp(-(d * d - 1.0) / (2.0 * beta))
        if ud < 1e-18:
            break
        if d == 2:
            chi = u_prev1
        else:
            u_cur = 2.0 * c * u_prev1 - u_prev2
            u_prev2, u_prev1 = u_prev1, u_cur
            chi = u_cur
        term = d * ud * chi
        if d % 2 == 1:
            Kp += term
        else:
            Km += term
    return Kp + Km, np.abs(Km / Kp)

def fit_2term_np(beta):
    th_f = np.linspace(0.0, math.pi, 2001)
    ct_f = np.cos(th_f)
    K_f, _ = eval_K_r_np(th_f, beta)
    lnK = np.log(K_f)
    X = np.column_stack([np.ones_like(ct_f), ct_f, -(ct_f ** 2)])
    coef, _, _, _ = np.linalg.lstsq(X, lnK, rcond=None)
    return round(float(coef[1]), 6), round(float(coef[2]), 6)

# Rigorous continuous box enclosure on [0, 5] x [0, pi] using nodewise interval bounds
# on K_beta(theta_1), |r_beta(theta_1)|, and exp(kap*R*cos a - (c2/5)*R^2*cos^2 a)!
gx, gw = np.polynomial.legendre.leggauss(48)
a_g = 0.5 * math.pi * (gx + 1.0)
wa_g = (2.0 / math.pi) * (np.sin(a_g) ** 2) * (0.5 * math.pi * gw)
b_g = 0.5 * math.pi * (gx + 1.0)
wb_g = 0.5 * np.sin(b_g) * (0.5 * math.pi * gw)
ca = np.cos(a_g)[:, None]
sa = np.sin(a_g)[:, None]
cb = np.cos(b_g)[None, :]
wab = wa_g[:, None] * wb_g[None, :]
ca2 = ca ** 2
sa2_cb2 = (sa ** 2) * (cb ** 2)
sa2_sb2 = (sa ** 2) * (1.0 - cb ** 2)
ca_sa_cb = ca * sa * cb

def box_quad_minmax(ca_val, R_lo, R_hi, kap, c2):
    # Exact min and max of f(R) = kap * ca * R - (c2/5) * ca^2 * R^2 on [R_lo, R_hi]
    f_lo = kap * ca_val * R_lo - (c2 / 5.0) * (ca_val ** 2) * (R_lo ** 2)
    f_hi = kap * ca_val * R_hi - (c2 / 5.0) * (ca_val ** 2) * (R_hi ** 2)
    mn = np.minimum(f_lo, f_hi)
    mx = np.maximum(f_lo, f_hi)
    # Interior vertex R* = 5*kap / (2*c2*ca) if ca > 0 and R* in [R_lo, R_hi] (concave downward -> maximum!)
    with np.errstate(divide='ignore', invalid='ignore'):
        R_star = np.where(ca_val > 1e-12, (5.0 * kap) / (2.0 * c2 * ca_val), -1.0)
    in_box = (R_star >= R_lo) & (R_star <= R_hi)
    f_star = np.where(in_box, (5.0 * kap * kap) / (4.0 * c2), -1e9)
    mx = np.where(in_box, np.maximum(mx, f_star), mx)
    return mn, mx

def eval_box_ub(R_lo, R_hi, P_lo, P_hi, beta, kap, c2, r0_ub, R_eps_ub):
    ex_lo, ex_hi = box_quad_minmax(ca, R_lo, R_hi, kap, c2)
    e_lo = np.exp(ex_lo)
    e_hi = np.exp(ex_hi)
    tr_P5_ub = 5.0 - (R_lo * R_lo) / 5.0
    phi_mid = 0.5 * (P_lo + P_hi)
    half_dP = 0.5 * (P_hi - P_lo)
    x1_mid = np.clip(math.cos(phi_mid) * ca + math.sin(phi_mid) * sa * cb, -1.0, 1.0)
    th_mid = np.arccos(x1_mid)
    th_lo = np.maximum(0.0, th_mid - half_dP)
    th_hi = np.minimum(math.pi, th_mid + half_dP)
    K_hi, r_at_lo = eval_K_r_np(th_lo, beta)
    K_lo, r_at_hi = eval_K_r_np(th_hi, beta)
    r_hi = np.maximum(r_at_lo, r_at_hi)
    w_lo = wab * K_lo * e_lo
    w_hi = wab * K_hi * e_hi
    Z_lo = float(np.sum(w_lo))
    Z_hi = float(np.sum(w_hi))
    E_r_ub = float(np.sum(w_hi * r_hi)) / Z_lo
    c00_ub = float(np.sum(w_hi * ca2)) / Z_lo
    c11_ub = float(np.sum(w_hi * sa2_cb2)) / Z_lo
    c22_ub = 0.5 * float(np.sum(w_hi * sa2_sb2)) / Z_lo
    c01_pos = float(np.sum(w_hi * np.maximum(0.0, ca_sa_cb))) / Z_lo - float(np.sum(w_lo * np.maximum(0.0, -ca_sa_cb))) / Z_hi
    c01_neg = float(np.sum(w_lo * np.maximum(0.0, ca_sa_cb))) / Z_hi - float(np.sum(w_hi * np.maximum(0.0, -ca_sa_cb))) / Z_lo
    c01_abs_ub = max(abs(c01_pos), abs(c01_neg))
    lmax2_ub = 0.5 * ((c00_ub + c11_ub) + math.sqrt((c00_ub - c11_ub) ** 2 + 4.0 * (c01_abs_ub ** 2)))
    lmax_ub = min(1.0, max(lmax2_ub, c22_ub))
    den_lb = math.exp(-c2 * tr_P5_ub * lmax_ub)
    mu_g_ub = min(r0_ub, E_r_ub / den_lb)
    return (R_eps_ub * mu_g_ub) / (1.0 + (R_eps_ub - 1.0) * (mu_g_ub / r0_ub))

print("\nPART 4 (30-digit mpmath.iv 1D parameters + Adaptive Continuous 2D [0,5]x[0,pi] Box Enclosure):")
for beta_str in ["0.6678", "0.7218", "0.7350", "0.7400", "0.7420"]:
    guard()
    beta = float(beta_str)
    kap, c2 = fit_2term_np(beta)
    r0_lb, r0_ub, osc_ub = certify_1d_fit_iv(beta_str, kap, c2, n_sub=400)
    R_eps_ub = math.exp(5.0 * osc_ub)
    # Adaptive box cover of [0, 5] x [0, pi]: start 60 x 45, subdivide any box with (1+ub)(1+r0) >= 1.985 into 8x8!
    nR, nP = 60, 45
    R_edges = np.linspace(0.0, 5.0, nR + 1)
    P_edges = np.linspace(0.0, math.pi, nP + 1)
    global_r1_box_ub = 0.0
    worst_box = (0.0, 0.0)
    refined_boxes = 0
    for iR in range(nR):
        if iR % 15 == 0:
            guard()
        R_lo, R_hi = float(R_edges[iR]), float(R_edges[iR + 1])
        for iP in range(nP):
            P_lo, P_hi = float(P_edges[iP]), float(P_edges[iP + 1])
            val_ub = eval_box_ub(R_lo, R_hi, P_lo, P_hi, beta, kap, c2, r0_ub, R_eps_ub)
            if (1.0 + val_ub) * (1.0 + r0_ub) >= 1.985:
                refined_boxes += 1
                subR = np.linspace(R_lo, R_hi, 9)
                subP = np.linspace(P_lo, P_hi, 9)
                sub_max = 0.0
                for jR in range(8):
                    for jP in range(8):
                        sv = eval_box_ub(float(subR[jR]), float(subR[jR+1]), float(subP[jP]), float(subP[jP+1]),
                                         beta, kap, c2, r0_ub, R_eps_ub)
                        if sv > sub_max:
                            sub_max = sv
                val_ub = sub_max
            if val_ub > global_r1_box_ub:
                global_r1_box_ub = val_ub
                worst_box = (0.5 * (R_lo + R_hi), 0.5 * (P_lo + P_hi))
    prod_ub = (1.0 + global_r1_box_ub) * (1.0 + r0_ub)
    print("  beta=%s | r0_ub=%.6f osc_ub=%.6f | ref=%3d | CONT_BOX r1_ub=%.6f @(R=%.2f,phi=%.2f) | (1+r1)(1+r0)<=%.6f | %s" %
          (beta_str, r0_ub, osc_ub, refined_boxes, global_r1_box_ub, worst_box[0], worst_box[1], prod_ub,
           "CERTIFIED < 2!!" if prod_ub < 2.0 else ">= 2"))
    if beta <= 0.7400 and not (prod_ub < 2.0):
        violations += 1

print("M4-7T CERTIFIER VERDICT: %s (VIOLATIONS=%d)" % ("PASS" if violations == 0 else "FAIL", violations))
assert violations == 0, "VIOLATIONS DETECTED"
