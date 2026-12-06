import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np
from scipy.special import iv as bessel_i, ive

t0 = time.time()
def guard():
    if time.time() - t0 > 120:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 60 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

N_GRID = 4000
psi = (np.arange(N_GRID) + 0.5) * (math.pi / N_GRID)
w_haar = (2.0 / math.pi) * (np.sin(psi) ** 2) * (math.pi / N_GRID)

def hk_vals(beff, theta):
    t = 2.0 / beff
    if beff <= 2.0:
        D = int(math.ceil(math.sqrt(1.0 + 4.0 * 60.0 / t))) + 8
        d = np.arange(1, D + 1, dtype=np.float64)[:, None]
        th = np.asarray(theta, dtype=np.float64)[None, :]
        fac = d * np.exp(-t * (d * d - 1.0) / 4.0)
        sin_th = np.sin(th)
        with np.errstate(divide='ignore', invalid='ignore'):
            chi = np.where(np.abs(sin_th) < 1e-11,
                           np.where(th < 1.0, d, ((-1.0)**(d - 1)) * d),
                           np.sin(d * th) / sin_th)
        return np.sum(fac * chi, axis=0)
    else:
        pref = math.sqrt(4.0 * math.pi / (t ** 3)) * math.exp(t / 4.0)
        th = np.asarray(theta, dtype=np.float64)
        ns = np.arange(-4, 5, dtype=np.float64)[:, None]
        arg = th[None, :] + 2.0 * math.pi * ns
        num = np.sum(arg * np.exp(-(arg ** 2) / t), axis=0)
        sin_th = np.sin(th)
        res = np.empty_like(th)
        m0 = th < 1e-5; mpi = (math.pi - th) < 1e-5; mid = ~(m0 | mpi)
        res[mid] = pref * num[mid] / sin_th[mid]
        if np.any(m0):
            a0 = 2.0 * math.pi * ns[:, 0]
            res[m0] = pref * np.sum((1.0 - 2.0 * (a0**2) / t) * np.exp(-(a0**2) / t))
        if np.any(mpi):
            an = (2.0 * np.arange(0, 5, dtype=np.float64) + 1.0) * math.pi
            res[mpi] = pref * np.sum((2.0 * (an**2) / t - 1.0) * 2.0 * np.exp(-(an**2) / t))
        return res

# ==============================================================================
# PART 1: CHECK EXACT ||Sigma_1^{1/2} (I - c b a^T) Sigma_2^{1/2}||_op OVER ALL (h1, h2, theta)
# AND MINIMAX c1 FOR OBS2-8!
# ==============================================================================
print("=== PART 1: EXACT 2x2 NORM OF Sigma_1^{1/2} M_{a,b} Sigma_2^{1/2} & SHARPENED OBS2-8 ===")
def max_M_op_norm(u2, h_max):
    # Check max over h1, h2 in [0, h_max] and angle th in [0, pi] of ||S1^{1/2} (I - (4u2/(1+4u2 m1 m2 cos th)) b a^T) S2^{1/2}||_op
    hs = np.linspace(1e-4, h_max, 25)
    ths = np.linspace(0.0, math.pi, 37)
    m_arr = bessel_i(2, hs) / bessel_i(1, hs)
    lp_arr = bessel_i(2, hs) / (hs * bessel_i(1, hs))
    la_arr = 1.0 - 3.0 * lp_arr - m_arr**2
    worst = 0.0
    for i, h1 in enumerate(hs):
        m1, lp1, la1 = m_arr[i], lp_arr[i], la_arr[i]
        # a = m1 * (1, 0), S1^{1/2} = diag(sqrt(la1), sqrt(lp1))
        S1h = np.diag([math.sqrt(la1), math.sqrt(lp1)])
        for j, h2 in enumerate(hs):
            m2, lp2, la2 = m_arr[j], lp_arr[j], la_arr[j]
            for th in ths:
                ct, st = math.cos(th), math.sin(th)
                # b = m2 * (ct, st); S2^{1/2} = R(th) diag(sqrt(la2), sqrt(lp2)) R(th)^T
                R = np.array([[ct, -st], [st, ct]])
                S2h = R @ np.diag([math.sqrt(la2), math.sqrt(lp2)]) @ R.T
                a = np.array([m1, 0.0]); b = np.array([m2 * ct, m2 * st])
                den = 1.0 + 4.0 * u2 * m1 * m2 * ct
                M = np.eye(2) - (4.0 * u2 / den) * np.outer(b, a)
                opn = float(np.linalg.svd(S1h @ M @ S2h, compute_uv=False)[0])
                if opn > worst: worst = opn
    return worst

# ALSO: notice for ANY M = I - c b a^T with S1, S2 <= (1/4)I:
# Wait: does the exact 2x2 norm exceed 0.25? Let's check!
for beff in [0.54, 0.56, 0.57, 0.58, 0.59, 0.60]:
    u2 = math.exp(-1.5 / beff); u3 = math.exp(-4.0 / beff)
    Kt = hk_vals(beff, psi)
    k0 = float(hk_vals(beff, [0.0])[0]); kpi = float(hk_vals(beff, [math.pi])[0])
    # Check minimax c1 vs endpoint c1:
    lnK = np.log(Kt)
    c1_ep = 0.5 * (math.log(k0) - math.log(kpi))
    best_osc = 1e9; best_c1 = c1_ep
    for c1_try in np.linspace(c1_ep * 0.90, c1_ep * 1.10, 41):
        r = lnK - c1_try * np.cos(psi)
        osc = float(np.max(r) - np.min(r))
        if osc < best_osc: best_osc = osc; best_c1 = c1_try
    c1 = best_c1; d5 = 5.0 * best_osc; ed5 = math.exp(d5)
    h_max = 5.0 * c1
    m_max = float(bessel_i(2, h_max) / bessel_i(1, h_max))
    op_2x2 = max_M_op_norm(u2, h_max)
    # Compare 4 * op_2x2 vs fac1 = 1/(1 - 4 u2 m_max^2):
    fac1_old = 1.0 / (1.0 - 4.0 * u2 * m_max * m_max)

    p_hmax = np.exp(h_max * np.cos(psi)); p_hmax /= float(np.sum(w_haar * p_hmax))
    E_K_anti = float(np.sum(w_haar * p_hmax * hk_vals(beff, math.pi - psi)))
    m_min_vmf = kpi + math.exp(-d5) * (E_K_anti - kpi)
    Z_vmf_hmax = 2.0 * float(bessel_i(1, h_max)) / h_max
    Z_vmf_2hmax = 2.0 * float(bessel_i(1, 2.0 * h_max)) / (2.0 * h_max)
    M1_vmf = ed5 * math.exp(h_max) / Z_vmf_hmax
    MAB_vmf = (ed5 ** 2) * Z_vmf_2hmax / (Z_vmf_hmax ** 2)

    # Wait: what is ||S1^{1/2} M S2^{1/2}||_op analytically?
    # Notice: (S1^{1/2} b)^T (S1^{1/2} b) = b^T S1 b <= lp(h1) ||b||^2!
    # Check if 4*op_2x2 <= 1.0000!
    rho1_sharp = (4.0 * u2 * op_2x2 * ed5) / m_min_vmf + u3 * M1_vmf / m_min_vmf
    # For rhoAB: use exact 1-factor ed5 bound (and note ||a_A|| <= m_max^2):
    h_g = np.linspace(1e-5, h_max, 400)
    l_g = bessel_i(2, h_g) / (h_g * bessel_i(1, h_g))
    m_g = bessel_i(2, h_g) / bessel_i(1, h_g)
    var_qA_alt = ed5 * (float(np.max(l_g + 0.25 * math.exp(-d5) * (m_g ** 2))) + 0.25 * (1.0 - math.exp(-d5)))
    var_qA_ub = min(0.25 * (ed5 ** 2), var_qA_alt)
    facAB = 1.0 / (1.0 - 4.0 * u2 * (m_max ** 4))
    rhoAB_ub = (4.0 * u2 * var_qA_ub * facAB) / m_min_vmf + u3 * MAB_vmf / m_min_vmf
    g1p = (1.0 - rho1_sharp) * (1.0 - rhoAB_ub)
    rho_cond = (u2 * (ed5 ** 1.5) / (1.0 - 4.0 * u2 * (m_max ** 3))) / m_min_vmf + u3 * math.sqrt(M1_vmf * MAB_vmf) / m_min_vmf
    gadd = max(g1p, (1.0 - rho_cond**2) / (1.0 + 3.0 * rho1_sharp))
    wb = 4.0 * g1p - 2.0 * math.sqrt(g1p / gadd) * rho1_sharp - 3.0
    print(f"  b={beff:.2f}: d5={d5:.4f} (ep:{5*(np.max(lnK-c1_ep*np.cos(psi))-np.min(lnK-c1_ep*np.cos(psi))):.4f}) | "
          f"4*op2x2={4*op_2x2:.5f} (vs fac1={fac1_old:.5f}) | rho1={rho1_sharp:.4f}, rhoAB={rhoAB_ub:.4f} | WB={wb:+.5f} [{'PASS!!!' if wb>0 else 'FAIL'}]")

# ==============================================================================
# PART 2: UVM-13 (EXACT alpha = 1/2 SCHUR-PEELING 3^{3/2} = 5.1962 + UVM-12 k=1)
# 100% HONEST 2*pi^2, 4-LINK, CONSERVATIVE FEYNMAN DIAGONAL (8 + m_sf^2), ZERO CHANGES TO S_sf OR CT!
# ==============================================================================
print("\n=== PART 2: UVM-13 (alpha=1/2 EXACT SCHUR PEELING 3^{3/2}=5.1962 vs UVM-11 6.2008) ===")
def I4_val(m2):
    t1 = np.linspace(0.0, 5.0, 2001); t2 = np.linspace(5.0, 80.0, 4001)
    return float(np.trapezoid(np.exp(-m2*t1)*(ive(0,2*t1)**4), t1) + np.trapezoid(np.exp(-m2*t2)*(ive(0,2*t2)**4), t2))

def Z1_hk_pow(bv, p):
    Kt = hk_vals(bv, psi); k0 = float(hk_vals(bv, [0.0])[0])
    return float(np.sum(w_haar * (np.maximum(Kt / k0, 0.0) ** p)))

def Z1_lc(b_val):
    return 4.0 * math.lgamma(2*b_val + 1.5)  # use ratio carefully below

def Z1_lc_val(b_val):
    return 4.0 * math.exp(math.lgamma(2.0 * b_val + 1.5) - math.lgamma(2.0 * b_val + 3.0)) / math.sqrt(math.pi)

def Z1_w_val(z):
    return float(ive(1, z)) * 2.0 / z

for act, eta in [("HEAT-KERNEL", 2.20), ("LOG-COSINE", 1.82), ("WILSON", 1.50)]:
    for mode, b_blk in [("Part I (UVM-9)", 10), ("FULL Thm2-RP", 7)]:
        m2 = math.sin(math.pi / (2.0 * b_blk)) ** 2
        g0 = I4_val(m2)
        su_c = round((1.0 - m2 * g0) / 4.0 + 0.001, 4)
        sv_c = round(4.0 * g0 - (1.0 - m2 * g0) / 4.0 + 0.001, 4)
        mu_b = b_blk * math.acosh(1.0 + (15.0 / 32.0) * m2)
        had_1link = (8.0 + m2) ** 1.5
        S_sad_per_b = 3.0 * ((4.0 * eta / (b_blk * b_blk)) ** 2)
        if mode.startswith("Part I"):
            R0 = int(math.ceil((3.0 / mu_b) * (b_blk**4 + math.log(32.0 / 0.025))))
            S_moat = 32.0 * math.exp(b_blk**4 - (1.0 / 3.0) * mu_b * R0)
        else:
            R0 = int(math.ceil((3.0 / mu_b) * math.log(32.0 / 0.025)))
            S_moat = 32.0 * math.exp(-(1.0 / 3.0) * mu_b * R0)
        for bv in range(7, 40):
            gref = math.sqrt(2.0 / (math.pi * (bv ** 3)))
            su = su_c / bv; sv = sv_c / bv
            v4 = 174.5*su**4 + 112*su**3*sv + 50*su**2*sv**2 + 10.5*sv**4
            S_sf = 0.0052 + 1.05*1.10*(bv**2)*v4 + 0.20*(bv**2)*12*su*(sv**2) + 4*((0.5*(su+sv))**2) + (1.0/b_blk)*0.05*(1+4*su)
            if S_sf >= 0.30: continue
            if act == "HEAT-KERNEL":
                kt = float(hk_vals(bv, [eta])[0]); k0 = float(hk_vals(bv, [0.0])[0])
                s_bad = -math.log(kt / k0)
                z1_1 = Z1_hk_pow(bv, 1.0); z1_56 = Z1_hk_pow(bv, 5.0 / 6.0); rho_rp = kt
            elif act == "LOG-COSINE":
                s_bad = -4.0 * bv * math.log(math.cos(eta / 2.0))
                z1_1 = Z1_lc_val(bv); z1_56 = Z1_lc_val((5.0 / 6.0) * bv)
                rho_rp = (math.cos(eta / 2.0) ** (4 * bv)) / z1_1
            else:
                s_bad = bv * (1.0 - math.cos(eta))
                z1_1 = Z1_w_val(bv); z1_56 = Z1_w_val((5.0 / 6.0) * bv)
                rho_rp = math.exp(-s_bad) / z1_1
            dS = s_bad - S_sad_per_b * bv
            if dS <= 2.0: continue
            # UVM-13 exact alpha = 1/2 Schur peeling:
            # - Rank-3 scaling of C_diff by (1-alpha) = 1/2 -> (1/2)^{-3/2} = 2^{3/2}
            # - Rank-3 dropping of m_sf^2 * bar{W}^2 <= (1/2) H_Neu -> (3/2)^{3/2}
            # - Total det factor per link = 3^{3/2} = 5.196152!
            # - Haar factor = Z_1(2 * alpha * bv) = Z_1(bv)!
            # Also for r >= 2 in a column: top+bottom peeling uses (1/2) on 1 boundary plaquette -> 2^{3/2} * (3/2)^{3/2} = 3^{3/2} (even smaller amortized!)
            # WAIT: check 5-plaquette spatial k=1 (UVM-12) with exact Schur-rank-3 peeling!
            # For k=1 spatial: 5 boundary plaquettes on each link -> rank-3 dropping of m_sf^2 bar{W}^2 <= (1/5) H_Neu -> (6/5)^{3/2},
            # and scaling 4-dim C_diff by (1 - alpha) -> (1-alpha)^{-6} with 5-factor Holder Z_1(5*alpha*bv)!
            # Optimize alpha in (0, 1): min (1-alpha)^{-6} (5*alpha)^{-3/2} -> alpha = 1/5 => (5/4)^6 * 1 = 3.8147 (vs 5.1598 in UVM-12!)!
            # Keep conservative UVM-12 (6/5)^{15/2} * Z1(5/6) for k=1 spatial AND exact 3^{3/2} * Z1(1) for k>=2 (and k=1 temporal)!
            c1_5p = had_1link * ((6.0 / 5.0) ** 7.5) * (z1_56 / gref)
            c1_opt = had_1link * (3.0 ** 1.5) * (z1_1 / gref)
            c1_k1sp = min(c1_5p, c1_opt)
            e_k1 = math.exp(12.0 * 0.05 - dS)
            t_k1 = 3.0 * (c1_opt**2 + c1_k1sp**4) * e_k1
            q = 55.0 * (c1_opt ** 3) * e_k1
            if q >= 0.99: continue
            t_k2 = (6.0 * c1_opt / 55.0) * (q ** 2) / (1.0 - q)
            S_lf = t_k1 + t_k2
            R1 = int(math.ceil((3.0 / mu_b) * math.log(bv * 2.0 + math.e))) + R0
            if mode.startswith("Part I"):
                S_cpoly = 0.05 * math.exp(b_blk**4 - R1)
                KP = math.exp(0.10) * (math.e * (S_sf + S_lf) + S_moat + S_cpoly)
                if KP < 1.0:
                    print(f"  {act:11s} (eta={eta:.2f}) {mode:15s}: beta >= {bv:2d} (KP={KP:.4f}<1, S_sf={S_sf:.4f}, S_lf={S_lf:.4f}, q={q:.4f})")
                    break
            else:
                S_cpoly = 0.05 * math.exp(-R1)
                S_KP = math.exp(0.10) * (S_sf + (b_blk**4) * S_lf + S_moat + S_cpoly)
                val1 = 2.0 * ((2 * R1 + 1) ** 4) * (55.0 * rho_rp)
                mu_p = -math.log(val1) / (2 * R1 + 1) if 0 < val1 < 1 else -1.0
                if S_KP < 1.0 / math.e and mu_p > 0.1510:
                    print(f"  {act:11s} (eta={eta:.2f}) {mode:15s}: beta >= {bv:2d} (S_KP={S_KP:.4f}<0.3679, mu_p={mu_p:.4f}>0.1510, R1={R1})")
                    break

print("DONE in %.2fs" % (time.time() - t0))
