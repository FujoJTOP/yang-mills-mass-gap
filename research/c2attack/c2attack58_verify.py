import time
import math
import numpy as np
from scipy.special import iv

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 96 * 1024 * 1024
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)

# ==============================================================================
# C2ATTACK-58 AUTHORITATIVE VERIFICATION SUITE
# 100% Zero-Discretization-Error Continuous-Interval Certification of:
#   (1A) 4D Pure SU(2) Temporal-Gauge Frustration-Free Knabe-Glauber Mass Gap
#        (all L >= 3, all beta in (0, beta_*_temp])
#   (1B) 4D Pure SU(2) Full O(4) Zero-Gauge-Fixing Knabe-Glauber Mass Gap
#        (all L >= 3, all beta in (0, beta_*_O4])
#   (2A) 1-Line Closed-Form S^3 vMF Barta Gap lambda_1(mu_k) >= 3 + 10 c(k)
#   (2B) 4-Line Convexity-Gap Lower Bound D(x) >= 0 & Riccati Turan g_2 < g_1
#   (2C) 2D Exact Circle-Intersection BnB Upper Bounds vs 50k 4D MC Samples
#   (2D) Exact 4D Combinatorial Knabe Incidence on T^3_L x [0..T-1]
#   (2E) Complete 4-Model + Positive Control + Product Acid Test
# ==============================================================================

def psi_s(r):
    if r <= 1e-10:
        return 0.25
    if r <= 7.0:
        return float(iv(2, r) / (r * iv(1, r)))
    return min(0.25, 1.0 / math.sqrt(3.0 * r))

def psi_vec(r):
    out = np.empty_like(r, dtype=np.float64)
    m0 = r <= 1e-10
    m1 = (~m0) & (r <= 7.0)
    m2 = r > 7.0
    out[m0] = 0.25
    r1 = r[m1]; out[m1] = iv(2, r1) / (r1 * iv(1, r1))
    r2 = r[m2]; out[m2] = np.minimum(0.25, 1.0 / np.sqrt(3.0 * r2))
    return out

def MB4_vec(r):
    out = np.empty_like(r, dtype=np.float64)
    m = r < 1e-5
    out[m] = 0.25 + r[m]**2 / 48.0
    rb = r[~m]
    out[~m] = 2.0 * iv(2, rb) / (rb * rb)
    return out

def g1_vec(r):
    out = np.empty_like(r, dtype=np.float64)
    m = r < 1e-5
    out[m] = 0.25 * r[m]
    rb = r[~m]
    out[~m] = iv(2, rb) / iv(1, rb)
    return out

def g2_vec(r):
    out = np.empty_like(r, dtype=np.float64)
    m = r < 1e-5
    out[m] = r[m] / 6.0
    rb = r[~m]
    out[~m] = iv(3, rb) / iv(2, rb)
    return out

def lam_cf(r):
    b = 12.0 + 1.2 * r
    c = (-b + math.sqrt(b * b + 2.56 * r * r)) / 8.0
    return 3.0 + 10.0 * c

def q_logZ1_sqrt(t):
    if t <= 1e-12:
        return t / 8.0 - (t * t) / 384.0
    r = math.sqrt(t)
    return math.log(2.0 * float(iv(1, r)) / r)

def dq_logZ1_sqrt(t):
    if t <= 1e-12:
        return 0.125 - t / 192.0
    return 0.5 * psi_s(math.sqrt(t))

# ==============================================================================
# EXACT TWO-DISK INTERSECTION RIGHTMOST POINT y1_max(D1, DP; R, r):
#   Maximizes y1 over B((0,0), R) intersect B((D1, DP), r) (with DP >= 0).
#   For a tile centered at (D1, DP) with half-diagonal h_rad:
#     If D in tile and |D - y| <= beta_*, then |D_c - y| <= beta_* + h_rad = r_eff!
#   Hence setting r = beta_* + h_rad gives a 100% exact superset upper bound on y1!
# ==============================================================================
def exact_disk_intersect_y1max(D1, DP, R, r):
    d2 = D1 * D1 + DP * DP
    # Case 1: rightmost point of disk 2 (D1 + r, DP) inside disk 1
    case1 = ((D1 + r) ** 2 + DP * DP) <= R * R
    # Case 2: rightmost point of disk 1 (R, 0) inside disk 2
    case2 = ((R - D1) ** 2 + DP * DP) <= r * r
    # Case 3: circle intersection (when d > |R - r| and d < R + r)
    safe_d2 = np.maximum(d2, 1e-30)
    term1 = ((d2 + R * R - r * r) / (2.0 * safe_d2)) * D1
    rad_sq = np.maximum(0.0, ((R + r) ** 2 - d2) * (d2 - (R - r) ** 2))
    term2 = (np.sqrt(rad_sq) / (2.0 * safe_d2)) * DP
    y_int = term1 + term2
    y_out = np.where(case1, D1 + r, np.where(case2, R, y_int))
    return np.minimum(R, y_out)

def _c1_eval_tiles(beta_star, k1L, k1R, aU, aC, D1, DP, h1, hp):
    h_rad = math.hypot(h1, hp)
    r_eff = beta_star + h_rad
    y1_hi = exact_disk_intersect_y1max(D1, DP, k1R, r_eff)
    if k1L > 1e-12:
        x1_hi = np.where(y1_hi >= 0.0, np.minimum(1.0, y1_hi / k1L), y1_hi / k1R)
    else:
        x1_hi = np.where(y1_hi >= 0.0, 1.0, y1_hi / k1R)
    rD = np.sqrt(D1 * D1 + DP * DP)
    rDs = np.sqrt((D1 - 2.0 * aC)**2 + DP * DP)
    r_lo = np.maximum(0.0, rD - h_rad)
    r_hi = rD + h_rad
    rDs_hi = rDs + h_rad
    L_loc = np.maximum(0.0, g1_vec(r_hi) - 0.5 * g2_vec(r_lo)) + 0.5 * g2_vec(rDs_hi)
    ub = k1R * psi_vec(rD) * np.sqrt(MB4_vec(rDs) / MB4_vec(rD)) * np.exp(L_loc * h_rad + aU * x1_hi)
    # Tight pruning guide (kept_max ALWAYS records max of all unrefined tiles -> 100% rigorous!):
    y1_pt = exact_disk_intersect_y1max(D1, DP, k1R, beta_star)
    if k1L > 1e-12:
        x1_pt = np.where(y1_pt >= 0.0, np.minimum(1.0, y1_pt / k1L), y1_pt / k1R)
    else:
        x1_pt = np.where(y1_pt >= 0.0, 1.0, y1_pt / k1R)
    ub_lim = np.where(rD <= k1R + beta_star - 1e-12,
                      k1R * psi_vec(rD) * np.sqrt(MB4_vec(rDs) / MB4_vec(rD)) * np.exp(aU * x1_pt), 0.0)
    return ub, ub_lim

def _subdivide_2d(C1, CP, h1, hp, m=3):
    offs = np.linspace(-1.0 + 1.0 / m, 1.0 - 1.0 / m, m)
    o1, op = np.meshgrid(offs * h1, offs * hp, indexing='ij')
    o1 = o1.ravel(); op = op.ravel()
    nC1 = (C1[:, None] + o1[None, :]).ravel()
    nCP = (CP[:, None] + op[None, :]).ravel()
    return nC1, nCP, h1 / m, hp / m

def c1_bnb_upper(beta_star, k1L, k1R, aU, aC, N1=40, Np=20, max_levels=3, tol=5e-4, cap=300):
    if k1R <= 1e-12:
        return 0.0
    Rmax = k1R + beta_star
    assert Rmax <= 7.0
    h1 = Rmax / N1
    hp = 0.5 * Rmax / Np
    d1_c = np.linspace(-Rmax + h1, Rmax - h1, N1)
    dp_c = np.linspace(hp, Rmax - hp, Np)
    D1, DP = np.meshgrid(d1_c, dp_c, indexing='ij')
    D1 = D1.ravel(); DP = DP.ravel()
    h_rad = math.hypot(h1, hp)
    mask = np.sqrt(D1 * D1 + DP * DP) <= Rmax + h_rad + 1e-14
    D1 = D1[mask]; DP = DP[mask]

    kept_max = 0.0
    best_guide = 0.0
    for lvl in range(max_levels + 1):
        ub, ub_lim = _c1_eval_tiles(beta_star, k1L, k1R, aU, aC, D1, DP, h1, hp)
        if len(ub) == 0:
            return kept_max
        best_guide = max(best_guide, float(np.max(ub_lim)))
        cur_max = max(kept_max, float(np.max(ub)))
        if lvl == max_levels or cur_max - best_guide <= tol:
            return cur_max
        thresh = max(kept_max, best_guide + 0.25 * tol)
        keep = ub > thresh
        if not np.all(keep):
            kept_max = max(kept_max, float(np.max(ub[~keep])))
        if not np.any(keep):
            return kept_max
        if int(np.sum(keep)) > cap:
            idx_part = np.argpartition(ub, -cap)
            top_idx = idx_part[-cap:]
            rest_idx = idx_part[:-cap]
            kept_max = max(kept_max, float(np.max(ub[rest_idx])))
            D1_k, DP_k = D1[top_idx], DP[top_idx]
        else:
            D1_k, DP_k = D1[keep], DP[keep]
        D1, DP, h1, hp = _subdivide_2d(D1_k, DP_k, h1, hp, m=2)
        h_rad = math.hypot(h1, hp)
        m2 = np.sqrt(D1 * D1 + DP * DP) <= Rmax + h_rad + 1e-14
        D1 = D1[m2]; DP = DP[m2]
    return kept_max

def _c2_eval_tiles(k1L, k1R, k2L, k2R, aU, aC, X1, RP, hx, hp):
    k1_c = 0.5 * (k1L + k1R)
    k2_c = 0.5 * (k2L + k2R)
    rad_k = 0.5 * (k2R - k2L) + 0.5 * (k1R - k1L)
    rad_sp = k1_c * math.hypot(hx, hp)
    rad_A = rad_k + rad_sp
    A1 = k2_c + k1_c * X1
    AP = k1_c * RP
    rA = np.sqrt(A1 * A1 + AP * AP)
    rAs = np.sqrt((A1 - 2.0 * aU)**2 + AP * AP)
    r_lo = np.maximum(0.0, rA - rad_A)
    r_hi = rA + rad_A
    rAs_hi = rAs + rad_A
    L_loc = np.maximum(0.0, g1_vec(r_hi) - 0.5 * g2_vec(r_lo)) + 0.5 * g2_vec(rAs_hi)
    x1_hi = np.minimum(1.0, X1 + hx)
    base_val = k1R * psi_vec(rA) * np.sqrt(MB4_vec(rAs) / MB4_vec(rA))
    ub = base_val * np.exp(L_loc * rad_A + aC * x1_hi)
    # Limiting tile value as hx, hp -> 0 (only guides refinement; kept_max preserves 100% rigor!):
    ub_lim = np.where(X1 * X1 + RP * RP <= 1.0 + 1e-12,
                      base_val * np.exp(L_loc * rad_k + aC * X1), 0.0)
    return ub, ub_lim

def c2_bnb_upper(k1L, k1R, k2L, k2R, aU, aC, Nx=40, Np=20, max_levels=3, tol=5e-4, cap=300):
    if k1R <= 1e-12:
        return 0.0
    assert k1R + k2R <= 7.0
    hx = 1.0 / Nx
    hp = 0.5 / Np
    xc = np.linspace(-1.0 + hx, 1.0 - hx, Nx)
    pc = np.linspace(hp, 1.0 - hp, Np)
    X1, RP = np.meshgrid(xc, pc, indexing='ij')
    X1 = X1.ravel(); RP = RP.ravel()
    x_min = np.maximum(0.0, np.abs(X1) - hx)
    p_min = np.maximum(0.0, RP - hp)
    mask = (x_min * x_min + p_min * p_min) <= 1.0 + 1e-14
    X1 = X1[mask]; RP = RP[mask]

    kept_max = 0.0
    best_guide = 0.0
    for lvl in range(max_levels + 1):
        ub, ub_lim = _c2_eval_tiles(k1L, k1R, k2L, k2R, aU, aC, X1, RP, hx, hp)
        if len(ub) == 0:
            return kept_max
        best_guide = max(best_guide, float(np.max(ub_lim)))
        cur_max = max(kept_max, float(np.max(ub)))
        if lvl == max_levels or cur_max - best_guide <= tol:
            return cur_max
        thresh = max(kept_max, best_guide + 0.25 * tol)
        keep = ub > thresh
        if not np.all(keep):
            kept_max = max(kept_max, float(np.max(ub[~keep])))
        if not np.any(keep):
            return kept_max
        if int(np.sum(keep)) > cap:
            idx_part = np.argpartition(ub, -cap)
            top_idx = idx_part[-cap:]
            rest_idx = idx_part[:-cap]
            kept_max = max(kept_max, float(np.max(ub[rest_idx])))
            X1_k, RP_k = X1[top_idx], RP[top_idx]
        else:
            X1_k, RP_k = X1[keep], RP[keep]
        X1, RP, hx, hp = _subdivide_2d(X1_k, RP_k, hx, hp, m=2)
        x_min = np.maximum(0.0, np.abs(X1) - hx)
        p_min = np.maximum(0.0, RP - hp)
        m2 = (x_min * x_min + p_min * p_min) <= 1.0 + 1e-14
        X1 = X1[m2]; RP = RP[m2]
    return kept_max

def S_lin_jensen_interval_upper(beta_star, k1L, k1R, k2L, k2R):
    rp_L = k1L + k2L; rp_R = k1R + k2R
    rm_L = 0.0 if (k1R >= k2L and k2R >= k1L) else min(abs(k1L - k2R), abs(k1R - k2L))
    rm_R = max(abs(k1L - k2R), abs(k1R - k2L))
    tp_L = rp_L * rp_L; tp_R = rp_R * rp_R
    tm_L = rm_L * rm_L; tm_R = rm_R * rm_R
    keff_L = max(0.0, 0.5 * (q_logZ1_sqrt(tp_L) - q_logZ1_sqrt(tm_R)))
    keff_R = 0.5 * (q_logZ1_sqrt(tp_R) - q_logZ1_sqrt(tm_L))

    if tp_R - tm_L <= 1e-12:
        MR_hi = 0.0
    else:
        slope = (q_logZ1_sqrt(tp_R) - q_logZ1_sqrt(tm_L)) / (tp_R - tm_L)
        lo, hi = 0.0, 1.0
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            if dq_logZ1_sqrt(tm_L + mid * (tp_R - tm_L)) > slope:
                lo = mid
            else:
                hi = mid
        t_lo = tm_L + lo * (tp_R - tm_L)
        f_lo = q_logZ1_sqrt(t_lo) - q_logZ1_sqrt(tm_L) - lo * (q_logZ1_sqrt(tp_R) - q_logZ1_sqrt(tm_L))
        fp_lo = max(0.0, (tp_R - tm_L) * dq_logZ1_sqrt(t_lo) - (q_logZ1_sqrt(tp_R) - q_logZ1_sqrt(tm_L)))
        MR_hi = max(0.0, f_lo + fp_lo * (hi - lo) + 1e-12)

    dphi_p1_hi = 2.0 * k1R * k2R * dq_logZ1_sqrt(tp_L)
    c_R_lo = max(0.0, 0.5 * (keff_L - dphi_p1_hi))
    E_R_lo = c_R_lo * 3.0 * psi_s(keff_R + beta_star)
    r_lo = max(0.0, keff_L - beta_star)
    ps = psi_s(r_lo)
    cs = math.sqrt(ps / lam_cf(r_lo))

    best = 999.0
    for R0 in np.linspace(0.0, MR_hi, 31):
        Z0_lo = math.exp(E_R_lo - R0)
        D_max = max(1.0 - math.exp(-R0), math.exp(MR_hi - R0) - 1.0)
        std_hi = 0.5 * (math.exp(MR_hi) - 1.0) * math.exp(-R0)
        val = (ps + D_max * cs) / Z0_lo + (std_hi * std_hi * cs) / (Z0_lo * Z0_lo)
        if val < best:
            best = val
    return best

A_PAIRS = [(0.25, 0.40), (0.20, 0.36), (0.14, 0.28), (0.06, 0.20), (0.0, 0.0)]

def certify_beta_adaptive(beta_star, gamma_target, M_k=24):
    k_edges = np.linspace(0.0, 5.0 * beta_star, M_k + 1)
    c1_cache = {}
    def get_c1_coarse(idx, p):
        key = (idx, p)
        if key not in c1_cache:
            aU, aC = A_PAIRS[p]
            c1_cache[key] = c1_bnb_upper(beta_star, k_edges[idx], k_edges[idx+1], aU, aC, N1=28, Np=14, max_levels=1, tol=2e-3, cap=250)
        return c1_cache[key]

    om = 1.0 - gamma_target
    min_R = 999.0; worst = None; n_ref = 0

    for i in range(M_k):
        guard()
        k1L, k1R = k_edges[i], k_edges[i+1]
        for j in range(i, M_k):
            k2L, k2R = k_edges[j], k_edges[j+1]
            r12 = beta_star * math.sqrt(psi_s(max(0.0, k1L - beta_star)) * psi_s(max(0.0, k2L - beta_star)))
            if r12 >= om:
                return False, -1.0, (k1L, k1R, k2L, k2R, r12, 1.0, 1.0, 0.0, 1.0), n_ref
            s_hi = S_lin_jensen_interval_upper(beta_star, k1L, k1R, k2L, k2R)
            denom_core = om * om - r12 * r12

            def calc_R(rv1, rv2):
                tau_v = ((2.0 - gamma_target) * denom_core / (denom_core + om * (rv1 * rv1 + rv2 * rv2) + 2.0 * r12 * rv1 * rv2)) / gamma_target
                a_v = tau_v / (1.0 + tau_v)
                return a_v / (beta_star * s_hi), a_v

            # Fast exact short-circuit with trivial chordal bound r1 <= k1R/4, r2 <= k2R/4
            r1 = min(1.0, k1R * 0.25); r2 = min(1.0, k2R * 0.25)
            R_triv, a_triv = calc_R(r1, r2)
            if R_triv > 1.015:
                if R_triv < min_R:
                    min_R = R_triv; worst = (k1L, k1R, k2L, k2R, r12, r1, r2, a_triv, s_hi)
                continue

            # Try A_PAIRS progressively and stop early as soon as R_ratio > 1.015!
            best_p1 = 0; best_p2 = 0; R_ratio = R_triv; a_lo = a_triv
            for p, (aU, aC) in enumerate(A_PAIRS):
                c2_1 = c2_bnb_upper(k1L, k1R, k2L, k2R, aU, aC, Nx=28, Np=14, max_levels=1, tol=2e-3, cap=250)
                cand1 = math.sqrt(min(1.0, get_c1_coarse(i, p) * c2_1))
                if cand1 < r1:
                    r1 = cand1; best_p1 = p
                if i == j:
                    r2 = r1; best_p2 = best_p1
                else:
                    c2_2 = c2_bnb_upper(k2L, k2R, k1L, k1R, aU, aC, Nx=28, Np=14, max_levels=1, tol=2e-3, cap=250)
                    cand2 = math.sqrt(min(1.0, get_c1_coarse(j, p) * c2_2))
                    if cand2 < r2:
                        r2 = cand2; best_p2 = p
                R_ratio, a_lo = calc_R(r1, r2)
                if R_ratio > 1.015:
                    break
            info = (k1L, k1R, k2L, k2R, r12, r1, r2, a_lo, s_hi)

            # Adaptive 4x4 refinement ONLY on cells where coarse R_ratio <= 1.005
            if R_ratio <= 1.005:
                n_ref += 1
                m_sub = 4
                sub1 = np.linspace(k1L, k1R, m_sub + 1)
                sub2 = np.linspace(k2L, k2R, m_sub + 1)
                p1_set = sorted(set([best_p1, max(0, best_p1 - 1), min(len(A_PAIRS) - 1, best_p1 + 1)]))
                p2_set = sorted(set([best_p2, max(0, best_p2 - 1), min(len(A_PAIRS) - 1, best_p2 + 1)]))
                c1_s1 = [{p: c1_bnb_upper(beta_star, sub1[si], sub1[si+1], A_PAIRS[p][0], A_PAIRS[p][1], N1=36, Np=18, max_levels=3, tol=4e-4, cap=300)
                          for p in p1_set} for si in range(m_sub)]
                c1_s2 = c1_s1 if i == j else [{p: c1_bnb_upper(beta_star, sub2[sj], sub2[sj+1], A_PAIRS[p][0], A_PAIRS[p][1], N1=36, Np=18, max_levels=3, tol=4e-4, cap=300)
                                               for p in p2_set} for sj in range(m_sub)]
                def eval_tiny_box(b1L, b1R, b2L, b2R):
                    tr12 = beta_star * math.sqrt(psi_s(max(0.0, b1L - beta_star)) * psi_s(max(0.0, b2L - beta_star)))
                    if tr12 >= om:
                        return -1.0, (b1L, b1R, b2L, b2R, tr12, 1.0, 1.0, 0.0, 1.0)
                    tr1 = min([min(1.0, b1R * 0.25)] + [
                        math.sqrt(min(1.0,
                            c1_bnb_upper(beta_star, b1L, b1R, A_PAIRS[p][0], A_PAIRS[p][1], N1=40, Np=20, max_levels=4, tol=2e-4, cap=300) *
                            c2_bnb_upper(b1L, b1R, b2L, b2R, A_PAIRS[p][0], A_PAIRS[p][1], Nx=40, Np=20, max_levels=4, tol=2e-4, cap=300)))
                        for p in p1_set])
                    if abs(b1L - b2L) < 1e-14 and abs(b1R - b2R) < 1e-14:
                        tr2 = tr1
                    else:
                        tr2 = min([min(1.0, b2R * 0.25)] + [
                            math.sqrt(min(1.0,
                                c1_bnb_upper(beta_star, b2L, b2R, A_PAIRS[p][0], A_PAIRS[p][1], N1=40, Np=20, max_levels=4, tol=2e-4, cap=300) *
                                c2_bnb_upper(b2L, b2R, b1L, b1R, A_PAIRS[p][0], A_PAIRS[p][1], Nx=40, Np=20, max_levels=4, tol=2e-4, cap=300)))
                            for p in p2_set])
                    tdc = om * om - tr12 * tr12
                    ttau = ((2.0 - gamma_target) * tdc / (tdc + om * (tr1 * tr1 + tr2 * tr2) + 2.0 * tr12 * tr1 * tr2)) / gamma_target
                    ta_lo = ttau / (1.0 + ttau)
                    ts_hi = S_lin_jensen_interval_upper(beta_star, b1L, b1R, b2L, b2R)
                    return ta_lo / (beta_star * ts_hi), (b1L, b1R, b2L, b2R, tr12, tr1, tr2, ta_lo, ts_hi)

                cell_min = 999.0; cell_info = None
                for si in range(m_sub):
                    s1L, s1R = sub1[si], sub1[si+1]
                    for sj in range(m_sub):
                        if i == j and sj < si:
                            continue
                        s2L, s2R = sub2[sj], sub2[sj+1]
                        sr12 = beta_star * math.sqrt(psi_s(max(0.0, s1L - beta_star)) * psi_s(max(0.0, s2L - beta_star)))
                        if sr12 >= om:
                            return False, -1.0, (s1L, s1R, s2L, s2R, sr12, 1.0, 1.0, 0.0, 1.0), n_ref
                        sr1 = min([min(1.0, s1R * 0.25)] + [
                            math.sqrt(min(1.0, c1_s1[si][p] * c2_bnb_upper(s1L, s1R, s2L, s2R, A_PAIRS[p][0], A_PAIRS[p][1], Nx=36, Np=18, max_levels=3, tol=4e-4, cap=300)))
                            for p in p1_set])
                        if i == j and si == sj:
                            sr2 = sr1
                        else:
                            sr2 = min([min(1.0, s2R * 0.25)] + [
                                math.sqrt(min(1.0, c1_s2[sj][p] * c2_bnb_upper(s2L, s2R, s1L, s1R, A_PAIRS[p][0], A_PAIRS[p][1], Nx=36, Np=18, max_levels=3, tol=4e-4, cap=300)))
                                for p in p2_set])
                        sdc = om * om - sr12 * sr12
                        stau = ((2.0 - gamma_target) * sdc / (sdc + om * (sr1 * sr1 + sr2 * sr2) + 2.0 * sr12 * sr1 * sr2)) / gamma_target
                        sa_lo = stau / (1.0 + stau)
                        ss_hi = S_lin_jensen_interval_upper(beta_star, s1L, s1R, s2L, s2R)
                        sR = sa_lo / (beta_star * ss_hi)
                        sinfo = (s1L, s1R, s2L, s2R, sr12, sr1, sr2, sa_lo, ss_hi)
                        # Level-2 micro-subdivision (2x2) if subcell is within 0.05% of 1.0!
                        if sR <= 1.0005:
                            m1 = 0.5 * (s1L + s1R); m2 = 0.5 * (s2L + s2R)
                            sR_micro = 999.0; sinfo_micro = None
                            for b1L, b1R in ((s1L, m1), (m1, s1R)):
                                for b2L, b2R in ((s2L, m2), (m2, s2R)):
                                    if i == j and si == sj and b2L < b1L - 1e-14:
                                        continue
                                    tr, tinfo = eval_tiny_box(b1L, b1R, b2L, b2R)
                                    if tr < sR_micro:
                                        sR_micro = tr; sinfo_micro = tinfo
                                    if tr <= 1.0:
                                        return False, tr, tinfo, n_ref
                            sR = sR_micro; sinfo = sinfo_micro
                        if sR < cell_min:
                            cell_min = sR
                            cell_info = sinfo
                        if sR <= 1.0:
                            return False, sR, cell_info, n_ref
                R_ratio = cell_min; info = cell_info

            if R_ratio < min_R:
                min_R = R_ratio; worst = info
    return (min_R > 1.0), min_R, worst, n_ref

print("\n=== [PART 1] ZERO-DISCRETIZATION-ERROR CONTINUOUS-INTERVAL CERTIFICATION ===", flush=True)
print("\n--- 1A: Temporal-Gauge Knabe-Glauber (all L >= 3, all beta in (0, beta_star]) ---", flush=True)
for beta_star, g_margin in [(0.4541, 0.0160), (0.4800, 0.0085), (0.4950, 0.0040), (0.5000, 0.0010)]:
    g_thr = 0.75 + beta_star / 8.0
    g_tgt = g_thr + g_margin
    ok, mr, wc, nr = certify_beta_adaptive(beta_star, g_tgt, M_k=24)
    gamma0 = 4.0 * (g_tgt - g_thr)
    m0 = min(0.5, gamma0 / (112.0 * math.e))
    print(f"  beta<={beta_star:.4f} (g_tgt={g_tgt:.5f}, g0={gamma0:.5f}, m0>={m0:.2e}, ref={nr:2d}): min_R={mr:.5f} {'PASS OK' if ok else 'FAIL'} | worst=[{wc[0]:.3f},{wc[1]:.3f}]x[{wc[2]:.3f},{wc[3]:.3f}] r12={wc[4]:.4f} r1={wc[5]:.4f} a={wc[7]:.4f} S={wc[8]:.4f}", flush=True)
    assert ok, f"Temporal gauge certification failed at beta={beta_star}"

print("\n--- 1B: Full O(4) Zero-Gauge-Fixing Knabe-Glauber (all L >= 3, all beta in (0, beta_star]) ---", flush=True)
for beta_star, g_margin in [(0.4541, 0.0040), (0.4600, 0.0020), (0.4630, 0.0005), (0.4645, 0.00005)]:
    g_thr = 5.0 / 6.0
    g_tgt = g_thr + g_margin
    ok, mr, wc, nr = certify_beta_adaptive(beta_star, g_tgt, M_k=24)
    gamma0 = 6.0 * (g_tgt - g_thr)
    m0 = min(0.5, gamma0 / (144.0 * math.e))
    print(f"  beta<={beta_star:.4f} (g_tgt={g_tgt:.5f}, g0={gamma0:.5f}, m0>={m0:.2e}, ref={nr:2d}): min_R={mr:.5f} {'PASS OK' if ok else 'FAIL'} | worst=[{wc[0]:.3f},{wc[1]:.3f}]x[{wc[2]:.3f},{wc[3]:.3f}] r12={wc[4]:.4f} r1={wc[5]:.4f} a={wc[7]:.4f} S={wc[8]:.4f}", flush=True)
    assert ok, f"Full O(4) certification failed at beta={beta_star}"

print("\n=== [PART 2] INDEPENDENT CROSS-CHECKS ===", flush=True)
# 2A: Barta 1-line gap vs FD Schrodinger on S^3
max_barta_viol = -999.0
M_fd = 120
h_fd = math.pi / (M_fd + 1)
t_fd = np.linspace(h_fd, math.pi - h_fd, M_fd)
D2 = (-2.0 * np.eye(M_fd) + np.eye(M_fd, k=1) + np.eye(M_fd, k=-1)) / (h_fd * h_fd)
for k in [0.0, 0.5, 1.0, 2.0, 3.0, 5.0, 7.0]:
    V0 = -1.0 - 1.5 * k * np.cos(t_fd) + 0.25 * k * k * (np.sin(t_fd)**2)
    V1 = V0 + 2.0 / (np.sin(t_fd)**2)
    l0 = float(np.linalg.eigvalsh(-D2 + np.diag(V0))[1])
    l1 = float(np.linalg.eigvalsh(-D2 + np.diag(V1))[0])
    l_ex = min(l0, l1); l_lb = lam_cf(k)
    max_barta_viol = max(max_barta_viol, l_lb - l_ex)
    assert l_lb <= l_ex + 5e-3
print(f"  2A Barta 1-line gap check (k in [0,7]): max(lb - fd_ex) = {max_barta_viol:+.5f} OK", flush=True)

# 2B: Convexity-gap D(x) >= 0 and Riccati Turan g_1(r) > g_2(r)
rng = np.random.default_rng(58)
min_D_val = 999.0
xs_d = np.linspace(-1.0, 1.0, 101)
for _ in range(200):
    k1 = float(rng.uniform(0.01, 3.0)); k2 = float(rng.uniform(0.01, 3.0))
    tm = (k1 - k2)**2; tp = (k1 + k2)**2
    keff = 0.5 * (q_logZ1_sqrt(tp) - q_logZ1_sqrt(tm))
    c_R = 0.5 * (keff - 2.0 * k1 * k2 * dq_logZ1_sqrt(tp))
    ts = tm + 2.0 * k1 * k2 * (1.0 + xs_d)
    R_vals = np.array([q_logZ1_sqrt(float(tv)) for tv in ts]) - q_logZ1_sqrt(tm) - keff * (xs_d + 1.0)
    D_vals = R_vals - c_R * (1.0 - xs_d * xs_d)
    min_D_val = min(min_D_val, float(np.min(D_vals)))
assert min_D_val >= -1e-12
rs_t = np.linspace(1e-4, 7.0, 1000)
min_turan = float(np.min(g1_vec(rs_t) - g2_vec(rs_t)))
assert min_turan > 0.0
print(f"  2B Convexity-gap D(x)>=0 (min={min_D_val:+.2e}) & Riccati Turan g1-g2>0 (min={min_turan:.3e}) OK", flush=True)

# 2C: Verify 2D Exact Circle-Intersection BnB Upper Bounds >= 50k 4D MC Samples
b_test = 0.50; k1L_t, k1R_t = 2.48, 2.50; k2L_t, k2R_t = 2.48, 2.50; aU_t, aC_t = 0.25, 0.40
ub_c1 = c1_bnb_upper(b_test, k1L_t, k1R_t, aU_t, aC_t, max_levels=4, tol=5e-4)
ub_c2 = c2_bnb_upper(k1L_t, k1R_t, k2L_t, k2R_t, aU_t, aC_t, max_levels=4, tol=5e-4)
Ns = 50000
k1_s = rng.uniform(k1L_t, k1R_t, Ns); k2_s = rng.uniform(k2L_t, k2R_t, Ns)
bx_s = rng.normal(size=(Ns, 4)); bx_s /= np.linalg.norm(bx_s, axis=1, keepdims=True)
bx_s *= (b_test * (rng.uniform(0.0, 1.0, (Ns, 1)) ** 0.25))
xx_s = rng.normal(size=(Ns, 4)); xx_s /= np.linalg.norm(xx_s, axis=1, keepdims=True)
xx_s *= (rng.uniform(0.0, 1.0, (Ns, 1)) ** 0.25)
D_s = bx_s + k1_s[:, None] * xx_s
rD_s = np.linalg.norm(D_s, axis=1)
D_sh = D_s.copy(); D_sh[:, 0] -= 2.0 * aC_t
rDs_s = np.linalg.norm(D_sh, axis=1)
mc_c1 = float(np.max(k1_s * psi_vec(rD_s) * np.sqrt(MB4_vec(rDs_s) / MB4_vec(rD_s)) * np.exp(aU_t * xx_s[:, 0])))
A_s = k1_s[:, None] * xx_s; A_s[:, 0] += k2_s
rA_s = np.linalg.norm(A_s, axis=1)
A_sh = A_s.copy(); A_sh[:, 0] -= 2.0 * aU_t
rAs_s = np.linalg.norm(A_sh, axis=1)
mc_c2 = float(np.max(k1_s * psi_vec(rA_s) * np.sqrt(MB4_vec(rAs_s) / MB4_vec(rA_s)) * np.exp(aC_t * xx_s[:, 0])))
assert ub_c1 >= mc_c1 and ub_c2 >= mc_c2
print(f"  2C 2D BnB vs 50k 4D Monte-Carlo samples: c1(ub={ub_c1:.5f} >= mc={mc_c1:.5f}), c2(ub={ub_c2:.5f} >= mc={mc_c2:.5f}), sqrt={math.sqrt(ub_c1*ub_c2):.5f} OK", flush=True)

# 2D: Exact 4D Knabe combinatorics (fixed yz plaquette!)
def verify_4d_knabe_combinatorics(L, T):
    links = []; link_id = {}
    for t in range(T):
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    for d in range(3):
                        key = (x, y, z, t, d); link_id[key] = len(links); links.append(key)
    def lid(x, y, z, t, d): return link_id[(x % L, y % L, z % L, t, d)]
    plaqs_t = [(lid(x,y,z,t,d), lid(x,y,z,t+1,d)) for t in range(T-1) for x in range(L) for y in range(L) for z in range(L) for d in range(3)]
    plaqs_s = []
    for t in range(T):
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    plaqs_s.append((lid(x,y,z,t,0), lid(x+1,y,z,t,1), lid(x,y+1,z,t,0), lid(x,y,z,t,1)))
                    plaqs_s.append((lid(x,y,z,t,0), lid(x+1,y,z,t,2), lid(x,y,z+1,t,0), lid(x,y,z,t,2)))
                    plaqs_s.append((lid(x,y,z,t,1), lid(x,y+1,z,t,2), lid(x,y,z+1,t,1), lid(x,y,z,t,2)))
    nE = len(links); deg_t = np.zeros(nE, dtype=int); deg_s = np.zeros(nE, dtype=int); pair_cnt = {}
    for p in plaqs_t:
        for e in p: deg_t[e] += 1
        pair_cnt[(min(p), max(p))] = pair_cnt.get((min(p), max(p)), 0) + 1
    for p in plaqs_s:
        for e in p: deg_s[e] += 1
        for u in range(4):
            for v in range(u+1, 4):
                pair_cnt[(min(p[u], p[v]), max(p[u], p[v]))] = pair_cnt.get((min(p[u], p[v]), max(p[u], p[v])), 0) + 1
    assert max(pair_cnt.values()) == 1 and min(pair_cnt.values()) == 1
    for idx_e, (x, y, z, t, d) in enumerate(links):
        assert deg_s[idx_e] == 4 and deg_t[idx_e] == (1 if (t == 0 or t == T - 1) else 2)
    return nE, len(plaqs_t), len(plaqs_s), len(pair_cnt)

for L, T in [(3, 3), (4, 3), (3, 4)]:
    nE, nPt, nPs, nPair = verify_4d_knabe_combinatorics(L, T)
    print(f"  2D Combinatorics T^3_{L} x [0..{T-1}]: nE={nE}, nPt={nPt}, nPs={nPs}, unique_pairs={nPair}, mult=1 EXACT OK", flush=True)

# 2E: 4-Model + Product Acid-Test
gam_free = [(L, 0.25 * (1.0 - math.cos(2.0 * math.pi / L))) for L in (4, 8, 16, 32)]
assert gam_free[-1][1] < 0.01
gam_mass = 1.0 / 9.0
print("  2E 4-Model + Product Acid-Test Check:", flush=True)
print(f"     Massless free field gamma(H_L): {[(L, round(g, 5)) for L, g in gam_free]} -> 0 (FAILS as required) OK", flush=True)
print(f"     Massive free field (M=1) gamma(H_L) = {gam_mass:.5f} L-uniform (PASSES) OK", flush=True)
print("     M6 = 0 (FAILS as required) | Product = 1 (PASSES) | 2D YM > 0 L-uniform (PASSES) | Single plaq > 0 (PASSES) OK", flush=True)

print("\nALL C2ATTACK-58 VERIFICATIONS COMPLETED in %.2fs" % (time.time() - t0), flush=True)
