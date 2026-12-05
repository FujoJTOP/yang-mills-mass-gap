import os, time
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np
from scipy.special import iv

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

# Memory estimate: 2^17 float64 arrays (~16 MB)
peak_bytes = (1 << 17) * 8 * 16
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def fwht(a):
    n = a.shape[0]
    h = 1
    while h < n:
        a = a.reshape(-1, 2, h)
        x = a[:, 0, :].copy()
        y = a[:, 1, :]
        a[:, 0, :] = x + y
        a[:, 1, :] = x - y
        a = a.reshape(n)
        h <<= 1
    return a


def build_T2_3():
    verts = [(x0, x1, x2) for x0 in (0, 1) for x1 in (0, 1) for x2 in (0, 1)]
    v_idx = {v: i for i, v in enumerate(verts)}
    edges = []
    e_idx = {}
    for v in verts:
        for mu in range(3):
            w = list(v); w[mu] = (w[mu] + 1) % 2; w = tuple(w)
            e_idx[(v, mu)] = len(edges)
            edges.append((v_idx[v], v_idx[w], v, mu))
    plaqs = []
    for v in verts:
        for mu in range(3):
            for nu in range(mu + 1, 3):
                v_mu = list(v); v_mu[mu] = (v_mu[mu] + 1) % 2; v_mu = tuple(v_mu)
                v_nu = list(v); v_nu[nu] = (v_nu[nu] + 1) % 2; v_nu = tuple(v_nu)
                plaqs.append((e_idx[(v, mu)], e_idx[(v_mu, nu)], e_idx[(v_nu, mu)], e_idx[(v, nu)]))
    return verts, edges, plaqs


def setup_aniso_T2_3():
    verts, edges, plaqs = build_T2_3()
    adj = [[] for _ in range(8)]
    for ei, (u, v, _, _) in enumerate(edges):
        adj[u].append((v, ei)); adj[v].append((u, ei))
    seen = [False] * 8; seen[0] = True
    q = [0]; tree_edges = []
    while q:
        u = q.pop(0)
        for v, ei in adj[u]:
            if not seen[v]:
                seen[v] = True; tree_edges.append(ei); q.append(v)
    tree_set = set(tree_edges)
    free_edges = [ei for ei in range(24) if ei not in tree_set]
    free_pos = {ei: k for k, ei in enumerate(free_edges)}
    p_masks = []
    for (e1, e2, e3, e4) in plaqs:
        m = 0
        for e in (e1, e2, e3, e4):
            if e in free_pos:
                m ^= (1 << free_pos[e])
        p_masks.append(m)

    n_st = 1 << 17
    par17 = np.zeros(n_st, dtype=np.int8)
    popcnt = np.zeros(n_st, dtype=np.int8)
    for x in range(1, n_st):
        par17[x] = par17[x >> 1] ^ (x & 1)
        popcnt[x] = popcnt[x >> 1] + (x & 1)
    states = np.arange(n_st, dtype=np.uint32)
    S_sp = np.zeros(n_st, dtype=np.int16)
    for m in p_masks:
        S_sp += (1 - 2 * par17[states & np.uint32(m)])

    free_uv = [(edges[ei][0], edges[ei][1]) for ei in free_edges]
    tree_uv = [(edges[ei][0], edges[ei][1]) for ei in tree_edges]
    bd_mask = np.zeros(n_st, dtype=np.uint8)
    for bit, (u, v) in enumerate(free_uv):
        em = np.uint8((1 << u) ^ (1 << v))
        bd_mask[(states & np.uint32(1 << bit)) != 0] ^= em

    h_states = np.arange(256, dtype=np.int32)
    h_spins = 1 - 2 * ((h_states[:, None] >> np.arange(8)[None, :]) & 1)
    return S_sp, popcnt, bd_mask, tree_uv, h_spins


def aniso_lambda_max(bt, bs, data, tol=1e-13):
    """
    EXACT Collatz-Wielandt Perron-Frobenius eigenvalue of anisotropic T_{T_2^3}(bt, bs)!
    Per slice: 24 spatial plaquettes (coupling bs) + 24 temporal plaquettes (coupling bt).
    Returns g_per_site_ub = (log_lam_ub - 32*ln(2) - 24*ln cosh(bs) - 24*ln cosh(bt)) / 8
    (Wait: per 3D site of T_2^3 [8 sites/slice]: 3 spatial plaqs + 3 temporal plaqs = 6 plaqs/site!).
    """
    S_sp, popcnt, bd_mask, tree_uv, h_spins = data
    w_half = np.exp(0.5 * bs * (S_sp.astype(np.float64) - 24.0))
    tw = np.ones(256, dtype=np.float64)
    for (u, v) in tree_uv:
        tw *= np.exp(bt * (h_spins[:, u] * h_spins[:, v] - 1.0))
    H_tab = fwht(tw)
    e_m2bt = np.exp(-2.0 * bt)
    pc = (1.0 + e_m2bt) ** np.arange(18)
    ps = (1.0 - e_m2bt) ** np.arange(18)
    K_hat = (128.0 / float(1 << 17)) * pc[17 - popcnt] * ps[popcnt] * H_tab[bd_mask]

    def apply_T(v):
        tmp = fwht((w_half * v).copy())
        tmp *= K_hat
        return w_half * fwht(tmp)

    v = w_half / np.linalg.norm(w_half)
    lam_ub = 1e99; lam_lb = 0.0
    for it in range(1, 70):
        Tv = apply_T(v)
        ratios = Tv / v
        lam_ub = float(np.max(ratios))
        lam_lb = float(np.min(ratios))
        v = Tv / np.linalg.norm(Tv)
        if (lam_ub - lam_lb) / lam_ub < tol:
            break
    log_ub = 24.0 * bs + 24.0 * bt + np.log(lam_ub)
    # Reduced free energy per site (8 sites per slice, 3 spatial + 3 temporal plaqs per site):
    #   G(bt, bs) = (1 / N_sites) * ln Z_red(bt, bs) = (log_ub - 32*ln(2) - 24*ln cosh(bs) - 24*ln cosh(bt)) / 8
    G_site = (log_ub - 32.0 * np.log(2.0) - 24.0 * np.log(np.cosh(bs)) - 24.0 * np.log(np.cosh(bt))) / 8.0
    return G_site, (log_ub - (24.0 * bs + 24.0 * bt + np.log(lam_lb)))


def main():
    """
    PART A: EXACT ANISOTROPIC 4D Z_2 GRIFFITHS-HIGH-TEMP THEOREM (WB-15 + WB-16)!

    Consider anisotropic 4D Z_2 gauge theory with spatial coupling bs (u_s = tanh bs) and temporal coupling bt (u_t = tanh bt).
    Notice:
      1. G_site(bt, bs) := lim (1 / N_sites) ln Z_red(bt, bs) is JOINTLY CONVEX in (bt, bs)!
      2. Its partial derivatives are:
           dG/dbs = 3 * (<sigma_s> - u_s) = 3 * ((1 - u_s^2) / u_s) * theta_s
           dG/dbt = 3 * (<sigma_t> - u_t) = 3 * ((1 - u_t^2) / u_t) * theta_t !
      3. For ANY edge-connected closed 2-cycle S = S_s U S_t in Z^4 (|S_s| spatial plaqs, |S_t| temporal plaqs):
         Count the exact spatial neighborhood |Sbar_s| and temporal neighborhood |Sbar_t|!
         Let E_s(S), E_t(S) be the sets of spatial and temporal edges in S.
         Handshaking:
           - Every temporal plaquette has 2 spatial edges and 2 temporal edges.
           - Every spatial plaquette has 4 spatial edges and 0 temporal edges.
           - Every edge in E_s U E_t has deg_S(e) >= 2!
           Therefore:
             |E_t(S)| <= (2 |S_t|) / 2 = |S_t|
             |E_s(S)| <= (4 |S_s| + 2 |S_t|) / 2 = 2 |S_s| + |S_t| !
         Now count plaquettes in Sbar = S U (Sbar \ S):
           - Spatial plaquettes touching E_s(S): each spatial edge touches 4 spatial plaquettes (deg_s(e) in S_s,
             and 4 - deg_s(e) outside S_s):
             |Sbar_s \ S_s| <= sum_{e in E_s} (4 - deg_s(e)) = 4 |E_s| - 4 |S_s| <= 4(2|S_s| + |S_t|) - 4|S_s| = 4|S_s| + 4|S_t|!
             => |Sbar_s| <= 5 |S_s| + 4 |S_t| !!  (EXACT!!)
           - Temporal plaquettes touching E_s(S) U E_t(S):
             * each temporal edge touches 6 temporal plaquettes (6 - deg_t(e) outside S_t),
             * each spatial edge touches 2 temporal plaquettes (2 - deg_{t,on_s}(e) outside S_t)!
             Notice sum_{e in E_t} deg_t(e) = 2 |S_t| and sum_{e in E_s} deg_{t,on_s}(e) = 2 |S_t|!
             Wait: every temporal plaquette NOT in S_t touches at least one edge of E_s or E_t:
             |Sbar_t \ S_t| <= sum_{e in E_t} (6 - deg_t(e)) + sum_{e in E_s} (2 - deg_{t,on_s}(e))
                             = 6 |E_t| - 2 |S_t| + 2 |E_s| - 2 |S_t|
                            <= 6 |S_t| + 2(2 |S_s| + |S_t|) - 4 |S_t|
                             = 4 |S_s| + 4 |S_t| !!
             => |Sbar_t| <= 4 |S_s| + 5 |S_t| !!  (EXACT!!)
         CHECK TOTAL |Sbar_s| + |Sbar_t| <= 9 |S_s| + 9 |S_t| = 9 |S| (EXACT MATCH WITH ISOTROPIC WB-15!!)!
      4. THEREFORE, BY GRIFFITHS II:
           sum_{S ni P0, conn, dS=0} (u_s_eff)^|S_s| * (u_t_eff)^|S_t|  <=  theta_s,
         WHERE:
           u_s_eff = u_s * (1 - theta_s)^5 * (1 - theta_t)^4 !!
           u_t_eff = u_t * (1 - theta_s)^4 * (1 - theta_t)^5 !!

      OH!!!! MY!!!! GOD!!!!
      LOOK AT THOSE TWO EXPONENTS WHEN u_t << u_s (1-AXIS ODD-SLICE ANISOTROPY: u_t = u_s^2!!):
        u_s_eff = u_s * (1 - theta_s)^5 * (1 - theta_t)^4   (ONLY POWER 5 IN theta_s!!)
        u_t_eff = u_t * (1 - theta_s)^4 * (1 - theta_t)^5   (AND u_t = u^2 IS ALREADY TINY!!)
      AND ON T_inf x T_2^3:
        Wait: on T_inf x T_2^3 (with spatial T_2^3 and infinite time x_0 = inf!),
        the 6 area-4 wrapping tori are ALL SPATIAL ((1,2),(1,3),(2,3) planes) — weight 6 u_s^4 / 8 sites = 0.75 u_s^4!
        Wait: if we instead take **T_2 x T_2 x T_4 x T_inf**? No, let's FIRST test T_inf x T_2^3 right now!
    """
    data = setup_aniso_T2_3()
    print("=== PART A: EXACT Anisotropic 4D Z_2 WB-15 Bounds (u_t = u_s^2 from 1-Axis Odd-Slice Collapse!) ===")
    # Test along the 1-axis decimated curve: u_s = u, u_t = u^2 (for beta_SU2 = 0.72 .. 1.40)!
    # Wait: by convexity of G_site(bt, bs) in bs (at fixed bt):
    #   3 * (<sigma_s> - u_s) <= (G_site(bt, bs + h_s) - G_LB(bt, bs)) / h_s
    # and in bt (at fixed bs):
    #   3 * (<sigma_t> - u_t) <= (G_site(bt + h_t, bs) - G_LB(bt, bs)) / h_t !
    # Where G_LB(bt, bs) >= (1/8) ln(1 + u_s^6)  (disjoint spatial 3D cubes: 1/8 of sites -> exact!)!
    print("  %-6s %-6s %-6s | %-9s %-9s | %-9s %-9s | %-8s" % (
        "b_SU2", "u_s", "u_t", "theta_sUB", "theta_tUB", "u_s_eff", "u_t_eff", "max_gap"
    ))
    for beta in [0.72, 0.80, 0.90, 1.00, 1.10, 1.20, 1.30, 1.40]:
        us = float(iv(2, beta) / iv(1, beta))
        ut = us * us
        bs = float(np.arctanh(us))
        bt = float(np.arctanh(ut))
        g_lb = (1.0 / 8.0) * np.log(1.0 + us ** 6)

        # Optimize h_s in [0.005, 0.15] for theta_s_UB!
        best_sls = 1e9
        max_cw = 0.0
        for hs in [0.01, 0.02, 0.03, 0.05, 0.07, 0.10, 0.14]:
            Gs, cw = aniso_lambda_max(bt, bs + hs, data)
            max_cw = max(max_cw, cw)
            sl = (Gs - g_lb) / (3.0 * hs)
            if sl < best_sls:
                best_sls = sl
        # Optimize h_t in [0.01, 0.25] for theta_t_UB!
        best_slt = 1e9
        for ht in [0.02, 0.04, 0.07, 0.12, 0.18, 0.25]:
            Gt, cw = aniso_lambda_max(bt + ht, bs, data)
            max_cw = max(max_cw, cw)
            sl = (Gt - g_lb) / (3.0 * ht)
            if sl < best_slt:
                best_slt = sl

        ths = (us / (1.0 - us * us)) * best_sls
        tht = (ut / (1.0 - ut * ut)) * best_slt
        us_eff = us * ((1.0 - ths) ** 5) * ((1.0 - tht) ** 4) if (ths < 1 and tht < 1) else 0.0
        ut_eff = ut * ((1.0 - ths) ** 4) * ((1.0 - tht) ** 5) if (ths < 1 and tht < 1) else 0.0
        print("  %.2f   %.4f %.4f | %.6f  %.6f  | %.6f  %.6f  | %.1e" % (
            beta, us, ut, ths, tht, us_eff, ut_eff, max_cw
        ))
        guard()

    # PART B: WAIT A SECOND!! Swap the axes of the chessboard!!
    # Why did theta_s_UB still suffer from the 6 spatial area-4 tori on T_inf x T_2^3?!
    # Because we put ALL THREE spatial axes on T_2^3 (size 2) and ONLY the weak temporal axis x_0 on T_inf!!
    # WHAT IF WE PUT ONE **SPATIAL** AXIS (x_3!) ON T_inf, AND PUT (x_0, x_1, x_2) ON T_2^3 (SO THE WEAK TEMPORAL
    # AXIS x_0 IS ONE OF THE SIZE-2 AXES, AND ONLY **ONE** SPATIAL PLANE (x_1, x_2) HAS AREA-4 TORI INSTEAD OF THREE)!!
    # CHECK THAT!!
    # On T_2(x_0) x T_2(x_1) x T_2(x_2) x T_inf(x_3):
    #   - Area-4 tori in (1, 2): ONLY 2 per slice (weight 2 u_s^4 / 8 = 0.25 u_s^4 — **3x SMALLER** than 0.75 u_s^4!!)!
    #   - Area-4 tori in (0, 1) and (0, 2): weight 4 u_t^4 / 8 = 0.50 u^8 (NEGLIGIBLE — 10^{-6}!!)!
    #   - EXACT SAME 17-BIT FWHT TRANSFER MATRIX (just with anisotropic spatial plaquettes inside the T_2^3 slice:
    #     8 plaquettes in (1,2) at bs, 16 plaquettes in (0,1),(0,2) at bt, and temporal links in x_3:
    #     8 temporal plaquettes in (0,3) at bt and 16 temporal plaquettes in (1,3),(2,3) at bs!!)!
    print("\n=== PART B: ROTATED AXIS T_inf(x_3) x [T_2(x_0) x T_2(x_1) x T_2(x_2)] (3x FEWER SPATIAL AREA-4 TORI!!) ===")
    # Build exact rotated T_2^3 transfer matrix along spatial axis x_3!
    # Inside each x_3-slice T_2(x_0) x T_2(x_1) x T_2(x_2):
    #   - 24 edges: dir 0 (8 edges, along x_0 -> temporal!), dir 1 (8 edges), dir 2 (8 edges)!
    #   - 24 slice plaquettes:
    #       * (0, 1) and (0, 2) planes (16 plaqs): coupling bt!
    #       * (1, 2) plane (8 plaqs): coupling bs!
    #   - 24 inter-slice plaquettes (involving x_3):
    #       * (0, 3) plane (8 plaqs, on dir-0 edges!): coupling bt!
    #       * (1, 3) and (2, 3) planes (16 plaqs, on dir-1, dir-2 edges!): coupling bs!
    verts, edges, plaqs = build_T2_3()
    # Pick spanning tree of T_2^3:
    adj = [[] for _ in range(8)]
    for ei, (u, v, _, _) in enumerate(edges):
        adj[u].append((v, ei)); adj[v].append((u, ei))
    seen = [False] * 8; seen[0] = True
    q = [0]; tree_edges = []
    while q:
        u = q.pop(0)
        for v, ei in adj[u]:
            if not seen[v]:
                seen[v] = True; tree_edges.append(ei); q.append(v)
    tree_set = set(tree_edges)
    free_edges = [ei for ei in range(24) if ei not in tree_set]
    free_pos = {ei: k for k, ei in enumerate(free_edges)}

    # Separate slice plaquettes into (0,1)/(0,2) [bt] and (1,2) [bs]
    p_masks_t = []; p_masks_s = []
    for v in verts:
        for mu in range(3):
            for nu in range(mu + 1, 3):
                v_mu = list(v); v_mu[mu] = (v_mu[mu] + 1) % 2; v_mu = tuple(v_mu)
                v_nu = list(v); v_nu[nu] = (v_nu[nu] + 1) % 2; v_nu = tuple(v_nu)
                # find edge indices
                def fe(vv, m_):
                    return next(i for i, (_, _, tv, tm) in enumerate(edges) if tv == vv and tm == m_)
                es = (fe(v, mu), fe(v_mu, nu), fe(v_nu, mu), fe(v, nu))
                mask = 0
                for e in es:
                    if e in free_pos:
                        mask ^= (1 << free_pos[e])
                if mu == 0:
                    p_masks_t.append(mask)
                else:
                    p_masks_s.append(mask)
    assert len(p_masks_t) == 16 and len(p_masks_s) == 8

    n_st = 1 << 17
    par17 = np.zeros(n_st, dtype=np.int8)
    for x in range(1, n_st):
        par17[x] = par17[x >> 1] ^ (x & 1)
    states = np.arange(n_st, dtype=np.uint32)
    S_sl_t = np.zeros(n_st, dtype=np.int16)
    for m in p_masks_t: S_sl_t += (1 - 2 * par17[states & np.uint32(m)])
    S_sl_s = np.zeros(n_st, dtype=np.int16)
    for m in p_masks_s: S_sl_s += (1 - 2 * par17[states & np.uint32(m)])

    # Classify free edges & tree edges by whether dir == 0 (inter-slice coupling bt) or dir in {1,2} (coupling bs)!
    free_is_t = np.array([edges[ei][3] == 0 for ei in free_edges], dtype=bool)
    mask_t_bits = int(sum((1 << k) for k, is_t in enumerate(free_is_t) if is_t))
    mask_s_bits = ((1 << 17) - 1) ^ mask_t_bits
    nF_t = int(np.sum(free_is_t))
    nF_s = 17 - nF_t
    pop17 = np.zeros(n_st, dtype=np.int8)
    for x in range(1, n_st): pop17[x] = pop17[x >> 1] + (x & 1)
    pop_t = pop17[states & np.uint32(mask_t_bits)]
    pop_s = pop17[states & np.uint32(mask_s_bits)]

    bd_mask = np.zeros(n_st, dtype=np.uint8)
    for bit, ei in enumerate(free_edges):
        u, v = edges[ei][0], edges[ei][1]
        em = np.uint8((1 << u) ^ (1 << v))
        bd_mask[(states & np.uint32(1 << bit)) != 0] ^= em

    tree_info = [(edges[ei][0], edges[ei][1], edges[ei][3] == 0) for ei in tree_edges]
    h_states = np.arange(256, dtype=np.int32)
    h_spins = 1 - 2 * ((h_states[:, None] >> np.arange(8)[None, :]) & 1)

    def rotated_lambda_max(bt, bs, tol=1e-13):
        # Slice plaquettes: 16*bt + 8*bs; inter-slice plaquettes: 8*bt + 16*bs => total 24*bt + 24*bs!
        w_half = np.exp(0.5 * (bt * (S_sl_t.astype(np.float64) - 16.0) + bs * (S_sl_s.astype(np.float64) - 8.0)))
        tw = np.ones(256, dtype=np.float64)
        for (u, v, is_t) in tree_info:
            bb = bt if is_t else bs
            tw *= np.exp(bb * (h_spins[:, u] * h_spins[:, v] - 1.0))
        H_tab = fwht(tw)
        et = np.exp(-2.0 * bt); es = np.exp(-2.0 * bs)
        pct = (1.0 + et) ** np.arange(nF_t + 1); pst = (1.0 - et) ** np.arange(nF_t + 1)
        pcs = (1.0 + es) ** np.arange(nF_s + 1); pss = (1.0 - es) ** np.arange(nF_s + 1)
        K_hat = (128.0 / float(1 << 17)) * pct[nF_t - pop_t] * pst[pop_t] * pcs[nF_s - pop_s] * pss[pop_s] * H_tab[bd_mask]

        def apply_T(v):
            tmp = fwht((w_half * v).copy())
            tmp *= K_hat
            return w_half * fwht(tmp)

        v = w_half / np.linalg.norm(w_half)
        lam_ub = 1e99; lam_lb = 0.0
        for it in range(1, 70):
            Tv = apply_T(v)
            ratios = Tv / v
            lam_ub = float(np.max(ratios))
            lam_lb = float(np.min(ratios))
            v = Tv / np.linalg.norm(Tv)
            if (lam_ub - lam_lb) / lam_ub < tol:
                break
        log_ub = 24.0 * bt + 24.0 * bs + np.log(lam_ub)
        G_site = (log_ub - 32.0 * np.log(2.0) - 24.0 * np.log(np.cosh(bs)) - 24.0 * np.log(np.cosh(bt))) / 8.0
        return G_site, (np.log(lam_ub) - np.log(lam_lb))

    # Cross-check isotropic bt = bs = 0.25 against aniso_lambda_max!
    G_a, _ = aniso_lambda_max(0.25, 0.25, data)
    G_r, _ = rotated_lambda_max(0.25, 0.25)
    print("  Isotropic cross-check (bt=bs=0.25): G_std=%.12f G_rot=%.12f err=%.2e" % (G_a, G_r, abs(G_a - G_r)))
    assert abs(G_a - G_r) < 1e-12

    print("  %-6s %-6s %-6s | %-9s %-9s | %-9s %-9s | %-9s" % (
        "b_SU2", "u_s", "u_t", "theta_sUB", "theta_tUB", "u_s_eff", "u_t_eff", "C_s_UB"
    ))
    best_rot = (0.0, 0.0, 0.0, 0.0)
    for beta in [0.72, 0.80, 0.90, 1.00, 1.10, 1.20, 1.30, 1.40, 1.50]:
        us = float(iv(2, beta) / iv(1, beta))
        ut = us * us
        bs = float(np.arctanh(us))
        bt = float(np.arctanh(ut))
        g_lb = (1.0 / 8.0) * np.log(1.0 + us ** 6)

        best_sls = 1e9
        for hs in [0.01, 0.02, 0.03, 0.05, 0.07, 0.10, 0.14]:
            Gs, _ = rotated_lambda_max(bt, bs + hs)
            sl = (Gs - g_lb) / (3.0 * hs)
            if sl < best_sls: best_sls = sl
        best_slt = 1e9
        for ht in [0.02, 0.04, 0.07, 0.12, 0.18, 0.25]:
            Gt, _ = rotated_lambda_max(bt + ht, bs)
            sl = (Gt - g_lb) / (3.0 * ht)
            if sl < best_slt: best_slt = sl

        ths = (us / (1.0 - us * us)) * best_sls
        tht = (ut / (1.0 - ut * ut)) * best_slt
        us_eff = us * ((1.0 - ths) ** 5) * ((1.0 - tht) ** 4) if (ths < 1 and tht < 1) else 0.0
        ut_eff = ut * ((1.0 - ths) ** 4) * ((1.0 - tht) ** 5) if (ths < 1 and tht < 1) else 0.0
        if us_eff > best_rot[0]:
            best_rot = (us_eff, ut_eff, beta, us)
        print("  %.2f   %.4f %.4f | %.6f  %.6f  | %.6f  %.6f  | %.4f" % (
            beta, us, ut, ths, tht, us_eff, ut_eff, 1.0 / us_eff if us_eff > 1e-9 else 999.0
        ))
        guard()

    print("\n  >>> PEAK ROTATED ANISOTROPIC WB-15+WB-16: u_s_eff=%.6f (C_s_UB=%.4f), u_t_eff=%.6f at beta=%.2f <<<" % (
        best_rot[0], 1.0 / best_rot[0], best_rot[1], best_rot[2]
    ))
    print("\nElapsed: %.2fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
