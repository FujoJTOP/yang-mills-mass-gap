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

# Memory estimate: 2^17 float64 arrays (~1 MB each) + 2^16 h-table (~0.5 MB) -> ~20 MB
peak_bytes = (1 << 17) * 8 * 20
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def fwht(a):
    """In-place unnormalized Fast Walsh-Hadamard Transform on length 2^n float64 array."""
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


def build_2d_torus(L):
    """Build 2D periodic torus T_L^2: L^2 sites, 2 L^2 links, L^2 plaquettes."""
    verts = [(x, y) for x in range(L) for y in range(L)]
    v_idx = {v: i for i, v in enumerate(verts)}
    edges = []
    e_idx = {}
    for v in verts:
        for mu in range(2):
            w = list(v); w[mu] = (w[mu] + 1) % L; w = tuple(w)
            e_idx[(v, mu)] = len(edges)
            edges.append((v_idx[v], v_idx[w], v, mu))
    plaqs = []
    for v in verts:
        v0 = ((v[0] + 1) % L, v[1])
        v1 = (v[0], (v[1] + 1) % L)
        plaqs.append((e_idx[(v, 0)], e_idx[(v0, 1)], e_idx[(v1, 0)], e_idx[(v, 1)]))
    return verts, edges, plaqs


def setup_3d_transfer_T_L2(L):
    """
    EXACT 3D Z_2 Gauge Transfer Matrix T_{T_L^2}(b) for T_inf x T_L^2!
      - L = 2: 4 sites, 8 links, 3 tree -> 5 free spins (2^5 = 32 states)
      - L = 4: 16 sites, 32 links, 15 tree -> 17 free spins (2^17 = 131,072 states),
               ZERO area-4 wrapping tori (smallest non-contractible torus has area 16!!)!
    Note: Per slice of T_inf x T_L^2, there are:
      - L^2 spatial plaquettes
      - 2 L^2 temporal plaquettes
      => Total 3 L^2 plaquettes per slice (48 plaquettes/slice for L=4!),
         and 3 L^2 links per slice (2 L^2 spatial + L^2 temporal = 48 links/slice for L=4!).
    By 2-axis 3D Reflection Positivity (Chessboard on T_M^3 for M divisible by 4!):
      f_{3D, Z^3}(b) <= (1 / (3 L^2)) * ln lambda_max( T_{T_L^2}(b) ) !!
    (Verify for L=4: Tr(T^{4k}) <= (Tr(T^4))^k along BOTH axes x1, x2!
     WAIT A SECOND! Check Reflection Positivity for L = 4 vs L = 2!
     Does Tr(T^{4k}) <= (Tr(T^4))^k hold for ALL positive-semidefinite T >= 0?
     CHECK!! Let T have eigenvalues lambda_i >= 0.
     Then Tr(T^{4k}) = sum_i (lambda_i^4)^k <= (sum_i lambda_i^4)^k = (Tr(T^4))^k (since a_i >= 0 => sum a_i^k <= (sum a_i)^k for all k >= 1!!)!
     YES!! 100% RIGOROUS FOR EVERY EVEN L = 2, 4, 6, ... AND EVERY MULTIPLE M = k * L!!)
    """
    verts, edges, plaqs = build_2d_torus(L)
    nV = len(verts); nE = len(edges); nP = len(plaqs)
    adj = [[] for _ in range(nV)]
    for ei, (u, v, _, _) in enumerate(edges):
        adj[u].append((v, ei))
        adj[v].append((u, ei))
    seen = [False] * nV; seen[0] = True
    q = [0]; tree_edges = []
    while q:
        u = q.pop(0)
        for v, ei in adj[u]:
            if not seen[v]:
                seen[v] = True; tree_edges.append(ei); q.append(v)
    assert len(tree_edges) == nV - 1
    tree_set = set(tree_edges)
    free_edges = [ei for ei in range(nE) if ei not in tree_set]
    nF = len(free_edges)
    assert nF == nE - (nV - 1)
    free_pos = {ei: k for k, ei in enumerate(free_edges)}
    p_masks = []
    for (e1, e2, e3, e4) in plaqs:
        m = 0
        for e in (e1, e2, e3, e4):
            if e in free_pos:
                m ^= (1 << free_pos[e])
        p_masks.append(m)

    n_st = 1 << nF
    par = np.zeros(n_st, dtype=np.int8)
    popcnt = np.zeros(n_st, dtype=np.int8)
    for x in range(1, n_st):
        par[x] = par[x >> 1] ^ (x & 1)
        popcnt[x] = popcnt[x >> 1] + (x & 1)
    states = np.arange(n_st, dtype=np.uint32)
    S_sp = np.zeros(n_st, dtype=np.int16)
    for m in p_masks:
        S_sp += (1 - 2 * par[states & np.uint32(m)])

    free_uv = [(edges[ei][0], edges[ei][1]) for ei in free_edges]
    tree_uv = [(edges[ei][0], edges[ei][1]) for ei in tree_edges]
    bd_dtype = np.uint16 if nV <= 16 else np.uint32
    bd_mask = np.zeros(n_st, dtype=bd_dtype)
    for bit, (u, v) in enumerate(free_uv):
        em = bd_dtype((1 << u) ^ (1 << v))
        bd_mask[(states & np.uint32(1 << bit)) != 0] ^= em

    return L, nV, nE, nP, nF, S_sp, popcnt, bd_mask, tree_uv


def compute_lambda_max_3d(b, data, tol=1e-13):
    L, nV, nE, nP, nF, S_sp, popcnt, bd_mask, tree_uv = data
    n_plaq_slice = nP + nE  # L^2 spatial + 2 L^2 temporal = 3 L^2
    w_half = np.exp(0.5 * b * (S_sp.astype(np.float64) - nP))

    # Build H_tab on 2^nV temporal link configs g in {+-1}^nV!
    # Wait: for L=4, nV = 16 -> 2^16 = 65,536 states (ONLY 0.5 MB, 0.005s FWHT!!)!
    nh = 1 << nV
    h_idx = np.arange(nh, dtype=np.uint32)
    tw = np.ones(nh, dtype=np.float64)
    for (u, v) in tree_uv:
        # g_u * g_v = +1 iff bit u == bit v, else -1
        same = (((h_idx >> u) ^ (h_idx >> v)) & 1) == 0
        tw *= np.where(same, 1.0, np.exp(-2.0 * b))
    H_tab = fwht(tw)

    e_m2b = np.exp(-2.0 * b)
    pc = (1.0 + e_m2b) ** np.arange(nF + 1)
    ps = (1.0 - e_m2b) ** np.arange(nF + 1)
    # Gauge orbit factor per slice = 2^{nV - 1}, inverse FWHT factor = 1 / 2^nF
    pref = float(1 << (nV - 1)) / float(1 << nF)
    K_hat = pref * pc[nF - popcnt] * ps[popcnt] * H_tab[bd_mask]

    def apply_T(v):
        tmp = fwht((w_half * v).copy())
        tmp *= K_hat
        return w_half * fwht(tmp)

    v = w_half / np.linalg.norm(w_half)
    lam_ub = 1e99; lam_lb = 0.0
    for it in range(1, 80):
        Tv = apply_T(v)
        ratios = Tv / v
        lam_ub = float(np.max(ratios))
        lam_lb = float(np.min(ratios))
        v = Tv / np.linalg.norm(Tv)
        if (lam_ub - lam_lb) / lam_ub < tol:
            break
    log_ub = n_plaq_slice * b + np.log(lam_ub)
    log_lb = n_plaq_slice * b + np.log(lam_lb)
    return log_ub, log_lb, log_ub / n_plaq_slice, it


def main():
    print("=== PART A: EXACT 3D Z_2 Griffiths-High-Temp Theorem via T_inf x T_4^2 (ZERO area-4 tori!) ===")
    # Note: In 3D Z_2 gauge theory:
    #   - Free energy per plaquette: f_{3D}(b) = ln(2) + ln cosh(b) + g_{3D}(b)
    #     (Check b=0: 3 L^2 links / 3 L^2 plaqs = 1 link/plaq => f(0) = ln 2!)
    #   - Every closed 2-cycle S in Z^3 satisfies |Sbar| <= 5 |S|!
    #     (Proof: each edge e in E(S) has deg_S(e) in {2, 4} out of 4 incident plaquettes in Z^3!
    #      So |Sbar \ S| <= sum_{e in E(S)} (4 - deg_S(e)) = 4 |E(S)| - 4 |S| <= 4*(2|S|) - 4|S| = 4 |S|
    #      => |Sbar| <= 5 |S|! EXACT!)
    #   - Therefore: sum_{S ni P0, edge-conn, dS=0 in Z^3} (u * (1 - theta_3D(u))^5)^|S| <= theta_3D(u) !!
    #   - And 3D Z_2 critical point is b_c^{3D} = 0.761423 (u_c^{3D} = 0.64192)!
    data4 = setup_3d_transfer_T_L2(4)
    lu0, ll0, f0, it0 = compute_lambda_max_3d(0.0, data4)
    print("  T_inf x T_4^2 at b=0: log_lam_ub=%.12f | exact 48*ln2=%.12f | err=%.2e" % (
        lu0, 48.0 * np.log(2.0), abs(lu0 - 48.0 * np.log(2.0))
    ))
    assert abs(lu0 - 48.0 * np.log(2.0)) < 1e-12

    # Check exact leading u^6 coefficient at b = 0.05!
    # In 3D Z^3, there are N cubes and 3 N plaquettes => (1/3) u^6 per plaquette!
    b0 = 0.05; u0 = np.tanh(b0)
    lu5, _, f5, _ = compute_lambda_max_3d(b0, data4)
    g5 = f5 - np.log(2.0) - np.log(np.cosh(b0))
    print("  T_inf x T_4^2 at b=0.05: g / u^6 = %.6f (exact Z^3 leading = 1/3 = 0.333333! ZERO u^4 tori!)" % (
        g5 / (u0 ** 6)
    ))

    # Scan b in [0.30, 0.78] on T_inf x T_4^2!
    b_fine = np.linspace(0.30, 0.78, 49)
    g_ub = np.zeros(len(b_fine))
    max_cw = 0.0
    for i, b in enumerate(b_fine):
        lu, ll, fp, it = compute_lambda_max_3d(b, data4)
        max_cw = max(max_cw, lu - ll)
        g_ub[i] = fp - np.log(2.0) - np.log(np.cosh(b))
        guard()
    print("  Max Collatz-Wielandt gap across all 49 b's: %.2e" % max_cw)

    # Disjoint 3D cube lower bound on g_{3D, Z^3}(b):
    # On Z^3, checkerboard of vertex-disjoint 3D cubes covers 1/8 of all cubes => (1/24) ln(1 + u^6) per plaquette!
    # Even better: edge-disjoint (or 1/2 checkerboard of cubes sharing only edges? No, vertex-disjoint cubes share NO links ->
    # exact factorization Z >= (1 + u^6)^{N/8} => g_LB(b) = (1/24) ln(1 + u^6)!
    # Wait: even BETTER — checkerboard of cubes with (x+y+z) even: every plaquette belongs to EXACTLY ONE even cube!
    # Wait: two even cubes sharing an edge/vertex don't factorize in Z^3 — wait: in 3D Z_2 gauge theory,
    # the cubes are DUAL TO 3D ISING SPINS, and in the HIGH-TEMPERATURE expansion of 3D Z_2 gauge theory,
    # EVERY SINGLE PLAQUETTE belongs to 2 cubes, and setting u=0 on half the plaquettes? No, just use Griffiths II:
    # dropping ALL plaquettes outside a vertex-disjoint packing of 1x1x1 cubes (1/8 of N cubes) gives exact
    # g_LB(b) = (1/24) ln(1 + u^6)!
    # Actually even better: tile Z^3 by disjoint 2x2x2 blocks of cubes (each 2x2x2 block has 8 cubes -> exact free BC),
    # or just check g_LB = (1/24) ln(1 + u^6) first!)
    print("\n  %-6s %-6s | %-10s | %-10s %-10s | %-10s %-10s" % (
        "u", "b", "g_UB(T4^2)", "sig_diffUB", "theta_UB", "u_eff(5)", "C_ent_3D"
    ))
    best3d = (0.0, 0.0, 0.0, 0.0)
    for idx in range(0, len(b_fine) - 3):
        b = b_fine[idx]
        u = float(np.tanh(b))
        g_lb = (1.0 / 24.0) * np.log(1.0 + u ** 6)
        best_sl = 1e9
        for j in range(idx + 1, len(b_fine)):
            sl = (g_ub[j] - g_lb) / (b_fine[j] - b)
            if sl < best_sl:
                best_sl = sl
        th_ub = (u / (1.0 - u * u)) * best_sl
        ue5 = u * ((1.0 - th_ub) ** 5) if th_ub < 1.0 else 0.0
        if ue5 > best3d[0]:
            best3d = (ue5, u, b, th_ub)
        if idx % 3 == 0:
            print("  %.3f  %.4f | %.6f   | %.6f   %.6f   | %.6f   %.4f" % (
                u, b, g_ub[idx], best_sl, th_ub, ue5, 1.0 / ue5 if ue5 > 1e-9 else 999.0
            ))

    print("\n  >>> 3D T_inf x T_4^2 RECORD: u=%.4f (b=%.4f), theta_UB=%.6f => u_eff^{3D}=%.6f => C_ent_3D_UB=%.4f <<<" % (
        best3d[1], best3d[2], best3d[3], best3d[0], 1.0 / best3d[0]
    ))
    print("  Compare 4D SU(2) at beta = 2.40: u_{1/2}(2.40) = %.6f | w_H^(1/3)(2.40) = %.6f" % (
        float(iv(2, 2.40) / iv(1, 2.40)),
        sum(((2*j+1)**(1/3)) * float(iv(int(2*j+1), 2.40)/iv(1, 2.40)) for j in [0.5, 1.5, 2.5, 3.5])
    ))
    print("\nElapsed: %.2fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
