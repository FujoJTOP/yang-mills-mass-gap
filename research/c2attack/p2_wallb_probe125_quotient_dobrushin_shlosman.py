import os, time
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np
from scipy.optimize import linprog

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

# Memory estimate: small dense matrices (<= 2000 x 2000 -> ~32 MB)
peak_bytes = 2000 * 2000 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def build_box_with_boundary(V_edges):
    """
    Given a set V_edges of undirected edges ((x, mu) with x in Z^4, mu in 0..3):
    Find:
      - ALL plaquettes in Z^4 containing at least one edge of V_edges
      - ALL boundary edges dV (edges NOT in V_edges that share a plaquette with at least one edge of V_edges)
      - ALL interior vertices V_int (vertices whose ALL 8 incident edges lie in V_edges!)
      - Exact Free Maxwell blocks H_{V, V} and H_{V, dV}, plus gauge-orbit matrix G_{V, V_int}!
    """
    V_set = set(V_edges)
    V_list = sorted(V_set)
    v_idx = {e: i for i, e in enumerate(V_list)}

    def plaq_edges(b, a, c):
        # a < c: +(b,a), +(b+ea, c), -(b+ec, a), -(b, c)
        ba = list(b); ba[a] += 1; ba = tuple(ba)
        bc = list(b); bc[c] += 1; bc = tuple(bc)
        return [((b, a), +1), ((ba, c), +1), ((bc, a), -1), ((b, c), -1)]

    def incident_plaqs_of_edge(e):
        x, mu = e
        out = []
        for nu in range(4):
            if nu == mu:
                continue
            a, c = (mu, nu) if mu < nu else (nu, mu)
            out.append((x, a, c))
            xm = list(x); xm[nu] -= 1
            out.append((tuple(xm), a, c))
        return out

    plaqs = set()
    for e in V_list:
        for p in incident_plaqs_of_edge(e):
            plaqs.add(p)

    dV_set = set()
    for p in plaqs:
        for (e, _) in plaq_edges(*p):
            if e not in V_set:
                dV_set.add(e)
    dV_list = sorted(dV_set)
    dv_idx = {e: i for i, e in enumerate(dV_list)}

    # Find all vertices touched by V_edges, and identify strictly interior vertices
    verts = set()
    for (x, mu) in V_list:
        verts.add(x)
        y = list(x); y[mu] += 1
        verts.add(tuple(y))
    V_int = []
    for v in sorted(verts):
        inc = []
        for mu in range(4):
            inc.append((v, mu))
            vm = list(v); vm[mu] -= 1
            inc.append((tuple(vm), mu))
        if all(e in V_set for e in inc):
            V_int.append(v)

    nV = len(V_list)
    ndV = len(dV_list)
    H_VV = np.zeros((nV, nV), dtype=np.float64)
    H_VdV = np.zeros((nV, ndV), dtype=np.float64)
    for p in plaqs:
        pes = plaq_edges(*p)
        for (e1, s1) in pes:
            if e1 not in v_idx:
                continue
            i1 = v_idx[e1]
            for (e2, s2) in pes:
                if e2 in v_idx:
                    H_VV[i1, v_idx[e2]] += s1 * s2
                else:
                    H_VdV[i1, dv_idx[e2]] += s1 * s2

    # Gauge matrix G (nV x n_int): column k = d(delta_{v_k}) on V_edges
    # For edge (x, mu): +1 if x == v_k, -1 if x + e_mu == v_k
    G = np.zeros((nV, len(V_int)), dtype=np.float64)
    for k, v in enumerate(V_int):
        for mu in range(4):
            ef = (v, mu)
            if ef in v_idx:
                G[v_idx[ef], k] += 1.0
            vm = list(v); vm[mu] -= 1
            eb = (tuple(vm), mu)
            if eb in v_idx:
                G[v_idx[eb], k] -= 1.0

    # Verify H_VV @ G == 0!
    if len(V_int) > 0:
        err_g = np.max(np.abs(H_VV @ G))
        assert err_g < 1e-12, f"Gauge invariance failed: {err_g}"

    return V_list, dV_list, V_int, H_VV, H_VdV, G


def fm_quotient_ds_constant(V_edges, name):
    """
    PART A: Exact 4D Free Maxwell Quotient Dobrushin-Shlosman constant!
    For each boundary link e' in dV, perturbing A_{e'} by +1 shifts the conditional mean
    of A_V by:
      delta_A(e') = - H_{V,V}^+ H_{V, dV}[:, e']   (defined modulo Ran(G)!)
    And the exact quotient L1 norm is:
      ||delta_A(e')||_{quot, L1} = min_{g in R^{|V_int|}} || delta_A(e') + G g ||_1 !!
    (Solved EXACTLY by LP, or for 1 interior vertex by exact median!)
    Also compute L2 norm (for comparison) and check whether alpha_DS = (1/|V|) sum_{e' in dV} ||delta_A(e')||_{quot, L1}
    approaches 1 on 4D Free Maxwell!
    """
    V_list, dV_list, V_int, H_VV, H_VdV, G = build_box_with_boundary(V_edges)
    nV, ndV, nInt = len(V_list), len(dV_list), len(V_int)
    vals, vecs = np.linalg.eigh(H_VV)
    n_zero = int(np.sum(vals < 1e-10))
    assert n_zero == nInt, f"Expected {nInt} gauge zero modes in H_VV, got {n_zero}!"
    keep = vals > 1e-10
    H_pinv = (vecs[:, keep] / vals[keep]) @ vecs[:, keep].T
    R = -H_pinv @ H_VdV  # (nV, ndV): column j = shift of A_V per unit shift of A_{dV[j]}

    # Compute exact quotient L1 norm of each column of R
    l1_raw_sum = float(np.sum(np.abs(R)))
    if nInt == 0:
        l1_quot_sum = l1_raw_sum
    elif nInt == 1:
        # Exact median minimization: min_c sum |r_i + c * g_i| where g_i in {+1, -1} (and 0)
        g = G[:, 0]
        nz = np.abs(g) > 0.5
        s = 0.0
        for j in range(ndV):
            r = R[:, j]
            # minimize sum_{i in nz} |r_i * g_i + c| => c = -median(r_i * g_i)
            c = -float(np.median(r[nz] * g[nz]))
            s += float(np.sum(np.abs(r + c * g)))
        l1_quot_sum = s
    else:
        # Use LP for each column (fast for small boxes; for larger boxes sample or group by symmetry!)
        # Actually, we can solve min_{g, t} sum t_i s.t. -t_i <= r_i + (G g)_i <= t_i
        # For nV <= 150 and ndV <= 300, LP takes ~0.5ms per column -> 0.15s total!
        # Wait: let's deduplicate identical column norms up to sign/permutation or just run LP on all if ndV <= 200!
        s = 0.0
        # Build reusable LP constraint matrices: variables = [g (nInt), t (nV)]
        # G g - t <= -r  and  -G g - t <= r
        c_obj = np.concatenate([np.zeros(nInt), np.ones(nV)])
        A_ub = np.vstack([
            np.hstack([G, -np.eye(nV)]),
            np.hstack([-G, -np.eye(nV)])
        ])
        bounds = [(None, None)] * nInt + [(0.0, None)] * nV
        for j in range(ndV):
            r = R[:, j]
            b_ub = np.concatenate([-r, r])
            res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
            assert res.success
            s += float(res.fun)
            if j % 50 == 49:
                guard()
        l1_quot_sum = s

    # Also compute exact L2-Hilbert-Schmidt / spectral norm of R (since L2 is gauge-fixed by H_pinv automatically!)
    # Wait: on 4D Free Maxwell, what is the exact spectral radius of the block-Jacobi operator
    # on a NON-OVERLAPPING partition or OVERLAPPING translates?
    # Note: for L1 path-coupling, alpha_DS = l1_quot_sum / nV!
    alpha_raw = l1_raw_sum / nV
    alpha_quot = l1_quot_sum / nV
    # Also compute max row L1 sum (single-link Dobrushin condition: max_{e in V} sum_{e' in dV} |R[e, e']|):
    max_row = float(np.max(np.sum(np.abs(R), axis=1)))
    min_row = float(np.min(np.sum(np.abs(R), axis=1)))
    print("  %-22s: |V|=%3d |dV|=%3d |Int|=%2d | alpha_raw=%.4f | alpha_quot=%.4f | row_L1=[%.3f, %.3f]" % (
        name, nV, ndV, nInt, alpha_raw, alpha_quot, min_row, max_row
    ))
    return alpha_quot


def z2_vertex_star_quotient_ds():
    """
    PART B: Exact 4D Z_2 Quotient Dobrushin-Shlosman on V = S_v (single vertex star, 8 links, 1 interior vertex)!
    Compute the EXACT optimal-transport (Wasserstein-1 in Hamming-quotient metric!) distance W_1^{quot}
    between mu_{S_v}(. | U_{dV}) and mu_{S_v}(. | U'_{dV}) when ONE boundary link e' in dV is flipped!
    Count:
      |V| = 8 links (after gauge flip at v: 2^7 = 128 quotient states = cosets {x, -x} of {+-1}^8!).
      |dV| = 48 boundary links (each flips EXACTLY ONE of the 24 plaquettes at v!).
      Wait: in Z_2 on S_v, flipping one boundary link e' ONLY flips the sign of ONE plaquette
      s_i * s_j -> - s_i * s_j (changing the action by -2 b s_i s_j)!
      So by symmetry across all 48 boundary links (Wait: 24 plaquettes, each has 2 boundary links -> 48 boundary links!):
      For ANY external sign configuration eps in {+1, -1}^24 on the 24 plaquettes at v:
        alpha_DS(S_v; b, eps) = (1/8) * sum_{p=1}^{24} 2 * W_1^{quot}(mu(eps), mu(eps^(p)))
                              = (1/4) * sum_{p=1}^{24} W_1^{quot}(mu(eps), mu(eps^(p))) !!
      Wait: CHECK THE QUOTIENT HAMMING DISTANCE ON {+-1}^8 / {+-1}:
        d_quot([x], [y]) = min( Hamming(x, y), 8 - Hamming(x, y) ) in {0, 1, 2, 3, 4}!!
      AND CHECK THE EXACT W_1^{quot} DISTANCE FOR FLIPPING ONE PLAQUETTE (s_0 * s_1):
        Wait: since mu(eps) and mu(eps^(p)) only differ by exp(+- b s_0 s_1), let's check BOTH:
        (1) Exact optimal-transport W_1^{quot} via LP (or exact 1-step greedy / exact duality!),
        (2) Trivial TV upper bound: W_1^{quot} <= 4 * TV (too loose!), vs exact 1-link flip coupling (W_1 <= 1 * P(flip))!
        WAIT A SECOND!!
        Can you couple mu(eps) and mu(eps^(p)) by ONLY flipping links in {0, 1}?!
        NO, because flipping s_0 changes 5 other plaquettes too!
        So let's solve the **EXACT** Kantorovich dual LP on the 128-state quotient graph (diameter 4, 128 nodes, 8*128/2 = 512 edges!!):
          W_1^{quot}(p, q) = max_{f : |f(u)-f(v)| <= 1 on graph edges} sum_u f(u) (p(u) - q(u)) !!
        WAIT A SECOND!!
        A 128-VARIABLE, 1024-CONSTRAINT LP SOLVES THE **EXACT** QUOTIENT WASSERSTEIN-1 DISTANCE IN 2 MILLISECONDS!!
    """
    print("\n=== PART B: Exact 4D Z_2 Quotient Dobrushin-Shlosman on Single Vertex Star V = S_v (8 links, 128 quotient states) ===")
    # 8 links at v: 0=(+0), 1=(-0), 2=(+1), 3=(-1), 4=(+2), 5=(-2), 6=(+3), 7=(-3)
    # 24 plaquettes at v: all pairs (i, j) with i < j and (i // 2) != (j // 2)!
    plaq24 = [(i, j) for i in range(8) for j in range(i + 1, 8) if (i // 2) != (j // 2)]
    assert len(plaq24) == 24

    # Quotient states: fix bit 7 = 0 (spin_7 = +1), so bits 0..6 range in 0..127!
    st = np.arange(128, dtype=np.int32)
    sp = np.ones((128, 8), dtype=np.int8)
    for bit in range(7):
        sp[:, bit] = 1 - 2 * ((st >> bit) & 1)

    # Precompute plaquette products P_val[128, 24] in {+1, -1}
    P_val = np.zeros((128, 24), dtype=np.int8)
    for k, (i, j) in enumerate(plaq24):
        P_val[:, k] = sp[:, i] * sp[:, j]

    # Build graph edges of quotient 7-cube: from state s, flipping bit b in 0..6 goes to s ^ (1<<b);
    # flipping bit 7 goes to (~s) & 127 (since flipping bit 7 then gauge-flipping all 8 bits flips bits 0..6!!)!
    # Check: d_quot([x], [y]) == shortest path distance on this 8-regular 128-vertex graph (folded 8-cube)!
    edges_g = []
    for s in range(128):
        for bit in range(7):
            t = s ^ (1 << bit)
            if s < t:
                edges_g.append((s, t))
        t7 = s ^ 127
        if s < t7:
            edges_g.append((s, t7))
    # Number of edges = 128 * 8 / 2 = 512!
    assert len(edges_g) == 512

    # Build Kantorovich dual LP constraints: f[u] - f[v] <= 1 and f[v] - f[u] <= 1, f[0] = 0
    nE_g = len(edges_g)
    from scipy.sparse import lil_matrix
    A = lil_matrix((2 * nE_g, 128), dtype=np.float64)
    for idx, (u, v) in enumerate(edges_g):
        A[2 * idx, u] = 1.0; A[2 * idx, v] = -1.0
        A[2 * idx + 1, v] = 1.0; A[2 * idx + 1, u] = -1.0
    A_csc = A.tocsc()
    b_ub = np.ones(2 * nE_g, dtype=np.float64)
    bounds = [(0.0, 0.0)] + [(None, None)] * 127

    def w1_quot(p, q):
        # max f . (p - q) = - min f . (q - p)
        res = linprog(q - p, A_ub=A_csc, b_ub=b_ub, bounds=bounds, method="highs")
        assert res.success
        return float(-res.fun)

    def ds_star_eval(b, eps24, all_plaqs=False):
        E = P_val @ eps24  # (128,)
        p = np.exp(b * (E - np.max(E)))
        p /= np.sum(p)
        # If all_plaqs=False (symmetric eps), only need plaq 0 times 24!
        if not all_plaqs:
            E1 = E - 2.0 * eps24[0] * P_val[:, 0]
            q = np.exp(b * (E1 - np.max(E1)))
            q /= np.sum(q)
            w1 = w1_quot(p, q)
            return 6.0 * w1, w1  # (1/4) * 24 * w1 = 6 * w1!
        else:
            tot = 0.0
            for k in range(24):
                Ek = E - 2.0 * eps24[k] * P_val[:, k]
                q = np.exp(b * (Ek - np.max(Ek)))
                q /= np.sum(q)
                tot += w1_quot(p, q)
            return 0.25 * tot, tot / 24.0

    rng = np.random.default_rng(7)
    print("  %-6s %-6s | %-12s %-12s %-12s %-12s" % (
        "b", "u=th", "a_DS(align)", "a_DS(anti)", "a_DS(max20)", "W1_avg(align)"
    ))
    for b in [0.05, 0.10, 0.15, 0.18, 0.20, 0.25, 0.30, 0.35]:
        u = float(np.tanh(b))
        a_al, w_al = ds_star_eval(b, np.ones(24), all_plaqs=False)
        a_af, _ = ds_star_eval(b, -np.ones(24), all_plaqs=False)
        a_max = max(a_al, a_af)
        # Test 20 random +-1 boundary sign patterns (and also 0-boundary!)
        for _ in range(20):
            eps = rng.choice([-1.0, 1.0], size=24)
            a_r, _ = ds_star_eval(b, eps, all_plaqs=True)
            if a_r > a_max:
                a_max = a_r
        print("  %.3f  %.4f | %.6f     %.6f     %.6f     %.6f" % (b, u, a_al, a_af, a_max, w_al))
        guard()


def main():
    print("=== PART A: 4D Free Maxwell Exact Quotient Dobrushin-Shlosman Constant alpha_DS(V) ===")
    # 1. Single link
    fm_quotient_ds_constant([((0, 0, 0, 0), 0)], "1-link {e_0}")
    # 2. Single plaquette (4 links)
    p0_e = [((0,0,0,0), 0), ((1,0,0,0), 1), ((0,1,0,0), 0), ((0,0,0,0), 1)]
    fm_quotient_ds_constant(p0_e, "1-plaq P_0")
    # 3. Single vertex star S_0 (8 links, 1 interior vertex!)
    s0_e = [((0,0,0,0), mu) for mu in range(4)] + [(tuple(-1 if i==mu else 0 for i in range(4)), mu) for mu in range(4)]
    fm_quotient_ds_constant(s0_e, "1-vertex star S_0")
    # 4. 2-vertex bond star S_0 U S_{e_0} (15 links, 2 interior vertices!)
    s1_e = [((1,0,0,0), mu) for mu in range(4)] + [(tuple((1 if i==0 else 0) - (1 if i==mu else 0) for i in range(4)), mu) for mu in range(4)]
    fm_quotient_ds_constant(list(set(s0_e) | set(s1_e)), "2-vertex star")
    # 5. 4-vertex plaquette star B_{star(P_0)} (28 links, 4 interior vertices!)
    p0_verts = [(0,0,0,0), (1,0,0,0), (1,1,0,0), (0,1,0,0)]
    st_p0 = set()
    for v in p0_verts:
        for mu in range(4):
            st_p0.add((v, mu))
            vm = list(v); vm[mu] -= 1
            st_p0.add((tuple(vm), mu))
    fm_quotient_ds_constant(list(st_p0), "4-vert star(P_0)")
    # 6. 8-vertex cube star B_{star(C_3)} (52 links, 8 interior vertices!)
    c3_verts = [(x0,x1,x2,0) for x0 in (0,1) for x1 in (0,1) for x2 in (0,1)]
    st_c3 = set()
    for v in c3_verts:
        for mu in range(4):
            st_c3.add((v, mu))
            vm = list(v); vm[mu] -= 1
            st_c3.add((tuple(vm), mu))
    fm_quotient_ds_constant(list(st_c3), "8-vert star(C_3)")
    # 7. 16-vertex hypercube star B_{star(Q_1)} (96 links, 16 interior vertices!)
    q1_verts = [(x0,x1,x2,x3) for x0 in (0,1) for x1 in (0,1) for x2 in (0,1) for x3 in (0,1)]
    st_q1 = set()
    for v in q1_verts:
        for mu in range(4):
            st_q1.add((v, mu))
            vm = list(v); vm[mu] -= 1
            st_q1.add((tuple(vm), mu))
    fm_quotient_ds_constant(list(st_q1), "16-vert star(Q_1)")
    guard()

    z2_vertex_star_quotient_ds()
    print("\nElapsed: %.2fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
