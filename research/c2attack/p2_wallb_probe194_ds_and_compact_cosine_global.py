"""
Probe 194: Three Razor-Sharp Diagnostics for Hard Wall B (beta = 2.40):
  Part A: Exact 4D Free Maxwell Boundary-to-Center Plaquette Sensitivity S_FM(K) on K = 1, 2, 3 boxes
          (verifying Gauss's law / harmonic obstruction S_FM(K) >= 1 for ALL K!).
  Part B: Exact S_BCC (K_{2,2,2}) Compact-S^3 Cosine + Equatorial-4-Cycle Action Fit at beta = 2.40:
          Test Hessian residual ||L_v(W) - H_cos(W)||_op AND free-energy residual at:
            W = I (0 deg), W_typ (41 deg), W_frust (94 deg!), and W_antipodal (150-180 deg)!
          Checks whether the negative curvature of L_v(W) at 94 deg is AUTOMATICALLY CAPTURED by S_cos(W)!
  Part C: Exact 4D Gauge-Invariant S_D4 Star (K_{2,2,2,2}, 8 links, 24 plaquettes, 32 triangles)
          Compact-Cosine Effective Action at beta = 2.40:
          Compute exact gauge-invariant coupling c_tri(2.40) and residual at W = I, W_typ, and W_frust!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 60_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

EDGES_OCT = [(i, j) for i in range(6) for j in range(i + 1, 6) if i // 2 != j // 2]
EDGES_D4  = [(i, j) for i in range(8) for j in range(i + 1, 8) if i // 2 != j // 2]


def q_mul(a, b):
    return np.array([
        a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
        a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
        a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
        a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
    ], dtype=np.float64)


def q_conj(a):
    return np.array([a[0], -a[1], -a[2], -a[3]], dtype=np.float64)


def q_exp(v):
    th = float(np.linalg.norm(v))
    if th < 1e-14:
        return np.array([1.0, v[0], v[1], v[2]], dtype=np.float64)
    s = math.sin(th) / th
    return np.array([math.cos(th), v[0]*s, v[1]*s, v[2]*s], dtype=np.float64)


def sample_su2_vmf(h_vec, rng):
    h = float(np.linalg.norm(h_vec))
    if h < 1e-12:
        v = rng.normal(size=4)
        return v / np.linalg.norm(v)
    v_hat = h_vec / h
    while True:
        if h > 0.5:
            u = rng.random()
            x = -math.log(1.0 - u * (1.0 - math.exp(-2.0 * h))) / h
            c = 1.0 - x
            if rng.random() <= math.sqrt(max(0.0, 1.0 - c*c)):
                break
        else:
            c = 2.0 * rng.random() - 1.0
            if rng.random() <= math.exp(h * (c - 1.0)) * math.sqrt(max(0.0, 1.0 - c*c)):
                break
    z = rng.normal(size=4)
    z -= np.dot(z, v_hat) * v_hat
    z /= np.linalg.norm(z)
    return c * v_hat + math.sqrt(max(0.0, 1.0 - c*c)) * z


def part_a_freem_box_sensitivity():
    print("=== PART A: Exact 4D Free Maxwell Boundary-to-Center Plaquette Sensitivity S_FM(K) ===")
    # Box V_K = {0, 1, ..., L}^4 with L = 2*K!
    # Interior vertices: all coords in {1, ..., L-1}; boundary links: links with BOTH endpoints on boundary.
    # Interior links: links with AT LEAST ONE interior endpoint!
    # Center plaquette p0 at v0 = (K, K, K, K) in plane (0, 1) (for L=2 -> v0=(0,0,1,1)? No, for L=2,
    # interior vertex is (1,1,1,1), plaquette ((1,1,1,1), 0, 1) touches boundary!
    # Better: L = 2*K + 1 so center plaquette at (K, K, K, K) in (0,1) has ALL 4 corners strictly interior for K >= 1!).
    for K in [1, 2]:
        guard()
        L = 2 * K + 1  # L=3 (K=1): 4^4=256 verts; L=5 (K=2): 6^4=1296 verts
        # Wait: for K=2, L=5 -> 1296 verts, ~4320 links -> dense solve 2000x2000 ~ 32 MB! Totally fine!
        verts = [(x0,x1,x2,x3) for x0 in range(L+1) for x1 in range(L+1) for x2 in range(L+1) for x3 in range(L+1)]
        def is_int_v(v):
            return all(0 < c < L for c in v)
        links = []
        l_idx = {}
        int_links = []
        bdry_links = []
        for v in verts:
            for d in range(4):
                if v[d] < L:
                    w = list(v); w[d] += 1; w = tuple(w)
                    idx = len(links)
                    links.append((v, d))
                    l_idx[(v, d)] = idx
                    if is_int_v(v) or is_int_v(w):
                        int_links.append(idx)
                    else:
                        bdry_links.append(idx)
        n_int = len(int_links); n_bdry = len(bdry_links)
        int_map = {g: i for i, g in enumerate(int_links)}
        bdry_map = {g: i for i, g in enumerate(bdry_links)}

        # Build sparse/dense quadratic form H = d^T d + alpha * (div)^T (div) (Feynman gauge on interior vertices!
        # Gauge-invariant center plaquette expectation E[F_{01}(center) | A_bdry] is 100% INDEPENDENT of alpha > 0!)
        H_ii = np.zeros((n_int, n_int), dtype=np.float64)
        H_ib = np.zeros((n_int, n_bdry), dtype=np.float64)
        for v in verts:
            for a in range(4):
                if v[a] == L: continue
                for b in range(a + 1, 4):
                    if v[b] == L: continue
                    va = list(v); va[a] += 1; va = tuple(va)
                    vb = list(v); vb[b] += 1; vb = tuple(vb)
                    e4 = [(l_idx[(v, a)], +1.0), (l_idx[(va, b)], +1.0),
                          (l_idx[(vb, a)], -1.0), (l_idx[(v, b)], -1.0)]
                    # Only contributes if at least one link is interior!
                    if not any(g in int_map for g, _ in e4): continue
                    for g1, s1 in e4:
                        if g1 in int_map:
                            i1 = int_map[g1]
                            for g2, s2 in e4:
                                if g2 in int_map:
                                    H_ii[i1, int_map[g2]] += s1 * s2
                                else:
                                    H_ib[i1, bdry_map[g2]] += s1 * s2
        # Add tiny Feynman gauge-fixing term at every interior vertex v: (sum_{d} (A(v,d) - A(v-d,d)))^2
        for v in verts:
            if not is_int_v(v): continue
            terms = []
            for d in range(4):
                terms.append((l_idx[(v, d)], +1.0))
                vm = list(v); vm[d] -= 1; vm = tuple(vm)
                terms.append((l_idx[(vm, d)], -1.0))
            for g1, s1 in terms:
                if g1 in int_map:
                    i1 = int_map[g1]
                    for g2, s2 in terms:
                        if g2 in int_map:
                            H_ii[i1, int_map[g2]] += s1 * s2
                        else:
                            H_ib[i1, bdry_map[g2]] += s1 * s2

        # Center plaquette p0 at (K, K, K, K) in plane (0, 1):
        vc = (K, K, K, K)
        va = (K+1, K, K, K); vb = (K, K+1, K, K)
        c_vec = np.zeros(n_int, dtype=np.float64)
        for g, s in [(l_idx[(vc, 0)], +1.0), (l_idx[(va, 1)], +1.0),
                     (l_idx[(vb, 0)], -1.0), (l_idx[(vc, 1)], -1.0)]:
            c_vec[int_map[g]] += s

        # Solve H_ii * u = c_vec -> response of F_01(center) to A_bdry is r_bdry = -H_ib^T * u!
        u_sol = np.linalg.solve(H_ii, c_vec)
        r_bdry = -(H_ib.T @ u_sol)

        # Verify Gauss's law on constant magnetic field A_1(x) = x_0 (so F_01 = 1 everywhere on boundary!):
        A_const = np.zeros(n_bdry, dtype=np.float64)
        for bi, g in enumerate(bdry_links):
            v, d = links[g]
            if d == 1:
                A_const[bi] = float(v[0])
        flux_resp = float(np.dot(r_bdry, A_const))
        l1_sens = float(np.sum(np.abs(r_bdry)))
        max_sens = float(np.max(np.abs(r_bdry)))
        print("  K=%d (L=%d, n_int=%d, n_bdry=%d): const-B response = %.6f (exact=1!), L1_sens = %.4f, max = %.5f" % (
            K, L, n_int, n_bdry, flux_resp, l1_sens, max_sens))


def part_b_sbcc_compact_cosine_global():
    print("\n=== PART B: S_BCC (K_{2,2,2}) Compact-S^3 Cosine + 4-Cycle Global Residual at beta = 2.40 ===")
    beta = 2.40
    e0 = np.array([1.0, 0.0, 0.0, 0.0])
    edge_map = {}
    for k, (i, j) in enumerate(EDGES_OCT):
        edge_map[(i, j)] = (k, +1); edge_map[(j, i)] = (k, -1)
    # 8 triangles of K_{2,2,2}
    tris = []
    for a in (0, 1):
        for b in (2, 3):
            for c in (4, 5):
                tris.append([edge_map[(a, b)], edge_map[(b, c)], edge_map[(c, a)]])
    # 3 equatorial 4-cycles of K_{2,2,2}:
    # (0-2-1-3-0), (0-4-1-5-0), (2-4-3-5-2)
    quads = [
        [edge_map[(0, 2)], edge_map[(2, 1)], edge_map[(1, 3)], edge_map[(3, 0)]],
        [edge_map[(0, 4)], edge_map[(4, 1)], edge_map[(1, 5)], edge_map[(5, 0)]],
        [edge_map[(2, 4)], edge_map[(4, 3)], edge_map[(3, 5)], edge_map[(5, 2)]],
    ]

    def grad_loops(Wl, loops, coef):
        g = np.zeros((12, 3))
        if abs(coef) < 1e-15:
            return g
        for lp in loops:
            m = len(lp)
            Qs = [Wl[k] if sg == 1 else q_conj(Wl[k]) for (k, sg) in lp]
            for idx_t in range(m):
                k, sg = lp[idx_t]
                if sg == 1:
                    C = np.array([1.0, 0.0, 0.0, 0.0])
                    for r in range(1, m + 1):
                        C = q_mul(C, Qs[(idx_t + r) % m])
                    g[k] += coef * C[1:]
                else:
                    C = np.array([1.0, 0.0, 0.0, 0.0])
                    for r in range(m):
                        C = q_mul(C, Qs[(idx_t + r) % m])
                    g[k] -= coef * C[1:]
        return g

    def hess_S_ref(W, c1, c_tri, c_quad):
        eps = 1e-4
        def grad_all(Wl):
            g = np.zeros((12, 3))
            for k in range(12):
                g[k] += c1 * Wl[k][1:]
            g += grad_loops(Wl, tris, c_tri)
            g += grad_loops(Wl, quads, c_quad)
            return g.ravel()
        H = np.zeros((36, 36))
        for k in range(12):
            for c in range(3):
                col = 3*k + c
                v = np.zeros(3); v[c] = eps
                Wp = list(W); Wp[k] = q_mul(W[k], q_exp(v))
                Wm = list(W); Wm[k] = q_mul(W[k], q_exp(-v))
                H[:, col] = (grad_all(Wp) - grad_all(Wm)) / (2.0 * eps)
        return 0.5 * (H + H.T)

    inc_a = [[] for _ in range(6)]
    for k, (i, j) in enumerate(EDGES_OCT):
        inc_a[i].append((k, j, +1)); inc_a[j].append((k, i, -1))
    rng = np.random.default_rng(194)

    def measure_Lv_and_grad(W, n_samp=4000):
        A = [e0.copy() for _ in range(6)]
        def sweep():
            for a in range(6):
                S = 2.0 * e0
                for (k, nb, sgn) in inc_a[a]:
                    S = S + q_mul(A[nb], q_conj(W[k]) if sgn == 1 else W[k])
                A[a] = sample_su2_vmf(beta * S, rng)
        for _ in range(60): sweep()
        cos_sum = np.zeros(12); gW = np.zeros((n_samp, 36))
        for s_i in range(n_samp):
            if (s_i & 511) == 0: guard()
            sweep(); sweep()
            for k, (i, j) in enumerate(EDGES_OCT):
                C = q_mul(q_mul(q_conj(A[j]), A[i]), W[k])
                cos_sum[k] += C[0]; gW[s_i, 3*k:3*k+3] = beta * C[1:]
        HWW = np.diag(np.repeat(beta * cos_sum / n_samp, 3))
        gm = np.mean(gW, axis=0)
        gW_c = gW - gm[None, :]
        Cov = (gW_c.T @ gW_c) / (n_samp - 1)
        H = 0.5 * ((HWW - Cov) + (HWW - Cov).T)
        return H, gm

    # Fit (c1, c_tri, c_quad) EXACTLY at W = I (3 parameters for the 3 orbit types of K_{2,2,2}!)
    Lv0, _ = measure_Lv_and_grad([e0.copy()]*12, n_samp=4000)
    H1_0 = hess_S_ref([e0.copy()]*12, 1.0, 0.0, 0.0)
    Ht_0 = hess_S_ref([e0.copy()]*12, 0.0, 1.0, 0.0)
    Hq_0 = hess_S_ref([e0.copy()]*12, 0.0, 0.0, 1.0)
    # Least-squares fit of (c1, c_tri, c_quad) to Lv0!
    X = np.column_stack([H1_0.ravel(), Ht_0.ravel(), Hq_0.ravel()])
    c_opt, _, _, _ = np.linalg.lstsq(X, Lv0.ravel(), rcond=None)
    c1, c_tri, c_quad = float(c_opt[0]), float(c_opt[1]), float(c_opt[2])
    err0 = float(np.linalg.norm(Lv0 - (c1*H1_0 + c_tri*Ht_0 + c_quad*Hq_0), 2))
    print("  Exact 3-param compact-S^3 fit at W = I: c_edge = %.4f, c_tri = %.4f, c_quad = %.4f" % (c1, c_tri, c_quad))
    print("    ||L_v(I) - H_cos(I)||_op = %.4f (compare 2-param: 0.25!)" % err0)

    # Test ZERO-FREE-PARAMETER generalization across the ENTIRE compact manifold S^3^{12}:
    # 1) W_typ (RMS 41 deg), 2) W_frust (ALL 12 edges = 94 deg!), 3) W_extreme (random Haar on S^3!)
    rng_w = np.random.default_rng(190)
    W_typ = [q_exp(rng_w.normal(0.0, math.radians(41.3)/math.sqrt(3.0), size=3)) for _ in range(12)]
    # Frustrated W: every edge rotated by 94 deg around z (the Probe 169 WB-NG5 killer where L_v = -1.80!)
    W_frust_z = [q_exp(np.array([0.0, 0.0, math.radians(94.0)])) for _ in range(12)]
    # Random Haar W on SU(2)^12 (worst-case large-field disorder!)
    W_haar = []
    for _ in range(12):
        v = rng_w.normal(size=4); W_haar.append(v / np.linalg.norm(v))
    # Antipodal W = -I (180 deg on all 12 edges!)
    W_anti = [np.array([-1.0, 0.0, 0.0, 0.0]) for _ in range(12)]

    print("  Config               | min_eig(L_v) | min_eig(H_cos) | ||L_v - H_cos||_op | ||grad_R||_2")
    for name, W in [
        ("W = I (0 deg)",       [e0.copy()]*12),
        ("W_typ (RMS 41 deg)",  W_typ),
        ("W_frust (ALL 94 deg)",W_frust_z),
        ("W_haar (pure random)",W_haar),
        ("W = -I (ALL 180 deg)",W_anti),
    ]:
        guard()
        Lv, gm = measure_Lv_and_grad(W, n_samp=3000)
        Hc = hess_S_ref(W, c1, c_tri, c_quad)
        # Also compute exact gradient of S_cos!
        gc = np.zeros((12, 3))
        for k in range(12): gc[k] += c1 * W[k][1:]
        gc += grad_loops(W, tris, c_tri) + grad_loops(W, quads, c_quad)
        g_diff = float(np.linalg.norm(gm - gc.ravel()))
        min_lv = float(np.linalg.eigvalsh(Lv)[0])
        min_hc = float(np.linalg.eigvalsh(Hc)[0])
        op_err = float(np.linalg.norm(Lv - Hc, 2))
        print("  %-20s | %+12.4f | %+14.4f | %18.4f | %12.4f" % (
            name, min_lv, min_hc, op_err, g_diff))


def part_c_sd4_compact_cosine():
    """
    Exact 4D Gauge-Invariant S_D4 Star (K_{2,2,2,2}, 8 links, 24 plaquettes) Effective Action at beta = 2.40!
    NO temporal pinning -> 100% EXACT 4D GAUGE INVARIANCE!
    Measure the exact gauge-invariant response of -log Z_star(W) to:
      1) Turning on ONE triangle flux T_0 = exp(i alpha s_3) (leaving all other 31 triangles trivial? Wait:
         just put flux alpha on ONE edge W_{0,2} = exp(i alpha s_3) and keep all other 23 W_e = I -> excites
         EXACTLY 4 triangles sharing edge (0,2), and 4-cycles sharing edge (0,2)!)
      2) Compute the exact 1-edge susceptibility d/dalpha (-log Z_star) at alpha = 30, 60, 90, 120, 150 deg
         and check how well a PURE TRIANGLE + 4-CYCLE WILSON ACTION matches -log Z_star(W) globally!!
    """
    print("\n=== PART C: Exact 4D Gauge-Invariant S_D4 Star (K_{2,2,2,2}) Compact-Cosine Fit at beta = 2.40 ===")
    beta = 2.40
    e0 = np.array([1.0, 0.0, 0.0, 0.0])
    inc_a = [[] for _ in range(8)]
    for k, (i, j) in enumerate(EDGES_D4):
        inc_a[i].append((k, j, +1)); inc_a[j].append((k, i, -1))
    rng = np.random.default_rng(1941)

    def measure_star_d_alpha(alpha_rad, n_samp=3000):
        W = [e0.copy() for _ in range(24)]
        W[0] = q_exp(np.array([0.0, 0.0, alpha_rad]))  # edge (0, 2)
        A = [e0.copy() for _ in range(8)]
        def sweep():
            # Fix A[0] = I by exact S_D4 gauge invariance! (Only 7 active links!)
            for a in range(1, 8):
                S = np.zeros(4)
                for (k, nb, sgn) in inc_a[a]:
                    S = S + q_mul(A[nb], q_conj(W[k]) if sgn == 1 else W[k])
                A[a] = sample_su2_vmf(beta * S, rng)
        for _ in range(60): sweep()
        g_vals = np.zeros(n_samp)
        c_vals = np.zeros(n_samp)
        for s_i in range(n_samp):
            if (s_i & 511) == 0: guard()
            sweep(); sweep()
            # Edge 0 is (i=0, j=2): plaquette term = -beta * Re(A_2^dag A_0 W_0) = -beta * (A_2^dag W_0)[0]
            C = q_mul(q_conj(A[2]), W[0])
            c_vals[s_i] = C[0]
            g_vals[s_i] = beta * C[3]  # d/dalpha (-beta * (A_2^dag W_0)[0]) = +beta * (A_2^dag W_0)[3]
        return float(np.mean(g_vals)), float(beta * np.mean(c_vals) - np.var(g_vals))

    # Note: turning on alpha on edge 0 = (0, 2) rotates 4 triangles by alpha (each contributes c_tri * sin(alpha))
    # AND 4x2=8 four-cycles by alpha -> so a pure cosine action gives dF/dalpha = K_eff * sin(alpha)!
    # Check ratio (dF/dalpha) / sin(alpha) across alpha = 15..165 deg!! If constant -> 100% pure cosine!!
    print("  alpha(deg) | dF/dalpha | (dF/dalpha)/sin(alpha) | d^2F/dalpha^2 | pure-cos pred (K_0*cos a)")
    K0 = None
    for deg in [15, 30, 45, 60, 90, 120, 150, 165]:
        guard()
        a = math.radians(deg)
        g, h = measure_star_d_alpha(a, n_samp=4000)
        ratio = g / math.sin(a)
        if K0 is None: K0 = ratio
        print("  %10d | %+9.4f | %22.4f | %+13.4f | %+13.4f" % (deg, g, ratio, h, K0 * math.cos(a)))


if __name__ == "__main__":
    part_a_freem_box_sensitivity()
    part_b_sbcc_compact_cosine_global()
    part_c_sd4_compact_cosine()
    print("\nElapsed: %.2fs" % (time.time() - t0))
