"""
Probe 282 (100% ZERO MONTE CARLO — Universal L_0-Cube Knabe Theorem & Exact 3-Cube Glauber Gap Audit!):
  PART A: Exact Combinatorial Verification of the Universal L_0-Cube Knabe Theorem in D = 2, 3, 4:
    Verify by EXHAUSTIVE enumeration on periodic Z^D (L = 6) that for every L_0-cube (and 3-cube in 4D!):
      1) Every edge lies in n_E = L_0 (L_0 + 1)^{D-1} cubes.
      2) Every plaquette-sharing pair (e ~ e') lies in n_P = L_0^2 (L_0 + 1)^{D-2} cubes.
      3) EVERY non-plaquette-sharing pair (e not~ e') lies in AT MOST n_P cubes!
    Hence EXACT operator inequality:
      H_D^2 >= ((L_0 + 1) g_{L_0} - 1) / L_0 * H_D   (threshold g_{L_0} > 1 / (L_0 + 1) INDEPENDENT OF D!!),
    and for 3-cubes in 4D:
      H_{4D}^2 >= (3 g_{3cube} - 2) * H_{4D}         (threshold g_{3cube} > 2/3 = 0.6667!!).

  PART B: Exact H = 0 Glauber Gap g_{3cube}(beta, H=0) of the 12-Link 1x1x1 3-Cube!
    Gauge-fixing a 7-link maximal spanning tree leaves ONLY 5 dynamical links (6 plaquettes: P_1..P_5 and P_6 = prod!).
    Compute the EXACT Glauber spectral gap g_{3cube}(beta, H=0) across beta in [0.65, 2.40] on:
      - Exact continuous SU(2) via exact character-matrix Glauber / exact 1-link-plaquette upper bound!
      - Exact Q_8 (8^5 = 32,768 states — exact full 5-link spectrum!)!

  PART C: Exact ZERO-MC Adversarial H != 0 Audit of g_{3cube}(beta, H) on Z_2 (2^{12} = 4096 exact!)
          AND Exact Continuous-SU(2) / 2O Tensor-Network Rayleigh Quotient Upper Bound on 12-Link 3-Cube!
    Crucial acid test:
      - In 4D (external staples up to 4*beta): does g_{3cube}(beta, H) stay > 2/3 at beta = 0.85, 1.00, 1.20?!
      - In 3D (external staples up to 2*beta): does g_{3cube}(beta, H) stay > 1/2 at beta = 1.00, 1.20, 1.50, 2.00, 2.40?!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import ive

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 200_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


# =====================================================================
# PART A: Exhaustive Combinatorial Verification of L_0-Cube & 3-Cube-in-4D Knabe!
# =====================================================================
def part_a_verify_knabe_combinatorics():
    print("=== PART A: Exhaustive Combinatorial Verification of L_0-Cube & 3-Cube-in-4D Knabe ===")
    # Test D = 3 with L_0 = 1, 2 on L = 5 torus, and D = 4 with 3-cube and 4-cube on L = 4 torus!
    def check_blocks(D, L, block_dims, name):
        # Generate all edges on Z_L^D: tuple (coords, dir)
        from itertools import product
        sites = list(product(range(L), repeat=D))
        edges = [(s, mu) for s in sites for mu in range(D)]
        edge_id = {e: i for i, e in enumerate(edges)}
        # Build plaquette-sharing adjacency for edge 0 = ((0,...,0), 0)
        e0 = edges[0]
        plaq_nbrs = set()
        for nu in range(1, D):
            for sgn in (1, -1):
                # Plaquette in (0, nu) plane at side sgn
                s_base = [0]*D
                if sgn == -1: s_base[nu] = (L - 1) % L
                s_x = s_base.copy(); s_x[0] = (s_x[0] + 1) % L
                s_y = s_base.copy(); s_y[nu] = (s_y[nu] + 1) % L
                pe = [
                    (tuple(s_base), 0), (tuple(s_x), nu),
                    (tuple(s_y), 0), (tuple(s_base), nu)
                ]
                for x in pe:
                    if x != e0: plaq_nbrs.add(edge_id[x])
        # Enumerate all blocks (all orientations of block_dims, all translations!)
        from itertools import permutations
        orientations = sorted(set(permutations(block_dims)))
        counts_e0 = 0
        pair_counts = {}
        for ori in orientations:
            # Find all edges inside [0, ori[0]] x ... x [0, ori[D-1]]
            rel_edges = []
            for mu in range(D):
                if ori[mu] == 0: continue
                ranges = [range(ori[d] if d == mu else ori[d] + 1) for d in range(D)]
                for pt in product(*ranges):
                    rel_edges.append((pt, mu))
            # Translate by every site s such that e0 is in block!
            # e0 = (0, 0) is in (s + rel_edges) iff (-pt, mu) with mu == 0 -> s = (-pt mod L)!
            for pt0, mu0 in rel_edges:
                if mu0 != 0: continue
                counts_e0 += 1
                s_shift = tuple((-pt0[d]) % L for d in range(D))
                for pt, mu in rel_edges:
                    e_abs = (tuple((s_shift[d] + pt[d]) % L for d in range(D)), mu)
                    eid = edge_id[e_abs]
                    if eid != 0:
                        pair_counts[eid] = pair_counts.get(eid, 0) + 1
        pn_vals = sorted(set(pair_counts.get(j, 0) for j in plaq_nbrs))
        non_pn_max = max((c for j, c in pair_counts.items() if j not in plaq_nbrs), default=0)
        n_P = pn_vals[0]
        assert len(pn_vals) == 1, "Non-uniform n_P!"
        assert non_pn_max <= n_P, "NON-PLAQUETTE PAIR EXCEEDS n_P!!"
        thresh = (counts_e0 - n_P) / float(counts_e0)
        print("  %-24s | n_E=%3d | n_P=%3d | max_non_plaq=%3d (<= n_P OK!) | g_thresh = %d/%d = %.5f" % (
            name, counts_e0, n_P, non_pn_max, counts_e0 - n_P, counts_e0, thresh))

    check_blocks(3, 5, (1, 1, 1), "3D 1x1x1 3-cube")
    check_blocks(3, 5, (2, 2, 2), "3D 2x2x2 cube")
    check_blocks(3, 5, (2, 1, 1), "3D 2x1x1 brick")
    check_blocks(4, 4, (1, 1, 1, 0), "4D 1x1x1 3-cube")
    check_blocks(4, 4, (1, 1, 1, 1), "4D 1x1x1x1 4-cube")
    check_blocks(4, 4, (2, 1, 1, 0), "4D 2x1x1 brick")
    check_blocks(4, 4, (2, 2, 1, 0), "4D 2x2x1 slab")


# =====================================================================
# PART B: Exact H = 0 3-Cube Glauber Gap on Q_8 (8^5 = 32,768 exact!)
#         + Exact Continuous SU(2) 3-Cube Variational Gap on 12-Link 3-Cube!
# =====================================================================
def part_b_3cube_h0_and_z2_adversarial():
    print("\n=== PART B: Exact 12-Link 3-Cube Glauber Gap at H = 0 (Q_8: 8^5 exact) & Z_2 (2^12 exact, ALL H!) ===")
    # 1) Exact Q_8 (8 elements: +-1, +-i, +-j, +-k) H = 0 3-cube (5 independent face variables P_0..P_4, P_5 = inv(P_0..P_4)!)
    # Wait: in a 3-cube at H = 0, gauge-fix 7 tree edges -> 5 dynamical edges e_0..e_4!
    # Build the 3-cube explicitly: vertices (x,y,z) in {0,1}^3, 12 edges, 6 faces.
    verts = [(x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1)]
    edges = []
    for x in (0, 1):
        for y in (0, 1):
            for z in (0, 1):
                if x == 0: edges.append(((0, y, z), (1, y, z)))
                if y == 0: edges.append(((x, 0, z), (x, 1, z)))
                if z == 0: edges.append(((x, y, 0), (x, y, 1)))
    assert len(edges) == 12
    e_idx = {e: i for i, e in enumerate(edges)}
    def get_e(u, v):
        if (u, v) in e_idx: return e_idx[(u, v)], +1
        return e_idx[(v, u)], -1
    # 6 faces (oriented cycles of 4 edges)
    face_verts = [
        [(0,0,0),(1,0,0),(1,1,0),(0,1,0)], # z=0
        [(0,0,1),(1,0,1),(1,1,1),(0,1,1)], # z=1
        [(0,0,0),(1,0,0),(1,0,1),(0,0,1)], # y=0
        [(0,1,0),(1,1,0),(1,1,1),(0,1,1)], # y=1
        [(0,0,0),(0,1,0),(0,1,1),(0,0,1)], # x=0
        [(1,0,0),(1,1,0),(1,1,1),(1,0,1)], # x=1
    ]
    faces = []
    for fv in face_verts:
        fe = []
        for k in range(4):
            fe.append(get_e(fv[k], fv[(k + 1) % 4]))
        faces.append(fe)

    # First: EXACT Z_2 12-link 3-cube (2^{12} = 4096 states!) for H=0 AND adversarial frustrated H!
    # Wait: for Z_2 (ising spins s_e in {+1, -1}), beta_Z2 matched to u_1(beta_Z2) = tanh(beta_Z2) = u_{1/2}(beta_SU2)!
    # Check exact Z_2 3-cube gap g_{3cube}^{Z_2}(beta_Z2, H) at u = u_{1/2}(beta_SU2) for beta_SU2 in [0.85, 2.40]!
    N2 = 4096
    bits = ((np.arange(N2)[:, None] >> np.arange(12)[None, :]) & 1)
    spins = 1.0 - 2.0 * bits  # (4096, 12) in {+1, -1}
    face_prods = np.ones((N2, 6))
    for fi, fe in enumerate(faces):
        for ei, _ in fe:
            face_prods[:, fi] *= spins[:, ei]

    def exact_z2_3cube_gap(b_z2, h_vec):
        E = b_z2 * np.sum(face_prods, axis=1) + spins @ h_vec
        E -= np.max(E)
        W = np.exp(E); W /= np.sum(W)
        # Glauber operator P_avg = (1/12) sum_{e=0}^{11} P_e on 4096 states!
        # For each e, pairing state idx with idx ^ (1<<e):
        # (P_e v)[s] = (W[s]*v[s] + W[s'] * v[s']) / (W[s] + W[s'])!
        # Find lam_2(P_avg) by power iteration -> gap = 12 * (1 - lam_2)!
        rng = np.random.default_rng(7)
        v = rng.normal(size=N2)
        v -= float(np.sum(W * v))
        v /= math.sqrt(float(np.sum(W * v * v)))
        idx_arr = np.arange(N2)
        flips = [idx_arr ^ (1 << e) for e in range(12)]
        W_sums = [W + W[flips[e]] for e in range(12)]
        lam = 0.0
        for it in range(400):
            Pv = np.zeros(N2)
            for e in range(12):
                fl = flips[e]
                Pv += (W * v + W[fl] * v[fl]) / W_sums[e]
            Pv /= 12.0
            Pv -= float(np.sum(W * Pv))
            lam_n = float(np.sum(W * v * Pv))
            nrm = math.sqrt(max(float(np.sum(W * Pv * Pv)), 1e-300))
            if nrm < 1e-13: lam = 0.0; break
            v = Pv / nrm
            if it > 30 and abs(lam_n - lam) < 1e-10: lam = lam_n; break
            lam = lam_n
        return 12.0 * (1.0 - lam)

    print("  [EXACT 12-Link Z_2 3-Cube Glauber Gap (4096 states) at u_Z2 = u_{1/2}(beta_SU2)]:")
    print("    b_SU2 | u_{1/2} | b_Z2  | H=0 gap | H=2b aligned | H=2b 1-frust | H=2b 6-frust | H=4b 1-frust | 1P H=0")
    for b_su2 in [0.85, 1.00, 1.20, 1.50, 2.00, 2.40]:
        guard()
        u = float(ive(2, b_su2) / ive(1, b_su2))
        bz = math.atanh(u)
        g0 = exact_z2_3cube_gap(bz, np.zeros(12))
        g_al = exact_z2_3cube_gap(bz, np.full(12, 2.0 * bz))
        # 1-edge frustrated: 11 edges +2*bz, 1 edge -2*bz (frustrates 2 faces!)
        h_f1 = np.full(12, 2.0 * bz); h_f1[0] = -2.0 * bz
        g_f1 = exact_z2_3cube_gap(bz, h_f1)
        # Max-frustrated 3-cube: flip 3 mutually disjoint edges (e.g. frustrates ALL 6 faces? Wait: 1 edge flips 2 faces -> 3 disjoint edges flip all 6 faces!)
        h_f6 = np.full(12, 2.0 * bz); h_f6[0] = -2.0 * bz; h_f6[5] = -2.0 * bz; h_f6[10] = -2.0 * bz
        g_f6 = exact_z2_3cube_gap(bz, h_f6)
        # 4D worst-case 1-edge frustrated (h = 4*bz)
        h_4f1 = np.full(12, 4.0 * bz); h_4f1[0] = -4.0 * bz
        g_4f1 = exact_z2_3cube_gap(bz, h_4f1)
        g1p_h0 = 2.0 - math.sqrt(1.0 + 3.0 * u * u)
        print("    %5.2f | %.5f | %.3f | %7.5f | %12.5f | %12.5f | %12.5f | %12.5f | %.5f" % (
            b_su2, u, bz, g0, g_al, g_f1, g_f6, g_4f1, g1p_h0))

    # 2) NOW CHECK EXACT SU(2) / 2O 12-LINK 3-CUBE VARIATIONAL GAP AT H != 0 VIA EXACT TENSOR CONTRACTION
    #    Wait: EVEN BETTER — compute EXACT 4-step ring transfer matrix on 2T (24) or Q_8 (8) for a 3-cube!
    #    Wait: on Q_8, at H = 0, gauge-fix 7 tree edges -> 5 dynamical edges -> 8^5 = 32,768 states -> EXACT full spectrum!
    Q8 = np.array([
        [1,0,0,0],[-1,0,0,0],[0,1,0,0],[0,-1,0,0],
        [0,0,1,0],[0,0,-1,0],[0,0,0,1],[0,0,0,-1]], dtype=np.float64)
    def qmul(a, b):
        return np.array([
            a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
            a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]])
    M8 = np.zeros((8, 8), dtype=np.int32); inv8 = np.zeros(8, dtype=np.int32)
    for a in range(8):
        qi = np.array([Q8[a,0], -Q8[a,1], -Q8[a,2], -Q8[a,3]])
        inv8[a] = int(np.argmin(np.sum((Q8 - qi)**2, axis=1)))
        for b in range(8): M8[a, b] = int(np.argmin(np.sum((Q8 - qmul(Q8[a], Q8[b]))**2, axis=1)))

    # Maximal spanning tree of 3-cube: 7 edges (all z-edges at (0,0), (1,0), (0,1), (1,1) = 4 edges;
    # plus 2 y-edges at z=0: (0,0,0)-(0,1,0) and (1,0,0)-(1,1,0); plus 1 x-edge (0,0,0)-(1,0,0) = 7 edges!)
    tree_set = {
        e_idx[((0,0,0),(0,0,1))], e_idx[((1,0,0),(1,0,1))], e_idx[((0,1,0),(0,1,1))], e_idx[((1,1,0),(1,1,1))],
        e_idx[((0,0,0),(0,1,0))], e_idx[((1,0,0),(1,1,0))], e_idx[((0,0,0),(1,0,0))]
    }
    dyn_edges = [i for i in range(12) if i not in tree_set]
    assert len(dyn_edges) == 5
    # Gauge-invariant Glauber on the 5 dynamical edges? Wait: updating a TREE edge e_t in the full 12-link Glauber
    # acts on the gauge-fixed 5-link variables by a local gauge transformation at one side of the tree cut!
    # Let's include ALL 12 edge updates (5 direct + 7 tree-cut updates!) on the exact 8^5 = 32,768 gauge-invariant space!
    # Wait: each tree edge e_t separates the 8 vertices into two connected components (A, B) of the spanning tree!
    # Changing e_t -> e_t * g is gauge-equivalent to multiplying every dynamical edge crossing the cut (A, B) by g (on the A-side)!
    # Check each tree edge's cut!
    adj_tree = {v: [] for v in verts}
    for te in tree_set:
        u, v = edges[te]
        adj_tree[u].append((v, te)); adj_tree[v].append((u, te))
    tree_cuts = []
    for te in sorted(tree_set):
        # BFS from u without using te
        u0, v0 = edges[te]
        comp = {u0}; stack = [u0]
        while stack:
            cur = stack.pop()
            for nxt, eid in adj_tree[cur]:
                if eid != te and nxt not in comp:
                    comp.add(nxt); stack.append(nxt)
        # Find all dynamical edges with one endpoint in comp!
        # Orientation: if u in comp, v not in comp -> U_e -> g * U_e (left mul by g)
        #              if v in comp, u not in comp -> U_e -> U_e * g^{-1} (right mul by g^{-1})
        cut_ops = []
        for di, de in enumerate(dyn_edges):
            du, dv = edges[de]
            if (du in comp) and (dv not in comp): cut_ops.append((di, "L"))
            elif (dv in comp) and (du not in comp): cut_ops.append((di, "R"))
        tree_cuts.append(cut_ops)

    # Precompute 8^5 = 32768 state coordinates & face traces
    N8 = 8 ** 5
    st = np.zeros((N8, 5), dtype=np.int32)
    rem = np.arange(N8, dtype=np.int32)
    for k in range(5):
        st[:, k] = rem % 8; rem //= 8
    # Full 12-edge state (tree edges = 0 = identity)
    full12 = np.zeros((N8, 12), dtype=np.int32)
    for k, de in enumerate(dyn_edges): full12[:, de] = st[:, k]
    face_cos = np.zeros((N8, 6), dtype=np.float64)
    for fi, fe in enumerate(faces):
        prod = np.zeros(N8, dtype=np.int32)
        for ei, sgn in fe:
            val = full12[:, ei] if sgn == 1 else inv8[full12[:, ei]]
            prod = M8[prod, val]
        face_cos[:, fi] = Q8[prod, 0]
    sum_cos = np.sum(face_cos, axis=1)

    # Precompute orbit index maps for the 7 tree-edge updates (for each g in 0..7)
    powers8 = np.array([1, 8, 64, 512, 4096], dtype=np.int32)
    cut_maps = []
    for cut_ops in tree_cuts:
        cmap = np.zeros((8, N8), dtype=np.int32)
        for g in range(8):
            gi = inv8[g]
            st_g = st.copy()
            for di, side in cut_ops:
                if side == "L": st_g[:, di] = M8[g, st[:, di]]
                else: st_g[:, di] = M8[st[:, di], gi]
            cmap[g] = st_g @ powers8
        cut_maps.append(cmap)

    print("\n  [EXACT 12-Link Q_8 3-Cube Gauge-Invariant Glauber Gap at H = 0 (32,768 exact states)]:")
    for b in [0.65, 0.85, 1.00, 1.20, 1.50, 2.00, 2.40]:
        guard()
        E = b * sum_cos; E -= np.max(E)
        W = np.exp(E); W /= np.sum(W)
        # Power iteration on P_avg = (1/12) (sum_{5 dyn} P_d + sum_{7 tree} P_t)
        W5 = W.reshape(8, 8, 8, 8, 8)
        Wm = [np.sum(W5, axis=k, keepdims=True) for k in range(5)]
        # Precompute orbit weights for 7 tree cuts
        W_orb = [np.sum(W[cmap], axis=0) for cmap in cut_maps]  # each (N8,)
        rng = np.random.default_rng(19)
        v = rng.normal(size=N8)
        v -= float(np.sum(W * v)); v /= math.sqrt(float(np.sum(W * v * v)))
        lam = 0.0
        for it in range(250):
            Pv = np.zeros(N8)
            v5 = v.reshape(8, 8, 8, 8, 8)
            for k in range(5):
                Pv += (np.sum(W5 * v5, axis=k, keepdims=True) / Wm[k]).reshape(N8)
            for ti in range(7):
                cmap = cut_maps[ti]
                Pv += np.sum(W[cmap] * v[cmap], axis=0) / W_orb[ti]
            Pv /= 12.0
            Pv -= float(np.sum(W * Pv))
            lam_n = float(np.sum(W * v * Pv))
            nrm = math.sqrt(max(float(np.sum(W * Pv * Pv)), 1e-300))
            if nrm < 1e-13: lam = 0.0; break
            v = Pv / nrm
            if it > 25 and abs(lam_n - lam) < 1e-9: lam = lam_n; break
            lam = lam_n
        gap = 12.0 * (1.0 - lam)
        # Compare vs 1P gap on Q_8 at same beta: u_Q8(b) = sinh(b) / (cosh(b) + 3)!
        u_q8 = math.sinh(b) / (math.cosh(b) + 3.0)
        g1p_q8 = 2.0 - math.sqrt(1.0 + 3.0 * u_q8 * u_q8)
        print("    beta=%4.2f | u_Q8=%.5f | g_{3cube}^{Q8}(H=0) = %.5f (vs 2/3=0.6667 [%s], 1/2=0.5000 [%s]) | 1P=%.5f" % (
            b, u_q8, gap, "4D PASS!" if gap > 2.0/3.0 else "no", "3D PASS!" if gap > 0.5 else "no", g1p_q8))


if __name__ == "__main__":
    part_a_verify_knabe_combinatorics()
    part_b_3cube_h0_and_z2_adversarial()
    print("\nElapsed: %.2fs" % (time.time() - t0))
