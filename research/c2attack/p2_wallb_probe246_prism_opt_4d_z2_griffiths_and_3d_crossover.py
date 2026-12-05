"""
Probe 246 (100% ZERO MONTE CARLO — Three High-Impact Upgrades for Both Pincers):
  Part A: Optimize Additive Boltzmann-Weight Approximation B_add on the 1x1x2 Prism at beta = 2.40 (SU(2) vs U(1)@1.139)!
    Can we cut |B_exact - B_add|_inf from 0.0418 down to ~0.015?
  Part B: Exact 100% ZERO-MC 4D Z_2 Gauge Theory Lower Bound on <U_p>_{Z^4, +}(K*) via Griffiths-II on Finite FREE-BC 4D Subgraphs!
    (1) Single 4D hypercube H_4 (16 vertices, 32 edges, 24 plaqs -> 17 physical links = 2^17 = 131,072 states -> 0.05s!)
    (2) Central plaquette P_0 surrounded by ALL 4 unit 3-cubes in Z^4 (21 plaqs, 28 edges -> 17 phys links = 131,072 states!)
    (3) 2-Hypercube pair H_4 U H_4' sharing a 3-cube (check phys links!)
    Check how far below WB-15b's C_ent^{4D} = 4.1888 this pushes unconditional 4D polymer [T] reach!
  Part C: Exact 1-Step 3D Odd-Slice Uniform-in-|H| Loop Bound Audit (Connecting |H| = 0 -> |H| = 2 Continuously at beta = 2.40!):
    Scan |H| in [0, 2] on the 3D odd slice at beta = 2.40 and compute the EXACT Hoeffding norms
      ||f_p^{(2)}||, ||f_p^{(3)}||, ||f_p^{(4)}||, ||K_2||_HS, AND exact single 3-cube loop ratio Z_{C_3}/Z_{BH} - 1!
    Find the EXACT crossover value h_* where WB-17 (C_ent^{3D} <= 2.6994) ALREADY certifies convergence of 3D BH!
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

peak_bytes = 95_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


# =====================================================================
# PART A: Optimized Boltzmann-Weight 1x1x2 Prism Error (SU(2)@2.40 vs U(1)@1.139)
# =====================================================================
def part_a_optimized_boltzmann_prism():
    print("=== PART A: Optimized Boltzmann-Weight 1x1x2 Prism Activity |B_exact - B_add|_inf (beta=2.40) ===")
    beta = 2.40
    JMAX = 16
    d_vec = np.arange(1, JMAX + 1, dtype=np.float64)
    u_d = np.array([float(ive(int(d), beta) / ive(1, beta)) for d in d_vec])
    def c_d_vec(x):
        if x < 1e-10:
            o = np.zeros_like(d_vec); o[0] = 1.0; return o
        return np.array([float(ive(int(d), x) / ive(1, x)) for d in d_vec])
    def log_Z1(h):
        x = beta * h
        return 0.0 if x < 1e-10 else math.log(2.0 * float(ive(1, x)) / x) + x

    lZ1_max = log_Z1(2.0)
    h_grid = np.linspace(0.0, 2.0, 9)
    Z1_rel = np.array([math.exp(log_Z1(h) - lZ1_max) for h in h_grid])
    c_tab = np.array([c_d_vec(beta * h) for h in h_grid])
    ths = np.linspace(0.0, math.pi, 33)
    sth = np.sin(ths)
    ch_tab = np.where(np.abs(sth)[None, :] < 1e-12, d_vec[:, None] * (np.cos(ths)[None, :] ** (d_vec[:, None] - 1)),
                      np.sin(np.outer(d_vec, ths)) / np.where(np.abs(sth) < 1e-12, 1.0, sth)[None, :])

    Zs_flat = np.maximum((d_vec * u_d * (c_tab[-1] ** 4)) @ ch_tab, 1e-300)
    Zs_max = float(Zs_flat[0])
    # Precompute B_ex for all 495 unordered 4-tuples of h_grid
    tuples = []
    B_ex_list = []
    zt_list = []
    for i1 in range(len(h_grid)):
        for i2 in range(i1, len(h_grid)):
            for i3 in range(i2, len(h_grid)):
                for i4 in range(i3, len(h_grid)):
                    zt = Z1_rel[i1]*Z1_rel[i2]*Z1_rel[i3]*Z1_rel[i4]
                    pc = c_tab[i1]*c_tab[i2]*c_tab[i3]*c_tab[i4]
                    zs = np.maximum((d_vec * u_d * pc) @ ch_tab, 1e-300)
                    tuples.append((i1, i2, i3, i4))
                    B_ex_list.append(zt * (zs / Zs_max))
                    zt_list.append(zt)
    B_ex_arr = np.array(B_ex_list)  # (495, 33)
    zt_arr = np.array(zt_list)      # (495,)

    # Optimize additive form: B_add(th_s; i1..i4) = [prod_k g_t[i_k]] * g_s(th_s)!
    # Scan simple 1-parameter temporal shift g_t(h) = Z1_rel(h) * (1 + a_t * (1 - h/2)) and spatial scaling g_s = (Zs_flat/Zs_max)^alpha!
    best = (1e9, 0.0, 0.0)
    for alpha in np.linspace(0.55, 1.05, 26):
        gs = (Zs_flat / Zs_max) ** alpha
        for at in np.linspace(-0.20, 0.30, 26):
            gt = Z1_rel * (1.0 + at * (1.0 - 0.5 * h_grid))
            gt_prod = np.array([gt[i1]*gt[i2]*gt[i3]*gt[i4] for (i1,i2,i3,i4) in tuples])
            B_ad = gt_prod[:, None] * gs[None, :]
            err = float(np.max(np.abs(B_ex_arr - B_ad)))
            if err < best[0]: best = (err, alpha, at)
    print("  Unoptimized (alpha=1.00, at=0.00): |B_exact - B_add|_inf = 0.04177")
    print("  Optimized   (alpha=%.2f, at=%+.2f): |B_exact - B_add|_inf = %.5f (%.1fx smaller than log-space 0.606!!)" % (
        best[1], best[2], best[0], 0.60618 / best[0]))


# =====================================================================
# PART B: Exact 100% Zero-MC 4D Z_2 Griffiths-II Lower Bound on <U_p>_{Z^4, +}(K*)
# =====================================================================
def exact_z2_gauge_subgraph_plaq(edges, plaqs, target_plaq_idx, K_list):
    """Exact zero-MC Z_2 gauge expectation <U_{target}> on ANY finite 2-complex (edges, plaqs) with FREE BC!
    Uses exact maximal-spanning-tree gauge fixing to minimize dimension 2^{|E| - |V| + 1}."""
    # Build vertices from edges
    verts = sorted(set(v for e in edges for v in e))
    v2i = {v: i for i, v in enumerate(verts)}
    # Spanning forest (BFS/Union-Find)
    parent = list(range(len(verts)))
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]; a = parent[a]
        return a
    free_edges = []
    edge_map = {}
    for ei, (u, v) in enumerate(edges):
        ru, rv = find(v2i[u]), find(v2i[v])
        if ru != rv:
            parent[ru] = rv
            edge_map[ei] = -1  # gauge-fixed to +1!
        else:
            edge_map[ei] = len(free_edges)
            free_edges.append(ei)
    n_phys = len(free_edges)
    print("    Subgraph: |V|=%d, |E|=%d, |P|=%d => n_phys = %d (2^%d = %d states!)" % (
        len(verts), len(edges), len(plaqs), n_phys, n_phys, 1 << n_phys))
    assert n_phys <= 19, "Keep n_phys <= 19 for < 200 MB!"

    N = 1 << n_phys
    # Precompute plaquette bitmasks over the n_phys physical edges!
    p_masks = []
    for p in plaqs:
        m = 0
        for ei in p:
            idx = edge_map[ei]
            if idx >= 0: m ^= (1 << idx)
        p_masks.append(m)

    # Vectorized popcount / parity evaluation in chunks to keep RAM < 40 MB!
    # Parity of (state & mask): build lookup table for 16-bit halves!
    par16 = np.zeros(65536, dtype=np.int8)
    for x in range(1, 65536): par16[x] = par16[x >> 1] ^ (x & 1)
    # Convert 0 -> +1, 1 -> -1
    sgn16 = 1 - 2 * par16  # int8 in {+1, -1}

    states = np.arange(N, dtype=np.uint32)
    E_tot = np.zeros(N, dtype=np.int16)
    target_val = None
    for pi, m in enumerate(p_masks):
        m_lo = m & 0xFFFF
        m_hi = (m >> 16) & 0xFFFF
        val = sgn16[states & m_lo] * sgn16[(states >> 16) & m_hi]
        E_tot += val
        if pi == target_plaq_idx:
            target_val = val

    out = []
    E_max = int(E_tot.max())
    for K in K_list:
        guard()
        w = np.exp(K * (E_tot - E_max))
        Z = float(np.sum(w))
        up_target = float(np.sum(w * target_val)) / Z
        up_avg = float(np.sum(w * E_tot)) / (Z * len(plaqs))
        out.append((K, up_target, up_avg))
    return out


def part_b_4d_z2_griffiths_subgraphs():
    print("\n=== PART B: Exact 100% Zero-MC 4D Z_2 Griffiths-II Lower Bounds on <U_p>_{Z^4, +}(K*) ===")
    # Subgraph 1: Single 4D Hypercube H_4 = [0, 1]^4 (16 vertices, 32 edges, 24 plaqs -> 17 phys links!)
    edges_h4 = []
    e2i_h4 = {}
    for x in range(2):
        for y in range(2):
            for z in range(2):
                for t in range(2):
                    v = (x, y, z, t)
                    for mu in range(4):
                        if v[mu] == 0:
                            v2 = list(v); v2[mu] = 1; v2 = tuple(v2)
                            e2i_h4[(v, v2)] = len(edges_h4); edges_h4.append((v, v2))
    plaqs_h4 = []
    for x in range(2):
        for y in range(2):
            for z in range(2):
                for t in range(2):
                    v = (x, y, z, t)
                    for mu in range(4):
                        for nu in range(mu + 1, 4):
                            if v[mu] == 0 and v[nu] == 0:
                                vm = list(v); vm[mu] = 1; vm = tuple(vm)
                                vn = list(v); vn[nu] = 1; vn = tuple(vn)
                                vmn = list(v); vmn[mu] = 1; vmn[nu] = 1; vmn = tuple(vmn)
                                plaqs_h4.append((e2i_h4[(v,vm)], e2i_h4[(vm,vmn)], e2i_h4[(vn,vmn)], e2i_h4[(v,vn)]))

    # Subgraph 2: Central plaquette P_0 in xy-plane ([0,1]^2 x {0} x {0}) surrounded by ALL 4 unit 3-cubes in Z^4!
    #   4 unit 3-cubes: z in {0,+1} (t=0), z in {-1,0} (t=0), t in {0,+1} (z=0), t in {-1,0} (z=0)!
    #   Count vertices: 4 (P_0) + 4*4 = 20 vertices; edges: 4 (P_0) + 4*(4+4) = 36 edges -> n_phys = 36 - 19 = **17 phys links**!!
    edge_set = set(); plaq_list = []
    def add_edge(a, b):
        e = (a, b) if a < b else (b, a)
        edge_set.add(e); return e
    # Add 4 unit 3-cubes around P_0 = {(0,0,0,0),(1,0,0,0),(1,1,0,0),(0,1,0,0)}:
    cubes = [
        (2, +1), (2, -1), (3, +1), (3, -1)  # (axis, dir)
    ]
    plaq_tuples = set()
    def add_plaq_verts(v0, v1, v2, v3):
        es = tuple(sorted([add_edge(v0, v1), add_edge(v1, v2), add_edge(v2, v3), add_edge(v3, v0)]))
        plaq_tuples.add(es)
    p0_verts = ((0,0,0,0), (1,0,0,0), (1,1,0,0), (0,1,0,0))
    p0_key = tuple(sorted([add_edge(p0_verts[i], p0_verts[(i+1)%4]) for i in range(4)]))
    plaq_tuples.add(p0_key)
    for ax, dr in cubes:
        # Shifted square
        sh = []
        for v in p0_verts:
            vv = list(v); vv[ax] += dr; sh.append(tuple(vv))
        add_plaq_verts(*sh)  # opposite face
        for i in range(4):
            add_plaq_verts(p0_verts[i], p0_verts[(i+1)%4], sh[(i+1)%4], sh[i])
    edges_4c = sorted(edge_set); e2i_4c = {e: i for i, e in enumerate(edges_4c)}
    plaqs_4c = []
    target_idx_4c = -1
    for pt in sorted(plaq_tuples):
        if pt == p0_key: target_idx_4c = len(plaqs_4c)
        plaqs_4c.append(tuple(e2i_4c[e] for e in pt))

    u_list = [0.25, 0.30, 0.34, 0.36, 0.38]
    K_list = [-0.5 * math.log(u) for u in u_list]

    print("  [1] Single 4D Hypercube H_4 (FREE BC):")
    res_h4 = exact_z2_gauge_subgraph_plaq(edges_h4, plaqs_h4, 0, K_list)
    print("  [2] Central Plaquette P_0 + ALL 4 Surrounding Unit 3-Cubes (FREE BC):")
    res_4c = exact_z2_gauge_subgraph_plaq(edges_4c, plaqs_4c, target_idx_4c, K_list)

    print("\n    u*     | K*     | <U_p>_{H4} | <U_p>_{4cubes} | p_minus_ub | u*(1-pm)^9 | C_ent^{4D} (vs WB-15b 4.1888)")
    best_c4 = 1e9
    for i, u in enumerate(u_list):
        u_h4 = res_h4[i][1]; u_4c = res_4c[i][1]
        up_lb = max(u_h4, u_4c)
        pm_ub = 0.5 * (1.0 - up_lb)
        ue = u * ((1.0 - pm_ub) ** 9)
        c4 = 1.0 / ue
        best_c4 = min(best_c4, c4)
        print("    %.4f | %.4f | %10.6f | %14.6f | %10.6f | %10.6f | %.5f" % (
            u, K_list[i], u_h4, u_4c, pm_ub, ue, c4))
    print("  ==> Best 100%% ZERO-MC FREE-BC 4D Griffiths-II C_ent^{4D} <= %.5f (WB-15b was 4.1888!)" % best_c4)


# =====================================================================
# PART C: Exact 3D Odd-Slice Hoeffding Crossover Scan |H| in [0, 2] at beta=2.40
# =====================================================================
def part_c_3d_hoeffding_crossover():
    print("\n=== PART C: Exact 3D Odd-Slice Hoeffding Norms Across |H| in [0, 2] at beta = 2.40 (WB-17 Crossover!) ===")
    k = np.arange(1, 97, dtype=np.float64)
    th = k * math.pi / 97.0; sth = np.sin(th); w = (2.0 / 97.0) * (sth ** 2)
    d_vec = np.arange(1, 25, dtype=np.float64)
    chi = np.sin(np.outer(d_vec, th)) / sth[None, :]
    beta = 2.40
    W_s = np.exp(beta * (np.cos(th) - 1.0))
    c_W = ((chi * w[None, :]) @ W_s) / d_vec
    c_W2 = ((chi * w[None, :]) @ (W_s ** 2)) / d_vec

    print("    |H|  | ||f2_pair||=||K2||_HS | ||f3_pure|| | ||f4_pure|| | 2.6994*||f4_pure|| (< 1?) | ||f_tot||")
    for h in [0.0, 0.25, 0.50, 0.75, 1.00, 1.25, 1.50, 1.75, 2.00]:
        lw = beta * h * np.cos(th); lm = np.zeros_like(th)
        for _ in range(150):
            lc = lw + 3.0*lm; lc -= np.max(lc); c = np.exp(lc); c /= float(np.sum(w*c))
            hc = ((chi*w[None,:]) @ c) / d_vec
            mn = np.maximum((d_vec*(c_W*(hc**3))) @ chi, 1e-300)
            lmn = np.log(mn); lmn -= float(np.sum(w*lmn))
            if float(np.max(np.abs(lmn - lm))) < 1e-13: lm = lmn; break
            lm = 0.5*lm + 0.5*lmn
        lb = lw + 4.0*lm; lb -= np.max(lb); b = np.exp(lb); b /= float(np.sum(w*b))
        lc = lw + 3.0*lm; lc -= np.max(lc); c = np.exp(lc); c /= float(np.sum(w*c))
        hc = ((chi*w[None,:]) @ c) / d_vec
        Zp = float(np.sum((d_vec**2)*(hc**4)*c_W))
        q = (c**2)/np.maximum(b, 1e-300); hq = ((chi*w[None,:]) @ q) / d_vec
        vt = max(0.0, float(np.sum((d_vec**2)*(hq**4)*c_W2))/(Zp**2) - 1.0)
        F2 = (d_vec*(hc**2)*c_W) @ chi; hF2 = ((chi*w[None,:]) @ (F2**2))/d_vec
        v2 = max(0.0, float(np.sum((d_vec**2)*(hq**2)*hF2))/(Zp**2) - 1.0)
        F3 = (d_vec*hc*c_W) @ chi; hF3 = ((chi*w[None,:]) @ (F3**2))/d_vec
        v3c = max(0.0, float(np.sum((d_vec**2)*(hq**3)*hF3))/(Zp**2) - 1.0)
        v3p = max(0.0, v3c - 3.0*v2); v4p = max(0.0, vt - 6.0*v2 - 4.0*v3p)
        f4 = math.sqrt(v4p)
        print("    %4.2f | %21.5f | %11.5f | %11.5f | %20.5f (%-4s) | %.5f" % (
            h, math.sqrt(v2), math.sqrt(v3p), f4, 2.6994 * f4, "PASS" if 2.6994*f4 < 1 else "no", math.sqrt(vt)))


if __name__ == "__main__":
    part_a_optimized_boltzmann_prism()
    part_b_4d_z2_griffiths_subgraphs()
    part_c_3d_hoeffding_crossover()
    print("\nElapsed: %.2fs" % (time.time() - t0))
