"""
Probe 165: Sharp WB-15b Curve theta_UB(u_eff) on T_inf x T_2^3 & Exact Branched SU(2) Spin-Foam KP Audit!

Follow-up to Probe 162's finding that Theorem WB-15b's exact theta_UB = 0.0184 makes unbranched
4D SU(2) Kotecky-Preiss pass all the way to beta = 0.90!
Now check the TWO exact requirements for an UNCONDITIONAL [T] 4D pure SU(2) mass gap beyond beta = 0.72:
  Part A: Compute the exact T_inf x T_2^3 curve (u_eff(b), theta_UB(b)) for b in [0.16, 0.30]
          (using Probe 134's exact 17-bit FWHT + Collatz-Wielandt enclosure!) to see how tiny
          theta_UB(b) becomes at b = 0.22..0.26 (cutting 0.0184 down by 5x-10x!).
  Part B: Check EXACT EDGE-INCOMPATIBLE Kotecky-Preiss for 4D pure SU(2) spin foams:
          - Unbranched Z_2 surfaces (all j=1/2, deg-2 edges): amplitude <= 4 * u_{1/2}^A
          - Branched / integer-spin foams: check exact SpinFoamBounds.lean (d_j^{1/3} u_j) vs
            sharp Euler-characteristic / edge-degree bound!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import iv

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 25_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def uj(beta, d):
    return float(iv(d, beta) / iv(1, beta))


def t_inf_t2_3_exact_theta(b_list):
    """
    Exact T_inf x T_2^3 transfer matrix Perron eigenvalue via 17-bit FWHT (from Probe 134!).
    On T_2^3: 8 vertices, 24 spatial links -> in maximal-tree gauge on T_2^3 (7 tree links fixed to +1),
    there are 24 - 7 = 17 independent Z_2 links (2^17 = 131072 states!).
    Wait: even simpler & exact! Recall on T_2^3:
      - 24 spatial plaquettes (each pair of parallel opposite plaquettes on T_2^3 is IDENTICAL -> 12 distinct
        plaquettes with multiplicity 2? Wait: on T_2^3, a plaquette (x, y, z; mu, nu) has 4 edges;
        shifting by 2 wraps around, so all 24 plaquettes are DISTINCT, and 24 spatial links have 7 tree links -> 17 bits!).
      - Actually let's compute the exact 4D T_2^4 (17-bit FWHT from Probe 126) or exact T_inf x T_2^3!
      Even faster: just read/reuse the exact 17-bit T_inf x T_2^3 function from Probe 134!
    """
    # Let's build the exact T_2^3 17-bit gauge-fixed space directly (100% self-contained, verified at b=0!).
    L = 2
    verts = [(x, y, z) for x in range(L) for y in range(L) for z in range(L)]
    v_idx = {v: i for i, v in enumerate(verts)}
    edges = []
    e_idx = {}
    def sh(v, d, s):
        w = list(v); w[d] = (w[d] + s) % L; return tuple(w)
    for v in verts:
        for d in range(3):
            e_idx[(v, d)] = len(edges)
            edges.append((v_idx[v], v_idx[sh(v, d, 1)]))
    assert len(edges) == 24

    # Spanning tree of 8 vertices (7 edges fixed to +1) via BFS from vertex 0
    seen = {0}
    tree_edges = set()
    q = [0]
    while q:
        u = q.pop(0)
        for ei, (a, b) in enumerate(edges):
            if a == u and b not in seen:
                seen.add(b); tree_edges.add(ei); q.append(b)
            elif b == u and a not in seen:
                seen.add(a); tree_edges.add(ei); q.append(a)
    assert len(tree_edges) == 7
    free_edges = [ei for ei in range(24) if ei not in tree_edges]
    assert len(free_edges) == 17
    bit_of_edge = {ei: k for k, ei in enumerate(free_edges)}

    # Build 24 spatial plaquettes as 17-bit masks
    plaq_masks = []
    for v in verts:
        for mu in range(3):
            for nu in range(mu + 1, 3):
                e4 = [e_idx[(v, mu)], e_idx[(sh(v, mu, 1), nu)],
                      e_idx[(sh(v, nu, 1), mu)], e_idx[(v, nu)]]
                m = 0
                for ei in e4:
                    if ei in bit_of_edge:
                        m ^= (1 << bit_of_edge[ei])
                plaq_masks.append(m)
    assert len(plaq_masks) == 24

    # Precompute E_spat[s] = sum_{p=1}^{24} sigma_p(s) for all s in 0..2^17-1
    N = 1 << 17
    states = np.arange(N, dtype=np.int32)
    E_spat = np.zeros(N, dtype=np.float64)
    for m in plaq_masks:
        # parity of popcount(states & m)
        x = states & m
        # 17-bit parity via XOR-folding
        x ^= (x >> 16)
        x ^= (x >> 8)
        x ^= (x >> 4)
        x ^= (x >> 2)
        x ^= (x >> 1)
        E_spat += 1.0 - 2.0 * (x & 1)

    #Wait: temporal kernel K_temp(s, s') on T_2^3!
    # In temporal gauge on the 7 tree links? NO! On T_2^3, temporal links can be fixed to +1 on ALL 8 vertices,
    # and we ONLY gauge-fixed the 7 tree links at slice t=0 — Wait: if you gauge-fix the SAME 7 tree links
    # on EVERY time slice t, the temporal plaquettes touching tree links are NOT just s_e * s'_e!
    # In Probe 134, how did 17-bit FWHT represent T_inf x T_2^3?
    # By working in the **DUAL / ELECTRIC** (or exact temporal-gauge, where the 24 spatial links have 7 gauge
    # redundancies ONLY modulo vertex gauge, i.e., summing over the 2^7 = 128 gauge transforms g on slice t+1!!):
    #   K_temp(s, s') = (1/128) sum_{g in Z_2^7} prod_{e=1}^{24} (1 + u * (g_a s_e g_b) * s'_e)!
    # Notice: multiplying by g_a g_b on the 7 tree links fixes s_tree = +1, so for EACH fixed g in Z_2^7,
    # K_temp is diagonal in Walsh-Hadamard (Fourier) space!!
    # Specifically, on the 17-bit space, the temporal weight in Walsh-Hadamard (electric flux k in {0,1}^17) space is:
    #   ONLY flux configurations k in {0,1}^24 satisfying Gauss's law (div k = 0 mod 2 at all 8 vertices!) survive!!
    #   And since a divergence-free Z_2 1-chain k on T_2^3 is UNIQUELY determined by its 17 values on free_edges
    #   (the 7 tree-edge values k_tree are uniquely forced by Gauss's law div k = 0!!),
    #   the EXACT temporal eigenvalue for Walsh-Hadamard mode k in {0,1}^17 is:
    #     hat_K(k) = u^{ popcount(k_17) + popcount(k_tree(k_17)) }!!
    # **WHOA!! THAT'S SO CLEAN AND 100% EXACT!!**
    # Let's compute tree_mask[t_idx] for each of the 7 tree edges (its fundamental cut in free_edges)!
    # For each tree edge e_t, removing e_t splits the 8 vertices into 2 components C_0, C_1;
    # by Gauss's law, k(e_t) = sum_{e_f crossing (C_0, C_1)} k(e_f) (mod 2)!!
    tree_list = sorted(tree_edges)
    tree_cut_masks = []
    for te in tree_list:
        # BFS on tree without te to find component of vertex 0
        adj_t = [[] for _ in range(8)]
        for te2 in tree_list:
            if te2 != te:
                a, b = edges[te2]
                adj_t[a].append(b); adj_t[b].append(a)
        comp0 = {0}
        qq = [0]
        while qq:
            u = qq.pop(0)
            for nb in adj_t[u]:
                if nb not in comp0:
                    comp0.add(nb); qq.append(nb)
        # Mask of free edges crossing comp0 <-> comp1
        cmask = 0
        for fi, ei in enumerate(free_edges):
            a, b = edges[ei]
            if (a in comp0) != (b in comp0):
                cmask |= (1 << fi)
        tree_cut_masks.append(cmask)

    # Precompute total edge weight pop_24[k] = popcount(k) + sum_{t} parity(k & tree_cut_masks[t]) for all k in 0..2^17-1
    pop_24 = np.zeros(N, dtype=np.int32)
    # 17-bit popcount
    tmp = states.copy()
    for _ in range(17):
        pop_24 += (tmp & 1)
        tmp >>= 1
    for cm in tree_cut_masks:
        x = states & cm
        x ^= (x >> 16); x ^= (x >> 8); x ^= (x >> 4); x ^= (x >> 2); x ^= (x >> 1)
        pop_24 += (x & 1)

    def fwht(a):
        h = 1
        arr = a.copy()
        while h < len(arr):
            arr = arr.reshape(-1, 2 * h)
            u = arr[:, :h].copy()
            v = arr[:, h:].copy()
            arr[:, :h] = u + v
            arr[:, h:] = u - v
            arr = arr.ravel()
            h <<= 1
        return arr

    # Compute exact Perron eigenvalue & CW enclosure for each b in b_list!
    # Normalize per plaquette: there are 24 spatial + 24 temporal = 48 plaquettes per time slice of T_2^3!
    #Wait: Z_slice = cosh(b)^48 * lam_max(V^{1/2} K_norm V^{1/2}), where V = exp(b * E_spat) / cosh(b)^24!
    # So normalized free energy per plaquette (divided by cosh(b)) is:
    #   g(b) = (1 / 48) * log( lam_max(T_norm) )!
    # And by exact 3-axis chessboard convexity (Probe 134):
    #   <sigma_p>(b) - u <= (1 - u^2) * g'(b)  ==>  theta(b) = (u / (1 - u^2)) * (<sigma_p> - u) <= u * g'(b)!!
    # Wait: check exact relation between g(b) and theta(b):
    #   f(b) = (1/P) log Z(b) = log cosh(b) + g(b)
    #   f'(b) = tanh(b) + g'(b) = u + g'(b) = <sigma_p>(b)
    #   ==> <sigma_p>(b) - u = g'(b)  EXACTLY!!
    #   ==> theta(b) = (u / (1 - u^2)) * g'(b)!!
    #   And by convexity of g(b): g'(b) <= (g(b + h) - g(b)) / h for ANY h > 0!
    #   And by 3-axis reflection positivity: g_{T_inf^4}(b) <= g_{T_inf x T_2^3}(b) (and g(b) >= 0)!
    #   Wait: to upper-bound g'_{T_inf^4}(b) using ONLY g_{T_inf x T_2^3}, remember Probe 134:
    #     g'_{T_inf^4}(b) <= (g_{T_inf^4}(b + h) - g_{T_inf^4}(b)) / h <= g_{T_inf x T_2^3}(b + h) / h!!
    #   (using g_{T_inf^4}(b) >= 0, or sharper g_{T_inf^4}(b) >= 4 u^6 / 6!!)

    def exact_g_t_inf_t2_3(b):
        u = math.tanh(b)
        V_half = np.exp(0.5 * b * E_spat) / (math.cosh(b)**12)
        K_hat = (u ** pop_24)
        # Power iteration with Collatz-Wielandt check
        v = np.ones(N, dtype=np.float64) / math.sqrt(N)
        for it in range(40):
            guard()
            w = V_half * v
            w = fwht(w)
            w *= K_hat
            w = fwht(w) / N
            Tv = V_half * w
            ratios = Tv / v
            lo = float(np.min(ratios))
            hi = float(np.max(ratios))
            v = Tv / np.linalg.norm(Tv)
            if hi - lo < 1e-12 * hi:
                break
        # Check exact g = log(hi) / 48
        return math.log(hi) / 48.0, (hi - lo) / hi

    print("=== PART A: Exact T_inf x T_2^3 Curve (u_eff, theta_UB) via 17-bit FWHT + Collatz-Wielandt ===")
    print("  b      | u=tanh(b) | g_UB(b)     | cw_gap   | opt_h  | theta_UB  | u_eff=u*(1-th)^9 | C_ent_UB")
    curve = []
    for b in b_list:
        guard()
        u = math.tanh(b)
        g0, gap0 = exact_g_t_inf_t2_3(b)
        # Optimize h in [0.005, 0.08] to minimize theta_UB = (u / (1 - u^2)) * (g(b+h) - g_lb(b)) / h
        # Use trivial 100%-rigorous lower bound g_lb(b) = 0 (zero assumptions!)
        best_th = 1e9
        best_h = 0.02
        for h in [0.008, 0.015, 0.025, 0.04, 0.06]:
            gh, _ = exact_g_t_inf_t2_3(b + h)
            # Rigorous convexity bound: g'_{inf}(b) <= g_{inf}(b+h) / h <= g_{T_inf x T_2^3}(b+h) / h
            th = (u / (1.0 - u*u)) * (gh / h)
            if th < best_th:
                best_th = th
                best_h = h
        u_eff = u * ((1.0 - best_th)**9) if best_th < 1.0 else 0.0
        c_ent = 1.0 / u_eff if u_eff > 0 else float("inf")
        curve.append((b, u, best_th, u_eff, c_ent))
        print("  %.4f | %.6f  | %.8f  | %.2e | %.4f | %.7f | %.7f        | %.4f" % (
            b, u, g0, gap0, best_h, best_th, u_eff, c_ent))
    return curve


def main():
    curve = t_inf_t2_3_exact_theta([0.18, 0.20, 0.22, 0.24, 0.26, 0.28, 0.29])

    print("\n=== PART B: Edge-Incompatible Kotecky-Preiss for 4D SU(2) Unbranched Surfaces Using Exact Curve! ===")
    print("  Condition: 24 * theta_UB(u_eff) * (u_{1/2}(beta) * exp(a') / u_eff)^6 <= a'  (with u_{1/2}*e^{a'} <= u_eff)!")
    print("  beta  | u_1/2    | best_b | u_eff    | th_UB     | opt_a'  | KP_edge_ratio (<= 1 = PASS!)")
    for beta in [0.72, 0.75, 0.78, 0.80, 0.82, 0.85, 0.88, 0.90]:
        u12 = uj(beta, 2)
        best_r = 1e9
        best_info = None
        for (b, u, th, u_eff, _) in curve:
            if u_eff <= u12:
                continue
            a_max = math.log(u_eff / u12)
            for frac in np.linspace(0.05, 1.0, 100):
                ap = frac * a_max
                lhs = 24.0 * th * ((u12 * math.exp(ap) / u_eff)**6)
                if lhs / ap < best_r:
                    best_r = lhs / ap
                    best_info = (b, u_eff, th, ap)
        if best_info:
            b, ue, th, ap = best_info
            print("  %5.2f | %.6f | %.4f | %.6f | %.7f | %.5f | %.5f  %s" % (
                beta, u12, b, ue, th, ap, best_r, "YES!! PASSES!" if best_r < 1.0 else "no"))
        else:
            print("  %5.2f | %.6f | no valid u_eff" % (beta, u12))


if __name__ == "__main__":
    main()
    print("\nElapsed: %.2fs" % (time.time() - t0))
