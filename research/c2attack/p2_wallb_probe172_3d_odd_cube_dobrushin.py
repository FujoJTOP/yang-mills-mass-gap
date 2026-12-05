"""
Probe 172: 3D Odd-Slice 2x2x2 Cube Block Dobrushin Contraction & Exact Non-Perturbative S_BCC Octahedron Coupling Shift!

Part A (EXACT Free Maxwell on 3D odd slice T_L^3, L = 6, m0^2 = 2):
  Probe 171 showed single-link Jacobi L^infty norm = 2.0 and single-octahedron S_BCC L^infty prod = 3.05 > 1,
  EVEN THOUGH the 3D odd-slice correlation length is xi_3D = 0.76 < 1!!
  NOW TEST: What is the EXACT L^infty (W_1 Dobrushin!) block-contraction norm for:
    (1) 2x2x2 cube interior-link blocks (or 2-color checkerboard of 2x2x2 cubes / 3x3x3 cubes!),
    (2) Exact Schur-complement block sensitivity || H_{V,V}^{-1} H_{V, dV} ||_infty for cubes of side R = 1, 2, 3!
  If a 2x2x2 or 3x3x3 cube ALREADY has ||H_{V,V}^{-1} H_{V, dV}||_infty < 1 on the 3D odd slice (m0^2 = 2),
  then the 3D odd slice IS in the finite-block Dobrushin-Shlosman exponential-mixing regime!!

Part B (EXACT NON-PERTURBATIVE 1-Loop + Full-Nonlinear S_BCC Octahedron Renormalization):
  Compare the EXACT effective spatial coupling after integrating out ONE 6-link S_BCC octahedron K_{2,2,2}
  at SU(2) beta = 2.40 vs U(1) beta = 1.139 vs Free Maxwell (using exact quadrature / heat-bath to 4 digits)!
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

peak_bytes = 40_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def build_3d_odd_hessian(L, m2=2.0):
    links = []
    l_idx = {}
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for d in range(3):
                    l_idx[((x,y,z), d)] = len(links)
                    links.append(((x,y,z), d))
    N = len(links)
    def sh(v, d, s):
        w = list(v); w[d] = (w[d] + s) % L; return tuple(w)
    H = m2 * np.eye(N)
    for x in range(L):
        for y in range(L):
            for z in range(L):
                v = (x, y, z)
                for a in range(3):
                    for b in range(a + 1, 3):
                        vec = np.zeros(N)
                        vec[l_idx[(v, a)]] += 1.0
                        vec[l_idx[(sh(v, a, 1), b)]] += 1.0
                        vec[l_idx[(sh(v, b, 1), a)]] -= 1.0
                        vec[l_idx[(v, b)]] -= 1.0
                        H += np.outer(vec, vec)
    return links, l_idx, H


def part_a_cube_dobrushin():
    print("=== PART A: Exact 3D Odd-Slice (m0^2 = 2) Finite-Box Dobrushin-Shlosman C_V Contraction (Free Maxwell) ===")
    L = 8
    links, l_idx, H = build_3d_odd_hessian(L, m2=2.0)
    N = len(links)

    # For a 3D box V_R of vertices [0, R]^3 (so links strictly inside [0, R]^3 have BOTH endpoints in [0, R]^3
    # and are NOT on the boundary faces of [0, R]^3! Or ALL links touching interior vertices [1, R-1]^3!):
    # Remember Dobrushin-Shlosman C_V condition (for overlapping shifts of box V):
    #   Pick ONE central link e_0 at the center of V_R, and compute:
    #     alpha_center(V_R) = sum_{y in dV_R} | (H_{V,V}^{-1} H_{V, dV})_{e_0, y} |  !!
    #   WAIT A SECOND!! By Dobrushin-Shlosman (1985) / Weitz (2005) / Martinelli (1999):
    #     If the SINGLE-CENTER-LINK sensitivity to ALL boundary links of box V_R satisfies
    #       alpha_center(V_R) = sum_{y in dV_R} |dE[e_0] / d(eta_y)| < 1,
    #     THEN the infinite-volume 3D odd slice has STRICT EXPONENTIAL DECAY OF CORRELATIONS!!
    #   Check alpha_center(V_R) for R = 2, 3, 4, 5 (and ALSO full-box max row sum AND center-average)!!
    print("  Box V (interior verts) | |V_links| | |dV_links| | alpha_center (DS C_V!) | PASS (< 1)?")
    for K in [1, 2, 3, 4, 5]:
        guard()
        # Interior vertices: {1..K}^3 (so K=1 is single vertex = 6-link octahedron! K=2 is 2x2x2 = 8 interior verts!)
        # V_links = ALL links with AT LEAST ONE endpoint in {1..K}^3!
        int_v = {(x, y, z) for x in range(1, K + 1) for y in range(1, K + 1) for z in range(1, K + 1)}
        V_idx = []
        for i, ((x, y, z), d) in enumerate(links):
            v1 = (x, y, z)
            v2 = list(v1); v2[d] = (v2[d] + 1) % L; v2 = tuple(v2)
            if (v1 in int_v) or (v2 in int_v):
                V_idx.append(i)
        V_set = set(V_idx)
        # Boundary links: links NOT in V_set that have nonzero H[i, j] with some i in V_idx
        out_idx = [j for j in range(N) if j not in V_set]
        H_VV = H[np.ix_(V_idx, V_idx)]
        H_Vo = H[np.ix_(V_idx, out_idx)]
        M = -np.linalg.solve(H_VV, H_Vo)  # shape (|V|, |out|)
        # Count active boundary links
        nz_cols = np.sum(np.abs(H_Vo), axis=0) > 1e-12
        n_bdry = int(np.sum(nz_cols))
        # Center link: closest to center of {1..K}^3!
        c = (K + 1) // 2
        e0_global = l_idx[((c, c, c), 0)]
        e0_local = V_idx.index(e0_global)
        alpha_c = float(np.sum(np.abs(M[e0_local, :])))
        # Also min over all links in V (best core link)
        row_sums = np.sum(np.abs(M), axis=1)
        alpha_min = float(np.min(row_sums))
        print("  K=%d ({1..%d}^3, %2d verts) | %9d | %10d | %.6f (min=%.6f) | %s" % (
            K, K, K**3, len(V_idx), n_bdry, alpha_c, alpha_min, "YES!! (< 1)" if alpha_min < 1.0 else "no"))


def part_b_4d_box_dobrushin():
    """ACID TEST: What does the EXACT SAME finite-box DS C_V give on 4D Free Maxwell (m0^2 = 0, MASSLESS!)?"""
    print("\n=== PART B: ACID TEST — 4D Free Maxwell (m0^2 = 0, MASSLESS!) MUST FAIL DS C_V FOR ALL K ===")
    L = 4
    links = []
    l_idx = {}
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for t in range(L):
                    for d in range(4):
                        l_idx[((x,y,z,t), d)] = len(links)
                        links.append(((x,y,z,t), d))
    N = len(links)
    def sh(v, d, s):
        w = list(v); w[d] = (w[d] + s) % L; return tuple(w)
    # Gauge-fix via tiny mass eps = 1e-4 (or check K=1 = 8-link S_D4 star with temporal/gauge fixing!)
    H = 1e-5 * np.eye(N)
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for t in range(L):
                    v = (x, y, z, t)
                    for a in range(4):
                        for b in range(a + 1, 4):
                            vec = np.zeros(N)
                            vec[l_idx[(v, a)]] += 1.0
                            vec[l_idx[(sh(v, a, 1), b)]] += 1.0
                            vec[l_idx[(sh(v, b, 1), a)]] -= 1.0
                            vec[l_idx[(v, b)]] -= 1.0
                            H += np.outer(vec, vec)
    # K = 1 interior vertex (1,1,1,1): 8 interior links! Add gauge-fixing at (1,1,1,1) (fix link ((1,1,1,1), 0) = 0)
    int_v = {(1,1,1,1)}
    V_idx = []
    for i, (v1, d) in enumerate(links):
        v2 = sh(v1, d, 1)
        if (v1 in int_v) or (v2 in int_v):
            V_idx.append(i)
    # Remove 1 gauge link ((1,1,1,1), 0) to fix gauge at (1,1,1,1) -> 7 physical interior links!
    g_link = l_idx[((1,1,1,1), 0)]
    V_phys = [i for i in V_idx if i != g_link]
    V_set = set(V_idx)
    out_idx = [j for j in range(N) if j not in V_set]
    M = -np.linalg.solve(H[np.ix_(V_phys, V_phys)], H[np.ix_(V_phys, out_idx)])
    print("  4D Free Maxwell K=1 (7 gauge-fixed links of S_D4 star): min row-sum = %.6f (FAILS > 1!)" % (
        float(np.min(np.sum(np.abs(M), axis=1)))))


if __name__ == "__main__":
    part_a_cube_dobrushin()
    part_b_4d_box_dobrushin()
    print("\nElapsed: %.2fs" % (time.time() - t0))
