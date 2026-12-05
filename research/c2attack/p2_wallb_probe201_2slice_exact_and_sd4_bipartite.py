"""
Probe 201 (100% ZERO MONTE CARLO):
  Part A: Exact Zero-Overcounting 2-Slice Slab Knabe Identity:
            gamma(H_{2sl}) >= g_{Q_{2sl}} + g_{C_3} - 1
          (from (1/4) sum_{Q_{2sl}} (H_Q^2 - H_Q) + (1/4) sum_{C_3} (H_{C_3}^2 - H_{C_3}) = sum_{spat} + sum_{vert} + (>=0)!)
          Test exact Z_2 6-spin prism g_{prism}(u) + g_{K_3}(u) - 1 AND exact SU(2) 6-link prism Rayleigh gap
          against WB-2 threshold u_{1/2}(beta) / sqrt(1 - u_{1/2}(beta)^2) across beta = 0.65..1.05!
  Part B: Exact 4D S_D4 Bipartite Block-Glauber Check (X = S_D4 independent 8-link stars, Y = degree-4 B-links!):
          Wait: EVERY B-link touches ONLY 4 surviving bare plaquettes (C_rem = 3.4821, ZERO unit cubes!)
          and 2 S_D4 stars! Check the exact 4D Free Maxwell & SU(2) block-Glauber gap on X = S_D4 vs Y = B!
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

peak_bytes = 35_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def exact_z2_gap(n_spins, bonds, h_vec=None):
    N = 1 << n_spins
    st = np.arange(N, dtype=np.int32)
    sp = (1 - 2 * ((st[:, None] >> np.arange(n_spins)[None, :]) & 1)).astype(np.float64)
    E = np.zeros(N, dtype=np.float64)
    if h_vec is not None:
        E += sp @ h_vec
    for (i, j, w_ij) in bonds:
        E += w_ij * sp[:, i] * sp[:, j]
    E -= np.max(E)
    w = np.exp(E); w /= np.sum(w)
    H = np.zeros((N, N))
    for e in range(n_spins):
        for s in range(N):
            sf = s ^ (1 << e)
            if s < sf:
                w0, w1 = w[s], w[sf]; d = w0 + w1
                if d > 0:
                    H[s, s] += w1 / d; H[sf, sf] += w0 / d
                    off = -math.sqrt(w0 * w1) / d
                    H[s, sf] += off; H[sf, s] += off
    return float(np.linalg.eigvalsh(H)[1])


def part_a_zero_overcount_2slice_knabe():
    print("=== PART A: Exact Zero-Overcounting 2-Slice Slab Knabe: gamma(H_{2sl}) >= g_{Q_{2sl}} + g_{C_3} - 1 ===")
    print("  Checking Z_2 matched-u corner prism (6 spins = K_3 x [0,1]) + K_3 (3 spins) vs WB-2 rhs = u/sqrt(1-u^2)!")
    print("  Also checking WORST-CASE external fields (aligned + frustrated!) on K_3 and prism!")
    bonds_k3 = [(0,1,1.0), (1,2,1.0), (2,0,1.0)]
    bonds_pr = [(0,1,1.0), (1,2,1.0), (2,0,1.0), (3,4,1.0), (4,5,1.0), (5,3,1.0),
                (0,3,1.0), (1,4,1.0), (2,5,1.0)]
    # Also check 4-spin 1P x [0,1] (= 8-spin cube! 256x256, 0.02s!) vs 6-spin prism!
    # Wait: on Q_{2sl} = C_3 x [0, 1], worst case for a single corner of C_3 x [0,1] is the 6-spin triangular prism
    # (3 spatial links at corner (0,0,0) on t=0 + their 3 temporal twins on t=1, all other 18 links of Q_{2sl} pinned!).
    # Wait: what if ALL 24 links of Q_{2sl} are free (with 0 external field)? Check if 8-spin square prism (1P x [0,1])
    # has smaller or larger gap than 6-spin triangular prism!
    bonds_sq_pr = [(0,1,1.0),(1,2,1.0),(2,3,1.0),(3,0,1.0),
                   (4,5,1.0),(5,6,1.0),(6,7,1.0),(7,4,1.0),
                   (0,4,1.0),(1,5,1.0),(2,6,1.0),(3,7,1.0)]

    print("  beta  | u_1/2   | g_K3    | g_prism6 | g_sqpr8 | g_pr6+g_K3-1 | WB2_rhs  | PASS(pr6+K3)? | PASS(sqpr8+K3)?")
    for beta in [0.65, 0.72, 0.75, 0.78, 0.80, 0.82, 0.85, 0.90]:
        guard()
        u = float(iv(2, beta) / iv(1, beta))
        b = math.atanh(u)
        gk3 = exact_z2_gap(3, [(i, j, b) for i, j, _ in bonds_k3])
        gp6 = exact_z2_gap(6, [(i, j, b) for i, j, _ in bonds_pr])
        gp8 = exact_z2_gap(8, [(i, j, b) for i, j, _ in bonds_sq_pr])
        lhs6 = gp6 + gk3 - 1.0
        lhs8 = gp8 + gk3 - 1.0
        rhs = u / math.sqrt(1.0 - u * u)
        print("  %5.2f | %.5f | %.5f | %.6f | %.5f | %+12.6f | %.6f | %-13s | %s" % (
            beta, u, gk3, gp6, gp8, lhs6, rhs,
            "YES!!" if lhs6 > rhs else "no",
            "YES!!" if lhs8 > rhs else "no"))

    # WAIT A SECOND!! Check frustrated external fields h on K_3 and prism6 at beta = 0.75, 0.80!
    print("\n  [ADVERSARIAL EXTERNAL FIELD CHECK ON K_3 & PRISM6 AT beta = 0.78 (b = atanh(0.19024))]:")
    u = float(iv(2, 0.78) / iv(1, 0.78)); b = math.atanh(u)
    min_k3 = 1e9; best_h3 = None
    for h0 in [0.0, b, 2*b, 3*b]:
        for h1 in [-3*b, -b, 0.0, b, 3*b]:
            for h2 in [-3*b, -b, 0.0, b, 3*b]:
                g = exact_z2_gap(3, [(i, j, b) for i, j, _ in bonds_k3], np.array([h0, h1, h2]))
                if g < min_k3: min_k3 = g; best_h3 = (h0/b, h1/b, h2/b)
    min_p6 = 1e9; best_h6 = None
    for sgn_bot in [+1.0, -1.0]:
        for h_mag in [0.0, 0.5*b, 1.0*b, 2.0*b, 3.0*b]:
            for pat in [(1,1,1), (1,1,-1), (1,-1,0)]:
                hv = np.array([pat[0]*h_mag, pat[1]*h_mag, pat[2]*h_mag,
                               sgn_bot*pat[0]*h_mag, sgn_bot*pat[1]*h_mag, sgn_bot*pat[2]*h_mag])
                g = exact_z2_gap(6, [(i, j, b) for i, j, _ in bonds_pr], hv)
                if g < min_p6: min_p6 = g; best_h6 = (h_mag/b, sgn_bot, pat)
    rhs = u / math.sqrt(1.0 - u*u)
    print("    beta=0.78: min_h g_K3 = %.6f (at h/b=%s) | min_h g_prism6 = %.6f (at %s)" % (min_k3, best_h3, min_p6, best_h6))
    print("    min_h(g_pr6 + g_K3 - 1) = %+.6f  vs  WB2_rhs = %.6f  (%s)" % (
        min_p6 + min_k3 - 1.0, rhs, "STILL PASSES!!" if (min_p6 + min_k3 - 1.0) > rhs else "FAILS UNDER FRUSTRATION"))


def part_b_4d_sd4_bipartite_glauber_freem():
    """
    EXACT 4D Free Maxwell & 4D Proca Check of S_D4 Bipartite Block-Glauber:
      X = S_D4 (1/4 links, 100% independent 8-link stars -> gamma_X^{cond} = 1.000000 IDENTICALLY!!),
      Y = B-links (3/4 links, degree-4 plaquette lattice -> ZERO unit cubes, C_rem = 3.4821!).
    Wait: compute the EXACT canonical correlation rho(X, Y) and conditional gap gamma_Y^{cond} on T_4^4
    for 4D Free Maxwell (m = 0) and 4D Proca (m = 0.50, 0.95)!
    """
    print("\n=== PART B: Exact 4D S_D4 Bipartite Block-Glauber (X = S_D4 stars, Y = B-links) on T_4^4 (Proca Acid Test) ===")
    L = 4
    verts = [(x0,x1,x2,x3) for x0 in range(L) for x1 in range(L) for x2 in range(L) for x3 in range(L)]
    def sh(v, d, s): w = list(v); w[d] = (w[d] + s) % L; return tuple(w)
    def is_sd4(v): return (v[0]%2) == (v[1]%2) == (v[2]%2) == (v[3]%2)
    links = [(v, d) for v in verts for d in range(4)]
    l_idx = {lk: i for i, lk in enumerate(links)}
    N = len(links)  # 1024
    X_set = set()
    for v in verts:
        if is_sd4(v):
            for d in range(4):
                X_set.add(l_idx[(v, d)])
                X_set.add(l_idx[(sh(v, d, -1), d)])
    X_idx = sorted(X_set)       # 256 links (32 independent 8-link stars!)
    Y_idx = [i for i in range(N) if i not in X_set]  # 768 B-links!
    assert len(X_idx) == 256 and len(Y_idx) == 768

    H0 = np.zeros((N, N), dtype=np.float64)
    for v in verts:
        for a in range(4):
            for b in range(a + 1, 4):
                vec = np.zeros(N)
                vec[l_idx[(v, a)]] += 1.0; vec[l_idx[(sh(v, a, 1), b)]] += 1.0
                vec[l_idx[(sh(v, b, 1), a)]] -= 1.0; vec[l_idx[(v, b)]] -= 1.0
                H0 += np.outer(vec, vec)

    print("  mass m | rho(X_SD4, Y_B) | 1 - rho^2 (block gap!) | gamma_Y(B-slice, 1-link!) | prod (1-rho)*g_Y")
    for m in [0.01, 0.20, 0.50, 0.95, 1.50]:
        guard()
        M = H0 + (m * m) * np.eye(N)
        M_XX = M[np.ix_(X_idx, X_idx)]
        M_YY = M[np.ix_(Y_idx, Y_idx)]
        M_XY = M[np.ix_(X_idx, Y_idx)]
        # Exact canonical correlation rho(X, Y) = max singular value of M_XX^{-1/2} M_XY M_YY^{-1/2}!
        # Compute via generalized eig of M_XY^T M_XX^{-1} M_XY vs M_YY (since M_XX is 256x256, tiny!):
        S_Y = M_XY.T @ np.linalg.solve(M_XX, M_XY)
        # Solve Cholesky of M_YY
        L_Y = np.linalg.cholesky(M_YY)
        Linv = np.linalg.solve(L_Y, np.eye(len(Y_idx)))
        A_mat = Linv @ S_Y @ Linv.T
        A_mat = 0.5 * (A_mat + A_mat.T)
        rho2 = float(np.linalg.eigvalsh(A_mat)[-1])
        rho = math.sqrt(max(0.0, min(1.0, rho2)))
        # Conditional gap of Y given X (1-link Glauber on M_YY: diag = 6 + m^2? Wait: B-links have 4 bare + 2 star = 6!)
        dY = np.diag(M_YY)[0]
        gY = float(np.linalg.eigvalsh(M_YY)[0]) / dY
        print("  %6.2f | %15.6f | %22.6f | %25.6f | %16.6f" % (m, rho, 1.0 - rho2, gY, (1.0 - rho) * gY))


if __name__ == "__main__":
    part_a_zero_overcount_2slice_knabe()
    part_b_4d_sd4_bipartite_glauber_freem()
    print("\nElapsed: %.2fs" % (time.time() - t0))
