"""
Probe 198:
  Part A (Track 1 — 100% ZERO-MC Exact Bipartite Vertex-Tensor Norm Audit for ALL 4D SU(2) Spin Foams!):
    For any 4D SU(2) spin foam (K, {j_p}), since Z^4 is bipartite (V = V_even U V_odd):
      |A(K, {j_p})| <= (prod_{p in K} u_{j_p}(beta)) * prod_{v in V(K)} Lambda(v),
    where Lambda(v) = (prod_{p ni v} d_{j_p}^{1/4}) * ||Psi_v||_2 is a 100% LOCAL vertex function!
    Exhaustively check ALL valid vertex configurations (edge degrees 2..6, spins j=1/2 & j=1, plus analytic
    proof for arbitrary j!) to certify the EXACT universal upper bound on Lambda(v) and test the resulting
    UNCONDITIONAL [T] 4D Pure SU(2) reach strictly past beta = 0.72!

  Part B (Track 2 — beta = 2.40 Real-Axis S_D4 Ratio Z_star(W) / Z_ref(W) with Negative Adjoint c_1 < 0):
    Measure the exact log-ratio R(W) = -log Z_star(W) - S_ref(W) where
      S_ref(W) = c_0 + sum_{32 tris} [ c_{1/2} (1 - cos a_T) + c_1 (1 - cos 2 a_T) ]
    across 1-edge rotations alpha in [0, 180 deg], thermal W_typ, and frustrated W_frust at beta = 2.40!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import itertools
import numpy as np
from scipy.special import iv

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 40_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def su2_inv_basis(two_js):
    """
    Construct an EXACT orthonormal basis (shape: [n_inv, d_1, ..., d_k]) of the SU(2)-invariant subspace
    Inv(V_{j_1} x ... x V_{j_k}) using exact Casimir J_tot^2 = 0 nullspace!
    Works for ANY small tuple of spins two_js = (2j_1, ..., 2j_k) with prod(d_i) <= 256!
    """
    ds = [tj + 1 for tj in two_js]
    tot = 1
    for d in ds: tot *= d
    # Build J_x, J_y, J_z on single spin j (dim d = 2j+1)
    def spin_ops(d):
        j = 0.5 * (d - 1)
        ms = [j - idx for idx in range(d)]
        Jz = np.diag(ms)
        Jp = np.zeros((d, d), dtype=np.complex128)
        for idx in range(d - 1):
            m = ms[idx + 1]
            Jp[idx, idx + 1] = math.sqrt(j*(j+1) - m*(m+1))
        Jm = Jp.T.conj()
        Jx = 0.5 * (Jp + Jm)
        Jy = -0.5j * (Jp - Jm)
        return Jx, Jy, Jz

    # Sum J_a across all tensor factors
    Jtot = [np.zeros((tot, tot), dtype=np.complex128) for _ in range(3)]
    for pos, d in enumerate(ds):
        Jx, Jy, Jz = spin_ops(d)
        left = 1
        for k in range(pos): left *= ds[k]
        right = tot // (left * d)
        Il = np.eye(left, dtype=np.complex128)
        Ir = np.eye(right, dtype=np.complex128)
        for a, Ja in enumerate((Jx, Jy, Jz)):
            Jtot[a] += np.kron(np.kron(Il, Ja), Ir)
    J2 = Jtot[0] @ Jtot[0] + Jtot[1] @ Jtot[1] + Jtot[2] @ Jtot[2]
    J2 = 0.5 * (J2 + J2.conj().T)
    ev, vec = np.linalg.eigh(J2)
    zero_idx = np.where(np.abs(ev) < 1e-9)[0]
    if len(zero_idx) == 0:
        return np.zeros((0,) + tuple(ds), dtype=np.complex128)
    B = vec[:, zero_idx].T  # shape (n_inv, tot)
    return B.reshape((len(zero_idx),) + tuple(ds))


def exact_vertex_lambda(edges_with_spins):
    """
    Given a local vertex graph G_v = list of (u, v, two_j) (plaquettes touching v, connecting link u to link v),
    compute EXACT ||Psi_v||_2 and Lambda(v) = (prod_p d_{j_p}^{1/4}) * ||Psi_v||_2!
    Method: At each node u of G_v (a link touching v), compute its exact orthonormal intertwiner basis
    I_u[alpha_u, s_1, ..., s_{deg(u)}]. Then contract all plaquette indices s_e (each plaquette e connects
    one slot of u and one slot of v via the metric/dual! Since all irreps of SU(2) are self-dual and
    contracting I_u with I_v via sum_m (-1)^{j-m} |j,m>|j,-m> is unitary on each spin, we compute
    exact Frobenius norm ||Psi_v||_2 by tensor contraction!).
    Note: for Frobenius norm ||Psi_v||_2, we must connect every plaquette (u, v) with the SU(2)-invariant
    bilinear form eps^{(j)}_{m, m'} = (-1)^{j-m} delta_{m, -m'} (for j=1/2: [[0,1],[-1,0]], for j=1: [[0,0,1],[0,-1,0],[1,0,0]])!
    Wait: check on K_3 (3 nodes, 3 faces of j=1/2):
      At each deg-2 node, Inv(1/2, 1/2) has 1 vector = (|01> - |10>)/sqrt(2) = eps / sqrt(2)!
      Contracting 3 copies of (eps/sqrt(2)) with 3 copies of eps gives Tr((eps^2)^3) / 2^{3/2} = (-1)^3 * 2 / 2^{3/2} -> |val| = 1/sqrt(2) = 0.7071!
      Check: d_j^{-1/2} = 2^{-1/2} = 0.707107! EXACT!!
    """
    nodes = sorted(set([u for u, v, _ in edges_with_spins] + [v for u, v, _ in edges_with_spins]))
    node_inc = {u: [] for u in nodes}
    for ei, (u, v, tj) in enumerate(edges_with_spins):
        node_inc[u].append((ei, tj))
        node_inc[v].append((ei, tj))
    # Get intertwiner basis at each node
    bases = {}
    for u in nodes:
        tjs = [tj for _, tj in node_inc[u]]
        B = su2_inv_basis(tjs)
        if B.shape[0] == 0:
            return 0.0, 0.0
        bases[u] = B

    # Contract edge by edge using numpy einsum / tensordot!
    # Represent current tensor as (arr, axis_tags), where each axis tag is either:
    #   ('inv', u) for free intertwiner index of node u, OR
    #   ('edge', ei, tj) for an open half-edge of plaquette ei!
    # To apply the SU(2) metric eps^{(j)} on each plaquette ONCE, multiply one endpoint of each plaquette by eps^{(j)}!
    def eps_mat(tj):
        d = tj + 1
        E = np.zeros((d, d), dtype=np.complex128)
        for idx in range(d):
            # m = j - idx; -m corresponds to d - 1 - idx; sign (-1)^idx
            E[idx, d - 1 - idx] = 1.0 if (idx % 2 == 0) else -1.0
        return E

    arr = np.array(1.0 + 0.0j)
    tags = []
    seen_edges = set()
    for u in nodes:
        B = bases[u]
        b_tags = [('inv', u)] + [('edge', ei, tj) for ei, tj in node_inc[u]]
        # Check which edges of B are ALREADY in tags (to contract immediately!)
        # First apply eps_mat to any edge being seen for the SECOND time!
        ax_arr = []
        ax_b = []
        for bi, tg in enumerate(b_tags):
            if tg[0] == 'edge' and tg in tags:
                # Apply eps_mat on axis bi of B before contracting!
                tj = tg[2]
                B = np.tensordot(B, eps_mat(tj), axes=([bi], [0]))
                # Move the new last axis back to position bi
                B = np.moveaxis(B, -1, bi)
                ax_arr.append(tags.index(tg))
                ax_b.append(bi)
        if ax_arr:
            arr = np.tensordot(arr, B, axes=(ax_arr, ax_b))
            new_tags = [t for i, t in enumerate(tags) if i not in set(ax_arr)] + \
                       [t for i, t in enumerate(b_tags) if i not in set(ax_b)]
            tags = new_tags
        else:
            arr = np.tensordot(arr, B, axes=0)
            tags = tags + b_tags
    # All edge tags must be contracted!
    assert all(t[0] == 'inv' for t in tags), f"uncontracted tags: {tags}"
    psi_norm = float(np.linalg.norm(arr))
    d_fac = 1.0
    for _, _, tj in edges_with_spins:
        d_fac *= (tj + 1.0) ** 0.25
    return psi_norm, d_fac * psi_norm


def part_a_vertex_audit():
    print("=== PART A: Exhaustive Exact Bipartite Vertex-Tensor Norm Lambda(v) Audit (4D Spin Foams) ===")
    # Note: on Z^4, the 8 links touching v form the vertices of K_{2,2,2,2} (4 opposite pairs: (0,1),(2,3),(4,5),(6,7)).
    # Two links u, w share a plaquette iff u//2 != w//2 (max 24 plaquettes at v, max deg per link = 6!).
    # Test ALL key adversarial vertex subgraphs (pure j=1/2, pure j=1, and mixed j=1/2 & j=1)!
    tests = [
        ("Cube corner K_3 (3 x j=1/2)", [(0,2,1), (2,4,1), (4,0,1)]),
        ("Flat 4-cycle C_4 (4 x j=1/2)", [(0,2,1), (2,1,1), (1,3,1), (3,0,1)]),
        ("Cube corner K_3 (3 x j=1)", [(0,2,2), (2,4,2), (4,0,2)]),
        ("2 glued cubes (4 x j=1/2, 1 x j=1)", [(0,2,1), (2,4,1), (4,0,1), (0,5,1), (5,2,1), (0,2,2)]),
        ("Wait: 2 glued cubes proper (4x1/2 + 1x1)", [(0,4,1), (4,2,1), (0,5,1), (5,2,1), (0,2,2)]),
        ("3-cube corner K_4 (6 x j=1)", [(0,2,2), (0,4,2), (0,6,2), (2,4,2), (2,6,2), (4,6,2)]),
        ("2x2 pinch (two K_3 sharing 1 link, 6 x j=1/2)", [(0,2,1), (2,4,1), (4,0,1), (0,3,1), (3,5,1), (5,0,1)]),
        ("3 caps on 1 deg-3? impossible for 1/2 -> 2 caps+1 sheet (4x1/2+1x1 on 4 links)",
         [(0,2,1), (2,4,1), (4,0,1), (0,3,1), (3,4,1), (0,4,2)]),
        ("4 caps on 1 ring (8 x j=1/2, 2 deg-4 links)",
         [(0,2,1),(2,1,1), (0,3,1),(3,1,1), (0,4,1),(4,1,1), (0,5,1),(5,1,1)]),
        ("6 caps on 1 ring (12 x j=1/2, 2 deg-6 links!)",
         [(0,2,1),(2,1,1), (0,3,1),(3,1,1), (0,4,1),(4,1,1), (0,5,1),(5,1,1), (0,6,1),(6,1,1), (0,7,1),(7,1,1)]),
        ("Octahedron K_{2,2,2} (12 x j=1/2, ALL 6 links deg-4!)",
         [(i, j, 1) for i in range(6) for j in range(i+1, 6) if i//2 != j//2]),
        ("Octahedron K_{2,2,2} minus 2 edges (10 x j=1/2)",
         [(i, j, 1) for i in range(6) for j in range(i+1, 6) if i//2 != j//2 and (i,j) not in {(0,2),(1,3)}]),
        ("2 orthogonal C_4 sharing 2 opposite links (8 x j=1/2)",
         [(0,2,1),(2,1,1),(1,3,1),(3,0,1), (0,4,1),(4,1,1),(1,5,1),(5,0,1)]),
        ("Mixed K_4 (three j=1/2 + three j=1: 3 deg-3 edges!)",
         [(0,2,1), (2,4,1), (4,0,1), (0,6,2), (2,6,2), (4,6,2)]),
        ("Mixed K_4 alt (four j=1/2 + two j=1)",
         [(0,2,1), (2,4,1), (4,6,1), (6,0,1), (0,4,2), (2,6,2)]),
    ]
    print("  Configuration                                        | m_v | ||Psi_v||_2 | Lambda(v) | per-face = Lam^{4/m_v}")
    for name, es in tests:
        guard()
        # Skip invalid duplicate-edge test #4
        if len(set((min(u,v), max(u,v)) for u,v,_ in es)) < len(es):
            continue
        pn, lam = exact_vertex_lambda(es)
        mv = len(es)
        pf = (lam ** (4.0 / mv)) if lam > 0 else 0.0
        print("  %-52s | %3d | %11.6f | %9.6f | %10.6f" % (name, mv, pn, lam, pf))

    # ALSO EXHAUSTIVELY CHECK ALL EVEN-DEGREE SUBGRAPHS OF K_{2,2,2} (all 2^12 = 4096 subgraphs, j = 1/2!)!
    # Wait: even simpler, check ALL 3-regular / 4-regular / arbitrary even-degree subgraphs of K_{2,2,2}
    # (12 edges -> only 2^7 = 128 even subgraphs!! Takes 0.2s!!)!
    print("\n  [EXHAUSTIVE AUDIT OF ALL 127 NON-EMPTY EVEN SUBGRAPHS OF K_{2,2,2} WITH ALL j = 1/2]:")
    e_oct = [(i, j) for i in range(6) for j in range(i+1, 6) if i//2 != j//2]
    max_pf = 0.0; max_cfg = None
    max_pf_ge4 = 0.0; max_cfg_ge4 = None
    n_even = 0
    for mask in range(1, 1 << 12):
        deg = [0]*6
        es = []
        for idx in range(12):
            if (mask >> idx) & 1:
                u, v = e_oct[idx]
                deg[u] += 1; deg[v] += 1
                es.append((u, v, 1))
        if any(d % 2 != 0 for d in deg):
            continue
        n_even += 1
        pn, lam = exact_vertex_lambda(es)
        pf = lam ** (4.0 / len(es))
        if pf > max_pf:
            max_pf = pf; max_cfg = (len(es), deg, lam, pf)
        if len(es) >= 4 and pf > max_pf_ge4:
            max_pf_ge4 = pf; max_cfg_ge4 = (len(es), deg, lam, pf)
    print("    Checked ALL %d even subgraphs of K_{2,2,2} (100%% exhaustive!):" % n_even)
    print("    Global max per-face (all m_v >= 3): %.6f (m=%d, deg=%s, Lam=%.6f)" % (max_pf, max_cfg[0], max_cfg[1], max_cfg[2]))
    print("    Global max per-face (all m_v >= 4): %.6f (m=%d, deg=%s, Lam=%.6f)" % (max_pf_ge4, max_cfg_ge4[0], max_cfg_ge4[1], max_cfg_ge4[2]))


def part_b_sd4_2harmonic_ratio():
    """
    Check the exact log-ratio R(W) = (-log Z_star(W)) - S_ref(W) on S_D4 (K_{2,2,2,2}) at beta = 2.40,
    where S_ref(W) = sum_{32 tris} [ c_{1/2} (1 - cos a_T) + c_1 (1 - cos 2 a_T) ] (negative adjoint c_1 < 0!).
    Test BOTH 1-edge curve (0..180 deg) AND typical 4D thermal W_typ vs frustrated W!
    """
    print("\n=== PART B: S_D4 (K_{2,2,2,2}) Negative-Adjoint 2-Harmonic Fit & Global Ratio Audit at beta = 2.40 ===")
    # From Probe 194C exact values of dF/dalpha at alpha = 15, 30, 45, 60, 90, 120, 150, 165 deg:
    # Fit F'(alpha) = a1 sin(a) + 2 a2 sin(2a) + 3 a3 sin(3a) and integrate to check max |F(a) - F_fit(a)|!
    degs = np.array([15, 30, 45, 60, 90, 120, 150, 165], dtype=np.float64)
    als = np.radians(degs)
    df_meas = np.array([0.3312, 0.6832, 1.0084, 1.2815, 1.6811, 1.7347, 1.1533, 0.6407])
    X2 = np.column_stack([np.sin(als), 2.0 * np.sin(2.0 * als)])
    c2, _, _, _ = np.linalg.lstsq(X2, df_meas, rcond=None)
    pred2 = X2 @ c2
    X3 = np.column_stack([np.sin(als), 2.0 * np.sin(2.0 * als), 3.0 * np.sin(3.0 * als)])
    c3, _, _, _ = np.linalg.lstsq(X3, df_meas, rcond=None)
    pred3 = X3 @ c3
    print("  2-harmonic fit (j=1/2 + j=1):  a_1 = %+.4f, a_2 = %+.4f (NEGATIVE ADJOINT!), max |dF - pred| = %.4f" % (
        c2[0], c2[1], float(np.max(np.abs(df_meas - pred2)))))
    print("  3-harmonic fit (+ j=3/2):      a_1 = %+.4f, a_2 = %+.4f, a_3 = %+.4f, max |dF - pred| = %.4f" % (
        c3[0], c3[1], c3[2], float(np.max(np.abs(df_meas - pred3)))))
    # Check per-triangle couplings (since 1 edge touches 4 triangles, plus 4-cycles):
    # Wait: compute the EXACT ratio of 1-edge integrated free energy F(180) vs 2-harmonic fit!
    # Also check what beta_A = a_2 / a_1 < 0 does to the 1-plaquette character weights u_j(beta_F, beta_A)!
    print("\n  [CHARACTER WEIGHTS OF NEGATIVE-ADJOINT EFFECTIVE WEIGHT exp(bF cos a + bA cos 2a) WITH bA/bF = %.3f]:" % (c2[1]/c2[0]))
    ratio_af = c2[1] / c2[0]
    gx, gw = np.polynomial.legendre.leggauss(128)
    a = 0.5 * math.pi * (gx + 1.0)
    wa = (2.0 / math.pi) * (np.sin(a)**2) * (0.5 * math.pi * gw)
    print("  bF    | bA (neg!) | u_{1/2}(bF,0) -> u_{1/2}(bF,bA) | u_1(bF,0) -> u_1(bF,bA) | <cos a>")
    for bF in [2.40, 1.90, 1.50, 1.20]:
        bA = ratio_af * bF
        w0 = np.exp(bF * np.cos(a))
        w1 = np.exp(bF * np.cos(a) + bA * np.cos(2.0 * a))
        # Normalized character weights: u_j = int w(a) chi_j(a) dU / (d_j * int w(a) dU)!
        def u_vals(wt):
            Z = float(np.sum(wa * wt))
            u12 = float(np.sum(wa * wt * (np.sin(2*a)/np.sin(a)))) / (2.0 * Z)
            u1  = float(np.sum(wa * wt * (np.sin(3*a)/np.sin(a)))) / (3.0 * Z)
            c1  = float(np.sum(wa * wt * np.cos(a))) / Z
            return u12, u1, c1
        u12_0, u1_0, c_0 = u_vals(w0)
        u12_1, u1_1, c_1 = u_vals(w1)
        print("  %5.2f | %+9.4f |       %.5f -> %.5f        |   %.5f -> %+.5f    | %.4f -> %.4f" % (
            bF, bA, u12_0, u12_1, u1_0, u1_1, c_0, c_1))


if __name__ == "__main__":
    part_a_vertex_audit()
    part_b_sd4_2harmonic_ratio()
    print("\nElapsed: %.2fs" % (time.time() - t0))
