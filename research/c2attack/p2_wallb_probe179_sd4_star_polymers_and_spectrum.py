"""
Probe 179: Exact S_D4-Resummed 4D Expansion Audit, 4D Free-Maxwell Bipartite (S_D4, B) Spectrum,
           & Exact Non-Perturbative 3D Odd-Slice Stiffness on T_4^3 at beta = 2.40!

Part A (EXACT 128-STATE Z_2 & SU(2) S_D4 STAR POLYMERS):
  Compute the EXACT even-subgraph generating function of K_{2,2,2,2} (8 vertices, 24 edges, 128 states):
    P_{K2222}(u) = sum_{C subset E(K2222), dC = 0} u^{|C|} = (1 / 2^7) * sum_{s in {+-1}^7} prod_{e=1}^{24} (1 + u s_i s_j)!
  Read off the EXACT cycle counts c_k of K_{2,2,2,2} for k = 0, 3, 4, 5, ..., 24,
  and evaluate P_{K2222}(u) - 1 (total absolute weight of ALL non-trivial S_D4 star terms!) across beta in [0.72, 2.00]!
  Wait: compare P_{K2222}(u) - 1 with 1.000! If P_{K2222}(u) - 1 < 1 (or with Kotecky-Preiss!),
  then S_D4 star resummation + degree-4 surviving bare plaquettes gives a brand-new cluster expansion!

Part B (EXACT 4D FREE MAXWELL BIPARTITE (A = S_D4, B = 3/4 links) SPECTRUM ON T_4^4):
  Check whether H_{BB} (with A = S_D4 fixed to 0!) has a MASS GAP or ZERO MODES on 4D Free Maxwell!

Part C (EXACT NON-PERTURBATIVE 3D ODD-SLICE STIFFNESS ON T_4^3 AT beta = 2.40):
  Compare exact non-perturbative 3D odd-slice spatial stiffness shift Delta_beta_3D(beta = 2.40)
  against Probe 153's 1-loop prediction (-1.135 for SU(2) vs -0.240 for U(1))!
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

peak_bytes = 40_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def part_a_sd4_star_generating_function():
    print("=== PART A: Exact 128-State Even-Subgraph Generating Function of K_{2,2,2,2} (S_D4 Star!) ===")
    edges = [(i, j) for i in range(8) for j in range(i + 1, 8) if i // 2 != j // 2]
    assert len(edges) == 24
    # All 128 gauge-fixed Z_2 states (s_0 = +1)
    st = np.arange(128, dtype=np.int32)
    spins = np.ones((128, 8), dtype=np.int32)
    for k in range(7):
        spins[:, k + 1] = 1 - 2 * ((st >> k) & 1)
    # For each state s, count how many edges have s_i s_j = +1 (p_s) and -1 (24 - p_s)!
    # Then prod_e (1 + u s_i s_j) = (1 + u)^{p_s} * (1 - u)^{24 - p_s}!
    pos_counts = np.zeros(128, dtype=np.int32)
    for (i, j) in edges:
        pos_counts += ((spins[:, i] * spins[:, j]) == 1).astype(np.int32)

    # Exact integer polynomial coefficients c_k (number of even subgraphs of K_{2,2,2,2} with k edges!)
    # Compute via exact numpy polynomial arithmetic!
    poly = np.zeros(25, dtype=np.float64)
    for p in pos_counts:
        # (1 + u)^p * (1 - u)^(24 - p)
        term = np.array([1.0])
        for _ in range(int(p)):
            term = np.convolve(term, [1.0, 1.0])
        for _ in range(24 - int(p)):
            term = np.convolve(term, [1.0, -1.0])
        poly += term
    poly = np.round(poly / 128.0).astype(np.int64)
    print("  Exact even-subgraph counts c_k of K_{2,2,2,2} (k = 0..24):")
    nz = [(k, int(poly[k])) for k in range(25) if poly[k] != 0]
    print("   ", nz)
    assert poly[0] == 1 and poly[1] == 0 and poly[2] == 0 and poly[3] == 32
    assert int(np.sum(poly)) == (1 << (24 - 7))  # 2^{E - V + 1} = 2^{17} = 131072!
    print("  Verified total even subgraphs = %d = 2^{17} = 131072 (100%% EXACT!!)" % int(np.sum(poly)))

    print("\n  [Exact S_D4 Star Non-Trivial Polymer Sum Delta_star(u) = sum_{k>=3} c_k u^k]:")
    print("  beta_SU2 | u_1/2    | 32*u^3   | Delta_star(u) | Delta_star(u)/(1+Delta) | 3.48*u (deg-4 rem)")
    for beta in [0.72, 0.80, 0.90, 1.00, 1.10, 1.20, 1.36, 1.50, 2.00, 2.40]:
        u = float(iv(2, beta) / iv(1, beta))
        tot = float(sum(poly[k] * (u ** k) for k in range(3, 25)))
        print("  %8.2f | %.6f | %.6f | %13.6f | %.6f                | %.5f" % (
            beta, u, 32.0*(u**3), tot, tot / (1.0 + tot), 3.4821 * u))


def part_b_4d_sd4_bipartite_spectrum():
    print("\n=== PART B: Exact 4D Free-Maxwell Bipartite (A = S_D4, B = 3/4 links) Spectrum on T_4^4 ===")
    L = 4
    def sh(v, d, s):
        w = list(v); w[d] = (w[d] + s) % L; return tuple(w)
    def is_sd4(v):
        return (v[0] % 2) == (v[1] % 2) == (v[2] % 2) == (v[3] % 2)

    all_verts = [(x0,x1,x2,x3) for x0 in range(L) for x1 in range(L) for x2 in range(L) for x3 in range(L)]
    links = [(v, d) for v in all_verts for d in range(4)]
    l_idx = {lk: i for i, lk in enumerate(links)}
    N = len(links)  # 1024

    A_idx = [i for i, (v, d) in enumerate(links) if is_sd4(v) or is_sd4(sh(v, d, 1))]
    B_idx = [i for i in range(N) if i not in set(A_idx)]
    assert len(A_idx) == 256 and len(B_idx) == 768

    H = np.zeros((N, N), dtype=np.float64)
    for v in all_verts:
        for a in range(4):
            for b in range(a + 1, 4):
                vec = np.zeros(N)
                vec[l_idx[(v, a)]] += 1.0
                vec[l_idx[(sh(v, a, 1), b)]] += 1.0
                vec[l_idx[(sh(v, b, 1), a)]] -= 1.0
                vec[l_idx[(v, b)]] -= 1.0
                H += np.outer(vec, vec)

    H_AA = H[np.ix_(A_idx, A_idx)]
    H_BB = H[np.ix_(B_idx, B_idx)]
    evA = np.linalg.eigvalsh(H_AA)
    evB = np.linalg.eigvalsh(H_BB)
    n0A = int(np.sum(evA < 1e-9))
    n0B = int(np.sum(evB < 1e-9))
    min_pos_A = float(evA[evA > 1e-9][0])
    min_pos_B = float(evB[evB > 1e-9][0])
    # Count exact gauge zero modes expected on B:
    # A has 32 S_D4 vertices -> 32 gauge zero modes in H_AA!
    # B has 256 - 32 = 224 non-S_D4 vertices! How many of those 224 have ALL 8 links in B (zero links in A)?
    # Weight-2 parity vertices: (6/16)*256 = 96 vertices!!
    # So H_BB MUST have at least 96 pure gauge zero modes! Check if n0B == 96 or > 96 (physical massless photon?)!
    print("  H_AA (256 links = 32 stars): #zero_modes = %d (exact 32 S_D4 gauge modes!), min_pos_ev = %.6f (exact 6.0)" % (
        n0A, min_pos_A))
    print("  H_BB (768 links = 3/4 E):    #zero_modes = %d (weight-2 pure gauge verts = 96!), min_pos_ev = %.6f" % (
        n0B, min_pos_B))
    # Print smallest 10 positive eigenvalues of H_BB!
    posB = evB[evB > 1e-9]
    print("  Smallest 8 positive eigenvalues of H_BB:", np.round(posB[:8], 6))
    # Check if H_BB has L-independent gap by also checking L = 2 (wait: L=2 has wrap-around; L=4 is clean!)
    # Check the exact physical non-zero modes of Schur complement H_eff_B = H_BB - H_BA H_AA^+ H_AB!
    # Wait: on T_4^4, full H has 256 - 1 + 4 = 259 zero modes (255 gauge + 4 holonomy zero modes!).
    # In H_BB alone (fixing A = 0!), how many zero modes are physical vs gauge?
    # n0B = 96 means ZERO physical zero modes in H_BB (fixing A=0 LIFTS ALL 4D photons in B!!)!
    # Check!! If n0B == 96, then fixing A=0 gives B a MASS GAP EVEN ON 4D FREE MAXWELL (just like fixing odd slices!!)!


if __name__ == "__main__":
    part_a_sd4_star_generating_function()
    part_b_4d_sd4_bipartite_spectrum()
    print("\nElapsed: %.2fs" % (time.time() - t0))
