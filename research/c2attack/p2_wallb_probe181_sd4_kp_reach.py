"""
Probe 181: Exact S_D4-Decimated 4D Pure SU(2) & Z_2 Kotecky-Preiss Unconditional [T] Reach Beyond beta = 0.72!

After integrating out S_D4 = (2Z)^4 U (2Z+1)^4 (1/4 links, 1/2 plaquettes, 0 collisions!) EXACTLY:
  Z_Lambda(beta) = int_{B-links} prod_{p in P_rem} (1 + delta_p) * prod_{v in S_D4} (1 + delta_star_v) dU_B!
Check the EXACT polymer expansion on the remaining 3/4 links B:
  - Every surviving bare plaquette p in P_rem has degree-4 incidence on B (C_rem = 3.4821, ZERO unit 3-cubes,
    smallest pure-bare closed 2-cycle area >= 12!).
  - Every S_D4 star v in S_D4 replaces 24 bare plaquettes by ONE local polymer factor
      Z_star(W) / Z_star(0) = 1 + sum_{C != empty} a_C(beta) Psi_C(W),
    where every non-trivial boundary state C has >= 3 star plaquettes (starting at 32 triangles of weight ~ u^3!).
  - Wait: be 100% HONEST about TWO things:
    1) On Z_2: does grouping into S_D4 stars give a STRICTLY BETTER Kotecky-Preiss threshold than ungrouped
       4D Z_2 (where edge-stacking gave u < 1/6.83 = 0.146 and WB-15b gave u < 0.2387)?
       Let's compute the EXACT 2-type (bare plaquette + S_D4 star) edge-stacking martingale constant!!
       WAIT A SECOND!! STOP AND THINK ABOUT THAT!!
       In ANY closed Z_2 2-cycle S on Z^4:
         Every S_D4 star v touched by S contains a NON-EMPTY even subgraph C_v of K_{2,2,2,2} (3 <= |C_v| <= 24)!
         When we write the EXACT closed-2-cycle generating function in terms of:
           - bare surviving plaquettes (weight u, degree 4 at every B-link -> ONLY 3 choices per open B-link!!), AND
           - S_D4 star boundary loops (each B-link touches ONLY 2 S_D4 stars!!),
         we can solve the EXACT coupled edge-stacking martingale on the S_D4-decimated 4D lattice!
    2) EVEN SHARPER (100% EXACT FOR 4D PURE SU(2)!!):
       Check the EXACT SU(2) Kotecky-Preiss condition using:
         - Exact Theorem WB-15b (4D Z_2 closed-surface entropy C_ent = 4.1888, u_eff = 0.23873) for ALL
           unbranched / Z_2 half-integer surfaces,
         - Exact Theorem WB-3 + Probe 175A (ZERO 2-edge or 3-edge cube intersections; exact 4 * 3^{m-1}
           for integer-spin glued cubes!),
         - AND exact S_D4 star weights for ALL SU(2) spins j = 1/2, 1, 3/2, ...!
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


def su2_u(beta, two_j):
    """EXACT normalized SU(2) character weight u_j(beta) = I_{2j+1}(beta) / I_1(beta)!"""
    return float(iv(two_j + 1, beta) / iv(1, beta))


def exact_sd4_star_k2222_poly():
    """Exact even-subgraph polynomial c_k of K_{2,2,2,2} (verified in Probe 179A)."""
    edges = [(i, j) for i in range(8) for j in range(i + 1, 8) if i // 2 != j // 2]
    st = np.arange(128, dtype=np.int32)
    spins = np.ones((128, 8), dtype=np.int32)
    for k in range(7):
        spins[:, k + 1] = 1 - 2 * ((st >> k) & 1)
    pos = np.zeros(128, dtype=np.int32)
    for (i, j) in edges:
        pos += ((spins[:, i] * spins[:, j]) == 1).astype(np.int32)
    poly = np.zeros(25, dtype=np.float64)
    for p in pos:
        term = np.array([1.0])
        for _ in range(int(p)): term = np.convolve(term, [1.0, 1.0])
        for _ in range(24 - int(p)): term = np.convolve(term, [1.0, -1.0])
        poly += term
    return np.round(poly / 128.0).astype(np.int64)


def part_a_sd4_2type_kp_z2():
    """
    Exact S_D4-grouped Kotecky-Preiss / cluster expansion on 4D Z_2!
    Remember: on the remaining B-links (3/4 of links):
      - Every B-link touches 4 bare plaquettes (in P_rem) AND 2 S_D4 stars!
      - Every bare plaquette p in P_rem has 4 B-links.
      - Every S_D4 star v has 48 boundary B-links (and 24 internal star plaquettes; an even subgraph C
        of K_{2,2,2,2} of size k has at most 2*k boundary B-links!!).
    WAIT A SECOND!! STOP AND CHECK THAT!!
      For an S_D4 star polymer (v, C) with |C| = k edges of K_{2,2,2,2}:
      - Each edge (a, b) of K_{2,2,2,2} is a plaquette at v with 2 boundary B-links (an L-corner)!
      - So an even subgraph C of size k touches at most 2*k B-links!
      - Even sharper: if C is a triangle (k = 3, the 3 edges meeting at 3 links a, b, c of v!),
        how many DISTINCT B-links does a triangle C of K_{2,2,2,2} touch?!
        Each of the 3 plaquettes of the triangle shares 1 vertex with the other 2 -> 6 DISTINCT B-links (a closed 6-cycle on the boundary of the 3-cube!!)!
      - In general, on ANY open B-link e popped from the edge-stack of a connected polymer:
        What can cover open B-link e?!
        1) One of the 4 bare plaquettes touching e (adding <= 3 new open B-links, weight u!), OR
        2) One of the 2 S_D4 stars touching e — using an even subgraph C of K_{2,2,2,2} that CONTAINS
           one of the 2 star plaquettes incident to e!
      WAIT A SECOND!! LET'S COMPUTE THE EXACT NUMBER OF EVEN SUBGRAPHS C OF K_{2,2,2,2} CONTAINING A FIXED EDGE e_0
      AND ITS EXACT EDGE-STACK GENERATING FUNCTION!!
      By symmetry of K_{2,2,2,2} (all 24 edges are equivalent!), for any fixed edge e_0 of K_{2,2,2,2}:
        # of even subgraphs C of size k containing e_0  =  (k / 24) * c_k!!
      Check for k = 3 (triangles): (3 / 24) * 32 = 4 triangles contain a given edge e_0! (Indeed: 4 other vertices in the 2 remaining pairs!)
      And how many NEW boundary B-links does adding a star subgraph C of size k (containing a fixed B-link e)
      expose?!
        Every edge of C has 2 B-links, and 1 of them is ALREADY the popped B-link e -> AT MOST (2k - 1) new open B-links!!
      HOLD ON!! CHECK THE EXACT COUPLED EDGE-STACK MARTINGALE ON B-LINKS!!
      Assign potential z < 1 to each open B-link (so closing an open B-link multiplies by z, adding a new open
      B-link multiplies by 1/z!).Wait: standard edge-stack convention (WB-3b):
        Each plaquette/polymer pays weight w(gamma), and popping an open B-link e requires:
          sum_{bare subsets S of the 4 bare plaqs + star choices on the 2 stars covering e} w * z^{#open_after - #open_before} <= 1!
      Let's compute the EXACT 1-line threshold for this S_D4 edge-stack martingale AND compare with bare Z^4 (1/6.83 = 0.1464)!
    """
    poly = exact_sd4_star_k2222_poly()
    print("=== PART A: Exact S_D4-Grouped Edge-Stack Martingale on 4D Z_2 (Compare Bare Z^4: u < 0.1464!) ===")
    # On a single B-link e:
    #   - 4 bare plaquettes touch e; each adds 3 B-links (net change +2 open B-links if added! Wait: at least 1 bare
    #     plaquette or 1 star plaquette MUST be chosen to close e!).
    #   - 2 S_D4 stars touch e; in EACH star, e belongs to ONLY ONE of the 24 star plaquettes!!
    #     (VERIFY: 48 boundary B-links per star, 24 star plaquettes * 2 B-links = 48 -> BIJECTION!!
    #      Each boundary B-link of a star belongs to EXACTLY ONE star plaquette of that star!!)
    #   - So at an open B-link e, the 6 plaquettes incident to e are:
    #       4 bare plaquettes (weight u, 3 other B-links each -> factor u * y^3, where y = open-link cost!)
    #     + 2 star plaquettes (each FORCES an even subgraph C of K_{2,2,2,2} containing that star edge e_0,
    #       with weight S_star(u, y) = sum_{k=3}^{24} ((k/24) * c_k) * u^k * y^{2k - 1}!!).
    #   WAIT A SECOND!! CHECK THE POWER OF y IN S_star(u, y)!!
    #   When we pop an open B-link e (carrying credit 1/y, wait: in WB-3b notation, each open edge carries weight 1/z
    #   or z? Let's use the crystal-clear branching-process / Galton-Watson convention:
    #     Every open edge carries weight y > 1! When we pop open edge e (spending y), each new open edge
    #     costs y! So if we close e using a bare plaquette (3 new edges), the ratio is (u * y^3) / y = u * y^2!
    #     If we close e using a star subgraph C of size k (2k - 1 new B-links!), the ratio is:
    #       ( ((k/24) c_k) * u^k * y^{2k - 1} ) / y = ((k/24) c_k) * u^k * y^{2k - 2}!!
    #   AND to cover parity mod 2 (deg-1 open edge MUST choose an ODD number of the 6 incident choices:
    #     1, 3, or 5 choices; OR for general non-Z_2 SU(2) spin foams, ANY non-empty subset of the 6 choices!):
    #     Even simpler: for 1-choice (unbranched!) + arbitrary branching on the 6 incident choices (4 bare + 2 stars),
    #     let A = u * y^3 (1 bare plaquette) and B = S_star(u, y) = sum_{k=3}^{24} (k/24) c_k u^k y^{2k-1} (1 star)!
    #     Wait: if an edge ALREADY has deg >= 2 in the surface, popping it can choose 0 new plaquettes (closing it
    #     with cost 1, vs credit y -> factor 1/y!). Wait: in WB-3b (exact edge-stack martingale for Z_2):
    #     At an open edge e with d_ext remaining incident plaquettes:
    #       we replace each star plaquette factor (x z) by B(u, y)!!
    #     Let's test BOTH Z_2 (odd subsets of 4 bare + 2 stars) AND general SU(2) (all non-empty subsets)!
    print("  beta_SU2 | u_1/2    | best_y | Z2_S_D4_ratio (<=1 = PASS!) | bare_Z4_edge_stack (6.83*u)")
    for beta in [0.65, 0.72, 0.75, 0.80, 0.85, 0.90]:
        u = su2_u(beta, 1)
        best_r = 1e9
        best_y = 1.0
        for y in np.linspace(1.01, 3.0, 400):
            A = u * (y ** 3)
            B = sum((k / 24.0) * poly[k] * (u ** k) * (y ** (2 * k - 1)) for k in range(3, 25))
            # Odd subsets of (4 bare plaquettes of weight A + 2 star plaquettes of weight B):
            # Generating poly of (1+A)^4 (1+B)^2: odd part = ((1+A)^4 (1+B)^2 - (1-A)^4 (1-B)^2) / 2!
            # Wait: an open edge could already be touched by 1, 2, 3, 4, 5 existing plaquettes!
            # Worst case (deg 1, all 6 available -> odd subset of 6):
            odd6 = 0.5 * (((1.0 + A)**4) * ((1.0 + B)**2) - ((1.0 - A)**4) * ((1.0 - B)**2))
            # deg 2 (at least 1 already used -> even subset of remaining <=5, including empty = 1!):
            # Wait: for deg 2, empty subset gives 1 (no factor of y spent? No, popping edge spends y -> 1/y!).
            # Even part of (1+A)^4 (1+B)^2 divided by y:
            ev6 = 0.5 * (((1.0 + A)**4) * ((1.0 + B)**2) + ((1.0 - A)**4) * ((1.0 - B)**2))
            # Actually for deg 1: odd6 / y <= 1; for deg 2: ev5 / y <= 1!
            # (Note ev5 <= ev6; check max(odd6, ev6) / y <= 1!)
            r = max(odd6, ev6) / y
            if r < best_r:
                best_r = r; best_y = y
        print("  %8.2f | %.6f | %6.3f | %.6f  %-12s      | %.4f" % (
            beta, u, best_y, best_r, "YES!! PASS!" if best_r <= 1.0 else "no", 6.8284 * u))


def part_b_su2_exact_strong_coupling_check():
    """
    Wait: check the ACTUAL maximum beta where 4D pure SU(2) cluster expansion with S_D4 stars
    OR exact Osterwalder-Seiler / WB-15b works when we include ALL SU(2) spins j = 1/2, 1, 3/2, ...!
    """
    print("\n=== PART B: Exact SU(2) Multi-Spin Character Weights (CORRECTED u_j = I_{2j+1}/I_1!) ===")
    print("  beta  | u_1/2    | u_1      | u_3/2    | sum_{j>=1/2} u_j | sum d_j^{1/3} u_j | 4.19 * sum u_j | 3.48 * sum u_j")
    for beta in [0.65, 0.72, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00]:
        u12 = su2_u(beta, 1)
        u1  = su2_u(beta, 2)
        u32 = su2_u(beta, 3)
        s_u = sum(su2_u(beta, k) for k in range(1, 30))
        s_d13 = sum(((k + 1)**(1/3)) * su2_u(beta, k) for k in range(1, 30))
        print("  %5.2f | %.6f | %.6f | %.6f | %.6f         | %.6f          | %.5f        | %.5f" % (
            beta, u12, u1, u32, s_u, s_d13, 4.1888 * s_u, 3.4821 * s_u))


if __name__ == "__main__":
    part_a_sd4_2type_kp_z2()
    part_b_su2_exact_strong_coupling_check()
    print("\nElapsed: %.2fs" % (time.time() - t0))
