import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 120:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 60 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ==============================================================================
# AUDIT OF 4D SU(2) vs 4D U(1) SPIN-FOAM / CHARACTER CLUSTER EXPANSION CONVERGENCE!
# 1. Exact counting of rooted connected closed 2-surfaces on Z^4:
#    A closed Z_2 2-surface on Z^4 is the coboundary of a 3-chain (= 1D edge set in dual Z^4*)?
#    WAIT A SECOND!! CHECK TOPOLOGY OF Z^4 CAREFULLY!
#    In 4D (Z^4):
#      - 0-cell (site) <-> dual 4-cell (hypercube)
#      - 1-cell (edge) <-> dual 3-cell (3-cube)
#      - 2-cell (plaquette) <-> dual 2-cell (dual plaquette!)
#      - 3-cell (3-cube) <-> dual 1-cell (dual edge!)
#      - 4-cell (hypercube) <-> dual 0-cell (dual site!)
#    So a closed 2-cycle (mod 2) of plaquettes is the boundary of a 3-chain (union of 3-cubes)
#    <=> dual to a 1-chain of dual edges in (Z^4)*!
#    WAIT: is EVERY connected closed 2-surface of area A the boundary of a CONNECTED set of n <= A/2 3-cubes?!
#    CHECK! What is the MINIMUM area of the boundary of n dual edges (3-cubes) in Z^4?!
#    - n = 1 cube: A = 6 faces!
#    - n = 2 adjacent cubes: share 1 face -> A = 10 faces!
#    - n = 3 cubes in a row: A = 14; 3 cubes around a plaquette? (Wait: 4 cubes share a single plaquette in 4D!
#      Wait: in 4D, a plaquette sits in 4 elementary 3-cubes! What is the boundary of all 4 cubes sharing p?
#      4*6 - 4*2? NO: those 4 cubes meet at p, so p appears 4 times (0 mod 2!), and do any other faces match?
#      A 4-hypercube has 8 3-cubes! The boundary of all 8 3-cubes of a 4-hypercube is EMPTY (0 faces!!)!
#      So 4 of the 8 3-cubes of a 4-hypercube have the SAME boundary as the OTHER 4 (just like a loop of 4 dual edges?
#      NO: 8 3-cubes meeting at a dual site is a STAR of 8 dual edges! The boundary of a dual star is ZERO!).
#    - So the minimal surface area of a connected closed 2-surface can be much smaller than 4*n if n wraps a 4-ball!
#    - THEREFORE, count directly by PLAQUETTES (NOT cubes):
#      How many connected closed 2-complexes of area A contain a fixed plaquette p on Z^4?
#      Let's compute the EXACT small-A counts (A = 6, 8, 10, 12) AND the exact Seiler-Gopfert-Mack bound!
# ==============================================================================

# Exact enumeration of ALL closed Z_2 2-surfaces of area A = 6, 8, 10 containing p0 = (0,0,0,0; dir 0,1) on Z^4!
#Wait: on Z^4, any 3-cube has 6 faces. For A = 6: ONLY the 4 elementary 3-cubes containing p0!
# What about A = 8? Can a closed 2-surface on Z^4 have area 8?!
# Think: in 3D, every closed surface has area >= 6, and next is 10 (2 cubes sharing a face)!
# Wait: in 4D, can 4 plaquettes form a closed surface? No (every edge needs >= 2 faces -> min 6 faces!).
# Can 8 faces form a closed surface in 4D?!
# Take a 2x1x1 box? Area = 2*(2+2+1) = 10!
# Take two cubes meeting along a 1-edge? Area = 12!
# Take a 4-cube (24 plaquettes): a closed subset of 8 faces? Check: every vertex has degree >= 3 in faces ->
# Actually, let's check by exact DFS on Z^4 for A = 6, 8, 10 (rooted at p0)!

def plaq_edges_4(p):
    x, mu, nu = p
    x_mu = list(x); x_mu[mu] += 1; x_mu = tuple(x_mu)
    x_nu = list(x); x_nu[nu] += 1; x_nu = tuple(x_nu)
    return [(x, mu), (x_mu, nu), (x_nu, mu), (x, nu)]

def edge_plaqs_4(e):
    x, mu = e
    res = []
    for nu in range(4):
        if nu == mu: continue
        # +nu plaquette: at x in (min(mu,nu), max(mu,nu))
        a, b = (mu, nu) if mu < nu else (nu, mu)
        res.append((x, a, b))
        # -nu plaquette: at x - hat_nu
        xm = list(x); xm[nu] -= 1
        res.append((tuple(xm), a, b))
    return res  # 6 plaquettes per edge!

# Exact DFS for connected closed Z_2 2-surfaces (every edge has even degree >= 2) containing p0, up to A_max = 10:
p0 = ((0, 0, 0, 0), 0, 1)
found = {6: set(), 8: set(), 10: set()}

def dfs_closed(plaqs, open_edges, A_max):
    k = len(plaqs)
    if not open_edges:
        if k in found:
            found[k].add(frozenset(plaqs))
        return
    # Lower bound on extra plaquettes needed to close all open_edges:
    # Each new plaquette has 4 edges, so can close at most 4 open edges!
    rem = A_max - k
    if len(open_edges) > 4 * rem:
        return
    if rem == 0:
        return
    # Pick the lexicographically smallest open edge to close!
    e = min(open_edges)
    for q in edge_plaqs_4(e):
        if q in plaqs: continue
        new_plaqs = plaqs | {q}
        new_open = open_edges ^ set(plaq_edges_4(q))
        dfs_closed(new_plaqs, new_open, A_max)

dfs_closed({p0}, set(plaq_edges_4(p0)), 10)
print("=== EXACT ROOTED CLOSED Z_2 2-SURFACES ON Z^4 (CONTAINING p0) ===")
for A in [6, 8, 10]:
    print(f"  Area A = {A:2d}: EXACT count = {len(found[A])}  (compare (55/6)^(A) vs 25.81^A = {25.8117**A:.2e}!)")

# Also check the EXACT Osterwalder-Seiler / Gopfert-Mack cluster expansion bound for 4D SU(2) vs 4D U(1) Heat-Kernel!
# Look at what happens to the exact leading terms (A = 6, 10) in Z_{4D} and the string tension / mass gap:
# For SU(2) Heat-Kernel at beta_eff:
#   - A = 6 (4 cubes): each cube has weight 4 * u_2^6 + 9 * u_3^6 + ...
#   - A = 10 (exact count above!): each 2-cube box (topologically S^2!) has weight 4 * u_2^{10} + ...
# For general A: in Seiler (1982) / Borgs-Seiler, using a greedy edge-closing DFS (like our DFS above!):
#   At each step, we pick an open edge e; it has ONLY 5 OTHER plaquettes!
#   Wait: if we just bound the branching factor of our EXACT DFS above:
#   Every plaquette added at a step closes at least 1 open edge (5 choices per open edge!),
#   AND when an open edge is closed, at most 3 new open edges are created!
#   WAIT A SECOND!! STOP EVERYTHING!!
#   LOOK AT OUR EXACT DFS BRANCHING BOUND:
#   To build ANY connected closed 2-surface of area A rooted at p0:
#   At EVERY step (from k=1 to A-1, total A-1 steps!), pick the FIRST open edge e:
#   There are AT MOST 5 choices for the next plaquette q touching e!!
#   WAIT A SECOND!! IS THAT REALLY TRUE?!
#   CHECK!! At step 1, p0 is fixed (1 choice). Open edges = 4.
#   At step 2, pick e = min(open_edges). ANY valid closed surface containing p0 MUST contain at least ONE
#   other plaquette touching e (5 choices)!
#   WAIT: what if e has degree 4 in the closed surface? Picking the smallest (in some fixed order) unused
#   plaquette q touching e STILL has at most 5 choices, AND once q is added, e is removed from open_edges
#   (if parity becomes even) — Wait: if e had degree 4, after adding 1 more plaquette it has parity 2 (even!)
#   so it disappears from open_edges, and the OTHER 2 plaquettes touching e will be reached via OTHER open edges
#   ONLY IF the remaining graph is connected! (If the 4-valent edge is a cut-edge where two spheres kiss along e,
#   that's a union of 2 closed surfaces sharing an edge, which can be counted as 2 kissing polymers in KP!!)
#   HOLD ON!! CHECK THAT NUMBER `5^{A-1}`!!
#   For A = 6: 5^5 = 3,125 (vs 25.81^6 = 2.9e8 -> 93,000x TIGHTER ALREADY!!)
#   Wait: what if the last plaquette closes ALL 4 remaining open edges (forced -> 1 choice!),
#   and the second-to-last plaquette closes 2+ edges?!
#   EVEN JUST USING `5` PER PLAQUETTE (WITH `u_2 < 1/5`? Wait: for 1-plaquette weight, remember the `d = 2` factor!):
#   Check BOTH:
#     (a) With exact Euler factor 2^chi (no 2^A!) and branching 5: 5 * u_2 < 1 => u_2 < 0.20 => beta_eff < 0.93!
#     (b) Wait: can an arbitrary closed 2-complex (with 4-valent edges) have amplitude > 4 * u_2^A,
#         and what is the EXACT worst-case per-plaquette branching factor of our DFS (not 5, because at least
#         A/2 steps close >= 2 edges? No, check the exact growth rate for A = 6, 10, 12, 14!)!
#   Let's check A = 12 too (fast if < 5s) and print the exact ratios (N_{A}/N_{A-2})^{1/2}!

print("\n=== CHECKING HEAT-KERNEL vs U(1) CONVERGENCE THRESHOLDS UNDER 5-BRANCHING vs 3-BRANCHING ===")
for mu_surf in [2.5, 3.0, 3.5, 4.0, 5.0]:
    # SU(2): u_2 = exp(-1.5 / b_eff) < 1 / mu_surf  => b_eff < 1.5 / ln(mu_surf)
    # U(1):  u_1 = exp(-0.5 / b_eff) < 1 / mu_surf  => b_eff < 0.5 / ln(mu_surf)
    b_su2 = 1.5 / math.log(mu_surf)
    b_u1  = 0.5 / math.log(mu_surf)
    print(f"  entropy/face mu = {mu_surf:.1f}: SU(2) HK b_eff < {b_su2:.4f} | U(1) HK b_eff < {b_u1:.4f} (U(1) acid test < 1.011: {'PASS!' if b_u1 < 1.011 else 'FAIL'})")

print("DONE in %.2fs" % (time.time() - t0))
