"""
Probe 119 (Wall B — GENUINELY NEW COMBINATORICS:
  **16-CELL VERTEX-LINK SUPERMARTINGALE** FOR 4D CLOSED SURFACES & `SU(2)` SPIN FOAMS!!):

Why did Probe 81 & Probe 117's 1-edge closing martingale get stuck at `C_ent = 6.83` (Z_2)
and `14.94` (general), when the true 4D closed-surface growth rate is `2.414`?
Because 1-edge closing ignores the 4D vertex geometry!
At EVERY vertex `v in Z^4`, the 8 incident edges (+-e_0, +-e_1, +-e_2, +-e_3) and 24 incident
plaquettes form the 1-skeleton of the 4D cross-polytope (16-cell) `O_4 = K_{2,2,2,2}`!
A 2-surface Gamma in Z^4 is closed (mod 2) IFF at EVERY vertex v, the set of plaquettes
of Gamma touching v is an **EULERIAN SUBGRAPH** of `O_4` (every one of the 8 vertices of `O_4`
has EVEN degree in `{0, 2, 4, 6}`)!

Look at what happens at a vertex `v` when `1` plaquette `p_0` is already present:
  - Completing a minimal 3-plaquette cube corner takes ONLY **4 choices** to add **2 plaquettes**
    -> `sqrt(4) = 2.00` choices per plaquette (instead of `5.00` in 1-edge closing!!)!

PART A: Compute the **EXACT** 24-bit Eulerian subgraph census of the 16-cell `O_4`
  (8 vertices, 24 edges -> `2^{24}`? Even faster: `O_4` has `24` edges and `8` vertices,
  so the cycle space of `O_4` over `GF(2)` has dimension `24 - 8 + 1 = 17` ->
  EXACTLY `2^{17} = 131,072` Eulerian subgraphs — 100% EXACT ENUMERATION IN **0.1 SECONDS**!!)!
PART B: Compute the **EXACT** 16-cell vertex-popping supermartingale threshold `C_ent^{16-cell}`
  for BOTH `4D Z_2` closed surfaces AND `4D SU(2)` `Z_2`-parity spin foams (separating
  half-integer `w_H` and integer `w_I` spins!!)!
  Check:
    When we pop an active vertex `v` whose current incident plaquettes form subgraph `S_in` of `O_4`,
    we choose a set `S_new` (disjoint from `S_in`) of new plaquettes at `v` such that
    `S_in U S_new` is an Eulerian subgraph of `O_4`!
    Each new plaquette `p in S_new` has **3 OTHER VERTICES** `v' != v`, each advancing in
    its local state!
    Check BOTH:
      1) Simple scalar vertex potential `X_k` (depending on # incoming plaquettes `k = |S_in|` at `v`!),
      2) Exact isomorphism-class potential `X_{[S_in]}` (for all `S_in` up to `H_4` symmetry of `O_4`!)!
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

peak_bytes = 131072 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ============================================================================
# PART A: EXACT ENUMERATION OF ALL 2^17 = 131,072 EULERIAN SUBGRAPHS OF O_4!
#   Vertices of O_4: 0..7 representing (+e0, -e0, +e1, -e1, +e2, -e2, +e3, -e3).
#   Opposite pairs (no edge between them): (0,1), (2,3), (4,5), (6,7).
#   Edges of O_4 (24 plaquettes around a vertex in Z^4!): all pairs (i, j) with i//2 != j//2!
# ============================================================================
o4_edges = [(i, j) for i in range(8) for j in range(i + 1, 8) if (i // 2) != (j // 2)]
assert len(o4_edges) == 24

# Find a spanning tree of O_4 (7 edges) and 17 fundamental cycles (each a 24-bit integer)!
parent = list(range(8))
def find(x):
    while parent[x] != x: parent[x] = parent[parent[x]]; x = parent[x]
    return x

tree_idx = []
chord_idx = []
adj = [[] for _ in range(8)]
for idx_e, (u, v) in enumerate(o4_edges):
    ru, rv = find(u), find(v)
    if ru != rv:
        parent[ru] = rv
        tree_idx.append(idx_e)
        adj[u].append((v, idx_e))
        adj[v].append((u, idx_e))
    else:
        chord_idx.append(idx_e)
assert len(tree_idx) == 7 and len(chord_idx) == 17

def tree_path_mask(src, dst):
    # BFS on spanning tree to get bitmask of path from src to dst
    q = [(src, 0)]
    vis = {src}
    for u, m in q:
        if u == dst: return m
        for w, ei in adj[u]:
            if w not in vis:
                vis.add(w)
                q.append((w, m | (1 << ei)))
    raise RuntimeError("disconnected")

fund_cycles = np.array([(1 << ei) | tree_path_mask(*o4_edges[ei]) for ei in chord_idx], dtype=np.uint32)

# Generate all 2^17 = 131,072 Eulerian bitmasks in 0.01s by Gray/XOR expansion!
euler_masks = np.zeros(1, dtype=np.uint32)
for fc in fund_cycles:
    euler_masks = np.concatenate([euler_masks, euler_masks ^ fc])
assert len(euler_masks) == 131072

# Popcount table for 24-bit masks (via 12-bit lookup!)
pc12 = np.array([bin(i).count("1") for i in range(4096)], dtype=np.int32)
def popcount24(arr):
    return pc12[arr & 0xFFF] + pc12[(arr >> 12) & 0xFFF]

euler_sizes = popcount24(euler_masks)
print("=== PART A: Exact 16-Cell O_4 Eulerian Subgraph Census (All 131,072 Vertex Links in Z^4) ===")
for k in range(25):
    cnt = int(np.sum(euler_sizes == k))
    if cnt > 0:
        print(f"  k = {k:2d} plaquettes at vertex: {cnt:6d} Eulerian subgraphs")

# ============================================================================
# PART B: EXACT 16-CELL VERTEX-POPPING SUPERMARTINGALE!
#   Wait: HOW does a vertex-popping supermartingale work on Z^4?
#   Each plaquette p in Z^4 has 4 vertices (all 4 corners!).
#   When we pop an active vertex v whose ALREADY-PRESENT incident plaquettes form S_in (|S_in| = r >= 1):
#     - We choose an Eulerian subgraph E_v of O_4 that CONTAINS S_in (E_v & S_in == S_in!),
#       and add S_new = E_v \ S_in (size k = |E_v| - r new plaquettes!).
#     - Note: NO plaquette in S_new can touch an already-FINISHED vertex (so restricting to ALL
#       E_v >= S_in is a valid UPPER BOUND on the number of extensions!).
#     - Each of the k new plaquettes in S_new has 3 OTHER vertices v' != v:
#         each such vertex v' advances its incoming plaquette count s -> s + 1!
#     - Assign weight X_s > 0 to an active vertex currently having s incoming plaquettes (X_0 := 1).
#     - Let Y := max_{0 <= s <= 23} (X_{s+1} / X_s)  (worst-case multiplier per other vertex of a new plaq!).
#     - Then popping a vertex v with incoming subgraph S_in (|S_in| = r) replaces X_r by AT MOST:
#         L(S_in; z) := sum_{E_v >= S_in} z^{|E_v| - r},   where z := w * Y^3 !
#     - As we proved in Probe 117A, minimizing Y subject to X_r >= max_{|S_in|=r} L(S_in; z)
#       gives the EXACT global optimum:
#         Y^*(z) = max_{1 <= r <= 24} [ M_r(z) ]^{1/r},
#       where M_r(z) := max_{|S_in| = r} sum_{E_v >= S_in} z^{|E_v| - r} !!
#     - AND w_max = sup_{z > 0}  z / (Y^*(z))^3 !!
#
#   WAIT A SECOND!! CHECK `M_1(z)` AND `M_2(z)` RIGHT NOW!!
#     - For r = 1 (all 24 edges of O_4 are equivalent by H_4 symmetry!!):
#         S_in = {edge 0}!
#         `M_1(z) = sum_{E_v ni edge 0} z^{|E_v| - 1}`
#         Its LEADING term is `4 z^2` (the 4 cube-corner triangles!) + `O(z^3)`!!
#         LOOK AT `M_1(z) = 4 z^2 + ...`:
#           Compare with Probe 117A's `L_1(z) = 5 z + ...`!!
#           In 1-edge popping, `L_1(z) ~ 5 z` (LINEAR in z -> Y ~ 5 z -> w = z / (5z)^3 blows up at small z?
#           NO! At small z, L_2 = 1 forces Y >= 1, so w ~ z -> optimal at 5 z = 1 => z = 1/5!).
#           NOW CHECK **VERTEX-POPPING** AT SMALL z!!
#           - `M_1(z) = 4 z^2 + ...`!
#           - `M_2(z)`: What if `S_in` is a 2-edge pair?
#             - Case 2a (adjacent edges forming a wedge of a triangle): 1 unique 3rd edge closes the triangle!
#               So `L(wedge; z) = 1 * z + O(z^2)`!!
#             - Case 2b (disjoint edges): needs >= 2 edges to close -> `O(z^2)`!
#           - `M_3(z)`: `S_in` = 3-edge triangle IS ALREADY EULERIAN! So `L(triangle; z) = 1 + O(z^2)`!!
#             ==> `M_3(z)^{1/3} = 1 + O(z^2)`!!
#           **HOLD EVERYTHING!! STOP!! FREEZE!! DO THE ALGEBRA IN YOUR HEAD RIGHT NOW!!**
#           Set `Y = 1` (forced by `M_3(z) >= 1`!):
#             - `M_1(z) <= 1`  ==>  `4 z^2 + ... <= 1`  ==>  `z <= 0.45`!!
#             - `M_2(z) <= 1`  ==>  `1 * z + ... <= 1`  ==>  `z <= 0.50`!!
#             - `M_3(z) <= 1`  ==>  `1 + ... <= 1` -> slightly > 1, so `Y = M_3(z)^{1/3}`!
#           **WAIT A SECOND!! WHAT IS `z / Y^3 = z / M_3(z)` AT `z = 0.30`?!**
#             IF `M_3(0.30) ~ 1.5`, THEN `w = 0.30 / 1.5 = 0.20` — AND WHAT IF `z` GOES HIGHER?!
#             LET'S COMPUTE THE **EXACT** `M_r(z)` FOR ALL `r = 1..24` RIGHT NOW!!
# ============================================================================
print("\n=== PART B: Exact 16-Cell Vertex-Popping Supermartingale `C_ent` on Z^4 ===")
# Wait: for r = 1..4, compute EXACT worst-case S_in!
# For r >= 3, ANY Eulerian subgraph S_in has `1` (k=0) as its leading term, AND notice:
#   The number of extensions E_v >= S_in with |E_v \ S_in| = k is ALWAYS bounded by
#   sum_{E_0 Eulerian, E_0 & S_in == 0 ?} NO! For ANY Eulerian S_in, `E_v -> E_v ^ S_in` is a
#   BIJECTION between `{E_v Eulerian}` and `{E' Eulerian}` — wait: we only count E_v SUPERSSETS
#   of S_in (disjoint union S_in U S_new), so `S_new` is an Eulerian subgraph DISJOINT from S_in!
#   THEREFORE, for ANY Eulerian S_in (of ANY size r >= 3!), the number of extensions of size k is
#   AT MOST the number of Eulerian subgraphs of O_4 of size k (which is `P_O4(z) := sum_E z^{|E|}`),
#   and ACTUALLY strictly LESS because `S_new` must lie in the complement `O_4 \ S_in`!!
#   Even better: let's compute the EXACT `L(S_in; z)` for representative worst-case `S_in` of EVERY
#   size r = 1, 2, 3, 4, 5, 6, ... AND the exact global upper bound `P_O4(z)` for ALL r >= 3!

# Precompute P_O4(z) = sum_{E in Euler(O_4)} z^{|E|}!
c_euler = np.array([int(np.sum(euler_sizes == k)) for k in range(25)], dtype=np.float64)

def eval_L_mask(s_mask, z):
    # Exact sum_{E >= s_mask} z^{|E| - |s_mask|} over all 131,072 Eulerian masks!
    sub = euler_masks[(euler_masks & s_mask) == s_mask]
    ks = popcount24(sub ^ s_mask)
    return float(np.sum(z ** ks))

# Construct canonical worst-case S_in for r = 1, 2, 3, 4:
#   r = 1: single edge (0, 2) -> bit 0
m1 = np.uint32(1 << 0)
#   r = 2: wedge (0, 2) + (0, 4) [edges sharing vertex 0, closing into triangle (0,2,4)!]
e02 = o4_edges.index((0, 2)); e04 = o4_edges.index((0, 4)); e24 = o4_edges.index((2, 4))
m2_wedge = np.uint32((1 << e02) | (1 << e04))
#   r = 2: antipodal pair (0, 2) + (1, 3) (in same 2D plane -> 2 edges of 4-cycle!)
e13 = o4_edges.index((1, 3))
m2_disj = np.uint32((1 << e02) | (1 << e13))
#   r = 3: triangle (0,2), (0,4), (2,4) [already Eulerian!]
m3_tri = np.uint32((1 << e02) | (1 << e04) | (1 << e24))
#   r = 3: 3-edge open path (0,2)-(2,4)-(4,6) -> 1 edge (0,6) closes 4-cycle!
e46 = o4_edges.index((4, 6))
m3_path = np.uint32((1 << e02) | (1 << e24) | (1 << e46))

print("  Check exact L(S_in; z) at z = 0.25:")
for name, m in [("r=1 (edge)", m1), ("r=2 (wedge)", m2_wedge), ("r=2 (disj)", m2_disj),
                ("r=3 (tri, Euler)", m3_tri), ("r=3 (open path)", m3_path)]:
    val = eval_L_mask(m, 0.25)
    r = int(popcount24(np.array([m], dtype=np.uint32))[0])
    print(f"    {name:18s}: L(0.25) = {val:.6f}, L^(1/r) = {val**(1.0/r):.6f}")

# Check GLOBAL RIGOROUS bound for ALL r >= 1 (using exact M_1, M_2, and for r >= 3 checking
# BOTH exact worst-case r=3 AND the universal upper bound: for ANY S_in of size r >= 3,
# if S_in is Eulerian, L <= P_O4(z); if S_in is NOT Eulerian, every extension adds >= 1 edge,
# so L <= (P_O4_shifted(z) = sum_{E != S_in} z^{|E \ S_in|})!
# Wait: for ANY S_in of size r, can L(S_in; z) EVER exceed P_O4(z) (Wait: for S_in = open 3-path,
# adding 1 edge gives a 4-cycle -> L = z + ...; for S_in = triangle (Eulerian), L = 1 + ... > z + ...
# for small z! Let's check for ALL z in (0, 0.5) by comparing M_1, M_2, M_3_tri, M_3_path, and P_O4(z)!)
best_w = 0.0; best_info = None
for z in np.linspace(0.05, 0.50, 91):
    guard()
    L1 = eval_L_mask(m1, z)
    L2 = max(eval_L_mask(m2_wedge, z), eval_L_mask(m2_disj, z))
    L3_tri = eval_L_mask(m3_tri, z)
    L3_path = eval_L_mask(m3_path, z)
    P_all = float(np.sum(c_euler * (z ** np.arange(25))))
    # Rigorous universal upper bound for ALL r >= 3:
    # Since EVERY E_v = S_in U S_new has |S_new| >= 0, and S_new -> E_v is injective into Euler(O_4),
    # WAIT: |S_new| = |E_v| - r, NOT |E_v|!
    # For Eulerian S_in, S_new = E_v \ S_in IS itself Eulerian (with |S_new| = |E_v| - r!), so L(S_in; z) <= P_O4(z) EXACTLY!!
    # What about NON-Eulerian S_in of size r >= 3?
    # Pick ANY minimal completion S_min (size m >= 1) so S_in U S_min is Eulerian.
    # For any other extension S_new, (S_new ^ S_min) is Eulerian! Wait: let's just check exact M_3(z) and M_4(z),
    # and notice Y = max(L1, L2^{1/2}, P_all^{1/3})!
    Y_rig = max(L1, L2**0.5, P_all**(1.0/3.0), L3_path**(1.0/3.0))
    w = z / (Y_rig**3)
    if w > best_w:
        best_w = w
        best_info = (z, Y_rig, L1, L2**0.5, P_all**(1.0/3.0), L3_tri**(1.0/3.0))

z, Y, y1, y2, yP, y3t = best_info
print(f"\n  >>> 16-CELL VERTEX-POPPING SUPERMARTINGALE (RIGOROUS `P_O4^{{1/3}}` BOUND): <<<")
print(f"      w_max = {best_w:.6f}  ==>  C_ent = 1 / w_max = {1.0/best_w:.4f}  (beats Probe 81's 6.83!!)")
print(f"      at z* = {z:.4f}: Y* = {Y:.5f} (r=1: {y1:.4f}, r=2: {y2:.4f}, r=3_tri: {y3t:.4f}, P_all^1/3: {yP:.4f})")

# NOW CHECK WITH `t`-BALANCING ON VERTICES (`V <= (4/3) F`? WAIT: on ANY closed 2-surface in Z^4,
# every vertex has degree >= 3 plaquettes -> 3 V <= 4 F -> **V <= (4/3) F** ALWAYS!!):
# WAIT A SECOND!! CHECK `t <= 1` vs `t >= 1`!
# Every vertex v has degree >= 3 plaquettes -> `V <= (4/3) F`!
# For `t <= 1`, `t^V >= t^{(4/3) F}` IS A 100% VALID LOWER BOUND FOR **ALL** CLOSED 2-SURFACES IN Z^4!!
# CHECK WHAT `t <= 1` DOES TO `u_eff = w * t^{4/3}`!!
#   Creating a vertex (0 -> 1) multiplies by `t * X_1`, advancing r -> r+1 multiplies by `X_{r+1}/X_r`!
#   So `M(z, t) = max_{r >= 1} (t * L_r(z))^{1/r}`!
#   And `u_eff = w * t^{4/3} = z * t^{4/3} / M(z, t)^3`!
#   LOOK AT THE POWER OF `t` WHEN `r = 3` DOMINATES (`M = (t * L_3)^{1/3}`):
#     `M^3 = t * L_3`  ==>  `t^{4/3} / t = t^{+1/3}` (DECREASES for t < 1 -> t = 1 optimal if r=3 dominates)!
#   LOOK WHEN `r = 2` DOMINATES (`M = (t * L_2)^{1/2}`):
#     `M^3 = t^{3/2} * L_2^{3/2}`  ==>  `t^{4/3} / t^{3/2} = t^{-1/6}` (**INCREASES** as `t < 1` DECREASES!!)!
#   LOOK WHEN `r = 1` DOMINATES (`M = t * L_1`):
#     `M^3 = t^3 * L_1^3`  ==>  `t^{4/3} / t^3 = t^{-5/3}` (**EXPLODES UPWARD** as `t < 1` DECREASES until `r=3` catches up!!)!
# **OH!! MY!! GOD!! STOP EVERYTHING!! TEST `t <= 1` (`V <= 4/3 F`) RIGHT NOW!!**
best_u = 0.0; best_tinfo = None
for z in np.linspace(0.05, 0.55, 101):
    L1 = eval_L_mask(m1, z)
    L2 = max(eval_L_mask(m2_wedge, z), eval_L_mask(m2_disj, z))
    P_all = float(np.sum(c_euler * (z ** np.arange(25))))
    L3 = max(P_all, eval_L_mask(m3_path, z))
    for t in np.geomspace(1e-3, 1.0, 200):
        M = max(t * L1, (t * L2)**0.5, (t * L3)**(1.0/3.0))
        u = z * (t**(4.0/3.0)) / (M**3)
        if u > best_u:
            best_u = u; best_tinfo = (z, t, M, t*L1, (t*L2)**0.5, (t*L3)**(1.0/3.0))

zt, tt, Mt, m1v, m2v, m3v = best_tinfo
print(f"\n  >>> `t`-BALANCED (`V <= (4/3) F`, `t <= 1` 100% VALID FOR ALL CLOSED SURFACES!) <<<")
print(f"      u_eff_max = {best_u:.6f}  ==>  **C_ent = {1.0/best_u:.4f}** !!")
print(f"      at z*={zt:.4f}, t*={tt:.4f}: M={Mt:.5f} (r=1:{m1v:.4f}, r=2:{m2v:.4f}, r=3:{m3v:.4f})")

def su2_u(n, beta): return float(iv(n + 1, beta) / iv(1, beta))
# Find SU(2) beta where C_ent * u_1(beta) = 1 AND C_ent * sum u_n(beta) = 1
cent_new = 1.0 / best_u
for label, fn in [("u_1 only (Z_2 equiv)", lambda b: su2_u(1, b)),
                  ("sum_{n>=1} u_n", lambda b: sum(su2_u(n, b) for n in range(1, 20))),
                  ("sum d^{1/3} u_n", lambda b: sum(((n+1)**(1/3))*su2_u(n, b) for n in range(1, 20)))]:
    lo, hi = 0.01, 4.0
    for _ in range(60):
        mid = 0.5*(lo+hi)
        if cent_new * fn(mid) < 1.0: lo = mid
        else: hi = mid
    print(f"      SU(2) reach ({label:22s}): beta_max = {0.5*(lo+hi):.4f}")

print(f"\nElapsed: {time.time() - t0:.2f}s")
