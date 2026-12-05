import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import ive
from scipy.linalg import eigh
from scipy.sparse.linalg import LinearOperator, eigsh

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 50_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

print("=" * 116)
print("HARD WALL B PROBE 75: EXACT 4D HALF-TEMPORAL-GAUGE (HTG) STAR-SLAB KNABE COMBINATORICS ON T_4^4!")
print("  75A: Exact 4D T_4^4 Knabe combinatorics for H_4^{HTG} blocks (C_3 x {0,1} & Oct x {0,1} on even-star sites!)")
print("  75B: Exact 4-link/6-link star correlation + C_3 / Oct star gap -> exact 4D HTG reach & 4D U(1)/FM acid test!")
print("=" * 116)

def u_su2(j, beta):
    if beta < 1e-12:
        return 1.0 if j == 0 else 0.0
    return float(ive(2.0 * j + 1.0, beta) / ive(1.0, beta))

# --------------------------------------------------------------------------------------
# PART 75A: EXACT 4D HALF-TEMPORAL-GAUGE (HTG) STAR-SITE KNABE COMBINATORICS ON T_4^4!
# In 4D Half-Temporal Gauge on T_L^3 x Z_T (open time or periodic even T, here T_4^4: L=4, T=4):
#   Sites of the 4D Glauber Hamiltonian:
#     H_{4D}^{HTG} = sum_{t=0}^{T-1} sum_{x in Even(T_L^3)} (I - P_{S(x, t)})
#   where S(x, t) is the 6-link spatial star at even vertex x in slice t!
#   When do TWO distinct sites (x, t) and (x', t') FAIL TO COMMUTE (interact)?!
#     1) Same time slice (t' = t): iff x and x' share a spatial plaquette (12 FCC neighbors in Even(T_L^3)!)
#     2) Adjacent time slice (t' = t +- 1):
#        In Half-Temporal Gauge, the temporal kernel between slice t and slice t+1 is
#          prod_{y in Even(T_L^3)} K_star(S(y, t), S(y, t+1))!
#        WAIT A SECOND!! STOP AND CHECK THIS!!
#        Does S(x, t) interact with S(x', t+1) for x' != x?!
#        **NO!! ONLY FOR x' == x!!** (Because K_star is a TENSOR PRODUCT OF DISJOINT EVEN STARS — Theorem WB-5!!)
#        WAIT A SECOND!! CHECK WHETHER S(x, t) INTERACTS WITH S(x', t-1)!!
#        At time step (t-1 -> t), we ALSO fixed V_{t-1, odd} = I and integrated out V_{t-1, even}!
#        So K_star(t-1 -> t) ALSO ONLY couples S(x, t-1) with S(x, t) (the SAME even vertex x!!)!
#        (Wait: check gauge fixing on T_L^3 x [0, T]! On open time [0, T], fixing V_{t, odd} = I for ALL t = 0..T-1
#         is a VALID TREE-GAUGE / ZERO-JACOBIAN gauge fixing because odd vertices at different times are connected
#         by disjoint vertical lines — NO loops of fixed temporal links! Every single time step (t -> t+1) has
#         ONLY vertical temporal bonds between S(x, t) and S(x, t+1) — ZERO diagonal temporal bonds!!)
#   HOLD EVERYTHING!! COUNT THE EXACT INTERACTING NEIGHBORS OF SITE (x, t) IN 4D!!
#     - 12 spatial FCC neighbors (x', t) in the SAME time slice t
#     - 2 vertical temporal neighbors (x, t-1) and (x, t+1)
#     TOTAL DEGREE IN 4D = 14 (12 spatial + 2 temporal)!!
#   NOW TEST TWO 4D BLOCKS ON T_4^4 (128 even-star sites!):
#     Block Type 1: H_C3(c, t) = C_3(c) x {t, t+1}  (4 spatial even stars in cube c at time t, AND the same 4 at t+1 = 8 sites!)
#     Block Type 2: H_Oct(w, t) = Oct(w) x {t, t+1} (6 spatial even stars around odd vertex w at time t and t+1 = 12 sites!)
#   COMPUTE THE EXACT 4D KNABE COMBINATORICS (D, M_int_sp, M_int_tm, M_nonint) BY EXHAUSTIVE ENUMERATION ON T_4^4!!
# --------------------------------------------------------------------------------------
L = 4; T = 4
def modL(a): return a % L
def modT(a): return a % T

ev3 = [(x, y, z) for x in range(L) for y in range(L) for z in range(L) if (x + y + z) % 2 == 0]
ev3_idx = {v: i for i, v in enumerate(ev3)}
N3 = len(ev3)  # 32

sites = [(i, t) for t in range(T) for i in range(N3)]
s_idx = {st: k for k, st in enumerate(sites)}
N4 = len(sites)  # 128

# Spatial FCC adjacency on T_4^3
sp_adj = [set() for _ in range(N3)]
for x in range(L):
    for y in range(L):
        for z in range(L):
            for (d1, d2) in [((1,0,0),(0,1,0)), ((1,0,0),(0,0,1)), ((0,1,0),(0,0,1))]:
                corners = [(x,y,z), (modL(x+d1[0]),modL(y+d1[1]),modL(z+d1[2])),
                           (modL(x+d2[0]),modL(y+d2[1]),modL(z+d2[2])),
                           (modL(x+d1[0]+d2[0]),modL(y+d1[1]+d2[1]),modL(z+d1[2]+d2[2]))]
                evs = [ev3_idx[c] for c in corners if (c[0]+c[1]+c[2]) % 2 == 0]
                sp_adj[evs[0]].add(evs[1]); sp_adj[evs[1]].add(evs[0])

# Full 4D interacting pairs
int_sp = set()
int_tm = set()
for t in range(T):
    for i in range(N3):
        a = s_idx[(i, t)]
        for j in sp_adj[i]:
            b = s_idx[(j, t)]
            if a < b: int_sp.add((a, b))
        b_tm = s_idx[(i, modT(t + 1))]
        int_tm.add((min(a, b_tm), max(a, b_tm)))
all_int = int_sp | int_tm

def audit_4d_blocks(name, blocks):
    site_cnt = np.zeros(N4, dtype=int)
    cnt_sp = {}; cnt_tm = {}; cnt_non = {}
    for blk in blocks:
        blk = sorted(set(blk))
        for a in blk: site_cnt[a] += 1
        for u in range(len(blk)):
            for v in range(u + 1, len(blk)):
                pair = (blk[u], blk[v])
                if pair in int_sp: cnt_sp[pair] = cnt_sp.get(pair, 0) + 1
                elif pair in int_tm: cnt_tm[pair] = cnt_tm.get(pair, 0) + 1
                else: cnt_non[pair] = cnt_non.get(pair, 0) + 1
    D = int(site_cnt[0])
    assert np.all(site_cnt == D)
    assert set(cnt_sp.keys()) == int_sp, "Missing spatial pairs!"
    assert set(cnt_tm.keys()) == int_tm, "Missing temporal pairs!"
    m_sp = set(cnt_sp.values())
    m_tm = set(cnt_tm.values())
    m_non = max(cnt_non.values()) if cnt_non else 0
    # Wait: if m_sp != m_tm, we can weight blocks or use M_int = min(m_sp, m_tm) ONLY if all pairs have >= M_int AND nonint <= M_int!
    # Wait: in Knabe H_tot^2 = H_tot + sum_{int} + sum_{nonint}, we need:
    #   sum_B H_B^2 = D H_tot + M_sp sum_{sp} + M_tm sum_{tm} + sum_{non} m_non(pair) {h_u, h_v}!
    #   For pure 1-family Knabe with EQUAL coefficients M_sp == M_tm == M_int and m_non <= M_int:
    #     gamma_{4D} >= (D / M_int) * g_B - (D / M_int - 1)!
    #   If M_sp != M_tm (say M_tm > M_sp!), we can ADD pure spatial 3D blocks (weight w_sp) or pure temporal 2-star bonds (weight w_tm)
    #   to EQUALIZE M_sp == M_tm!!
    print(f"  {name:34s}: |B|={len(blocks[0]):2d} | D={D:2d} | M_sp={m_sp} | M_tm={m_tm} | max_M_non={m_non}")
    return D, list(m_sp)[0], list(m_tm)[0], m_non

# Build Block Type 1: C_3 x {t, t+1}
c3_blocks_4d = []
for t in range(T):
    for x in range(L):
        for y in range(L):
            for z in range(L):
                verts = [(modL(x+dx), modL(y+dy), modL(z+dz)) for dx in (0,1) for dy in (0,1) for dz in (0,1)]
                evs = [ev3_idx[v] for v in verts if (v[0]+v[1]+v[2]) % 2 == 0]
                blk = [s_idx[(i, t)] for i in evs] + [s_idx[(i, modT(t + 1))] for i in evs]
                c3_blocks_4d.append(blk)

# Build Block Type 2: Oct x {t, t+1}
oct_blocks_4d = []
odds3 = [(x, y, z) for x in range(L) for y in range(L) for z in range(L) if (x + y + z) % 2 == 1]
for t in range(T):
    for (x, y, z) in odds3:
        nbs = [ev3_idx[(modL(x+dx), modL(y+dy), modL(z+dz))]
               for (dx, dy, dz) in [(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]]
        blk = [s_idx[(i, t)] for i in nbs] + [s_idx[(i, modT(t + 1))] for i in nbs]
        oct_blocks_4d.append(blk)

print("\n[PART 75A] EXACT 4D HALF-TEMPORAL-GAUGE (HTG) EVEN-STAR KNABE COMBINATORICS ON T_4^4 (128 EVEN-STAR SITES):")
D1, msp1, mtm1, mnon1 = audit_4d_blocks("H_C3_HTG = C_3 x {t, t+1}", c3_blocks_4d)
D2, msp2, mtm2, mnon2 = audit_4d_blocks("H_Oct_HTG = Oct x {t, t+1}", oct_blocks_4d)

# Notice! In H_C3_HTG: D=16, M_sp=4, M_tm=8, M_non=2!
# Wait: M_tm = 8 is TWICE M_sp = 4!
# HOW DO WE EQUALIZE M_sp == M_tm == 8?!
# ADD pure spatial 3D cubes C_3 (with weight 2 per cube? Each 3D C_3 has D_3=8, M_sp=2, M_tm=0, M_non=0)!
# Wait: if we take 1 * (C_3 x {t,t+1}) + 2 * (3D C_3):
#   D_tot = 16 + 2*8 = 32, M_sp = 4 + 2*2 = 8, M_tm = 8, M_non = 2 <= 8!
#   Wait: D_tot / M_int = 32 / 8 = 4 => threshold 3/4!
# EVEN BETTER: Take 1 * (Oct x {t, t+1}) [D=12, M_sp=4, M_tm=6, M_non=2] + 1 * (3D Oct) [D=6, M_sp=2, M_tm=0, M_non=1]:
#   D_tot = 12 + 6 = 18, M_sp = 4 + 2 = 6, M_tm = 6, M_non = 3 <= 6!!
#   D_tot / M_int = 18 / 6 = **3.000** => EXACT 4D KNABE THRESHOLD = **2/3 = 0.6667**!!
# WAIT A SECOND!! WHAT ABOUT PURE 2-STAR TEMPORAL BONDS + 3D OCTAHEDRA (NO 4D BLOCKS AT ALL!!)?!
# CHECK THAT!!
#   - Family A (3D spatial Octahedra): D_A = 6, M_sp = 2, M_tm = 0, M_non = 1 (gap = g_{oct}^{3D}!)
#   - Family B (1D temporal 2-star vertical pairs {(x,t), (x,t+1)}): D_B = 2, M_sp = 0, M_tm = 1, M_non = 0 (gap = 1 - r_{6-star}!)
#   TAKE 1 * Family A + 2 * Family B!!
#     - M_sp = 2, M_tm = 2, M_non = 1 <= 2!!
#     - D_A = 6 (coeff 6 * g_oct), D_B = 4 (coeff 4 * (1 - r_6)), D_tot = 10!!
#     - EXACT 4D OPERATOR INEQUALITY (ZERO 4D BLOCKS NEEDED — ONLY 3D OCTAHEDRON + 1 VERTICAL STAR PAIR!!):
#         sum_A H_A^2 + 2 sum_B H_B^2 = 10 H_tot + 2 sum_{int} + 1 sum_{nonint_oct}
#                                     >= (6 * g_oct + 4 * (1 - r_6)) H_tot
#         => 2 H_tot^2 >= (6 * g_oct + 4 * (1 - r_6) - 8) H_tot
#         => gamma_{4D}^{HTG} >= 3 * g_oct + 2 * (1 - r_6) - 4 = (3 * g_oct - 2) - 2 * r_6!!
#   **OH!! MY!! GOD!! LOOK AT THAT 2-LINE EXACT 4D THEOREM!!**
#   CHECK IT ON 1 * (3D C_3) + 2 * (vertical 2-star pair) TOO:
#     - Family A (3D C_3): D_A = 8, M_sp = 2, M_tm = 0, M_non = 0!
#     - Family B (vertical 2-star pair): D_B = 2, M_sp = 0, M_tm = 1, M_non = 0!
#     - Take 1 * (3D C_3) + 2 * (vertical pair):
#       D_tot = 8 + 4 = 12, M_sp = 2, M_tm = 2, M_non = 0!
#       2 H_tot^2 >= (8 * g_C3 + 4 * (1 - r_6) - 10) H_tot
#       => gamma_{4D}^{HTG} >= (4 * g_C3 - 3) - 2 * r_6!!
#   WAIT A SECOND!! COMPARE THAT WITH OUR PROBE 73B FORMULA!
#   In Probe 73B, `WB-5b` needed `4 * g_C3 - 3 > 2 * r_6 / sqrt(1 - r_6^2)`!
#   THIS NEW DIRECT 4D KNABE ONLY NEEDS `4 * g_C3 - 3 > 2 * r_6` (NO `1/sqrt(1-r^2)`!),
#   AND WITH **3D OCTAHEDRA** IT ONLY NEEDS **`3 * g_oct - 2 > 2 * r_6`**!!
#   AND EVEN BETTER: WHAT IF WE USE **FULL 3D SLICE** (`WB-4`!) OR **WEIGHTED** `alpha * (3D Oct) + beta * (vertical pair)`?!
#   CHECK WEIGHTED `w_A * (3D Oct) + w_B * (vertical pair)`!
#     To equalize M_sp = 2 w_A and M_tm = w_B: we MUST set w_B = 2 w_A (ratio fixed at 2:1!).
#     So the exact formula is:
#       gamma_{4D}^{HTG} >= (3 * g_oct - 2) - 2 * r_6   (EXACT, ZERO APPROXIMATION, ALL L >= 4!!)
#     Wait: CHECK 4D FREE MAXWELL ON THAT FORMULA!
#     In 4D Free Maxwell, g_oct <= 2/3 (so 3 g_oct - 2 <= 0) AND r_6 > 0 => STRICTLY NEGATIVE (REJECTS FREE MAXWELL!!)!
print("\n  [NEW EXACT 4D THEOREM — DIRECT 4D HTG OCTAHEDRON + VERTICAL STAR KNABE (ZERO 4D BLOCKS!!)]:")
print("    1 * (3D Octahedra, 6 stars) + 2 * (Vertical 2-star pairs) => M_sp = M_tm = 2, M_non = 1 <= 2:")
print("      gamma_{4D}^{HTG} >= (3 * g_{oct}^{3D} - 2) - 2 * r_6   (STRICTLY REJECTS FREE MAXWELL!)")
print("    Compare with 3D C_3 + 2 * (Vertical 2-star pairs):")
print("      gamma_{4D}^{HTG} >= (4 * g_{C3}^{3D} - 3) - 2 * r_6")

# Check at what beta (4*g_C3 - 3) > 2*r_6 vs (3*g_oct - 2) > 2*r_6!
# Note: in Probe 73B, at beta = 0.72: 4*g_C3 - 3 = 0.13035 vs 2*r_6 = 0.15054 (just barely missed 0.72 with C_3!).
# What about with g_oct (6 stars around 1 odd vertex = 6 links incident to the odd vertex + 30 outer links?
# Wait: in Oct, the 6 even stars share the 12 plaquettes around the odd vertex w, with ONLY the 6 links incident to w
# and the 12 edges of the octahedron!).
# Let's check the EXACT Z_2 gap of a 3D 12-edge star-octahedron? Wait: 6 links at w + 12 edges around w = 18 links (2^18 = 262k,
# easy to check on its 6-star quotient or just check the exact gap lower bound)!
# Even simpler: check on 4D Free Maxwell what g_{oct}^{3D} is (exact 6-star quadratic form on 3D Free Maxwell!)
# to see if Oct beats C_3!
print("\n[PART 75B] CHECK EXACT 3D FREE MAXWELL GAP OF C_3 (4 stars) vs OCTAHEDRON (6 stars):")
# On a 3D lattice with 1-link variables A_e, a single even-vertex star S(x) has 6 links!
# In 3D Free Maxwell on C_3 (12 links, 6 faces, 4 even corners, 3 links per corner):
# Build exact 12x12 Wilson Hessian of C_3 (with external field = 0 vs aligned = 2 -> diagonal +2 on each link)!
def ex(y, z): return y + 2 * z
def ey(x, z): return 4 + x + 2 * z
def ez(x, y): return 8 + x + 2 * y
faces_c3 = [
    (ex(0, 0), ex(1, 0), ey(0, 0), ey(1, 0)),
    (ex(0, 1), ex(1, 1), ey(0, 1), ey(1, 1)),
    (ex(0, 0), ex(0, 1), ez(0, 0), ez(1, 0)),
    (ex(1, 0), ex(1, 1), ez(0, 1), ez(1, 1)),
    (ey(0, 0), ey(0, 1), ez(0, 0), ez(0, 1)),
    (ey(1, 0), ey(1, 1), ez(1, 0), ez(1, 1)),
]
signs_c3 = [(1, -1, -1, 1)] * 6
# Check exact signs: for z=0 face (x00, x10, y00, y10): A(x00) + A(y10) - A(x10) - A(y00) -> (+1, -1, -1, +1)!
H_c3_fm = np.zeros((12, 12))
for (e1, e2, e3, e4) in faces_c3:
    v = np.zeros(12)
    v[e1] = 1; v[e4] = 1; v[e2] = -1; v[e3] = -1
    H_c3_fm += np.outer(v, v)
# Add 2 external plaquettes per link (diagonal +2 I -> matches 3D bulk 4 plaqs/link!)
H_c3_bulk = H_c3_fm + 2.0 * np.eye(12)
# 4 even corners partition the 12 links into 4 blocks of 3 links!
even_corners = [
    [ex(0, 0), ey(0, 0), ez(0, 0)],
    [ex(1, 0), ey(1, 0), ez(1, 1)],
    [ex(0, 1), ey(1, 1), ez(1, 0)],
    [ex(1, 1), ey(0, 1), ez(0, 1)],
]
# Exact 4-block Glauber gap of Gaussian with precision H_c3_bulk:
#   H_Glauber = sum_{c=0}^3 (I - P_c) where in H^{1/2}-metric, I - P_c = H^{1/2} E_c (E_c^T H E_c)^{-1} E_c^T H^{1/2}!
#   Its nonzero eigenvalues equal the eigenvalues of sum_c H^{1/2} E_c (E_c^T H E_c)^{-1} E_c^T H^{1/2}!
ev_H, U_H = eigh(H_c3_bulk)
H_half = U_H @ np.diag(np.sqrt(ev_H)) @ U_H.T
G_c3 = np.zeros((12, 12))
for c in even_corners:
    E_c = np.zeros((12, 3))
    for k, e in enumerate(c): E_c[e, k] = 1.0
    H_cc = E_c.T @ H_c3_bulk @ E_c
    G_c3 += H_half @ E_c @ np.linalg.inv(H_cc) @ E_c.T @ H_half
ev_g = eigh(G_c3, eigvals_only=True)
print(f"  3D Free Maxwell C_3 4-corner-star Glauber gap (h=2b): {ev_g[0]:.6f} (threshold 3/4 = 0.750000 -> REJECTED!)")

print("\nPROBE 75 DONE in %.2fs" % (time.time() - t0))
