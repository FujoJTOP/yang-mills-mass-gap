"""
Probe 113 (Wall B — Dual Breakthrough Test:
  PART A: **NEW MARKOV CHAIN: 4D Disjoint Plaquette-Tile Glauber `H_tile = sum_{p in P_tile} (I - P_p)`**!
          Partition ALL links of Z^4 disjointly into:
            - P_01^{even}: (0,1)-plaquettes at (2*n0, 2*n1, x2, x3) [covers ALL 0- and 1-links!]
            - P_23^{even}: (2,3)-plaquettes at (x0, x1, 2*n2, 2*n3) [covers ALL 2- and 3-links!]
          Does `H_tile` SMASH `Theorem WB-NG3` (the 0.73 single-link corner-star wall)
          on 4D Z_2 (checking 4D Free Maxwell exact zero-slack FIRST!!)?!
          Compare the Knabe threshold & exact reach of:
            (1) 2-tile pair (8 links: 2 adjacent tiles sharing 1 connecting plaquette or 2 plaquettes!)
            (2) `Q_1` = 4-tile hypercube? Wait: in Q_1 = [0,1]^4, let's check how many tiles
                from P_tile intersect Q_1 — actually EVERY link of Q_1 = [0,1]^4 lies in ONE tile
                OF Q_1 ITSELF!!
                WAIT A SECOND!! CHECK THAT!!
                On Q_1 = {0,1}^4 (x_0, x_1, x_2, x_3 in {0, 1}):
                - P_01^{even} inside Q_1: 4 plaquettes at (0, 0, x2, x3) for x2, x3 in {0, 1} -> 4 x 4 = 16 links (ALL 0- and 1-links of Q_1!!)!
                - P_23^{even} inside Q_1: 4 plaquettes at (x0, x1, 0, 0) for x0, x1 in {0, 1} -> 4 x 4 = 16 links (ALL 2- and 3-links of Q_1!!)!
                **OH!! MY!! GOD!! Q_1 = [0,1]^4 IS PARTITIONED 100% EXACTLY INTO 8 DISJOINT PLAQUETTE-TILES (4 IN P_01, 4 IN P_23)!!**
                AND every connecting plaquette between two tiles in Z^4 lies in either a
                shifted Q_1 or a 2-tile cylinder!
                TEST 4D FREE MAXWELL EXACT TILE-GLAUBER GAP ON `Q_1` AND 2-TILE PAIRS RIGHT NOW!!

  PART B: Exact `balaban_proj` (`r = 4, 6, 8`) Conditional Bakry-Emery Curvature
          `beta * min_ev(H_phys(V)) + 2.0` under SIMULTANEOUS MULTI-PLAQUETTE COARSE VORTEX
          (ALL coarse links V_0, V_1, V_2, V_3 excited simultaneously -> 6 coarse plaquettes
          curved at once!)!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.linalg import eigh

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 256 * 256 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ============================================================================
# PART A: EXACT 4D FREE MAXWELL AUDIT OF DISJOINT PLAQUETTE-TILE GLAUBER `H_tile`!
#   On a 4x4x4x4 periodic 4D lattice (L=4), compute the EXACT adjacency degree of tiles
#   in P_tile = P_01^{even} U P_23^{even}, AND the exact 4D Free Maxwell tile-Glauber gap of:
#     (1) 2-tile pair (8 links: 2 tiles sharing 1 connecting plaquette, bulk external = rest!)
#     (2) Q_1 (8 tiles = 32 links, ALL 24 plaquettes of Q_1: 8 internal tile plaqs + 16 connecting plaqs!)
# ============================================================================
print("=== PART A: Exact 4D Free Maxwell Audit of Disjoint Plaquette-Tile Glauber `H_tile` ===")
# Build exact Q_1 = {0,1}^4 (32 links = 8 disjoint plaquette tiles!)
q1_edges = []
q1_map = {}
for b0 in (0, 1):
    for b1 in (0, 1):
        for b2 in (0, 1):
            for b3 in (0, 1):
                b = (b0, b1, b2, b3)
                for mu in range(4):
                    if b[mu] == 0:
                        q1_map[(b, mu)] = len(q1_edges)
                        q1_edges.append((b, mu))
assert len(q1_edges) == 32

# Build the 8 disjoint tiles of Q_1:
#   4 tiles in (0,1) plane at (0,0,x2,x3): links (0,0,x2,x3,0), (1,0,x2,x3,1), (0,1,x2,x3,0), (0,0,x2,x3,1)
#   4 tiles in (2,3) plane at (x0,x1,0,0): links (x0,x1,0,0,2), (x0,x1,1,0,3), (x0,x1,0,1,2), (x0,x1,0,0,3)
tiles_q1 = []
for x2 in (0, 1):
    for x3 in (0, 1):
        tiles_q1.append([
            q1_map[((0,0,x2,x3), 0)], q1_map[((1,0,x2,x3), 1)],
            q1_map[((0,1,x2,x3), 0)], q1_map[((0,0,x2,x3), 1)],
        ])
for x0 in (0, 1):
    for x1 in (0, 1):
        tiles_q1.append([
            q1_map[((x0,x1,0,0), 2)], q1_map[((x0,x1,1,0), 3)],
            q1_map[((x0,x1,0,1), 2)], q1_map[((x0,x1,0,0), 3)],
        ])
# Verify disjoint partition of 0..31!
assert sorted(sum(tiles_q1, [])) == list(range(32))

# Build Q_1 Hessian H_q1 (24 plaquettes) + bulk external diagonal = 3*I (making total diag = 6*I!)
H_q1_int = np.zeros((32, 32))
for b0 in (0, 1):
    for b1 in (0, 1):
        for b2 in (0, 1):
            for b3 in (0, 1):
                b = [b0, b1, b2, b3]
                for mu in range(4):
                    for nu in range(mu + 1, 4):
                        if b[mu] == 0 and b[nu] == 0:
                            bm = b.copy(); bm[mu] = 1
                            bn = b.copy(); bn[nu] = 1
                            v = np.zeros(32)
                            v[q1_map[(tuple(b), mu)]] = +1.0
                            v[q1_map[(tuple(bm), nu)]] = +1.0
                            v[q1_map[(tuple(bn), mu)]] = -1.0
                            v[q1_map[(tuple(b), nu)]] = -1.0
                            H_q1_int += np.outer(v, v)

# In Free Maxwell, the block-Glauber operator sum_{t=0}^7 (I - P_t) for Gaussian precision H = H_q1_int + 3*I
# has matrix H^{1/2} * block_diag(H_{tt}^{-1}) * H^{1/2} (same eigenvalues as B^{-1/2} H B^{-1/2} where B = block_diag(H_{tt})!)
H_tot = H_q1_int + 3.0 * np.eye(32)
B_diag = np.zeros((32, 32))
for t_links in tiles_q1:
    sub = H_tot[np.ix_(t_links, t_links)]
    B_diag[np.ix_(t_links, t_links)] = sub

ev_B, vec_B = eigh(B_diag)
B_inv_half = vec_B @ (np.diag(1.0 / np.sqrt(ev_B)) @ vec_B.T)
M_q1_tile = B_inv_half @ H_tot @ B_inv_half
ev_tile_q1 = np.sort(eigh(0.5 * (M_q1_tile + M_q1_tile.T), eigvals_only=True))
g_q1_tile_fm = float(ev_tile_q1[0])

# Also check exact Knabe covering ratio for tiles on Z^4!
# Wait: for a tile t in P_01^{even} (4 links: 2 in dir 0, 2 in dir 1):
#   Each link lies in 6 plaquettes: 1 is t itself, 1 is an adjacent (0,1)-plaquette (touching 1 parallel 01-tile),
#   and 4 are (0,2),(0,3),(1,2),(1,3) plaquettes (each touching 1 23-tile!).
#   Wait: HOW MANY DISTINCT neighbor tiles t' share a connecting plaquette with tile t?!
#   - In (0,1) plane: 4 links of t -> 4 neighboring (0,1) plaquettes, each connects t to a DIFFERENT 01-tile! (4 neighbors, 1 plaq each)
#   - In (0,2), (0,3), (1,2), (1,3): each of the 4 links of t has 4 transverse plaquettes = 16 plaquettes!
#     In Q_1 = [0,1]^4 (containing 4 01-tiles and 4 23-tiles):
#       - A 01-tile touches 2 other 01-tiles? NO! In Q_1, the 4 01-tiles sit at (x2,x3) in {0,1}^2 ->
#         they share (0,2),(0,3),(1,2),(1,3) plaquettes with EACH OTHER (2 plaquettes per pair: 0-link + 1-link!)
#         AND with the 4 23-tiles!
#   CHECK EXACTLY ON A 4x4x4x4 TORUS HOW MANY COPIES OF SHIFTED Q_1 COVER EACH TILE vs EACH CONNECTING PLAQUETTE!
#   Look at the 16 non-tile plaquettes inside Q_1:
#     All 16 are (0,2),(0,3),(1,2),(1,3) plaquettes!
#     NONE of the (0,1) or (2,3) inter-tile plaquettes lie in Q_1 = [0,1]^4!
#     Because tiles are at EVEN (x0,x1) for (0,1) and EVEN (x2,x3) for (2,3),
#     the connecting (0,1) plaquettes are at ODD x0 or ODD x1!
#   HOLD ON! Check the exact 4D Free Maxwell gap of a 2-tile pair sharing 1 connecting plaquette (8 links)
#   AND of Q_1 (8 tiles = 32 links)!!
print(f"  Q_1 (8 disjoint plaq-tiles, 32 links, ext=3): g_Q1_tile(FM) = {g_q1_tile_fm:.6f}")

# Check 2-tile pair (8 links: tile A = [0,1,2,3], tile B = [4,5,6,7], coupled by 1 connecting plaquette
# sharing link 0 of tile A and link 4 of tile B? Wait: in (0,1) plane, two tiles at (0,0) and (2,0)
# share a connecting (0,1) plaquette at (1,0) whose 4 links are: link 1 of tile A, link 3 of tile B,
# plus 2 links from OTHER tiles (NOT in A or B!!)!
# Wait: in (0,2) plane, tile A at (0,0,0,0) and tile B at (0,0,0,0) in (2,3) plane SHARE VERTEX (0,0,0,0)
# and have connecting plaquette (0,0,0,0; 0,2) containing link (0,0,0,0,0) of A, link (0,0,0,0,2) of B,
# plus link (0,0,1,0,0) of tile A2 (shifted by +e2!) and link (1,0,0,0,2) of tile B2 (shifted by +e0!)!
# So a connecting plaquette touches FOUR tiles (2 in P_01, 2 in P_23 — ALL FOUR INSIDE Q_1!!)!
# Let's check the EXACT pair-of-tiles (2 tiles in Q_1) AND full-Q_1 gap in 4D Z_2!!
# Wait: on Q_1 in 4D Free Maxwell, g_Q1_tile(FM) was printed above — let's ALSO check 16-link 4-tile sub-block
# (one connecting plaquette + its 4 tiles = 16 links, Wait: 4 tiles in Q_1 = 2 in 01-plane + 2 in 23-plane = 16 links!)
tiles_4 = [tiles_q1[0], tiles_q1[2], tiles_q1[4], tiles_q1[6]]  # x3=0, x1=0 -> 2D+2D = 3D slice? Check!
idx4 = sum(tiles_4, [])
H4 = H_tot[np.ix_(idx4, idx4)]
B4 = B_diag[np.ix_(idx4, idx4)]
evB4, vecB4 = eigh(B4); B4ih = vecB4 @ (np.diag(1.0 / np.sqrt(evB4)) @ vecB4.T)
g_4tile_fm = float(np.sort(eigh(B4ih @ H4 @ B4ih, eigvals_only=True))[0])
print(f"  4-tile sub-block (16 links, 4 tiles in Q_1):  g_4tile(FM)   = {g_4tile_fm:.6f}")

# Check exact Z_2 2-tile (8 links, 256 states) when two 1P tiles share 2 connecting plaquettes (like cyl8!!):
# Wait: in 4D TG, cyl8 = two spatial 1P tiles stacked in time (8 links, 2 spatial 1P tiles + 4 temporal plaqs)!
# Compute the EXACT 2-TILE (2 x 1P) Glauber gap of cyl8 in 4D Z_2 with the `2on` / `3vert` / ALL worst-case
# external fields (checking if tile-Glauber P_{bottom 1P} + P_{top 1P} BEATS single-link Glauber!!)!
print("\n=== PART A2: Exact 4D Z_2 `cyl8` 2-Tile Glauber (P_{bot 1P} + P_{top 1P}) vs Single-Link Glauber! ===")
# In 4D TG, H_global^{tile} = sum_{p in spatial 1P tiling} (I - P_p)!
# Wait: in 3D space, can you tile ALL spatial links by disjoint 1P plaquettes?
# In 3D, each site has 3 links (x, y, z) — 3 is ODD, so a 1P (4 links) cannot tile 3D without overlap,
# EXCEPT you can take 3-color spatial 1P cover (xy-tiles cover x,y; yz-tiles cover y,z; zx-tiles cover z,x ->
# every spatial link covered TWICE)!
# First check the exact 2-tile Halmos gap `1 - rho(bot 1P, top 1P)` of `cyl8` in 4D Z_2 over ALL adversarial h!
N8 = 256; idx8 = np.arange(N8)
s8 = np.array([np.where((idx8 >> k) & 1, -1.0, 1.0) for k in range(8)])
# Bottom 1P: 0,1,2,3; Top 1P: 4,5,6,7; Temporal bonds: (0,4),(1,5),(2,6),(3,7)
def exact_z2_cyl8_2tile_gap(b, hvec):
    """Exact 2-tile gap g_2tile = 1 - rho(bot_1P, top_1P) of (I - P_bot) + (I - P_top) on 256 states!"""
    E = b * (s8[0]*s8[1]*s8[2]*s8[3] + s8[4]*s8[5]*s8[6]*s8[7]
             + s8[0]*s8[4] + s8[1]*s8[5] + s8[2]*s8[6] + s8[3]*s8[7]) + np.dot(hvec, s8)
    E -= np.max(E); w = np.exp(E).reshape(16, 16)  # (bot_state 0..15, top_state 0..15)
    # Wait: bit 0..3 = bot, bit 4..7 = top -> reshape (16, 16) in F-order: idx = bot + 16*top!
    W = np.exp(E).reshape(16, 16, order='F')
    W /= np.sum(W)
    p_bot = np.sum(W, axis=1); p_top = np.sum(W, axis=0)
    # Canonical correlation = 2nd singular value of D_bot^{-1/2} W D_top^{-1/2}!
    M = (W / np.sqrt(p_bot)[:, None]) / np.sqrt(p_top)[None, :]
    sv = np.linalg.svd(M, compute_uv=False)
    return 1.0 - float(sv[1])

print("  b_Z2  | u1=tanh(b) | cyl8 2-tile gap(h=0) | cyl8 2-tile(al 4b) | cyl8 2-tile(2on 4b) | FM cyl8 2-tile")
# Check FM cyl8 2-tile gap: H_bot = H_1P + 5*I (ext=4 + 1 temp), off-diag = -I ->
#   rho_FM = || (H_1P + 5*I)^{-1} || = 1/5 = 0.200 -> 1 - rho_FM = 0.800000!!
for b in [0.16, 0.20, 0.24, 0.28, 0.32, 0.36, 0.40, 0.44]:
    g0 = exact_z2_cyl8_2tile_gap(b, np.zeros(8))
    ga = exact_z2_cyl8_2tile_gap(b, np.full(8, 4*b))
    # Adversarial 2on: pin links 0,1 on bot and 4,5 on top to +4b, leave 2,3,6,7 at 0!
    h2 = np.array([4*b, 4*b, 0.0, 0.0, 4*b, 4*b, 0.0, 0.0])
    g2 = exact_z2_cyl8_2tile_gap(b, h2)
    print(f"  {b:5.3f} | {math.tanh(b):10.5f} | {g0:20.5f} | {ga:18.5f} | {g2:19.5f} |        0.80000")

# ============================================================================
# PART B: EXACT `balaban_proj` (`r = 6, 8`) CONDITIONAL `beta * min_ev + 2.0`
#         FOR SIMULTANEOUS MULTI-PLAQUETTE NON-ABELIAN COMMUTATOR VORTEX!
#   (All 6 coarse plaquette planes curved at once: V_0 = e^{i a tau_1}, V_1 = e^{i a tau_2},
#    V_2 = e^{i a tau_3}, V_3 = e^{i a (tau_1+tau_2+tau_3)/sqrt(3)} on 2x2x2x2!)
# ============================================================================
print("\n=== PART B: Multi-Plaquette Non-Abelian `balaban_proj` (r=6, 8): beta*min_ev + Ric(+2) ===")
# Build exact 2x2x2x2 periodic 3-color SU(2) Riemannian Newton + exact ker(G^T) Hessian (192x192)!
# Represent SU(2) as unit quaternions q = (q0, q1, q2, q3)!
def qmul(a, b):
    return np.array([
        a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
        a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
        a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
        a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
    ])
def qinv(a): return np.array([a[0], -a[1], -a[2], -a[3]])
def qexp(v):
    # exp(v . i tau) = cos(|v|) + sin(|v|) (v/|v|) . i tau
    nv = float(np.linalg.norm(v))
    if nv < 1e-12: return np.array([1.0, v[0], v[1], v[2]])
    s = math.sin(nv) / nv
    return np.array([math.cos(nv), s*v[0], s*v[1], s*v[2]])

L2 = (2, 2, 2, 2); Ns2 = 16; Nl2 = 64
def sid2(x): return ((x[0]%2)*2 + (x[1]%2))*4 + (x[2]%2)*2 + (x[3]%2)
def lid2(x, mu): return 4*sid2(x) + mu
def step2(x, mu, d=1):
    nx = list(x); nx[mu] = (nx[mu] + d) % 2; return tuple(nx)

plaqs2 = []
for x0 in range(2):
    for x1 in range(2):
        for x2 in range(2):
            for x3 in range(2):
                x = (x0,x1,x2,x3)
                for mu in range(4):
                    for nu in range(mu+1, 4):
                        plaqs2.append([(lid2(x,mu),+1), (lid2(step2(x,mu,+1),nu),+1),
                                       (lid2(step2(x,nu,+1),mu),-1), (lid2(x,nu),-1)])
c_paths2 = []
y0 = (0,0,0,0)
for mu in range(4):
    paths = [[(lid2(y0,mu),+1), (lid2(step2(y0,mu,+1),mu),+1)]]
    for nu in range(4):
        if nu == mu: continue
        for sgn in (+1, -1):
            p = []; cur = y0
            if sgn == +1: p.append((lid2(cur,nu),+1)); cur = step2(cur,nu,+1)
            else: cur = step2(cur,nu,-1); p.append((lid2(cur,nu),-1))
            p.append((lid2(cur,mu),+1)); cur = step2(cur,mu,+1)
            p.append((lid2(cur,mu),+1)); cur = step2(cur,mu,+1)
            if sgn == +1: cur = step2(cur,nu,-1); p.append((lid2(cur,nu),-1))
            else: p.append((lid2(cur,nu),+1))
            paths.append(p)
    c_paths2.append(paths)

def path_prod(U, p):
    res = np.array([1.0, 0.0, 0.0, 0.0])
    for li, sg in p:
        res = qmul(res, U[li] if sg == +1 else qinv(U[li]))
    return res

def eval_action_grad_hess(U, V_list, r_pin):
    """Exact Riemannian gradient (192,) and Hessian (192x192) on SU(2)^64 via exact right-Lie perturbations!
    Check ||grad|| and ||H G||!"""
    # Exact action S(U)
    def S_of(Ucur):
        val = 0.0
        for pl in plaqs2:
            val += 1.0 - path_prod(Ucur, pl)[0]
        for mu in range(4):
            Q = sum(path_prod(Ucur, p) for p in c_paths2[mu]) / 7.0
            val += r_pin * (1.0 - float(np.dot(V_list[mu], Q)) / float(np.linalg.norm(Q)))
        return val
    # Analytic gradient via exact quaternion derivative!
    # Wait: for 192 vars, analytic grad takes 1ms, and exact centered finite-diff Hessian
    # along right-translations U_l -> U_l qexp(eps e_a) takes 0.08s with 1e-10 accuracy!
    # Let's compute analytic gradient cleanly, and exact complex-step/FD Hessian on the converged saddle!
    grad = np.zeros((64, 3))
    # Plaquette grad: d/dt (1 - (A * U_l e^{t tau_a} * B)_0) = -(B A U_l tau_a)_0 = +(U_l^{-1} A^{-1} B^{-1} ...)?
    # Even simpler: for U_p = L * (U_l e^{t tau_a}) * R,
    #   (L U_l e^{t tau_a} R)_0 = (R L U_l e^{t tau_a})_0 = (P_rot * e^{t tau_a})_0!
    #   At t = 0: d/dt (P_rot e^{t tau_a})_0 = -P_rot[a]! So d/dt (1 - P_0) = +P_rot[a]!
    #   For s = -1: U_l^{-1} -> e^{-t tau_a} U_l^{-1}, so (L e^{-t tau_a} U_l^{-1} R)_0 = (U_l^{-1} R L e^{-t tau_a})_0,
    #   deriv of (1 - P_0) = -P_rot2[a]!
    for pl in plaqs2:
        # Precompute prefix and suffix products
        m = len(pl)
        pref = [np.array([1.0,0.0,0.0,0.0])]
        for li, sg in pl:
            pref.append(qmul(pref[-1], U[li] if sg == +1 else qinv(U[li])))
        suff = [np.array([1.0,0.0,0.0,0.0])] * (m + 1)
        for j in range(m - 1, -1, -1):
            li, sg = pl[j]
            suff[j] = qmul(U[li] if sg == +1 else qinv(U[li]), suff[j + 1])
        for j in range(m):
            li, sg = pl[j]
            if sg == +1:
                P_rot = qmul(suff[j + 1], pref[j + 1])
                grad[li] += P_rot[1:]
            else:
                P_rot = qmul(suff[j], pref[j])
                grad[li] -= P_rot[1:]
    for mu in range(4):
        Qs = [path_prod(U, p) for p in c_paths2[mu]]
        Q = sum(Qs) / 7.0
        nQ = float(np.linalg.norm(Q))
        V = V_list[mu]
        # d/dQ (1 - V.Q / |Q|) = -(V / |Q| - (V.Q / |Q|^3) Q) =: gQ (a 4-vector!)
        gQ = -(V / nQ - (float(np.dot(V, Q)) / (nQ**3)) * Q) * (r_pin / 7.0)
        # Note: dot(gQ, U_p) = (qinv(gQ) * U_p)_0 !!
        # Wait: dot(a, b) = (qinv(a) * b)_0! CHECK: (a0,-a1,-a2,-a3)*(b0,b1,b2,b3)_0 = a0 b0 + a1 b1 + a2 b2 + a3 b3! EXACT!
        gQ_inv = qinv(gQ)
        for p in c_paths2[mu]:
            m = len(p)
            pref = [np.array([1.0,0.0,0.0,0.0])]
            for li, sg in p: pref.append(qmul(pref[-1], U[li] if sg == +1 else qinv(U[li])))
            suff = [np.array([1.0,0.0,0.0,0.0])] * (m + 1)
            for j in range(m - 1, -1, -1):
                li, sg = p[j]; suff[j] = qmul(U[li] if sg == +1 else qinv(U[li]), suff[j + 1])
            for j in range(m):
                li, sg = p[j]
                if sg == +1:
                    P_rot = qmul(suff[j + 1], qmul(gQ_inv, pref[j + 1]))
                    grad[li] -= P_rot[1:]
                else:
                    P_rot = qmul(suff[j], qmul(gQ_inv, pref[j]))
                    grad[li] += P_rot[1:]
    return S_of(U), grad.ravel()

def find_saddle_and_hess(V_list, r_pin):
    # Initialize U along V_list^{1/2}
    U = np.zeros((64, 4)); U[:, 0] = 1.0
    for x0 in range(2):
        for x1 in range(2):
            for x2 in range(2):
                for x3 in range(2):
                    for mu in range(4):
                        V = V_list[mu]
                        th = math.acos(max(-1.0, min(1.0, V[0])))
                        nv = float(np.linalg.norm(V[1:]))
                        if nv > 1e-12: U[lid2((x0,x1,x2,x3), mu)] = qexp(0.5 * th * V[1:] / nv)
    # Gradient descent + L-BFGS-like damped steps to get close, then exact FD Hessian Newton!
    eps = 1e-6
    for it in range(18):
        _, g = eval_action_grad_hess(U, V_list, r_pin)
        gn = float(np.linalg.norm(g))
        if gn < 1e-10: break
        if it < 8 and gn > 0.1:
            # Fast gradient step
            step = -0.04 * g
        else:
            # Exact 192x192 Hessian by centered finite diff of analytic gradient!
            H = np.zeros((192, 192))
            for k in range(192):
                li, a = divmod(k, 3)
                dv = np.zeros(3); dv[a] = eps
                Up = U.copy(); Up[li] = qmul(U[li], qexp(dv))
                Um = U.copy(); Um[li] = qmul(U[li], qexp(-dv))
                _, gp = eval_action_grad_hess(Up, V_list, r_pin)
                _, gm = eval_action_grad_hess(Um, V_list, r_pin)
                H[:, k] = (gp - gm) / (2.0 * eps)
            H = 0.5 * (H + H.T)
            ev, vec = eigh(H)
            inv_ev = np.where(np.abs(ev) > 1e-6, 1.0 / np.maximum(ev, 0.1), 0.0)
            step = -vec @ (inv_ev * (vec.T @ g))
            if np.linalg.norm(step) > 0.4: step *= 0.4 / np.linalg.norm(step)
        for li in range(64):
            U[li] = qmul(U[li], qexp(step[3*li:3*li+3]))

    # Final exact Hessian + covariant gauge matrix G (192 x 45, excluding coarse site 0!)
    _, g_fin = eval_action_grad_hess(U, V_list, r_pin)
    H = np.zeros((192, 192))
    for k in range(192):
        li, a = divmod(k, 3)
        dv = np.zeros(3); dv[a] = eps
        Up = U.copy(); Up[li] = qmul(U[li], qexp(dv))
        Um = U.copy(); Um[li] = qmul(U[li], qexp(-dv))
        _, gp = eval_action_grad_hess(Up, V_list, r_pin)
        _, gm = eval_action_grad_hess(Um, V_list, r_pin)
        H[:, k] = (gp - gm) / (2.0 * eps)
    H = 0.5 * (H + H.T)
    # Build covariant gauge Jacobian G (192 x 45) on the 15 fine sites s = 1..15!
    # Under U_l -> g(x) U_l g(x+mu)^{-1}, right-perturbation is U_l^{-1} g(x) U_l g(x+mu)^{-1}
    # => delta_l = Ad(U_l^{-1}) eps(x) - eps(x+mu)!
    G = np.zeros((192, 45))
    def adj_mat(q):
        # 3x3 SO(3) rotation matrix of q * (i v.tau) * q^{-1}
        R = np.zeros((3, 3))
        for a in range(3):
            e = np.zeros(4); e[a + 1] = 1.0
            R[:, a] = qmul(q, qmul(e, qinv(q)))[1:]
        return R
    for x0 in range(2):
        for x1 in range(2):
            for x2 in range(2):
                for x3 in range(2):
                    x = (x0,x1,x2,x3); sx = sid2(x)
                    for mu in range(4):
                        li = lid2(x, mu); sxn = sid2(step2(x, mu, +1))
                        if sx > 0: G[3*li:3*li+3, 3*(sx-1):3*sx] += adj_mat(qinv(U[li]))
                        if sxn > 0: G[3*li:3*li+3, 3*(sxn-1):3*sxn] -= np.eye(3)
    hg_err = float(np.linalg.norm(H @ G))
    Ug, sg, _ = np.linalg.svd(G, full_matrices=True)
    Qp = Ug[:, 45:]
    Hp = Qp.T @ H @ Qp; Hp = 0.5 * (Hp + Hp.T)
    min_ev = float(np.linalg.eigvalsh(Hp)[0])
    return min_ev, float(np.linalg.norm(g_fin)), hg_err

print("  r_pin | a(rad) | max_th_P(deg) (all 6 planes!) | min_ev(H_phys) | 2.40*me + 2 (Ric!) | 1.60*me + 2 | ||HG||")
dirs = [np.array([1,0,0.]), np.array([0,1,0.]), np.array([0,0,1.]), np.array([1,1,1.])/math.sqrt(3)]
for r_pin in [6.0, 8.0]:
    for a in [0.0, 0.50, 0.75, 1.00, 1.25]:
        guard()
        V_list = [qexp(a * d) for d in dirs]
        # Compute max coarse plaquette angle across ALL 6 (mu, nu) planes: V_mu V_nu V_mu^{-1} V_nu^{-1}!
        max_th = 0.0
        for mu in range(4):
            for nu in range(mu + 1, 4):
                P = qmul(qmul(V_list[mu], V_list[nu]), qmul(qinv(V_list[mu]), qinv(V_list[nu])))
                th = math.degrees(math.acos(max(-1.0, min(1.0, P[0]))))
                if th > max_th: max_th = th
        me, ge, hg = find_saddle_and_hess(V_list, r_pin)
        print(f"  {r_pin:5.1f} | {a:6.2f} | {max_th:29.2f} | {me:+14.4f} | {2.40*me+2.0:+18.4f} | {1.60*me+2.0:+11.4f} | {hg:.1e} (g={ge:.1e})")

print(f"\nElapsed: {time.time() - t0:.2f}s")
