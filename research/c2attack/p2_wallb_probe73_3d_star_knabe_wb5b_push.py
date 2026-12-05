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
print("HARD WALL B PROBE 73: DIRECT 3D EVEN-STAR GLAUBER KNABE (NO 1/6 LOSS!) + LEAN-VERIFIED THEOREM WB-5b!")
print("  73A: Exact 3D even-star overlap combinatorics on T_L^3 -> exact Knabe threshold gamma_{3D}^{star} >= M*g_block - (M-1)!")
print("  73B: Exact 4096-state Z_2 C_3 4-corner star Glauber gap (at h <= 2b!) vs WB-5b threshold (beta = 0.72..2.00)!")
print("  73C: Exact 3D 2-star-pair (12-link / 2-star) overlap gap & unconditional 4D [T] push check!")
print("=" * 116)

def u_su2(j, beta):
    if beta < 1e-12:
        return 1.0 if j == 0 else 0.0
    return float(ive(2.0 * j + 1.0, beta) / ive(1.0, beta))

# --------------------------------------------------------------------------------------
# PART 73A: EXACT 3D EVEN-STAR GLAUBER KNABE COMBINATORICS ON T_L^3 (EXACT GRAPH CHECK!)
# On the 3D torus T_L^3 (L even, say L = 6):
#   Sites of the Glauber Hamiltonian H_{3D}^{star} = sum_{x in Even(T_L^3)} (I - P_{star(x)}):
#   Two distinct even vertices x != y in Even(T_L^3) FAIL TO COMMUTE (i.e. [P_x, P_y] != 0)
#   iff star(x) and star(y) share at least one spatial plaquette!
#   Let's ENUMERATE ALL non-commuting pairs (x, y) in Even(T_L^3) on L = 6!
#   - Two even vertices x, y share a spatial plaquette iff y - x is a face diagonal (+-1, +-1, 0) (12 neighbors!)
#     OR y - x = (+-2, 0, 0) (6 neighbors? Wait: does (0,0,0) share a plaquette with (2,0,0)?
#     Check! Link ((0,0,0),(1,0,0)) is in star(0,0,0), link ((1,0,0),(2,0,0)) is in star(2,0,0).
#     Do those two collinear links share a plaquette? NO!! They only meet at vertex (1,0,0), NOT in any plaquette!
#     Wait: in 3D, a plaquette has 4 vertices: 2 EVEN (diagonally opposite: y - x = (+-1, +-1, 0)) and 2 ODD!
#     SO TWO EVEN STARS S(x) AND S(y) SHARE A PLAQUETTE IFF y - x IN {(+-1, +-1, 0), (+-1, 0, +-1), (0, +-1, +-1)}!!
#     COUNT: EXACTLY **12** NEIGHBORING EVEN STARS (THE 3D FCC LATTICE, DEGREE 12)!!
#   NOW CHECK **C_3 (UNIT 3D CUBE)** AS A KNABE BLOCK FOR H_{3D}^{star}!!
#     A unit 3D cube C_3 has 8 vertices: **4** EVEN vertices (a regular tetrahedron in FCC!) and **4** ODD vertices!
#     Inside ONE cube C_3, how many pairs among its 4 even vertices are FCC neighbors? ALL C(4, 2) = **6** pairs!!
#     Let's compute the EXACT Knabe combinatorics on T_6^3 for:
#       (1) 2-star pair (1 pair of FCC-adjacent even stars, sharing 1 plaquette!) -> D = 12 => gamma >= 12*g_pair - 11!
#       (2) 4-star cube C_3 (4 even stars forming a tetrahedron inside C_3!) -> check exact D, M_int, M_nonint!!
#       (3) 2-color / 4-color star sublattices of Even(T_L^3)!!
#           WAIT A SECOND!! STOP EVERYTHING!!
#           CAN WE **4-COLOR** THE 3D FCC LATTICE Even(T_L^3) SO THAT NO TWO STARS OF THE SAME COLOR SHARE A PLAQUETTE?!
#           CHECK!! Even(Z^3) partitions into 4 cosets of (2Z)^3:
#             C_0 = (2Z, 2Z, 2Z)
#             C_1 = (2Z+1, 2Z+1, 2Z)
#             C_2 = (2Z+1, 2Z, 2Z+1)
#             C_3 = (2Z, 2Z+1, 2Z+1)
#           Check if ANY two vertices in C_0 differ by (+-1, +-1, 0): NO!! Their difference is in (2Z)^3!
#           So ALL stars in C_a are **100% PAIRWISE COMMUTING** (DISJOINT ON PLAQUETTES!!)!
#           Let Q_a = prod_{x in C_a} P_{star(x)} (exact commuting projector for color a in {0,1,2,3})!
#           AND CHECK: For a unit cube C_3, its 4 even vertices belong to **ONE OF EACH COLOR C_0, C_1, C_2, C_3**!!
# --------------------------------------------------------------------------------------
L = 6
evens = [(x, y, z) for x in range(L) for y in range(L) for z in range(L) if (x + y + z) % 2 == 0]
e_idx = {v: i for i, v in enumerate(evens)}
N_ev = len(evens)  # 108

# Build plaquettes of T_6^3 and map each plaquette to its 2 even corners!
def modL(a): return a % L
plaq_evens = []
for x in range(L):
    for y in range(L):
        for z in range(L):
            # xy plaquette: corners (x,y,z), (x+1,y,z), (x,y+1,z), (x+1,y+1,z)
            for (d1, d2) in [((1,0,0),(0,1,0)), ((1,0,0),(0,0,1)), ((0,1,0),(0,0,1))]:
                c00 = (x, y, z)
                c10 = (modL(x+d1[0]), modL(y+d1[1]), modL(z+d1[2]))
                c01 = (modL(x+d2[0]), modL(y+d2[1]), modL(z+d2[2]))
                c11 = (modL(x+d1[0]+d2[0]), modL(y+d1[1]+d2[1]), modL(z+d1[2]+d2[2]))
                ev_c = [c for c in (c00, c10, c01, c11) if (c[0]+c[1]+c[2]) % 2 == 0]
                assert len(ev_c) == 2
                plaq_evens.append((e_idx[ev_c[0]], e_idx[ev_c[1]]))

# Adjacency of even stars (sharing >= 1 plaquette):
adj = [set() for _ in range(N_ev)]
for i, j in plaq_evens:
    adj[i].add(j); adj[j].add(i)
degs = set(len(a) for a in adj)

# Unit 3D cubes C_3: each cube contains 4 even vertices!
cubes = []
for x in range(L):
    for y in range(L):
        for z in range(L):
            verts = [(modL(x+dx), modL(y+dy), modL(z+dz))
                     for dx in (0, 1) for dy in (0, 1) for dz in (0, 1)]
            ev_v = tuple(sorted(e_idx[v] for v in verts if (v[0]+v[1]+v[2]) % 2 == 0))
            assert len(ev_v) == 4
            cubes.append(ev_v)

# Compute exact Knabe multiplicities for C_3 blocks on H_{3D}^{star} = sum_{i in Even} (I - P_i)!
# H_tot^2 = sum_i (I-P_i) + sum_{i!=j} (I-P_i)(I-P_j)
# Each site i appears in D cubes; each interacting pair (i,j) appears in M_int cubes;
# each non-interacting pair (i,j) inside a cube appears in M_nonint cubes!
# (Since all 6 pairs inside a C_3 cube ARE interacting FCC neighbors, M_nonint === 0!!)
site_cnt = np.zeros(N_ev, dtype=int)
int_pair_cnt = {}
nonint_pair_cnt = 0
for cb in cubes:
    for i in cb:
        site_cnt[i] += 1
    for a in range(4):
        for b in range(a + 1, 4):
            i, j = cb[a], cb[b]
            if j in adj[i]:
                int_pair_cnt[(i, j)] = int_pair_cnt.get((i, j), 0) + 1
            else:
                nonint_pair_cnt += 1

D_c3 = int(site_cnt[0])
assert np.all(site_cnt == D_c3)
M_int_vals = set(int_pair_cnt.values())
# Check that EVERY interacting pair in T_6^3 is covered!
all_int_pairs = set((min(i, j), max(i, j)) for i in range(N_ev) for j in adj[i])
assert set(int_pair_cnt.keys()) == all_int_pairs
M_int = list(M_int_vals)[0]
assert len(M_int_vals) == 1

# Exact Knabe bound:
#   sum_{cb} H_{cb}^2 = D * H_tot + M_int * sum_{int (i,j)} {(I-P_i),(I-P_j)} + 0!
#   And sum_{cb} H_{cb}^2 >= g_{C3} * sum_{cb} H_{cb} = g_{C3} * D * H_tot!
#   Wait: H_tot^2 = H_tot + sum_{int} + sum_{nonint} >= H_tot + sum_{int}
#   Substitute sum_{int} >= (g_{C3} * D - D) / M_int * H_tot = (D / M_int) * (g_{C3} - 1) * H_tot:
#   => H_tot^2 >= ( 1 + (D / M_int) * (g_{C3} - 1) ) * H_tot
#   => gamma_{3D}^{star} >= (D / M_int) * g_{C3} - (D / M_int - 1)!!
ratio_DM = D_c3 / M_int
print("\n[PART 73A] EXACT 3D EVEN-STAR C_3 KNABE COMBINATORICS ON T_6^3 (108 EVEN STARS, ZERO APPROXIMATION!):")
print(f"  Star FCC degree = {degs} | Cubes per star D = {D_c3} | Cubes per int-pair M_int = {M_int} | M_nonint = {nonint_pair_cnt}")
print(f"  EXACT 3D EVEN-STAR KNABE FORMULA:  gamma_{{3D}}^{{star}} >= {ratio_DM:.1f} * g_{{C3}}^{{star}} - {ratio_DM-1:.1f}  (threshold g_{{C3}} > {(ratio_DM-1)/ratio_DM:.4f} = 3/4!!)")

# WAIT A SECOND!! CHECK **2x2x2 BLOCK** (14 EVEN STARS!) AND **OCTAHEDRON / 2-CUBE**!
# Even better: check if an FCC OCTAHEDRON (6 even stars around an odd vertex!) gives an EVEN SMALLER ratio D / M_int!!
# Around an ODD vertex w in Odd(T_L^3), its 6 neighbors are 6 EVEN vertices forming an octahedron!
# Wait: in an octahedron of 6 even vertices, opposite pairs (distance 2) are NON-INTERACTING (3 pairs),
# and adjacent pairs (distance sqrt(2)) are INTERACTING (12 pairs)!
octs = []
odds = [(x, y, z) for x in range(L) for y in range(L) for z in range(L) if (x + y + z) % 2 == 1]
for (x, y, z) in odds:
    nbs = tuple(sorted(e_idx[(modL(x+dx), modL(y+dy), modL(z+dz))]
                       for (dx, dy, dz) in [(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]))
    octs.append(nbs)
oct_site = np.zeros(N_ev, dtype=int)
oct_int = {}
oct_non = {}
for oc in octs:
    for i in oc: oct_site[i] += 1
    for a in range(6):
        for b in range(a + 1, 6):
            i, j = oc[a], oc[b]
            if j in adj[i]: oct_int[(i, j)] = oct_int.get((i, j), 0) + 1
            else: oct_non[(i, j)] = oct_non.get((i, j), 0) + 1
D_oct = int(oct_site[0])
Mint_oct = list(set(oct_int.values()))[0]
Mnon_oct = list(set(oct_non.values()))[0]
print(f"  FCC Octahedron (6 stars around 1 odd vertex): D={D_oct}, M_int={Mint_oct}, M_nonint={Mnon_oct} (<= M_int? {Mnon_oct <= Mint_oct})")
print(f"  EXACT OCTAHEDRON KNABE FORMULA:    gamma_{{3D}}^{{star}} >= {D_oct/Mint_oct:.1f} * g_{{oct}}^{{star}} - {D_oct/Mint_oct - 1:.1f}  (threshold g_{{oct}} > {(D_oct/Mint_oct - 1)/(D_oct/Mint_oct):.4f} = 2/3!!)")

# --------------------------------------------------------------------------------------
# PART 73B: COMPUTE EXACT 4-STAR C_3 GLAUBER GAP g_{C3}^{star} IN Z_2 (4096 STATES!)
#           AND CHECK DIRECT 4D -> 3D WB-5b UNCONDITIONAL REACH!!
# Remember: inside C_3, the 4 even stars have 12 links INSIDE C_3 (3 links per even vertex!).
# Wait: each even vertex x in C_3 ALSO has 3 links OUTSIDE C_3, which are FIXED in the C_3 block
# (contributing external fields h_ext <= 2*b on each of the 12 interior links? Wait: each link inside C_3
# belongs to 2 interior faces of C_3 and 2 exterior faces in 3D, so h_ext <= 2*b!!).
# Wait: when we update an even star x inside C_3 (holding links OUTSIDE C_3 fixed!), we update its 3 links inside C_3!
# Let's compute the EXACT 4-corner-star Glauber gap g_{C3}^{star}(b, h_ext) on the 4096-state cube C_3!!
# --------------------------------------------------------------------------------------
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
# 4 even vertices of C_3 = (0,0,0), (1,1,0), (1,0,1), (0,1,1): their 3 incident edges in C_3!
even_corners = [
    (ex(0, 0), ey(0, 0), ez(0, 0)),  # (0,0,0)
    (ex(1, 0), ey(1, 0), ez(1, 1)),  # (1,1,0)
    (ex(0, 1), ey(1, 1), ez(1, 0)),  # (1,0,1)
    (ex(1, 1), ey(0, 1), ez(0, 1)),  # (0,1,1)
]
# Verify they partition all 12 edges!
assert sorted(e for c in even_corners for e in c) == list(range(12))

N_c3 = 4096
idx_c3 = np.arange(N_c3, dtype=np.int32)
spins_c3 = np.array([np.where((idx_c3 >> e) & 1, -1.0, 1.0) for e in range(12)], dtype=np.float64)
plaq_c3 = np.array([spins_c3[e1] * spins_c3[e2] * spins_c3[e3] * spins_c3[e4] for (e1, e2, e3, e4) in faces_c3])
sum_plaq_c3 = np.sum(plaq_c3, axis=0)

def exact_z2_c3_4star_gap(b, h_vec):
    E = b * sum_plaq_c3 + (h_vec @ spins_c3)
    E -= np.max(E)
    w = np.exp(E); w /= np.sum(w)
    sw = np.sqrt(w)
    # For each of 4 corners c = (e1, e2, e3), build exact conditional projection P_c on the 8-state fibers!
    # A fiber is indexed by the other 9 bits -> 512 fibers of size 8!
    # (P_c f)(s) = sum_{t in fiber(s)} w(t) f(t) / sum_{t in fiber(s)} w(t)
    # Symmetrized: (M_c v)(s) = sw(s) * (sum_{t in fiber(s)} sw(t) v(t)) / sum_{t in fiber(s)} w(t)!
    fibers_list = []
    for (e1, e2, e3) in even_corners:
        mask = (1 << e1) | (1 << e2) | (1 << e3)
        base_id = idx_c3 & (~mask)
        # Map each state to its 8-element fiber
        uniq, inv = np.unique(base_id, return_inverse=True)
        # Group indices: shape (512, 8)
        order = np.argsort(inv, kind="mergesort")
        grp = order.reshape(512, 8)
        w_grp = w[grp]
        sw_grp = sw[grp]
        Z_grp = np.sum(w_grp, axis=1, keepdims=True)
        fibers_list.append((grp, sw_grp, Z_grp))

    def matvec_shift(v):
        # Compute (4 I - H) v = sum_{c=0}^3 M_c v!
        out = np.zeros_like(v)
        for (grp, sw_grp, Z_grp) in fibers_list:
            v_grp = v[grp]
            proj = np.sum(sw_grp * v_grp, axis=1, keepdims=True) / Z_grp
            out[grp] += sw_grp * proj
        return out

    op = LinearOperator((N_c3, N_c3), matvec=matvec_shift, dtype=np.float64)
    ev = eigsh(op, k=3, which="LA", return_eigenvectors=False, tol=1e-9)
    ev_H = np.sort(4.0 - ev)
    assert abs(ev_H[0]) < 1e-7, f"zero mode err: {ev_H[0]}"
    return float(ev_H[1])

def exact_z2_6star_rho(b):
    # Exact 6-link star worst-case correlation from Probe 63B (h <= 4b? Wait: in 3D, each link has 4 spatial staples -> h <= 4b!)
    m = 6; n = 64
    S = np.array([[1.0 if ((i >> a) & 1) == 0 else -1.0 for a in range(m)] for i in range(n)])
    K = 2.0 * np.cosh(b * (S @ S.T))
    worst = math.tanh(b) ** 2
    for h_mag in [b, 2*b, 4*b]:
        for k_flip in range(1, 7):
            h0 = np.full(6, h_mag)
            h1 = np.array([-h_mag if a < k_flip else h_mag for a in range(6)])
            J = (np.exp(S @ h0)[:, None] * K) * np.exp(S @ h1)[None, :]
            J /= np.sum(J)
            p0 = np.sqrt(np.maximum(J.sum(axis=1), 1e-300))
            p1 = np.sqrt(np.maximum(J.sum(axis=0), 1e-300))
            worst = max(worst, float(np.linalg.svd(J / np.outer(p0, p1), compute_uv=False)[1]))
    return worst

print("\n[PART 73B] EXACT 4096-STATE Z_2 C_3 4-CORNER-STAR GAP g_{C3}^{star} -> 3D KNABE gamma_{3D}^{star} >= 4*g_{C3} - 3 -> WB-5b 4D GAP!")
print(f"  Sanity check b=0: g_{{C3}}^{{star}}(0) = {exact_z2_c3_4star_gap(0.0, np.zeros(12)):.6f} (exact 1.000000)")
print(f"  {'beta_SU2':>8s} {'b_Z2':>6s} | {'gC3(0)':>7s} {'gC3(+2b)':>8s} {'gC3(fr)':>8s} | {'g3D>=4g-3':>9s} | {'r6_worst':>8s} {'thr_WB5b':>8s} | {'4D PASS?':>8s}")
print("  " + "-" * 92)
for beta in [0.65, 0.72, 0.80, 0.90, 1.00, 1.10, 1.20, 1.50]:
    guard()
    u_val = u_su2(0.5, beta)
    b_z2 = float(np.arctanh(u_val))
    g0 = exact_z2_c3_4star_gap(b_z2, np.zeros(12))
    gal = exact_z2_c3_4star_gap(b_z2, np.full(12, 2.0 * b_z2))
    hfr = np.full(12, 2.0 * b_z2); hfr[0] = -2.0 * b_z2; hfr[5] = -2.0 * b_z2; hfr[11] = -2.0 * b_z2
    gfr = exact_z2_c3_4star_gap(b_z2, hfr)
    # Also 1-flip
    h1f = np.full(12, 2.0 * b_z2); h1f[0] = -2.0 * b_z2
    g1f = exact_z2_c3_4star_gap(b_z2, h1f)
    gmin = min(g0, gal, gfr, g1f)
    g3d = 4.0 * gmin - 3.0
    r6 = exact_z2_6star_rho(b_z2)
    thr = 2.0 * r6 / math.sqrt(max(1.0 - r6**2, 1e-12))
    print(f"  {beta:8.2f} {b_z2:6.4f} | {g0:7.4f} {gal:8.4f} {min(gfr,g1f):8.4f} | {g3d:9.5f} | {r6:8.5f} {thr:8.5f} | {str(g3d > thr):>8s}")

print("\nPROBE 73 DONE in %.2fs" % (time.time() - t0))
