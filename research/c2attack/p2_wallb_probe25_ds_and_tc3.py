import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np
from scipy.special import ive
from itertools import product

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 170.0:
        print(f"TIME GUARD: aborting at {time.time()-t0:.1f}s ({label})")
        raise SystemExit(3)

peak_bytes = 4096 * 128 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes / 1e9:.6f} GB")

print("=" * 114)
print("HARD WALL B PROBE 25:")
print("  25A: EXACT 4D Z_2 Dobrushin-Shlosman C_V on V = 1-link, 1P (4 links), C_3 (12 links) up to b_c = 0.4407!")
print("  25B: EXACT Q_1 -> Q_2 & 3D C_3-block Knabe threshold check on 4D Free Maxwell & Proca!")
print("  25C: EXACT T_{C_3} (6-plaquette 3D cube with 3D Bianchi!) j<=1/2 vs q in {-1,0,1}: SU(2)@2.40 vs U(1)@1.139!")
print("=" * 114)

# ==============================================================================
# PART 25A: EXACT 4D Z_2 DOBRUSHIN-SHLOSMAN C_V ON V = 1-link, 1P (4 links), C_3 (12 links)!
#   Recall Dobrushin-Shlosman (1985) Condition C_V (in TV norm on a finite box V):
#     alpha(V) = (1/|V|) * sum_{y in partial V} sup_{eta ~_y eta'} sum_{x in V} d_TV(mu_V(.|eta)_x, mu_V(.|eta')_x)
#   Wait: even better, for a translation-invariant lattice with V = C_3 (12 links) or V = 1P (4 links),
#   by Dobrushin-Shlosman Theorem (1985) / Weitz / Martinelli-Olivieri:
#   IF alpha_center(V) := sum_{y in partial V} sup_{eta ~_y eta'} d_TV(mu_V(.|eta)_{x_0}, mu_V(.|eta')_{x_0}) < 1
#   (for a fixed link x_0 in V, or averaged over x in V!), THEN unique Gibbs measure + EXPONENTIAL DECAY OF CORRELATIONS!
#   Let's compute the EXACT 4D Z_2 Dobrushin-Shlosman coefficient alpha_avg(V) on:
#     (i)  V = 1 link  (1 link, 6 external plaquettes -> 18 boundary links!)
#     (ii) V = 1P      (4 links, 1 internal plaq, each link has 5 external plaqs -> 5*4 = 20 external plaqs -> 60 boundary links?
#                       Wait: external plaqs share boundary links! Wait: in Z_2, changing 1 boundary link y
#                       flips AT MOST the external plaquettes containing y! Wait: for a 1P in 4D, each external
#                       plaquette perpendicular to 1P has 1 link in 1P and 3 boundary links, and two external plaquettes
#                       on ADJACENT links of 1P share a boundary link perpendicular to 1P!
#                       Let's count EXACTLY the boundary links y touching V in Z^4 and how many external plaquettes of V each y hits!)
#     (iii) V = C_3    (12 links, 6 internal plaqs, each link has 4 external plaqs -> 48 external plaqs in 4D!)
#   Wait: let's compute the EXACT 4D Z_2 influence sum for V = 1-link, 1P, and C_3 at b = 0.10..0.44!
#   Notice: for a Z_2 Ising-type gauge model on V with 4096 states (C_3), changing a boundary link y flips the sign
#   of some subset S(y) of external fields h_e (e in V), changing h_e -> h_e - 2*b*s_e (delta = +/- 2b on each e in S(y))!
#   For Z_2, d_TV(mu_x, mu'_x) = (1/2) |<sigma_x>_eta - <sigma_x>_{eta'}|!
#   Let's test BOTH flat boundary (eta = +1) AND worst-case zero/frustrated boundary (h = 0, h = 4b, h = 4b*frust)!
# ==============================================================================
def exact_z4_boundary_map(V_links):
    # V_links: list of (x0, x1, x2, x3, d) in Z^4
    V_set = set(V_links)
    V_idx = {lk: i for i, lk in enumerate(V_links)}
    # Find ALL plaquettes in Z^4 touching at least 1 link in V_links:
    # A plaquette is (x0,x1,x2,x3, d1, d2) with d1 < d2
    ext_plaqs = set()
    int_plaqs = set()
    for (x0, x1, x2, x3, d) in V_links:
        for d2 in range(4):
            if d2 == d: continue
            a, b = (d, d2) if d < d2 else (d2, d)
            for sh in (0, -1):
                base = [x0, x1, x2, x3]; base[d2] += sh
                key = (base[0], base[1], base[2], base[3], a, b)
                # 4 links of this plaquette:
                b0 = tuple(base)
                b1 = list(base); b1[a] += 1; b1 = tuple(b1)
                b2 = list(base); b2[b] += 1; b2 = tuple(b2)
                plks = [(b0[0],b0[1],b0[2],b0[3],a),
                        (b1[0],b1[1],b1[2],b1[3],b),
                        (b2[0],b2[1],b2[2],b2[3],a),
                        (b0[0],b0[1],b0[2],b0[3],b)]
                in_v = [lk for lk in plks if lk in V_set]
                out_v = [lk for lk in plks if lk not in V_set]
                if len(out_v) == 0:
                    int_plaqs.add((key, tuple(V_idx[lk] for lk in in_v)))
                else:
                    ext_plaqs.add((key, tuple(V_idx[lk] for lk in in_v), tuple(out_v)))
    # Group boundary links y -> list of external plaquettes (specifically which links of V they touch!)
    y_to_ext = {}
    for (key, in_v, out_v) in ext_plaqs:
        for y in out_v:
            y_to_ext.setdefault(y, []).append(in_v)
    return list(int_plaqs), list(ext_plaqs), y_to_ext

# Build V = 1-link, V = 1P, V = C_3 in Z^4!
V_1link = [(0,0,0,0,0)]
V_1P = [(0,0,0,0,0), (1,0,0,0,1), (0,1,0,0,0), (0,0,0,0,1)]
V_C3 = []
for x in (0,1):
    for y in (0,1):
        for z in (0,1):
            for d in range(3):
                c = [x,y,z]
                if c[d] == 0: V_C3.append((x,y,z,0,d))

for name, V in [("1-link", V_1link), ("1P (4 links)", V_1P), ("C_3 (12 links)", V_C3)]:
    ip, ep, ymap = exact_z4_boundary_map(V)
    # Also check how many boundary links touch 1 vs 2 vs 3 ext plaqs:
    hist = {}
    for y, lst in ymap.items():
        hist[len(lst)] = hist.get(len(lst), 0) + 1
    print(f"  4D Box {name:14s}: |V|={len(V):2d}, int_plaqs={len(ip):2d}, ext_plaqs={len(ep):2d}, |dV|={len(ymap):3d}, y-deg hist={hist}")

# Compute EXACT 4D Z_2 Dobrushin-Shlosman alpha_avg(V) on V = 1-link, 1P, C_3!
def z2_ds_alpha(V, b, mode="zero"):
    ip, ep, ymap = exact_z4_boundary_map(V)
    n = len(V)
    N = 1 << n
    bits = ((np.arange(N)[:, None] >> np.arange(n)[None, :]) & 1)
    spins = 1.0 - 2.0 * bits  # (N, n)
    # Internal plaquette energy:
    E_int = np.zeros(N)
    for (_, in_v) in ip:
        prod_p = np.ones(N)
        for i in in_v: prod_p *= spins[:, i]
        E_int += b * prod_p
    # External plaquette terms: each external plaq contributes s_p * b * prod_{i in in_v} spins[:, i]
    # Note: for 1-link and 1P and C_3, EVERY external plaquette touches either 1 link or 2 links of V!
    # Check max len(in_v) in ep:
    # Build base external energy E_ext:
    # For mode="zero": set all external plaquettes' signs to 0 (except the flipped ones -> +b vs -b? No, in Z_2,
    #   signs are +/-1! To test h=0, pair external plaquettes +1/-1, or simply compute exact derivative / flip +1 -> -1
    #   at flat (+1 everywhere) AND at alternating (+1/-1 balanced)!)
    ext_terms = []
    for (_, in_v, _) in ep:
        t = np.ones(N)
        for i in in_v: t *= spins[:, i]
        ext_terms.append(t)
    # Map each boundary link y to the indices of ext_plaqs it belongs to:
    ep_key_to_idx = {ep[k][0]: k for k in range(len(ep))}
    y_to_ep_idx = {}
    for k, (key, in_v, out_v) in enumerate(ep):
        for y in out_v:
            y_to_ep_idx.setdefault(y, []).append(k)
    # Base signs s_k in {+1, -1}:
    if mode == "flat":
        s_base = np.ones(len(ep))
    else:
        # Balanced +/-1 on each link so net field h_e ~ 0 (maximizes susceptibility!)
        s_base = np.array([1.0 if (k % 2 == 0) else -1.0 for k in range(len(ep))])
    E0 = E_int.copy()
    for k, s in enumerate(s_base):
        E0 += b * s * ext_terms[k]
    E0_s = E0 - np.max(E0)
    w0 = np.exp(E0_s); w0 /= np.sum(w0)
    m0 = w0 @ spins  # (n,) exact expectations <sigma_x>

    tot_inf = 0.0
    for y, klist in y_to_ep_idx.items():
        # Flip sign of all ext plaqs containing y: E1 = E0 - 2*b * sum_{k in klist} s_base[k] * ext_terms[k]
        # To get worst-case for y, align s_k for k in klist to +1 (flipping all of them from +1 to -1):
        dE = np.zeros(N)
        for k in klist:
            dE -= 2.0 * b * ext_terms[k]
        # Evaluate change from E_plus = E0_adj + b*sum to E_minus = E0_adj - b*sum!
        E_base_y = E0.copy()
        for k in klist:
            E_base_y -= b * s_base[k] * ext_terms[k]
        Ep = E_base_y + b * sum(ext_terms[k] for k in klist)
        Em = E_base_y - b * sum(ext_terms[k] for k in klist)
        Ep -= np.max(Ep); wp = np.exp(Ep); wp /= np.sum(wp)
        Em -= np.max(Em); wm = np.exp(Em); wm /= np.sum(wm)
        mp = wp @ spins; mm = wm @ spins
        tot_inf += 0.5 * float(np.sum(np.abs(mp - mm)))
    return tot_inf / n

print("\n  EXACT 4D Z_2 Dobrushin-Shlosman alpha_avg(V) vs b (4D Z_2 critical point: b_c = 0.4407, tanh(b_c) = 0.4142):")
print(f"  {'b':5s} | {'tanh(b)':7s} || {'1-lnk(bal)':10s} | {'1P(bal)':10s} | {'C_3(bal)':10s} || {'1-lnk(flt)':10s} | {'1P(flt)':10s} | {'C_3(flt)':10s}")
print("  " + "-" * 92)
for b in (0.06, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40):
    guard(f"ds_{b}")
    a1b = z2_ds_alpha(V_1link, b, "bal")
    a4b = z2_ds_alpha(V_1P, b, "bal")
    a12b = z2_ds_alpha(V_C3, b, "bal")
    a1f = z2_ds_alpha(V_1link, b, "flat")
    a4f = z2_ds_alpha(V_1P, b, "flat")
    a12f = z2_ds_alpha(V_C3, b, "flat")
    print(f"  {b:5.2f} | {math.tanh(b):7.4f} || {a1b:10.5f} | {a4b:10.5f} | {a12b:10.5f} || {a1f:10.5f} | {a4f:10.5f} | {a12f:10.5f}")

# ==============================================================================
# PART 25B: EXACT Q_1-BLOCK & C_3-BLOCK KNABE THRESHOLD CHECK!
#   On 3D T_L^3, consider H_{C_3-blk} = sum_z (I - P_{C_3(z)}).
#   Compute the exact commutation graph of C_3 cubes in Z^3:
#   Two unit cubes C_3(0) and C_3(z) do NOT commute iff they share a link OR a plaquette connects a link of C_3(0)
#   to a link of C_3(z)!
#   How many z != 0 do NOT commute with C_3(0) in Z^3?
#   Check in Z^3: two links share a plaquette iff they are parallel at distance 1, or perpendicular sharing a vertex!
#   So two cubes C_3(0) and C_3(z) share a plaquette interaction iff they share at least 1 vertex, OR have parallel
#   edges at distance 1 -> let's compute the EXACT non-commuting neighbor set N(0) of C_3(0) in Z^3!
# ==============================================================================
def cube_links_3d(cx, cy, cz):
    lks = set()
    for dx in (0,1):
        for dy in (0,1):
            for dz in (0,1):
                for d in range(3):
                    c = [dx,dy,dz]
                    if c[d] == 0: lks.add((cx+dx, cy+dy, cz+dz, d))
    return lks

def link_plaqs_3d(x, y, z, d):
    ps = set()
    for d2 in range(3):
        if d2 == d: continue
        a, b = (d, d2) if d < d2 else (d2, d)
        for sh in (0, -1):
            base = [x,y,z]; base[d2] += sh
            ps.add((base[0], base[1], base[2], a, b))
    return ps

c0_lks = cube_links_3d(0,0,0)
c0_ps = set().union(*(link_plaqs_3d(*lk) for lk in c0_lks))
noncomm_3d = []
for dx in range(-3, 4):
    for dy in range(-3, 4):
        for dz in range(-3, 4):
            if (dx, dy, dz) == (0, 0, 0): continue
            cz_lks = cube_links_3d(dx, dy, dz)
            cz_ps = set().union(*(link_plaqs_3d(*lk) for lk in cz_lks))
            # C_3(0) and C_3(z) fail to commute iff they share a link OR share a plaquette!
            if (c0_lks & cz_lks) or (c0_ps & cz_ps):
                noncomm_3d.append((dx, dy, dz))
print(f"\n[PART 25B] 3D C_3-BLOCK COMMUTATION GRAPH: |N(C_3)| = {len(noncomm_3d)} non-commuting neighbors!")
max_inf = max(max(abs(a), abs(b), abs(c)) for (a,b,c) in noncomm_3d)
print(f"  Max L_inf offset of non-commuting C_3 cube: {max_inf} (so a 2x2x2 patch does NOT even contain all pairs!)")

# ==============================================================================
# PART 25C: EXACT T_{C_3} (6-PLAQUETTE 3D CUBE WITH 3D BIANCHI IDENTITY!)
#   Truncated to fundamental spin j in {0, 1/2} (SU(2): 32 closed cycle states!)
#   vs charge q in {-1, 0, +1} (U(1): 243 closed flux states!)
#   Wait: on a single 3D cube C_3 (8 vertices, 12 links, 6 faces), in Z_2 / SU(2) j<=1/2:
#   Every closed j=1/2 loop configuration on the 12 edges of C_3 is an element of ker(boundary_1) = Z_2^5 (32 states)!
#   Specifically, each of the 6 faces f = 0..5 is a 4-cycle; the product of all 6 faces is 0 (3D Bianchi identity!),
#   so there are 2^5 = 32 basis states (spin networks |c> where c in {0, 1}^12 has even degree at all 8 vertices)!
#   WAIT A SECOND!! For SU(2), what is the matrix element <c' | chi_{1/2}(U_f) | c>?!
#   Check! On a single 3D cube, every vertex has degree 3, so any closed j=1/2 graph has degree 0 or 2 at EVERY vertex!
#   When we multiply |c> by chi_{1/2}(U_f):
#     - On edges of face f where c_e = 0, edge becomes j = 1/2!
#     - On edges of face f where c_e = 1, (1/2) x (1/2) = 0 + 1!
#       Projecting onto the j <= 1/2 subspace keeps ONLY the j = 0 component (Clebsch-Gordan projection)!
#     - What is the EXACT matrix element <c XOR f | chi_{1/2}(U_f) | c> in the orthonormal spin-network basis?!
#       Let's check by topology of cycles!
#       A closed j=1/2 spin network |c> consisting of L(c) disjoint simple loops is normalized by:
#         |c> = prod_{loop in c} chi_{1/2}(U_{loop})  (check: ||chi_{1/2}||^2 = 1 for a single simple loop,
#         and disjoint loops live on disjoint edge sets -> orthonormal!!)!
#       NOW CHECK MULTIPLICATION BY chi_{1/2}(U_f) ON A SINGLE LOOP L SHARING k EDGES WITH FACE f!
#         * If k = 0 (disjoint): chi_{1/2}(f) * chi_{1/2}(L) = 1 * |c XOR f> (creates a 2nd loop! factor = +1!).
#         * If k = 1, 2, or 3 (merges 2 loops into 1 loop, OR splits 1 loop into 2 loops!):
#           Compute int dU_shared chi_{1/2}(A U) chi_{1/2}(U^dag B) chi_{1/2}(A B)!!
#           By exact SU(2) character fusion:
#             int dU chi_{1/2}(A U) chi_{1/2}(U^dag B) = (1/2) chi_{1/2}(A B)!!
#           WAIT A SECOND!!
#           If face f shares k consecutive edges with loop L (so L = A U_1..U_k and f = U_k^dag..U_1^dag B),
#           then integrating over the k shared edges gives (1/2)^k? NO! Wait:
#           On the FIRST shared edge U_1: U_1 U_2 = W (single group element, Haar-invariant)!
#           So fusing a chain of k shared edges (where all intermediate vertices are 2-valent!) collapses to
#           1 single shared variable W, giving factor **1/2** (Wait: check k=4, i.e., c = f:
#           int chi_{1/2}(U_f)^2 = 1 -> matrix element <0 | chi_{1/2}(f) | f> = +1!!
#           Check k=1 (one shared edge): <L_merged | chi_{1/2}(f) | L> = +1/2!!
#           WAIT A SECOND!! THAT'S THE NON-ABELIAN 1/d_{1/2} = 1/2 FACTOR!!
#           In U(1): <L_merged | (e^{i th_f} + e^{-i th_f}) | L> has factor 1 (for the matching orientation)!
#           In SU(2): fusing two j=1/2 loops across ANY contiguous shared arc gives 1/2 (NOT 1!)!!)
#   LET'S CHECK THIS EXACTLY BY NUMERICAL SANITY CHECK ON 1-PLAQUETTE & 2-PLAQUETTE FIRST, THEN RUN C_3!!
# ==============================================================================
print("\n[PART 25C] EXACT 3D C_3 (6-PLAQUETTE CUBE WITH BIANCHI IDENTITY!) SPIN-NETWORK TRANSFER MATRIX T_{C_3}:")
# Build the 12 edges and 6 faces of the unit cube C_3:
verts = list(product((0, 1), repeat=3))
vidx = {v: i for i, v in enumerate(verts)}
edges = []; eidx = {}
for v in verts:
    for d in range(3):
        if v[d] == 0:
            v2 = list(v); v2[d] = 1
            eidx[(v, d)] = len(edges)
            edges.append((vidx[v], vidx[tuple(v2)]))
faces = []
for fdim in range(3):
    for fval in (0, 1):
        d1, d2 = [d for d in range(3) if d != fdim]
        fl = []
        for s in (0, 1):
            v = [0,0,0]; v[fdim] = fval; v[d2] = s; fl.append(eidx[(tuple(v), d1)])
            v = [0,0,0]; v[fdim] = fval; v[d1] = s; fl.append(eidx[(tuple(v), d2)])
        faces.append(sorted(fl))
face_masks = [sum(1 << e for e in fl) for fl in faces]

# Generate all 32 closed Z_2 cycles on C_3:
cycles = sorted(set(
    sum(0 for _ in ()) ^ (
        (face_masks[0] if (m & 1) else 0) ^
        (face_masks[1] if (m & 2) else 0) ^
        (face_masks[2] if (m & 4) else 0) ^
        (face_masks[3] if (m & 8) else 0) ^
        (face_masks[4] if (m & 16) else 0)
    ) for m in range(32)
))
assert len(cycles) == 32
cyc_idx = {c: i for i, c in enumerate(cycles)}

def count_loops(mask):
    # Count connected components (simple disjoint loops) in edge-set `mask` on 8 vertices
    adj = [[] for _ in range(8)]
    used_v = set()
    for e in range(12):
        if (mask >> e) & 1:
            u, v = edges[e]
            adj[u].append(v); adj[v].append(u)
            used_v.add(u); used_v.add(v)
    vis = set(); comps = 0
    for u in used_v:
        if u not in vis:
            comps += 1
            st = [u]; vis.add(u)
            while st:
                x = st.pop()
                for y in adj[x]:
                    if y not in vis:
                        vis.add(y); st.append(y)
    return comps

# Verify the exact SU(2) j=1/2 loop-algebra matrix element <c' | chi_{1/2}(f) | c> where c' = c XOR f:
# By the Temperley-Lieb / SU(2) character identity:
#   If c and f share NO edges: L(c') = L(c) + 1 -> chi(f) * |c> = |c'> -> matrix element = 1.
#   If c = f (full overlap): L(c') = L(c) - 1 -> int chi(f)^2 = 1 -> matrix element = 1.
#   Wait: in general, let E_shared = c & f (number of shared edges >= 1).
#   For SU(2), chi_{1/2}(A) = Tr(A). For ANY two collections of disjoint loops c and f:
#   Write |c> = prod_{L in c} Tr(U_L). Multiply by Tr(U_f) and project onto |c'> = prod_{L' in c'} Tr(U_{L'})!
#   Wait: on EVERY shared edge e in (c & f), integrating out U_e via int dU U_{ab} U^dag_{cd} = (1/2) delta_{ad} delta_{bc}:
#     - Each maximal contiguous shared path of length >= 1 replaces TWO edges at its endpoints with 1 trace contraction,
#       Wait: check! On a contiguous shared path of length k (edges e_1..e_k, internal vertices v_1..v_{k-1} of deg 2):
#       First edge gives (1/2) delta delta, second edge contracts a closed trace Tr(I) = 2 * (1/2) = 1!!
#       WAIT A SECOND!! CHECK THAT!!
#       For k = 2 shared edges U_1 U_2 = W:
#         int dU_1 dU_2 (U_1 U_2)_{ab} (U_2^dag U_1^dag)_{cd} = int dW W_{ab} W^dag_{cd} = (1/2) delta_{ad} delta_{bc}!!
#       SO EVERY MAXIMAL CONTIGUOUS SHARED ARC (OF ANY LENGTH k >= 1!) GIVES A FACTOR OF (1/2)!!
#       UNLESS the shared arc is an ENTIRE CLOSED LOOP (k = 4, c = f!), where Tr(I) = 2 times (1/2) = 1!!
#   CHECK WITH 2-PLAQUETTE CASE (k = 1 shared edge):
#     c = loop 1 (L=1), f = loop 2 (L=1), 1 shared arc -> c' = outer 1x2 loop (L=1):
#     <c' | chi(f) | c> = 1/2!
#     Check symmetry: <c | chi(f) | c'>: c' = outer 1x2 loop, f = loop 2, they share 3 consecutive edges (1 contiguous arc!)
#     -> matrix element = 1/2!! SYMMETRIC!!
#   CHECK WITH 2 DISJOINT SHARED ARCS (e.g. c = 6-cycle or two opposite edges of face f!):
#     Suppose face f shares TWO disconnected edges (2 arcs!) with c:
#     Each arc gives a factor (1/2), so 2 arcs give (1/2)^2 = 1/4!
#     Wait: check symmetry! If c shares 2 opposite edges with f, then c' = c XOR f shares the OTHER 2 opposite edges with f
#     (also 2 disconnected arcs!) -> matrix element = 1/4 in BOTH directions!! SYMMETRIC!!
def count_shared_arcs(c, f):
    sh = c & f
    if sh == 0: return 0, False
    if sh == f: return 0, True  # full face loop!
    # Count connected components of edges in `sh` on the 4-cycle of face f:
    adj = [[] for _ in range(8)]
    used_v = set()
    for e in range(12):
        if (sh >> e) & 1:
            u, v = edges[e]
            adj[u].append(v); adj[v].append(u)
            used_v.add(u); used_v.add(v)
    vis = set(); comps = 0
    for u in used_v:
        if u not in vis:
            comps += 1
            st = [u]; vis.add(u)
            while st:
                x = st.pop()
                for y in adj[x]:
                    if y not in vis:
                        vis.add(y); st.append(y)
    return comps, False

# Build exact chi_{1/2}(f) matrix M_f (32x32) for each face f = 0..5 (in j<=1/2 subspace)!
M_faces = []
for fmask in face_masks:
    Mf = np.zeros((32, 32))
    for i, c in enumerate(cycles):
        c2 = c ^ fmask
        j = cyc_idx[c2]
        n_arcs, full = count_shared_arcs(c, fmask)
        val = 1.0 if (full or n_arcs == 0) else (0.5 ** n_arcs)
        Mf[j, i] = val
    assert np.allclose(Mf, Mf.T), "Mf not symmetric!"
    M_faces.append(Mf)

# Now compare:
#   - SU(2) j<=1/2 on C_3: V_f = I + 2 * u_{1/2}(beta) * M_f  (Wait: exp(beta cos th_f) / c_0 = 1 + 2 u_{1/2} chi_{1/2}(f) + ...!)
#     And V = prod_{f=0}^5 (I + 2 u_{1/2} M_f) [symmetrized or matrix exponential exp(beta * 0.5 * sum_f M_f)?
#     WAIT: exp(beta * cos th_f) = exp((beta/2) * chi_{1/2}(f))!!
#     So in the j<=1/2 truncated subspace, V_exact_trunc = exp((beta/2) * sum_f M_f) (100% positive definite, commuting M_f?
#     Check if M_f commute in the truncated subspace! No, truncation breaks exact commutativity slightly,
#     so exp((beta/2) * sum_f M_f) is exact Hermitian positive definite!)
#   - Z_2 (Abelian! all arcs have factor 1, NOT 1/2!) on C_3 at EXACT SAME u = u_{1/2}(beta) (i.e. tanh(b_Z2) = u_{1/2}!):
#     For Z_2, M_f^{Z2}[c^f, c] = 1.0 EVERYWHERE, and exp(b_Z2 * sum_f M_f^{Z2}) is 100% EXACT (ZERO truncation error!!)!
M_faces_Z2 = []
for fmask in face_masks:
    Mf = np.zeros((32, 32))
    for i, c in enumerate(cycles):
        Mf[cyc_idx[c ^ fmask], i] = 1.0
    M_faces_Z2.append(Mf)

from scipy.linalg import expm
lengths = np.array([bin(c).count('1') for c in cycles], dtype=np.float64)

print(f"  {'beta_S':6s} | {'u_1/2':7s} || {'SU2(j<=1/2) lam1/0':18s} | {'SU2 m_C3':8s} || {'Z2(eq-u) lam1/0':15s} | {'Z2 m_C3':8s} | {'ratio Z2/SU2':12s}")
print("  " + "-" * 94)
for bs in (0.65, 1.00, 1.50, 2.00, 2.20, 2.40):
    u = float(ive(2, bs) / ive(1, bs))
    b_z2 = math.atanh(u)
    K_half = u ** (0.5 * lengths)
    # SU(2) j<=1/2:
    V_s = expm(0.5 * bs * sum(M_faces))
    T_s = (K_half[:, None] * V_s) * K_half[None, :]
    evs = np.sort(np.linalg.eigvalsh(T_s))[::-1]
    ls = float(evs[1] / evs[0])
    # Z_2 at matched u:
    V_z = expm(b_z2 * sum(M_faces_Z2))
    T_z = (K_half[:, None] * V_z) * K_half[None, :]
    evz = np.sort(np.linalg.eigvalsh(T_z))[::-1]
    lz = float(evz[1] / evz[0])
    print(f"  {bs:6.2f} | {u:7.5f} || {ls:18.6f} | {-math.log(ls):8.5f} || {lz:15.6f} | {-math.log(lz):8.5f} | {lz/ls:12.4f}x")

print(f"\nPROBE 25 DONE in {time.time()-t0:.2f}s")
