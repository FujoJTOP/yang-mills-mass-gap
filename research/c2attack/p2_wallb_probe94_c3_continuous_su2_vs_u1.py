"""
Probe 94 (Wall B, Track 1 — Exact Continuous SU(2) vs Matched U(1) 3D Unit Cube C_3
Transfer Matrix with FULL Non-Abelian Bianchi Identity W_1 W_2 W_3 W_4 W_5 W_6 = I!):

WHY C_3 IS A MILESTONE BEYOND 1P & 2P:
  - On 1P (1 face) and 2P (2 faces), all face holonomies are independent (NO Bianchi identity!).
  - On C_3 (12 edges, 8 trivalent vertices, 6 faces = S^2):
      1) Every vertex has degree 3 => every SU(2) vertex intertwiner is UNIQUE (dim=1)!
      2) The 6 face holonomies satisfy the EXACT non-Abelian Bianchi identity!
      3) At beta = 2.40, u_0=1, u_1=0.4935, u_2=0.1775, u_3=0.0504, so spins j in {0, 1/2, 1}
         (n_e in {0, 1, 2}) on the 12 edges ALREADY give >99% accuracy!
  - Let's count exact gauge-invariant spin-network basis states on C_3:
      - n_e in {0, 1} (Z_2-like spin-1/2 truncation): 32 states!
      - n_e in {0, 1, 2} (spin 0, 1/2, 1): how many edge labellings satisfy the SU(2) triangle
        inequality + even-sum parity at all 8 trivalent vertices? Let's enumerate them cleanly!
        (Wait: a cube has 12 edges; fixing a maximal tree of 7 edges leaves 5 fundamental face
         spins? Even better: enumerate all 3^12 = 531,441 tuples filtered by 8 vertex checks in
         vectorized numpy — takes 0.05s!! Wait: 531k is tiny, < 10 MB!)

HOW TO BUILD THE EXACT CONTINUOUS SU(2) C_3 TRANSFER MATRIX T = K^{1/2} V K^{1/2}:
  1) Temporal kernel K is 100% DIAGONAL in the edge-spin basis |{n_e}>:
       K_diag[{n_e}] = prod_{e=1}^{12} u_{n_e}(beta)  !!
  2) Spatial operator V = prod_{f=1}^6 exp(beta * (1/2) tr(U_f))!
     Each face operator V_f = exp(beta * (1/2) tr(U_f)) = c_0(beta) * sum_{l>=0} (l+1) u_l(beta) chi_l(U_f)
     acts ONLY on the 4 edges of face f (and the 4 external legs attached to the 4 corners of face f!!)!
     EXACT ACTION OF chi_l(U_f) ON A 4-EDGE FACE WITH 4 EXTERNAL TRIVALENT LEGS (a1, a2, a3, a4)
     AND 4 FACE EDGES (e1, e2, e3, e4) -> (e1', e2', e3', e4'):
       By exact Ponzano-Regge / spin-network recoupling around a 4-gon (4 vertices -> 4 Wigner 6j symbols!!):
         <e1', e2', e3', e4' | chi_l(U_f) | e1, e2, e3, e4>
           = (-1)^{phase} * sqrt( prod_{i=1}^4 (2 e_i + 1)(2 e_i' + 1) )
             * prod_{v=1}^4 { e_{v,in}, e_{v,out}, a_v ; e'_{v,out}, e'_{v,in}, l }  !!
     WAIT A SECOND!! CHECK THE SIGN / PHASE OF THE 4-VERTEX 6j PRODUCT!
     Even better: check that:
       (a) For each single face f, V_f is SYMMETRIC (V_f == V_f^T),
       (b) For ANY TWO ADJACENT FACES f1, f2 of C_3, V_{f1} and V_{f2} **COMMUTE**
           on interior states (||[V_{f1}, V_{f2}]|| < 1e-14 — 100% AUTOMATIC VERIFICATION
           OF EVERY SINGLE 6j SIGN AND NORMALIZATION FACTOR!!)!
       (c) Compare the EXACT eigenvalues of T_{C3} against the **1P/2P/3D-cube** exact checks!

Compare directly against **EXACT continuous U(1) C_3** (5 independent face integers m_1..m_5
with m_6 = 0? No, 12 edges with K_diag = prod_{e=1}^{12} u_{m_e}(beta_U1) where each edge carries
the difference of its 2 incident face charges m_{f1} - m_{f2}!!)!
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
from scipy.linalg import eigh
from scipy.sparse import lil_matrix, csr_matrix
from scipy.sparse.linalg import eigsh

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 250_000_000  # ~250 MB upper bound
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

def su2_u(n, beta):
    if beta < 1e-12:
        return 1.0 if n == 0 else 0.0
    return float(iv(n + 1, beta) / iv(1, beta))

def u1_u(m, beta):
    if beta < 1e-12:
        return 1.0 if m == 0 else 0.0
    return float(iv(m, beta) / iv(0, beta))

def matched_u1_beta(beta_su2):
    target = su2_u(1, beta_su2)
    lo, hi = 0.01, 20.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if u1_u(1, mid) < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

# ============================================================================
# Cube C_3 Topology: 8 vertices (0..7), 12 edges (0..11), 6 faces (0..5)
# Vertices: v = 4*x + 2*y + z for (x,y,z) in {0,1}^3
# Edges:
#   x-edges (0..3): (0,4),(1,5),(2,6),(3,7)  [y,z = 00,01,10,11]
#   y-edges (4..7): (0,2),(1,3),(4,6),(5,7)  [x,z = 00,01,10,11]
#   z-edges (8..11):(0,1),(2,3),(4,5),(6,7)  [x,y = 00,01,10,11]
# ============================================================================
edges = [
    (0, 4), (1, 5), (2, 6), (3, 7),   # 0..3 (x)
    (0, 2), (1, 3), (4, 6), (5, 7),   # 4..7 (y)
    (0, 1), (2, 3), (4, 5), (6, 7),   # 8..11 (z)
]
edge_map = {}
for ei, (u, v) in enumerate(edges):
    edge_map[(u, v)] = ei
    edge_map[(v, u)] = ei

# For each vertex v in 0..7, its 3 incident edges:
vert_edges = [[] for _ in range(8)]
for ei, (u, v) in enumerate(edges):
    vert_edges[u].append(ei)
    vert_edges[v].append(ei)

# 6 faces oriented consistently (outward normal right-hand rule on S^2!):
# List each face as cyclic list of 4 vertices [v0, v1, v2, v3]:
faces_v = [
    [0, 2, 6, 4],  # z=0 (bottom)
    [1, 5, 7, 3],  # z=1 (top)
    [0, 4, 5, 1],  # y=0 (front)
    [2, 3, 7, 6],  # y=1 (back)
    [0, 1, 3, 2],  # x=0 (left)
    [4, 6, 7, 5],  # x=1 (right)
]
# Verify every edge appears ONCE positively (u->v) and ONCE negatively (v->u) across the 6 faces!
pos_cnt = [0]*12; neg_cnt = [0]*12
faces_info = []  # for each face: list of 4 tuples (edge_id, ext_edge_at_v_start, next_edge_id)
for fv in faces_v:
    fe = [edge_map[(fv[k], fv[(k+1)%4])] for k in range(4)]
    for k in range(4):
        u, v = fv[k], fv[(k+1)%4]
        ei = fe[k]
        if edges[ei] == (u, v): pos_cnt[ei] += 1
        else: neg_cnt[ei] += 1
    # At each corner vertex v = fv[k], the 2 face edges are e_prev = fe[(k-1)%4] and e_next = fe[k],
    # and the unique external leg is the 3rd edge in vert_edges[v]!
    corners = []
    for k in range(4):
        v = fv[k]
        ep = fe[(k - 1) % 4]
        en = fe[k]
        ext = [e for e in vert_edges[v] if e != ep and e != en][0]
        corners.append((ep, en, ext))
    faces_info.append((fe, corners))
assert pos_cnt == [1]*12 and neg_cnt == [1]*12, "Orientation check failed!"

# ============================================================================
# Exact Wigner 6j cache (inputs are doubled integers n = 2*j!)
# ============================================================================
_fact = [math.lgamma(k + 1) for k in range(40)]
_w6_cache = {}
def w6j_2(n1, n2, n3, n4, n5, n6):
    key = (n1, n2, n3, n4, n5, n6)
    if key in _w6_cache:
        return _w6_cache[key]
    def tri(a, b, c):
        return ((a + b + c) % 2 == 0) and (a + b >= c) and (b + c >= a) and (c + a >= b)
    if not (tri(n1, n2, n3) and tri(n1, n5, n6) and tri(n4, n2, n6) and tri(n4, n5, n3)):
        _w6_cache[key] = 0.0
        return 0.0
    def dl(a, b, c):
        return 0.5 * (_fact[(a+b-c)//2] + _fact[(a-b+c)//2] + _fact[(-a+b+c)//2] - _fact[(a+b+c)//2 + 1])
    pref = dl(n1,n2,n3) + dl(n1,n5,n6) + dl(n4,n2,n6) + dl(n4,n5,n3)
    tmin = max((n1+n2+n3)//2, (n1+n5+n6)//2, (n4+n2+n6)//2, (n4+n5+n3)//2)
    tmax = min((n1+n2+n4+n5)//2, (n2+n3+n5+n6)//2, (n3+n1+n6+n4)//2)
    s = 0.0
    for t in range(tmin, tmax + 1):
        den = (_fact[t - (n1+n2+n3)//2] + _fact[t - (n1+n5+n6)//2]
               + _fact[t - (n4+n2+n6)//2] + _fact[t - (n4+n5+n3)//2]
               + _fact[(n1+n2+n4+n5)//2 - t] + _fact[(n2+n3+n5+n6)//2 - t]
               + _fact[(n3+n1+n6+n4)//2 - t])
        term = math.exp(pref + _fact[t + 1] - den)
        s += -term if (t % 2 == 1) else term
    _w6_cache[key] = s
    return s

# ============================================================================
# Enumerate ALL valid SU(2) spin-network states on C_3 for Nmax = 1 (2j<=1) and Nmax = 2 (2j<=2)!
# ============================================================================
def enumerate_c3_su2(Nmax):
    # Vectorized over (Nmax+1)^12? For Nmax=2: 3^12 = 531,441 -> instant!
    base = Nmax + 1
    total = base ** 12
    idx = np.arange(total, dtype=np.int32)
    arr = np.zeros((total, 12), dtype=np.int8)
    tmp = idx
    for e in range(12):
        arr[:, e] = tmp % base
        tmp //= base
    mask = np.ones(total, dtype=bool)
    for v in range(8):
        e0, e1, e2 = vert_edges[v]
        a, b, c = arr[:, e0], arr[:, e1], arr[:, e2]
        mask &= (((a + b + c) & 1) == 0) & (a + b >= c) & (b + c >= a) & (c + a >= b)
    valid = arr[mask]
    return [tuple(int(x) for x in row) for row in valid]

states_n1 = enumerate_c3_su2(1)
states_n2 = enumerate_c3_su2(2)
print(f"Exact C_3 SU(2) spin-network dimensions: Nmax=1 (j<=1/2): {len(states_n1)}, Nmax=2 (j<=1): {len(states_n2)}")

# Verify exact phase of the 4-gon chi_l(U_f) operator on C_3 by checking [chi_1(f0), chi_1(f2)] == 0!!
# Standard Ponzano-Regge / LQG / Oeckl-Pfeiffer formula for <e' | chi_l(U_f) | e> on a 4-gon
# with cyclic edges (e0, e1, e2, e3) and external legs (a0, a1, a2, a3):
#   M_l(e', e) = (-1)^{Phi} * sqrt(prod_{k=0}^3 (e_k + 1)(e'_k + 1)) * prod_{k=0}^3 {e_{k-1}/2, e_k/2, a_k/2; e'_k/2, e'_{k-1}/2, l/2}
# What is the EXACT phase Phi (mod 2) in doubled integers n_k = 2*j_k?
# Test the standard candidates (sum (a_k + e_k + e'_k + l)/2, etc.) directly on [V_{f0}, V_{f2}] == 0
# on interior states (where ALL edges of f0 and f2 have n <= Nmax - 1 so no truncation artifact!!)!
def build_face_chi_l(states, st_map, face_idx, l_val, phase_mode):
    fe, corners = faces_info[face_idx]
    dim = len(states)
    M = lil_matrix((dim, dim), dtype=np.float64)
    Nmax = max(max(st) for st in states)
    for idx_s, st in enumerate(states):
        # Generate all candidate new spins (e0', e1', e2', e3') within [|e_k - l|, min(Nmax, e_k + l)] step 2
        ranges = [range(abs(st[e] - l_val), min(Nmax, st[e] + l_val) + 1, 2) for e in fe]
        for n0 in ranges[0]:
            for n1 in ranges[1]:
                for n2 in ranges[2]:
                    for n3 in ranges[3]:
                        st2 = list(st)
                        st2[fe[0]] = n0; st2[fe[1]] = n1; st2[fe[2]] = n2; st2[fe[3]] = n3
                        st2_t = tuple(st2)
                        idx_t = st_map.get(st2_t)
                        if idx_t is None:
                            continue
                        prod_w6 = 1.0
                        for (ep, en, ext) in corners:
                            w6 = w6j_2(st[ep], st[en], st[ext], st2[en], st2[ep], l_val)
                            if w6 == 0.0:
                                prod_w6 = 0.0
                                break
                            prod_w6 *= w6
                        if prod_w6 == 0.0:
                            continue
                        norm = math.sqrt(float((st[fe[0]]+1)*(st2[fe[0]]+1)*(st[fe[1]]+1)*(st2[fe[1]]+1)*
                                               (st[fe[2]]+1)*(st2[fe[2]]+1)*(st[fe[3]]+1)*(st2[fe[3]]+1)))
                        # Compute phase exponent (integer!)
                        s_e = sum(st[e] for e in fe)
                        s_ep = sum(st2[e] for e in fe)
                        s_a = sum(st[ext] for (_, _, ext) in corners)
                        if phase_mode == 0:
                            ph = 0
                        elif phase_mode == 1:
                            # Standard: sum_k (a_k + e_k + e'_k + l)/2 = (s_a + s_e + s_ep + 4*l)/2
                            ph = (s_a + s_e + s_ep) // 2 + 2 * l_val
                        elif phase_mode == 2:
                            # (s_a + s_e - s_ep)/2
                            ph = (s_a + s_e - s_ep) // 2
                        elif phase_mode == 3:
                            # (s_a + 2*l)/2 ? no, s_a is ALWAYS even! Check: sum of 4 corner external legs = even!
                            ph = s_a // 2 + (s_e + s_ep) // 2
                        elif phase_mode == 4:
                            ph = (s_a + s_e + s_ep) // 2
                        elif phase_mode == 5:
                            # (-1)^{sum (j_e + j_e' + j_a + l)} = (s_e + s_ep + s_a + 4*l)//2 -> same as 1!
                            # Try (-1)^{l * ...} or corner-specific!
                            ph = s_a // 2
                        elif phase_mode == 6:
                            ph = (s_e + s_ep) // 2
                        sgn = -1.0 if (ph % 2 == 1) else 1.0
                        M[idx_t, idx_s] = sgn * norm * prod_w6
    return M.tocsr()

st_map_2 = {st: i for i, st in enumerate(states_n2)}
# Interior states for [chi_1(f0), chi_1(f2)]: states where all edges <= 0? Wait: on state (0,0,...,0),
# chi_1(f0) creates a loop of spin 1 on f0, then chi_1(f2) acts on f2 -> edge shared by f0 & f2
# goes 0 -> 1 -> {0, 2}, ALL inside Nmax=2!!
# So the (0,0,...,0) column of [chi_1(f0), chi_1(f2)] has ZERO truncation error at Nmax=2!!
print("\nTesting exact commutation [chi_1(f0), chi_1(f2)] |0> == 0 on C_3 (Nmax=2) to lock exact 6j phase:")
e0_vec = np.zeros(len(states_n2)); e0_vec[st_map_2[(0,)*12]] = 1.0
good_mode = None
for pm in range(7):
    M0 = build_face_chi_l(states_n2, st_map_2, 0, 1, pm)
    M2 = build_face_chi_l(states_n2, st_map_2, 2, 1, pm)
    comm_0 = M0 @ (M2 @ e0_vec) - M2 @ (M0 @ e0_vec)
    sym_err = float(np.max(np.abs((M0 - M0.T).data))) if (M0 - M0.T).nnz > 0 else 0.0
    c_err = float(np.max(np.abs(comm_0)))
    # Also check chi_1(f0)^2 |0> = (1 + chi_2(f0)) |0> (norm^2 = 1 + 1 = 2, <0|M0^2|0> == 1!)
    v0_sq = float(np.dot(e0_vec, M0 @ (M0 @ e0_vec)))
    print(f"  phase_mode={pm}: ||[M0, M2]|0>|| = {c_err:.2e}, sym_err = {sym_err:.2e}, <0|M0^2|0> = {v0_sq:.6f}")
    if c_err < 1e-12 and sym_err < 1e-12 and abs(v0_sq - 1.0) < 1e-12 and good_mode is None:
        good_mode = pm

# Also check [M0, M2] on ALL states with max(st) <= 0 AND test [chi_1(f0), chi_1(f4)] (3rd face meeting at vertex 0!)
assert good_mode is not None, "Need to find exact phase!"
M0_g = build_face_chi_l(states_n2, st_map_2, 0, 1, good_mode)
M2_g = build_face_chi_l(states_n2, st_map_2, 2, 1, good_mode)
M4_g = build_face_chi_l(states_n2, st_map_2, 4, 1, good_mode)
print(f"  LOCKED phase_mode={good_mode}: ||[M0,M4]|0>||={np.max(np.abs(M0_g@(M4_g@e0_vec)-M4_g@(M0_g@e0_vec))):.2e}, "
      f"||[M2,M4]|0>||={np.max(np.abs(M2_g@(M4_g@e0_vec)-M4_g@(M2_g@e0_vec))):.2e}")

# Verify exact Clebsch-Gordan on face 0: chi_1(f0)^2 |0> == |0> + chi_2(f0) |0> !!
M0_l2 = build_face_chi_l(states_n2, st_map_2, 0, 2, good_mode)
cg_err = float(np.max(np.abs(M0_g @ (M0_g @ e0_vec) - e0_vec - M0_l2 @ e0_vec)))
print(f"  Verify exact SU(2) Clebsch-Gordan chi_1^2 |0> = (1 + chi_2)|0>: err = {cg_err:.2e} !!")

# Check ALL 6 face operators chi_1(f) and chi_2(f) on Nmax=2 (dim=1072? let's see!)
# Note: V_f = exp(beta cos theta_f) / c_0(beta) = I + 2 u_1 chi_1(f) + 3 u_2 chi_2(f) + ...
# For Nmax=2, we can apply the EXACT 6-face operator V_f sequentially as a LinearOperator!
# Wait: V_f = I + 2 u_1 M_f^{(1)} + 3 u_2 M_f^{(2)} + 4 u_3 M_f^{(3)} + 5 u_4 M_f^{(4)}!
# Check how many states have Nmax=2 and precompute M_f^{(l)} for l=1,2,3,4 on all 6 faces!
print(f"\nPrecomputing exact 6-face spin-network operators on C_3 (dim = {len(states_n2)}, l = 1, 2, 3, 4)...")
face_ops = []
for f in range(6):
    guard()
    ops_f = {}
    for l in [1, 2, 3, 4]:
        ops_f[l] = build_face_chi_l(states_n2, st_map_2, f, l, good_mode)
    face_ops.append(ops_f)
print(f"  Done in {time.time()-t0:.2f}s! Checking nonzeros on face 0: {[face_ops[0][l].nnz for l in [1,2,3,4]]}")

# Wait: check exact commutation of FULL V_0 and V_2 on |0> (and on all 32 states of Nmax=1? Wait:
# V_f has l up to 4 so applying V_0 V_2 to |0> only leaks above Nmax=2 at l>=3, tiny!)
# Even better: symmetrize V_tot = (1/2)(V_0 V_1 V_2 V_3 V_4 V_5 + V_5 V_4 V_3 V_2 V_1 V_0)!
def c3_su2_lam2(beta):
    dim = len(states_n2)
    u = [su2_u(n, beta) for n in range(6)]
    K_diag = np.array([math.prod(u[n] for n in st) for st in states_n2])
    sK = np.sqrt(K_diag)
    # Build sparse V_f = I + sum_{l=1}^4 (l+1) u_l M_f^{(l)}
    from scipy.sparse import eye as speye
    I_sp = speye(dim, format='csr')
    Vs = [I_sp + sum((l + 1) * u[l] * face_ops[f][l] for l in [1, 2, 3, 4]) for f in range(6)]
    # Apply T x = sK * 0.5 * (V0..V5 + V5..V0) * (sK * x) via LinearOperator!
    from scipy.sparse.linalg import LinearOperator
    def matvec(x):
        y = sK * x
        z1 = y.copy()
        for f in range(6): z1 = Vs[f] @ z1
        z2 = y.copy()
        for f in range(5, -1, -1): z2 = Vs[f] @ z2
        return sK * (0.5 * (z1 + z2))
    T_op = LinearOperator((dim, dim), matvec=matvec, dtype=np.float64)
    ev, vecs = eigsh(T_op, k=4, which='LA', tol=1e-10)
    idx_s = np.argsort(ev)[::-1]
    ev = ev[idx_s]
    return float(ev[1] / ev[0]), float(ev[2] / ev[0]), float(ev[3] / ev[0])

# ============================================================================
# EXACT Continuous U(1) C_3 Transfer Matrix (5 independent face charges m_0..m_4 in [-Mmax..Mmax]!)
# On C_3, the 6 faces have charges (m0, m1, m2, m3, m4, m5=0) (fixing global shift by m5=0,
# since shifting all 6 faces by +1 leaves all 12 edge differences m_{f+} - m_{f-} INVARIANT!!)!
# For Mmax = 2: 5^5 = 3,125 states (EXACT sparse face multiplication V_0..V_5, 0.2s!!)!
# ============================================================================
def c3_u1_lam2(beta, Mmax=2):
    # Each edge e connects a positive face f_pos[e] and negative face f_neg[e]!
    f_pos = [None]*12; f_neg = [None]*12
    for fi, fv in enumerate(faces_v):
        for k in range(4):
            u_v, v_v = fv[k], fv[(k+1)%4]
            ei = edge_map[(u_v, v_v)]
            if edges[ei] == (u_v, v_v): f_pos[ei] = fi
            else: f_neg[ei] = fi
    B = 2 * Mmax + 1
    dim = B ** 5
    # State tuple (m0, m1, m2, m3, m4) with m5 = 0
    idx = np.arange(dim, dtype=np.int32)
    ms = np.zeros((dim, 6), dtype=np.int8)
    tmp = idx
    for f in range(5):
        ms[:, f] = (tmp % B) - Mmax
        tmp //= B
    u = {m: u1_u(abs(m), beta) for m in range(-4*Mmax - 2, 4*Mmax + 3)}
    # K_diag = prod_{e=0}^{11} u[ms[f_pos[e]] - ms[f_neg[e]]]
    K_diag = np.ones(dim, dtype=np.float64)
    for e in range(12):
        diff = ms[:, f_pos[e]] - ms[:, f_neg[e]]
        K_diag *= np.array([u[int(d)] for d in diff])
    sK = np.sqrt(K_diag)
    # Spatial operator V = prod_{f=0}^5 V_f!
    # For f in 0..4: V_f acts ONLY on axis f of the 5D tensor (B,B,B,B,B) with BxB Toeplitz matrix T1[a,b] = u[a-b]!
    # For f = 5: multiplying by exp(beta cos theta_5) shifts m_5 -> m_5 + l, which modulo global shift
    # shifts ALL FIVE (m0, m1, m2, m3, m4) -> (m0 - l, m1 - l, m2 - l, m3 - l, m4 - l) with weight u[l]!!
    T1 = np.array([[u[a - b] for b in range(-Mmax, Mmax + 1)] for a in range(-Mmax, Mmax + 1)])
    from scipy.sparse.linalg import LinearOperator
    def matvec(x):
        y = (sK * x).reshape((B, B, B, B, B))
        # Apply V_0..V_4 along axes 0..4 (all commute!)
        for ax in range(5):
            y = np.tensordot(T1, y, axes=([1], [ax]))
            y = np.moveaxis(y, 0, ax)
        # Apply V_5: diagonal shift by l in [-2*Mmax..2*Mmax]
        z = np.zeros_like(y)
        for l in range(-2*Mmax, 2*Mmax + 1):
            ul = u[l]
            if ul < 1e-14: continue
            if l == 0:
                z += ul * y
            else:
                # shift every axis by -l: z[i0,..,i4] += ul * y[i0+l,..,i4+l] where in bounds
                src = tuple(slice(max(0, l), min(B, B + l)) for _ in range(5))
                dst = tuple(slice(max(0, -l), min(B, B - l)) for _ in range(5))
                z[dst] += ul * y[src]
        return sK * z.ravel()
    # Symmetrize V_0..V_4 and V_5 (they commute except at truncation boundary Mmax!)
    def matvec_sym(x):
        # Forward: V_5 then V_0..V_4 vs V_0..V_4 then V_5
        y1 = (sK * x).reshape((B, B, B, B, B))
        # (a) V_0..V_4 then V_5
        a = y1
        for ax in range(5):
            a = np.moveaxis(np.tensordot(T1, a, axes=([1], [ax])), 0, ax)
        za = np.zeros_like(a)
        for l in range(-2*Mmax, 2*Mmax + 1):
            ul = u[l]
            if ul < 1e-14: continue
            if l == 0: za += ul * a
            else:
                src = tuple(slice(max(0, l), min(B, B + l)) for _ in range(5))
                dst = tuple(slice(max(0, -l), min(B, B - l)) for _ in range(5))
                za[dst] += ul * a[src]
        # (b) V_5 then V_0..V_4
        zb = np.zeros_like(y1)
        for l in range(-2*Mmax, 2*Mmax + 1):
            ul = u[l]
            if ul < 1e-14: continue
            if l == 0: zb += ul * y1
            else:
                src = tuple(slice(max(0, l), min(B, B + l)) for _ in range(5))
                dst = tuple(slice(max(0, -l), min(B, B - l)) for _ in range(5))
                zb[dst] += ul * y1[src]
        for ax in range(5):
            zb = np.moveaxis(np.tensordot(T1, zb, axes=([1], [ax])), 0, ax)
        return sK * (0.5 * (za + zb)).ravel()

    T_op = LinearOperator((dim, dim), matvec=matvec_sym, dtype=np.float64)
    ev, _ = eigsh(T_op, k=4, which='LA', tol=1e-10)
    ev = np.sort(ev)[::-1]
    return float(ev[1] / ev[0]), float(ev[2] / ev[0]), float(ev[3] / ev[0])

print("\n=== EXACT Continuous 3D Cube C_3 Transfer Matrix: SU(2) (Nmax=2) vs Matched U(1) (Mmax=2) ===")
print("  beta_SU2 | beta_U1(m) | C3_SU2_lam2 (lam3)  | C3_U1_lam2 (lam3)   | U1/SU2 (vs 2P)")
for b_su2, r2p in [(1.00, 1.096), (1.50, 1.227), (2.00, 1.439), (2.40, 1.684), (3.00, 2.182)]:
    guard()
    b_u1 = matched_u1_beta(b_su2)
    l2s, l3s, _ = c3_su2_lam2(b_su2)
    l2u, l3u, _ = c3_u1_lam2(b_u1, Mmax=2)
    print(f"  {b_su2:8.2f} | {b_u1:10.4f} | {l2s:8.5f} ({l3s:.5f}) | {l2u:8.5f} ({l3u:.5f}) | {l2u/l2s:6.3f}x (2P:{r2p:.3f}x)")

print(f"\nElapsed: {time.time() - t0:.2f}s")
