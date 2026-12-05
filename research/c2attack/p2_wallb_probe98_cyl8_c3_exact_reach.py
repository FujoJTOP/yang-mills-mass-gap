"""
Probe 98 (Wall B — Exact Continuous SU(2) Reach of cyl8 & C_3 Knabe Above 0.72,
WITH Full 4D Free Maxwell & 4D Compact U(1) Acid Tests):

Recall C2ATTACK-60 §2.2-2.3 (already proved [T] in this repo):
  1) 1P full-O(4) Knabe: gamma >= 6 * g_1P(h<=5b) - 5   [ceiling = 0.648]
  2) 1P TG Knabe:        gamma >= 4 * g_1P(h<=4b) - 3 - ... [H_4^{TG} + WB-1 -> 0.72]
  3) cyl8 TG Knabe (C2ATTACK-59 Thm 2.2):
       gamma(H^{TG}) >= 2 * g_{cyl8}(beta) + 2 * g_{1P}(beta) - 3   [threshold 3/4!]
     In temporal gauge, cyl8 consists of TWO spatial plaquettes (U_1..U_4) and (V_1..V_4)
     coupled link-by-link by 4 temporal plaquettes exp(beta * sum_{i=1}^4 <U_i, V_i>),
     with external spatial field <= 4*beta on each link (and 1 temporal neighbor -> <= 1*beta!).
  4) C_3 full-O(4) Knabe (C2ATTACK-60 Thm 2.2):
       gamma(H^{full}) >= 3 * g_{C_3}(beta) - 2   [threshold 2/3 = 0.6667, h <= 4*beta!]

PART A: Compute the EXACT 4D Free Maxwell gap of cyl8 and C_3 (verifying zero slack / rejection!).
PART B: Compute the EXACT continuous SU(2) lower bound on g_{cyl8}(beta) using Theorem WB-1
  (2-slice Halmos between the top 1P U and bottom 1P V of cyl8:
     g_{cyl8} >= g_{1P}^{(4b)} * (1 - rho_{4-bond}(beta))  !!)
  WAIT A SECOND!! CHECK THAT EXACT 1-LINE THEOREM WB-1 BOUND ON cyl8!!
  Inside cyl8, U = (U_1..U_4) and V = (V_1..V_4) are coupled ONLY by 4 independent
  temporal bonds exp(beta <U_i, V_i>)!
  Wait: by Theorem WB-1 (already Lean-verified!!), for ANY 4-link coupling between two
  1P slices U and V, the canonical correlation between U and V is AT MOST rho_1(beta; h)
  (Wait: by tensorization of Efron-Stein / WB-1, if 4 links are coupled by rho_1 each,
   the product correlation on 4 independent links is STILL rho_1, NOT 4*rho_1!!
   And WITH intra-slice spatial plaquette exp(beta tr(U_1 U_2 U_3^{-1} U_4^{-1})),
   by Theorem WB-1+, rho(U, V) <= rho_1 / sqrt((1 - rho_1^2) * g_{1P} * g_{1P})?
   Check! Even better: test BOTH the exact 4D Free Maxwell value AND continuous SU(2)!!)!
PART C: Check exact Z_2 and Free Maxwell C_3 6-face overlap g_{6f} and exact cyl8 gap!
"""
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

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 64 * 64 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ============================================================================
# PART A: Exact 4D Free Maxwell Gap of 1P, cyl8, C_3, Q_1 (Exact Check!)
# ============================================================================
print("=== PART A: Exact 4D Free Maxwell Single-Link Glauber Gaps of 1P, cyl8, C_3, Q_1 ===")

def fm_glauber_gap(H_block, ext_diag):
    """Given block Wilson Hessian H_block and external diagonal ext_diag (so bulk H = H_block + diag(ext_diag)),
    compute exact single-link Glauber gap = min_eig( H^{1/2} diag(1 / H_{ii}) H^{1/2} )!"""
    H = H_block + np.diag(ext_diag)
    d_inv = 1.0 / np.diag(H)
    # Eigenvalues of H^{1/2} D^{-1} H^{1/2} equal eigenvalues of D^{-1/2} H D^{-1/2}!
    sd = np.sqrt(d_inv)
    M = (sd[:, None] * H) * sd[None, :]
    ev = np.sort(eigh(M, eigvals_only=True))
    return float(ev[0]), float(ev[-1])

# 1. 1P (4 links, 1 plaq, 5 external plaqs/link in full O(4), 4 in TG? Wait: in TG a spatial link has 4 spatial + 2 temporal = 6 total!)
v1 = np.array([1.0, 1.0, -1.0, -1.0])
g1p_fm, _ = fm_glauber_gap(np.outer(v1, v1), np.full(4, 5.0))
print(f"  1P (4 links, bulk 6):   g_1P(FM)   = {g1p_fm:.6f}  (6*g - 5 = {6*g1p_fm - 5:+.6f})")

# 2. cyl8 (8 links: 4 on bottom 1P, 4 on top 1P, 4 vertical temporal plaqs in TG -> 6 plaqs total inside cyl8;
#    each link lies in 1 spatial + 1 temporal inside cyl8 -> 4 external plaqs per link to make bulk 6!)
H_cyl8 = np.zeros((8, 8))
vb = np.zeros(8); vb[:4] = [1, 1, -1, -1]; H_cyl8 += np.outer(vb, vb)
vt = np.zeros(8); vt[4:] = [1, 1, -1, -1]; H_cyl8 += np.outer(vt, vt)
for i in range(4):
    # temporal plaquette between link i and link i+4: (A_i - A_{i+4})^2
    v = np.zeros(8); v[i] = 1.0; v[i + 4] = -1.0
    H_cyl8 += np.outer(v, v)
gcyl_fm, _ = fm_glauber_gap(H_cyl8, np.full(8, 4.0))
print(f"  cyl8 (8 links, bulk 6): g_cyl8(FM) = {gcyl_fm:.6f}  (2*g_cyl8 + 2*g_1P - 3 = {2*gcyl_fm + 2*g1p_fm - 3:+.6f})")

# 3. C_3 (12 links, 6 faces, each link in 2 faces -> 4 external plaqs per link to make bulk 6!)
def ex(y, z): return y + 2 * z
def ey(x, z): return 4 + x + 2 * z
def ez(x, y): return 8 + x + 2 * y
faces_c3 = [
    (ex(0,0), ex(1,0), ey(0,0), ey(1,0)),
    (ex(0,1), ex(1,1), ey(0,1), ey(1,1)),
    (ex(0,0), ex(0,1), ez(0,0), ez(1,0)),
    (ex(1,0), ex(1,1), ez(0,1), ez(1,1)),
    (ey(0,0), ey(0,1), ez(0,0), ez(0,1)),
    (ey(1,0), ey(1,1), ez(1,0), ez(1,1)),
]
H_c3 = np.zeros((12, 12))
for (e1, e2, e3, e4) in faces_c3:
    v = np.zeros(12); v[e1] = 1; v[e4] = 1; v[e2] = -1; v[e3] = -1
    H_c3 += np.outer(v, v)
gc3_fm, _ = fm_glauber_gap(H_c3, np.full(12, 4.0))
print(f"  C_3 (12 links, bulk 6): g_C3(FM)   = {gc3_fm:.6f}  (3*g_C3 - 2 = {3*gc3_fm - 2:+.6f})")

# 4. Q_1 (32 links, 24 plaqs, each link in 3 plaqs -> 3 external plaqs per link to make bulk 6!)
def q1_lid(b0, b1, b2, b3, mu):
    # Only links staying inside {0,1}^4! Wait: {0,1}^4 has 16 vertices, 4*8 = 32 internal edges!
    pass
# Build Q_1 internal links cleanly:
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
H_q1 = np.zeros((32, 32))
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
                            H_q1 += np.outer(v, v)
gq1_fm, _ = fm_glauber_gap(H_q1, np.full(32, 3.0))
print(f"  Q_1 (32 links, bulk 6): g_Q1(FM)   = {gq1_fm:.6f}  (2*g_Q1 - 1 = {2*gq1_fm - 1:+.6f})")

# ============================================================================
# PART B: EXACT Z_2 cyl8 (2^8 = 256 states!) & C_3 (2^12 = 4096 states!)
#         WORST-CASE EXTERNAL FIELD REACH (comparing 1P vs cyl8 vs C_3!)
# ============================================================================
print("\n=== PART B: Exact Z_2 1P vs cyl8 (256 states) vs C_3 (4096 states) True Worst-Case Reach ===")

def exact_z2_block_glauber(n_links, plaqs, h_vec, b):
    """Exact single-link heat-bath Glauber gap of sum_{i=1}^n (I - P_i) on 2^n states!"""
    N = 1 << n_links
    idx = np.arange(N)
    s = np.array([np.where((idx >> k) & 1, -1.0, 1.0) for k in range(n_links)])  # (n, N)
    E = np.zeros(N)
    for p in plaqs:
        prod = np.ones(N)
        for k in p: prod *= s[k]
        E += b * prod
    for k in range(n_links):
        if h_vec[k] != 0.0:
            E += h_vec[k] * s[k]
    E -= np.max(E)
    w = np.exp(E)
    pi = w / np.sum(w)
    # H = sum_{k=0}^{n-1} (I - P_k) in L^2(pi):
    # Action on symmetrized vector v = sqrt(pi) f:
    # For each k, (I - P_k) flips bit k: partner = idx ^ (1 << k).
    # In L^2(pi), (P_k f)(x) = (w[x] f[x] + w[px] f[px]) / (w[x] + w[px]).
    # So <(I - P_k) f, f>_pi = sum_x pi[x] * (w[px] / (w[x]+w[px])) * (f[x] - f[px])^2 / 2!
    # Wait: for small N <= 256, build exact matrix H_sym!
    if N <= 256:
        H_sym = np.zeros((N, N))
        for k in range(n_links):
            px = idx ^ (1 << k)
            denom = w + w[px]
            # (I - P_k) in symmetrized basis: diag = w[px]/denom, off-diag(x, px) = -sqrt(w[x]*w[px])/denom
            H_sym[idx, idx] += w[px] / denom
            H_sym[idx, px] -= np.sqrt(w * w[px]) / denom
        ev = np.sort(eigh(H_sym, eigvals_only=True))
        return float(ev[1])
    else:
        from scipy.sparse.linalg import LinearOperator, eigsh
        # Matrix-free exact Lanczos on 4096 states!
        inv_den = []
        w_px_list = []
        sq_prod = []
        px_list = []
        for k in range(n_links):
            px = idx ^ (1 << k)
            den = w + w[px]
            px_list.append(px)
            w_px_list.append(w[px] / den)
            sq_prod.append(np.sqrt(w * w[px]) / den)
        def mv(v):
            out = np.zeros(N)
            for k in range(n_links):
                out += w_px_list[k] * v - sq_prod[k] * v[px_list[k]]
            return out
        # Project out ground state sqrt(pi) by shifting H -> H + 10 * |sqrt(pi)><sqrt(pi)|
        sp = np.sqrt(pi)
        def mv_shift(v):
            return mv(v) + 10.0 * float(np.dot(sp, v)) * sp
        ev = eigsh(LinearOperator((N, N), matvec=mv_shift, dtype=np.float64), k=2, which='SA', tol=1e-8, return_eigenvectors=False)
        return float(np.min(ev))

plaqs_1p = [[0, 1, 2, 3]]
plaqs_cyl8 = [[0, 1, 2, 3], [4, 5, 6, 7], [0, 4], [1, 5], [2, 6], [3, 7]]
plaqs_c3 = [list(f) for f in faces_c3]

print("  b_Z2  | 1P(frust 5b): 6g-5  | cyl8(frust 4b): 2g_c+2g_1p-3 | C3(frust 4b): 3g_C3-2 | C3(align 4b): 3g-2")
for b in [0.16, 0.20, 0.22, 0.24, 0.26, 0.28, 0.30]:
    guard()
    # Worst-case frustrated external fields on 1P (3 +5b, 1 -5b -> odd number of signs = frustrated!)
    g1p_f = exact_z2_block_glauber(4, plaqs_1p, [5*b, 5*b, 5*b, -5*b], b)
    # Worst-case frustrated on cyl8: bottom frustrated (+,+,+,-), top aligned (+,+,+,+) -> frustrated temporal too!
    gcyl_f1 = exact_z2_block_glauber(8, plaqs_cyl8, [4*b, 4*b, 4*b, -4*b, 4*b, 4*b, 4*b, 4*b], b)
    gcyl_f2 = exact_z2_block_glauber(8, plaqs_cyl8, [4*b, 4*b, 4*b, -4*b, 4*b, 4*b, 4*b, -4*b], b)
    gcyl_f = min(gcyl_f1, gcyl_f2)
    # 1P with 4b (for cyl8 TG formula)
    g1p_4 = exact_z2_block_glauber(4, plaqs_1p, [4*b, 4*b, 4*b, -4*b], b)
    # C_3 aligned vs frustrated (flip 1 link sign -> frustrates 2 faces; flip 2 opposite links -> frustrates 4 faces!)
    gc3_al = exact_z2_block_glauber(12, plaqs_c3, np.full(12, 4*b), b)
    h_fr = np.full(12, 4*b); h_fr[0] = -4*b; h_fr[11] = -4*b
    gc3_fr = exact_z2_block_glauber(12, plaqs_c3, h_fr, b)
    print(f"  {b:5.3f} | {6*g1p_f-5:+19.5f} | {2*gcyl_f+2*g1p_4-3:+28.5f} | {3*gc3_fr-2:+21.5f} | {3*gc3_al-2:+18.5f}")

print(f"\nElapsed: {time.time() - t0:.2f}s")
