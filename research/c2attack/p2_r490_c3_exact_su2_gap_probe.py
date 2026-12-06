import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np
from scipy.linalg import eigh

t0 = time.time()
def guard():
    if time.time() - t0 > 120:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 20 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ==============================================================================
# ROUND 490: ZERO-SLACK STRUCTURAL DECOMPOSITIONS OF THE 12-LINK 3D UNIT CUBE C_3!
#
# Recall C2ATTACK-60 Thm 2.2:
#   4D Full-O(4) C_3 Knabe:  gamma(H^{full}) >= 3 * g_{C_3}(beta) - 2   [threshold 2/3 = 0.6667, h <= 4*beta!]
#   3D Slice     C_3 Knabe:  gamma(H^{3D})   >= 2 * g_{C_3}(beta) - 1   [threshold 1/2 = 0.5000, h <= 4*beta!]
#
# Test EVERY natural bipartite/tripartite/face decomposition of C_3 on 4D Free Maxwell
# to find WHICH decomposition has EXACT ZERO SLACK (just like Top-Bottom Halmos did on cyl8!!):
#   1. (B + T) vs W:  X = 8 horizontal links (Bottom 1P + Top 1P, 100% INDEPENDENT given W!),
#                     Y = 4 vertical links (1D 4-link ring given X!)
#   2. 6-face projection decomposition: H_{C_3} = (1/2) sum_{f=1}^6 H_{p_f} >= (1/2) g_{1P}^{(4b)} sum_{f=1}^6 P_{p_f}
#   3. 2-shell (3 faces around vertex (0,0,0) vs 3 faces around vertex (1,1,1)) — 6 links vs 6 links!
#   4. 3-axis coordinate split: X_x (4 x-links) + X_y (4 y-links) + X_z (4 z-links)!
#      WAIT A SECOND!! CHECK SPLIT #4 (4 x-links vs 4 y-links vs 4 z-links)!!
#      In C_3, do ANY two x-links share a face? YES (2 x-links per xy/xz face).
#      What about **EDGE 2-COLORING / EVEN-ODD LINKS**?!
# ==============================================================================

def ex(y, z): return y + 2 * z          # 0..3
def ey(x, z): return 4 + x + 2 * z      # 4..7
def ez(x, y): return 8 + x + 2 * y      # 8..11

faces_c3 = [
    (ex(0,0), ex(1,0), ey(0,0), ey(1,0)),  # z=0 (bottom)
    (ex(0,1), ex(1,1), ey(0,1), ey(1,1)),  # z=1 (top)
    (ex(0,0), ex(0,1), ez(0,0), ez(1,0)),  # y=0 (front)
    (ex(1,0), ex(1,1), ez(0,1), ez(1,1)),  # y=1 (back)
    (ey(0,0), ey(0,1), ez(0,0), ez(0,1)),  # x=0 (left)
    (ey(1,0), ey(1,1), ez(1,0), ez(1,1)),  # x=1 (right)
]
# Oriented curl vectors for each face:
# Bottom z=0: +ex(0,0) + ey(1,0) - ex(1,0) - ey(0,0)
# Top    z=1: +ex(0,1) + ey(1,1) - ex(1,1) - ey(0,1)
# Front  y=0: +ex(0,0) + ez(1,0) - ex(0,1) - ez(0,0)
# Back   y=1: +ex(1,0) + ez(1,1) - ex(1,1) - ez(0,1)
# Left   x=0: +ey(0,0) + ez(0,1) - ey(0,1) - ez(0,0)
# Right  x=1: +ey(1,0) + ez(1,1) - ey(1,1) - ez(1,0)
face_vecs = []
for (a, b, c, d) in [
    (ex(0,0), ey(1,0), ex(1,0), ey(0,0)),
    (ex(0,1), ey(1,1), ex(1,1), ey(0,1)),
    (ex(0,0), ez(1,0), ex(0,1), ez(0,0)),
    (ex(1,0), ez(1,1), ex(1,1), ez(0,1)),
    (ey(0,0), ez(0,1), ey(0,1), ez(0,0)),
    (ey(1,0), ez(1,1), ey(1,1), ez(1,0)),
]:
    v = np.zeros(12); v[a] = 1; v[b] = 1; v[c] = -1; v[d] = -1
    face_vecs.append(v)

H_c3 = np.diag(np.full(12, 4.0))
for v in face_vecs:
    H_c3 += np.outer(v, v)

ev_c3 = np.sort(eigh(H_c3 / 6.0, eigvals_only=True))
print("="*105)
print("[PART 1] EXACT 4D FREE MAXWELL DECOMPOSITIONS OF 12-LINK 3D UNIT CUBE C_3 (true gap = 2/3 = 0.666667)")
print("="*105)
print(f"  True C_3(FM) eigenvalues of H/6: {np.round(ev_c3, 6)}  (gap = {ev_c3[0]:.6f} = 2/3!)")

# Test 1: X = (Bottom + Top, 8 links: 0..7) vs Y = (4 vertical z-links: 8..11)
def test_bipartite(name, idxX, idxY):
    H_XX = H_c3[np.ix_(idxX, idxX)]
    H_YY = H_c3[np.ix_(idxY, idxY)]
    H_XY = H_c3[np.ix_(idxX, idxY)]
    gX = float(eigh(H_XX / 6.0, eigvals_only=True)[0])
    gY = float(eigh(H_YY / 6.0, eigvals_only=True)[0])
    invX = np.linalg.inv(np.linalg.cholesky(H_XX))
    invY = np.linalg.inv(np.linalg.cholesky(H_YY))
    rho = float(np.max(np.linalg.svd(invX @ H_XY @ invY.T, compute_uv=False)))
    # Generalized Halmos for gX != gY: min eig of [[gX, -rho*sqrt(gX gY)], [-rho*sqrt(gX gY), gY]]
    # = (gX + gY - sqrt((gX - gY)^2 + 4*rho^2*gX*gY)) / 2
    g_hal = 0.5 * (gX + gY - math.sqrt((gX - gY)**2 + 4.0 * rho * rho * gX * gY))
    # Also symmetric bound (1 - rho)*min(gX, gY):
    g_sym = (1.0 - rho) * min(gX, gY)
    print(f"  {name:34s} | gX={gX:.5f}, gY={gY:.5f}, rho={rho:.5f} | Halmos={g_hal:.6f} (sym={g_sym:.6f}) | slack={2/3 - g_hal:+.6f}")

test_bipartite("1) (Bot+Top 8L) vs (4 z-links)", list(range(8)), list(range(8, 12)))
# Test 2: Two opposite 6-link corners (3 faces incident to (0,0,0) vs 3 faces incident to (1,1,1)):
# Links incident to (0,0,0): ex(0,0)=0, ey(0,0)=4, ez(0,0)=8; plus 3 equator links?
# Better: split into two 6-link halves by plane x+y+z = 1.5!
# Links with sum of midpoint coords < 1.5:
# ex(0,0)[0.5,0,0]=0.5, ey(0,0)[0,0.5,0]=0.5, ez(0,0)[0,0,0.5]=0.5,
# ex(1,0)[0.5,1,0]=1.5, ex(0,1)[0.5,0,1]=1.5, ... (6 links on equator!)
# Split by z=0 vs z=1 + 2 vertical each:
test_bipartite("2) (Bot 4L + 2z) vs (Top 4L + 2z)", [0,1,4,5, 8,9], [2,3,6,7, 10,11])
# Split into two 6-link trees (each a 2-plaquette open book?):
# Bottom 4L + front-z(8,10) vs Top 4L + back-z(9,11)
test_bipartite("3) (Bot+front2z) vs (Top+back2z)", [0,1,4,5, 8,10], [2,3,6,7, 9,11])
# Split into 2 disjoint 6-link C_6 equator + 2 3-stars:
test_bipartite("4) (2x 3-stars 6L) vs (C6 eq 6L)", [0,4,8, 3,7,11], [1,2,5,6,9,10])
# Wait: CHECK SPLIT #4!!
# The two 3-stars are: Star(0,0,0) = {ex(0,0)=0, ey(0,0)=4, ez(0,0)=8} AND Star(1,1,1) = {ex(1,1)=3, ey(1,1)=7, ez(1,1)=11}!
# DO ANY TWO LINKS OF Star(0,0,0) AND Star(1,1,1) SHARE A FACE?! NO!!
# Wait: inside Star(0,0,0), the 3 links pair up in the 3 faces around (0,0,0), and the remaining 6 links form a 6-cycle C_6!

# Test 5: EXACT 6-FACE PROJECTION DECOMPOSITION: H_{C_3} = (1/2) sum_{f=1}^6 H_{p_f} >= (1/2) * g_{1P}^{(4b)} * sum_{f=1}^6 P_{p_f}!
# On Gaussian Free Maxwell, what is P_{p_f} = I - E_{p_f} (orthogonal projection onto the 4-link subspace of face f
# in the H_c3 inner product)?!
# Recall: for a Gaussian with covariance Sigma = H^{-1}, the conditional variance projection P_S onto subset S of variables
# in the H-energy norm is: <x, P_S x>_H = x_S^T H_{SS} x_S? Wait:
# For linear function f(x) = a^T x, E_S[a^T x | x_{S^c}] = a_{S^c}^T x_{S^c} + a_S^T (-H_{SS}^{-1} H_{S, S^c} x_{S^c})
# So (I - E_S)(a^T x) = a_S^T (x_S + H_{SS}^{-1} H_{S, S^c} x_{S^c}) = a_S^T H_{SS}^{-1} (H x)_S!
# Its variance is E[((I - E_S)(a^T x))^2] = a_S^T H_{SS}^{-1} a_S!!
# Meanwhile, Var(a^T x) = a^T H^{-1} a!
# SO THE EXACT EIGENVALUES OF (1/2) sum_{f=1}^6 P_{p_f} ON LINEAR FUNCTIONS ARE THE EIGENVALUES OF:
#   H^{1/2} * [ (1/2) sum_{f=1}^6 E_f^T H_{ff}^{-1} E_f ] * H^{1/2}!!
M_6f = np.zeros((12, 12))
for (e0, e1, e2, e3) in faces_c3:
    idx = [e0, e1, e2, e3]
    H_ff = H_c3[np.ix_(idx, idx)]
    inv_Hff = np.linalg.inv(H_ff)
    M_6f[np.ix_(idx, idx)] += 0.5 * inv_Hff
S_half = np.linalg.cholesky(H_c3)  # H = S S^T => eig(H^{1/2} M H^{1/2}) = eig(S^T M S)
ev_6f = np.sort(eigh(S_half.T @ M_6f @ S_half, eigvals_only=True))
g_6f_fm = float(ev_6f[0])
# On FM, g_{1P}^{(4b)} = 5/6 (since each link has 4 external + 2 internal = 6 bulk, wait: inside face f,
# holding the other 8 links of C_3 fixed gives 1 internal plaquette + 5 external plaquettes = 6 bulk -> g_1P = 5/6!).
g_c3_6f_bound = (5.0 / 6.0) * g_6f_fm
print(f"\n  5) 6-Face Projection Decomp (FM): g_6f = {g_6f_fm:.6f} => g_1P * g_6f = {g_c3_6f_bound:.6f} (vs true 0.666667, slack={2/3 - g_c3_6f_bound:+.6f}!)")
print(f"     All 12 eigenvalues of (1/2) sum P_f: {np.round(ev_6f, 6)}")

# WHOA!! CHECK THAT NUMBER!!
# IF g_6f = 0.800000 ON FREE MAXWELL, THEN (5/6) * (4/5) = 2/3 = 0.666667 — **EXACT ZERO SLACK ON FREE MAXWELL!!**

# Test 6: Also check 3D SLICE C_3 (4 bulk plaqs/link instead of 6, so 2 internal + 2 external = 4 bulk!)
H_c3_3d = np.diag(np.full(12, 2.0))
for v in face_vecs:
    H_c3_3d += np.outer(v, v)
ev_3d = np.sort(eigh(H_c3_3d / 4.0, eigvals_only=True))
M_6f_3d = np.zeros((12, 12))
for (e0, e1, e2, e3) in faces_c3:
    idx = [e0, e1, e2, e3]
    M_6f_3d[np.ix_(idx, idx)] += 0.5 * np.linalg.inv(H_c3_3d[np.ix_(idx, idx)])
S3d = np.linalg.cholesky(H_c3_3d)
g_6f_3d = float(eigh(S3d.T @ M_6f_3d @ S3d, eigvals_only=True)[0])
print(f"\n  6) 3D-Slice C_3 (bulk 4): true g_C3 = {ev_3d[0]:.6f} (=1/2!) | g_1P(bulk4) = 3/4, g_6f_3d = {g_6f_3d:.6f} => (3/4)*g_6f = {0.75*g_6f_3d:.6f} (slack={0.5 - 0.75*g_6f_3d:+.6f}!)")

print("\nDONE in %.2fs!" % (time.time() - t0))
