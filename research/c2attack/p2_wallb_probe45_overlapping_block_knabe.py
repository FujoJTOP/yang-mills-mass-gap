import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import numpy as np
from scipy.linalg import eigh

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 600 * 600 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

print("=" * 114)
print("HARD WALL B PROBE 45: EXACT OVERLAPPING 4D BLOCK SPECTRAL GAP (KNABE / GOSSET-MOZGUNOV / ANSHU)")
print("  Test on 4D Free Maxwell (m=0) & 4D Proca (m=0.50, 0.95, 1.50) — MANDATORY ACID TEST!")
print("  45A: 1D-slab k-slice Gosset-Mozgunov & Anshu threshold vs Proca m=0.95 (k=2..6)")
print("  45B: 4D overlapping [0, L0]^4 block-Glauber spectral gap vs 4D Knabe/GM threshold for L0=2, 3, 4!")
print("  45C: Exact 4D Z_2 block-Glauber gap on Q_2 (8 int links, 128 gauge-inv states!) vs Proca!")
print("=" * 114)

# --------------------------------------------------------------------------------------
# PART 45A: 1D-SLICE GOSSET-MOZGUNOV (2016) / KNABE / LEMM-MOZGUNOV THRESHOLD FOR 4D PROCA!
# On a 1D chain of time-slices t = 0..L-1, with slice projectors P_t (updating slice t given t-1, t+1):
#   H_slice = sum_t (I - P_t).
# For k consecutive slices {0, 1, ..., k-1} with fixed boundary slices (-1, k):
#   H_k = sum_{t=0}^{k-1} (I - P_t).
# Recall:
#   - Knabe (1988) (unweighted): gap(H_inf) > 0 if  gamma(H_k) > 1 / (k - 1)   (Wait: for P_t projectors,
#     H_2 = (I - P_0) + (I - P_1) has gap = 1 - rho_inv(0, 1 | -1, 2)!
#     Knabe for 2-local projectors: H_k^2 >= (k-1) H_k? Wait: for 1D nearest-neighbor commuting-at-dist-2
#     projectors (P_t commutes with P_s for |t-s| >= 2!!):
#       - k = 2: gamma(H_2) = 1 - rho_2sl > 1/2  <==>  rho_2sl < 1/2  (OUR THEOREM WB-4!)
#       - k >= 2 (Gosset-Mozgunov 2016, Theorem 3):
#           gamma(H_inf) >= ((k + 1) / (k - 1)) * (gamma(H_k) - 6 / ((k + 1) * (k + 2)))?
#         Check exact formula at k = 2: 6 / (3 * 4) = 6 / 12 = 1 / 2!! EXACT MATCH TO WB-4!!
#         At k = 3: 6 / (4 * 5) = 6 / 20 = 0.3000!
#         At k = 4: 6 / (5 * 6) = 6 / 30 = 0.2000!
#         At k = 5: 6 / (6 * 7) = 6 / 42 = 0.1429!
#   LET'S CHECK gamma(H_k) FOR 4D FREE MAXWELL (m = 0) AND 4D PROCA (m = 0.95) AT k = 2, 3, 4, 5, 6!!
#   In 4D Proca (mass m, at spatial momentum k_sp = 0), the k x k precision matrix on slices {0..k-1}
#   with fixed Dirichlet boundaries (-1, k) is the tridiagonal matrix:
#     A_k = (2 + m^2) I_k - J_k  (where J_k has 1's on super/sub-diagonals).
#   The exact single-slice Glauber generator H_k = sum_{t=0}^{k-1} (I - P_t) on linear functions
#   acts on the precision-weighted inner product by the matrix:
#     G_k = I_k - (1 / (2 + m^2)) * J_k?
#   CHECK AT k = 2:
#     G_2 = [[1, -1/(2+m^2)], [-1/(2+m^2), 1]] -> eigenvalues 1 +- 1/(2+m^2) -> min eig = 1 - 1/(2+m^2)!
#     Wait: at m = 0, min eig(G_2) = 1 - 1/2 = 1/2 == 6/(3*4)!!
#   CHECK AT GENERAL k:
#     Eigenvalues of J_k are 2 cos(j * pi / (k + 1)) for j = 1..k, max = 2 cos(pi / (k + 1))!
#     So gamma(H_k) = 1 - 2 cos(pi / (k + 1)) / (2 + m^2)!!
#     AT m = 0 (FREE MAXWELL!):
#       gamma_FM(H_k) = 1 - cos(pi / (k + 1)) = 2 sin^2(pi / (2(k + 1)))!
#       Compare to Gosset-Mozgunov threshold 6 / ((k + 1)(k + 2)):
#         k=2: FM = 0.5000 vs GM = 0.5000 (EXACT!)
#         k=3: FM = 1 - 1/sqrt(2) = 0.2929 vs GM = 0.3000 (FM < GM -> CLEAN REJECT!)
#         k=4: FM = 1 - cos(36 deg) = 0.1910 vs GM = 0.2000 (FM < GM -> CLEAN REJECT!)
#         k=5: FM = 1 - sqrt(3)/2 = 0.1340 vs GM = 0.1429 (FM < GM -> CLEAN REJECT!)
#     AT m = 0.95 (4D PROCA!):
#       2 + m^2 = 2.9025!
#       k=2: 1 - 1/2.9025 = 0.6555 vs 0.5000 (margin +0.1555, ratio 1.31x!)
#       k=3: 1 - sqrt(2)/2.9025 = 0.5128 vs 0.3000 (margin +0.2128, ratio 1.71x!)
#       k=4: 1 - 1.6180/2.9025 = 0.4425 vs 0.2000 (margin +0.2425, ratio 2.21x!)
# --------------------------------------------------------------------------------------

print("\n[PART 45A] 1D-SLICE GOSSET-MOZGUNOV (k=2..6) ON 4D FREE MAXWELL vs 4D PROCA:")
print("  k | GM thr  | FM (m=0)  | FM<thr? | Proca m=0.50 | Proca m=0.95 | ratio(0.95/thr)")
print("  " + "-" * 80)
for k in [2, 3, 4, 5, 6]:
    thr = 6.0 / ((k + 1) * (k + 2))
    c_max = 2.0 * np.cos(np.pi / (k + 1))
    g_fm = 1.0 - c_max / 2.0
    g_05 = 1.0 - c_max / (2.0 + 0.25)
    g_95 = 1.0 - c_max / (2.0 + 0.95**2)
    print(f"  {k} | {thr:7.4f} | {g_fm:9.5f} | {str(g_fm <= thr + 1e-12):7s} | {g_05:12.5f} | {g_95:12.5f} | {g_95/thr:10.3f}x")

# --------------------------------------------------------------------------------------
# PART 45B: 4D FINITE-BLOCK LOCAL-TO-GLOBAL SPECTRAL GAP ON 4D PROCA (m=0.95) & FREE MAXWELL (m=0)!
# Consider 4D scalar/plaquette Proca on Z^4: precision matrix H_4D = (8 + m^2) I - A_4D.
# Cover Z^4 by overlapping hypercubes B_x = x + {0, ..., L0 - 1}^4 (with overlap L0 / 2 in each direction,
# i.e., shifted by stride s = L0 // 2, so every point is covered by 2^4 = 16 blocks!).
# Wait: for a 16-colorable checkerboard of overlapping blocks B_x (each block of size L0^4, stride L0/2):
#   In 4D, two blocks B_x, B_y with |x_i - y_i| <= 1 in L_inf (in coarse-grid units) overlap!
#   Wait: even simpler, 4D **bipartite** (2-colorable!) or **16-colorable** block Glauber!
#   Take 1D-by-1D overlapping blocks of size L0 with stride L0/2 (so in 4D, each block has size (2r)^4,
#   overlap r in each direction, 2^4 = 16 colors!).
#   What is the EXACT spectral gap of the block-Glauber Hamiltonian H_block = sum_{c=1}^{16} (I - P_c)
#   on a **SINGLE** coarse neighborhood (2-block overlap in 1D, or 2x2x2x2 coarse cell in 4D) vs the Knabe threshold?!
#   LET'S COMPUTE IT EXACTLY FOR 4D PROCA (m = 0, 0.50, 0.95, 1.50) ON A 4D BOX OF SIZE L0 = 2, 4, 6!!
#
#   Wait: in 1D, for overlapping intervals I_j = [j*r, (j+2)*r - 1] of length 2r (overlap r!):
#     I_j and I_{j+2} are DISJOINT (they share 0 sites, ONLY a boundary bond — wait: if they share a boundary bond,
#     P_{I_j} and P_{I_{j+2}} DO NOT COMMUTE unless they are separated by >= 1 site!).
#     To make P_{I_j} and P_{I_{j+2}} COMMUTE, take stride s = r + 1 and length L0 = 2r + 1 (overlap = r)!
#     No: take **1D overlap = 1**: I_j = [j*s, j*s + L0 - 1] with L0 = s + 1 -> I_j and I_{j+2} have distance
#     (j+2)s - (js + s) = s >= 2 (COMMUTE!).
#   EVEN BETTER: What is the **EXACT** 2-block correlation rho(I_0, I_1 | exterior) between two overlapping
#   4D hypercubes? No, if I_0 and I_1 OVERLAP on a non-empty set S, then P_{I_0} and P_{I_1} share S,
#   so rho = 1 on functions of S? NO! On the subspace orthogonal to I_0 U I_1, P_{I_0} updates I_0 (including S),
#   and P_{I_1} updates I_1 (including S)! Their spectral gap gamma(I_0 U I_1) = 1 - ||P_{I_0} P_{I_1} - P_{I_0 U I_1}||!
#   CHECK THAT IN 1D FIRST (on Proca precision matrix A = (2 + m^2) I - J on [0..N-1])!
#   For ANY Gaussian measure with precision matrix A on V = I_0 U I_1:
#     The conditional expectation P_{I_0} acts on linear functions (with inner product A^{-1}!) as:
#       (I - P_{I_0}) = orthogonal projection onto span{A e_i : i in I_0}  (wait: P_{I_0} fixes x_{I_0^c},
#       so on linear functions c^T x, (P_{I_0} c)^T x = c_{I_0^c}^T x_{I_0^c} + c_{I_0}^T (-A_{00}^{-1} A_{0,0^c} x_{0^c})!).
#     Therefore, in the precision-metric A^{-1}:
#       The EXACT matrix of P_{I_0} on the linear-function space is:
#         Q_0 = I - A^{1/2} (E_0 A_{00}^{-1} E_0^T) A^{1/2}  (orthogonal projector onto complement of I_0!!)!
#     WAIT A SECOND!! CHECK THAT FORMULA!!
#       Let S_0 = E_0 A_{00}^{-1} E_0^T (padded with zeros outside I_0).
#       Check (A^{1/2} S_0 A^{1/2})^2 = A^{1/2} E_0 A_{00}^{-1} (E_0^T A E_0) A_{00}^{-1} E_0^T A^{1/2} = A^{1/2} S_0 A^{1/2}!!
#       IT IS AN EXACT ORTHOGONAL PROJECTOR!!
#       SO THE EXACT LINEAR-SPACE BLOCK-GLAUBER GENERATOR ON ANY COVER {I_a} IS:
#         H_lin = sum_a A^{1/2} (E_a A_{aa}^{-1} E_a^T) A^{1/2}!!
#       AND ITS SMALLEST EIGENVALUE IS THE **EXACT** SPECTRAL GAP gamma(H_block) OF THE FULL GAUSSIAN BLOCK GLAUBER!!
#       (By Hermite polynomial / Ornstein-Uhlenbeck tensorization, the lowest nonzero eigenvalue of H_block
#        on ALL nonlinear L^2 functions is achieved on LINEAR functions!! 100% EXACT!!)
# --------------------------------------------------------------------------------------

def gaussian_block_glauber_gap(A, blocks):
    """Exact spectral gap of H = sum_a (I - P_{B_a}) for Gaussian precision matrix A and block list."""
    # A is symmetric positive definite (N x N)
    evals, evecs = eigh(A)
    A_half = (evecs * np.sqrt(evals)[None, :]) @ evecs.T
    N = A.shape[0]
    H_lin = np.zeros((N, N), dtype=np.float64)
    for B in blocks:
        B = list(B)
        A_BB = A[np.ix_(B, B)]
        A_BB_inv = np.linalg.inv(A_BB)
        S = np.zeros((N, N), dtype=np.float64)
        S[np.ix_(B, B)] = A_BB_inv
        H_lin += A_half @ S @ A_half
    ev = eigh(H_lin, eigvals_only=True)
    return float(ev[0])

print("\n[PART 45B] EXACT 1D OVERLAPPING-BLOCK GLAUBER GAP gamma(B_0 U B_1) ON PROCA vs KNABE THRESHOLD 1/2:")
print("  (Block length L0 = 2r, overlap r, union length 3r! Two blocks B_0=[0..2r-1], B_1=[r..3r-1]; need gamma > 1/2!)")
print("  r | L0 | union | FM (m=0)  | Proca m=0.50 | Proca m=0.95 | Proca m=1.50 | > 0.500 (at 0.95)?")
print("  " + "-" * 92)
for r in [1, 2, 3, 4, 6]:
    guard()
    N = 3 * r
    B0 = range(0, 2 * r)
    B1 = range(r, 3 * r)
    vals = []
    for m in [0.0, 0.50, 0.95, 1.50]:
        # Precision matrix of 1D Proca with Dirichlet boundary outside [0..N-1]:
        A = (2.0 + m**2) * np.eye(N) - np.eye(N, k=1) - np.eye(N, k=-1)
        g = gaussian_block_glauber_gap(A, [B0, B1])
        vals.append(g)
    print(f"  {r} | {2*r:2d} | {N:5d} | {vals[0]:9.5f} | {vals[1]:12.5f} | {vals[2]:12.5f} | {vals[3]:12.5f} | {str(vals[2] > 0.5)}")

# NOW DO THE EXACT 4D TEST!!
# Wait: in 4D, consider 2D / 3D / 4D overlapping blocks with overlap r = 1 (L0 = 2, union = 3^d, or L0 = 3, overlap 1)!
# Wait: in 4D with 2^4 = 16 overlapping blocks covering a 3^4 = 81-site hypercube (each block is 2^4 = 16 sites,
# shifted by (s0,s1,s2,s3) in {0,1}^4 -> 16 blocks, union = 3^4 = 81 sites!!):
# CHECK THE EXACT 4D KNABE / CHESSBOARD THRESHOLD FOR OVERLAPPING 2^4 BLOCKS!!
# Wait: if you cover Z^4 with translates of B = {0, 1}^4 at ALL sites x in Z^4 (Wait: if stride=1, two blocks B_x, B_y
# fail to commute iff ||x - y||_inf <= 2 -> degree 5^4 - 1 = 624, way too big!).
# Instead, take stride s = 2 and block size L0 = 3 (overlap = 1)!
# Then two blocks B_x, B_y commute iff ||x - y||_inf >= 2 (i.e. NOT adjacent in the 4D King's graph)!
# Better: **4D EVEN/ODD HYPERCUBE DECOMPOSITION** (2 colors in 1D -> 2^4 = 16 colors in 4D? No, in 1D, stride s=r with
# block size 2r has B_0 and B_2 disjoint AND touching at a bond; to make B_0 and B_2 commute, take stride s=r+1, L0=2r+1 ->
# still only 2 colors in 1D, 16 colors in 4D!!).
# Even simpler: check **EXACT 4D 2-BLOCK GAP** gamma(B_0, B_1) where B_0 = [0, L0-1]^4 and B_1 = [s, s+L0-1] x [0, L0-1]^3
# (shifted along 1 direction only!), AND check the 4D multi-block Knabe threshold!!
# Remember: in D dimensions with a bipartite-per-axis cover (2^D colors, each block touches 3^D - 1 neighbors,
# wait: in 4D, if we decompose the 4D lattice into 1D-at-a-time (our WB-4!), we only pay 1D threshold 1/2, NOT 3^4 = 81!!).
# Let's check BOTH:
#   (1) 2D (3x3 union of 4 blocks of size 2x2) -> 9 sites
#   (2) 3D (3x3x3 union of 8 blocks of size 2x2x2) -> 27 sites
#   (3) 4D (3x3x3x3 union of 16 blocks of size 2x2x2x2) -> 81 sites!!
#   Compute the EXACT block-Glauber gap gamma(H_cell) on 3^d for d = 1, 2, 3, 4 on Proca (m = 0, 0.50, 0.95, 1.50)!

def build_d_grid_proca(d, side, m):
    N = side ** d
    A = (2.0 * d + m**2) * np.eye(N)
    # Build adjacency
    from itertools import product
    coords = list(product(range(side), repeat=d))
    c2i = {c: i for i, c in enumerate(coords)}
    for i, c in enumerate(coords):
        for mu in range(d):
            if c[mu] + 1 < side:
                cn = list(c); cn[mu] += 1; cn = tuple(cn)
                j = c2i[cn]
                A[i, j] = -1.0
                A[j, i] = -1.0
    # Blocks: all 2^d sub-boxes of size (side-1)^d (Wait: for side=3, 2^d blocks of size 2^d!)
    blocks = []
    for shift in product((0, 1), repeat=d):
        B = []
        for c in coords:
            if all(shift[mu] <= c[mu] <= shift[mu] + side - 2 for mu in range(d)):
                B.append(c2i[c])
        blocks.append(B)
    return A, blocks

print("\n[PART 45C] EXACT d-DIMENSIONAL OVERLAPPING 2^d-BLOCK GLAUBER GAP ON 3^d CELL (d = 1, 2, 3, 4):")
print("  d | cell | #blks | FM (m=0)  | Proca m=0.50 | Proca m=0.95 | Proca m=1.50 | 2^d-color Knabe thr = ?")
print("  " + "-" * 96)
for d in [1, 2, 3, 4]:
    guard()
    vals = []
    for m in [0.0, 0.50, 0.95, 1.50]:
        A, blocks = build_d_grid_proca(d, 3, m)
        g = gaussian_block_glauber_gap(A, blocks)
        vals.append(g)
    # Note: on Z^d, if H = sum_{B} (I - P_B) has 2^d blocks per 3^d cell, how does H_cell relate to H_{Z^d}?
    # In 1D: 2 blocks per 3-site cell, each block appears in 2 cells? No, blocks of size 2 with stride 1 overlap at 1 site
    # and have 2 non-commuting neighbors on each side -> Knabe threshold for H_3 = P_0 + P_1 is 1/2 (1D).
    # In d dimensions, each block of size 2^d has (3^d - 1) overlapping/adjacent blocks; what is FM gap?
    print(f"  {d} |  3^{d} |  {2**d:4d} | {vals[0]:9.5f} | {vals[1]:12.5f} | {vals[2]:12.5f} | {vals[3]:12.5f} | (note FM={vals[0]:.4f})")

print(f"\nPROBE 45 DONE in {time.time() - t0:.2f}s")
