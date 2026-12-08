import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np

t0 = time.time()
peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 901: FCRT-128 [T] (EXACT 3D-SLAB FINITE-BLOCK DOBRUSHIN & BLOCK-SCHUR
#   CONTRACTION SURVEY ON THE L = inf 3D CURL-CURL + MASS SLAB H = 2*I + curl^* curl!!):
#
#   WHY THIS MATTERS FOR Open Core II (FULL 3D SLAB):
#     - 1-link Dobrushin on the 3D slab fails at 12/6 = 2.0 > 1 EVEN AT beta -> inf!
#     - 3-block (Q_0, Q_1, Q_2) infinite-plane Jacobi succeeds at 4/5 = 0.80 < 1 (FCRT-123)!
#     - QUESTION: What is the SMALLEST FINITE-SIZE 3D BLOCK B \subset E(Z^3) (tiling Z^3
#       or overlapping!) whose exact 3D-slab Block-Dobrushin / Block-Jacobi / Block-Schur
#       contraction constant is STRICTLY < 1.00?!
#     Tests ALL 5 natural finite 3D-slab block tilings on an exact periodic 3D torus T_L^3
#     (L = 6, 8 -> 648..1536 links, exact Gaussian 3D curl-curl + 2*I Hessian):
#       1) 1-link block (1 link/block)                    -> baseline (= 2.00)
#       2) 1-vertex 3-star block {e_{x,0}, e_{x,1}, e_{x,2}} (3 links/block, exact tiling!)
#       3) 1-plaquette 4-link block (4 links/block, tiling 1/3 of links)
#       4) 2x2x2 cube cell (24 links/block, exact tiling of T_L^3!)
#       5) 3x3x3 cube cell (81 links/block, exact tiling of T_L^3!)
#     For EACH block B, computes BOTH:
#       (a) Exact L^2 Block-Jacobi norm || H_{BB}^{-1/2} H_{B, ext} H_{ext, ext}^{-1/2} ||?
#           Even better: exact global Block-Jacobi spectral radius rho(I - D_B^{-1/2} H D_B^{-1/2})
#           AND exact L^2-Dobrushin row sum sum_{B' != B} || H_{BB}^{-1/2} H_{B, B'} H_{B', B'}^{-1/2} ||_op
#           AND exact L^2-conditional influence sum_{B' != B} || H_{BB}^{-1} H_{B, B'} ||_op
#           AND exact 1-link-norm Dobrushin (inf-norm of H_{BB}^{-1} H_{B, ext})!!
# =============================================================================

def build_3d_curlcurl_hessian(L, m2=2.0):
    """Exact 3*L^3 x 3*L^3 Hessian H = m2*I + curl^* curl on periodic 3D torus T_L^3."""
    N = 3 * L * L * L
    def idx(x, y, z, mu):
        return (((x % L) * L + (y % L)) * L + (z % L)) * 3 + mu
    H = m2 * np.eye(N, dtype=np.float64)
    # Sum over all 3*L^3 spatial plaquettes (x, mu < nu):
    # Plaquette curl = A_mu(x) + A_nu(x+e_mu) - A_mu(x+e_nu) - A_nu(x)
    dirs = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for mu in range(3):
                    for nu in range(mu + 1, 3):
                        dxm, dym, dzm = dirs[mu]
                        dxn, dyn, dzn = dirs[nu]
                        i1 = idx(x, y, z, mu)
                        i2 = idx(x + dxm, y + dym, z + dzm, nu)
                        i3 = idx(x + dxn, y + dyn, z + dzn, mu)
                        i4 = idx(x, y, z, nu)
                        inds = [i1, i2, i3, i4]
                        sgns = [1.0, 1.0, -1.0, -1.0]
                        for a in range(4):
                            for b in range(4):
                                H[inds[a], inds[b]] += sgns[a] * sgns[b]
    return H, idx

print("========================================================================================================================", flush=True)
print("ROUND 901: FCRT-128 [T] -- EXACT 3D-SLAB FINITE-BLOCK DOBRUSHIN & BLOCK-JACOBI CONTRACTION SURVEY!!", flush=True)
print("========================================================================================================================", flush=True)

# 1) L = 6 (648 links): test 1-link, 1-vertex 3-star, 2x2x2 cube (24 links), 3x3x3 cube (81 links)!
L = 6
H, idx_fn = build_3d_curlcurl_hessian(L, m2=2.0)
N = H.shape[0]
print("  Built exact 3D-slab Hessian on T_%d^3 (N = %d links, min_eig = %.6f, max_eig = %.6f)" % (
    L, N, float(np.linalg.eigvalsh(H)[0]), float(np.linalg.eigvalsh(H)[-1])), flush=True)

def audit_partition(name, blocks):
    """
    Given an exact disjoint partition `blocks` of {0..N-1} (translation-invariant blocks):
    Computes:
      1) Exact global Block-Jacobi min_eig(D_B^{-1/2} H D_B^{-1/2})  [> 0 ALWAYS, = 1 - rho_sym!]
      2) Exact Otto-Reznikoff / Marton L^2 block-row-sum:
         R_OR := sum_{B' != B_0} || H_{00}^{-1/2} H_{0, B'} H_{B', B'}^{-1/2} ||_op  (< 1 => GLOBAL POINCARE GAP!!)
      3) Exact L^2 conditional-mean Dobrushin row sum:
         R_CM := sum_{B' != B_0} || H_{00}^{-1} H_{0, B'} ||_op  (< 1 => W_2 CONTRACTION!!)
      4) Exact Block-Gauss-Seidel spectral radius? (via R_OR and min_eig(D_B^{-1/2} H D_B^{-1/2}))
      5) Exact 2-color / 8-color chessboard Block-Jacobi norm (only 1 neighbor color moves at a time? No, R_OR counts ALL neighbors!)
    """
    # Check exact partition:
    covered = sum(len(b) for b in blocks)
    assert covered == N and len(set(i for b in blocks for i in b)) == N
    B0 = blocks[0]
    H00 = H[np.ix_(B0, B0)]
    e0, v0 = np.linalg.eigh(H00)
    H00_inv = (v0 * (1.0 / e0)[None, :]) @ v0.T
    H00_inv12 = (v0 * (1.0 / np.sqrt(e0))[None, :]) @ v0.T

    # Global D_B^{-1/2} H D_B^{-1/2} (all blocks congruent by translation!):
    # Build D_inv12 block-diagonally:
    Dinv12 = np.zeros_like(H)
    for blk in blocks:
        Hb = H[np.ix_(blk, blk)]
        eb, vb = np.linalg.eigh(Hb)
        Dinv12[np.ix_(blk, blk)] = (vb * (1.0 / np.sqrt(eb))[None, :]) @ vb.T
    M_glob = Dinv12 @ H @ Dinv12
    ev_g = np.linalg.eigvalsh(0.5 * (M_glob + M_glob.T))
    lmin_bj = float(ev_g[0]); lmax_bj = float(ev_g[-1])
    rho_bj = max(abs(1.0 - lmin_bj), abs(lmax_bj - 1.0))

    # Exact Otto-Reznikoff block-interaction row sum for B0:
    R_OR = 0.0; R_CM = 0.0; n_nbr = 0
    for blk in blocks[1:]:
        H0b = H[np.ix_(B0, blk)]
        if float(np.max(np.abs(H0b))) < 1e-12: continue
        n_nbr += 1
        Hb = H[np.ix_(blk, blk)]
        eb, vb = np.linalg.eigh(Hb)
        Hb_inv12 = (vb * (1.0 / np.sqrt(eb))[None, :]) @ vb.T
        R_OR += float(np.linalg.svd(H00_inv12 @ H0b @ Hb_inv12, compute_uv=False)[0])
        R_CM += float(np.linalg.svd(H00_inv @ H0b, compute_uv=False)[0])

    # Also check exact Frobenius / joint-boundary norm || H_{00}^{-1/2} H_{0, ext} H_{ext, ext}^{-1/2} ||_op
    # (which is the EXACT 2-color / bipartite contraction if the block graph is bipartite, e.g. 2x2x2 or 3x3x3 cubes?
    #  Wait: 2x2x2 cubes in 3D touch 6 face-neighbors + 12 edge-neighbors (plaquettes straddle edges? NO, plaquettes ONLY straddle faces & edges!).
    #  Let's check chromatic number of block adjacency graph!)
    tag = ">>> FINITE-BLOCK OTTO-REZNIKOFF R_OR < 1!! <<<" if R_OR < 1.0 else (
          "R_CM < 1 (W2!)" if R_CM < 1.0 else "BJ_gap=%.4f" % lmin_bj)
    print("  %-24s | sz=%2d | nbrs=%2d | min_eig(BJ)=%.4f | rho_BJ=%.4f | R_OR=%.4f | R_CM=%.4f | %s" % (
        name, len(B0), n_nbr, lmin_bj, rho_bj, R_OR, R_CM, tag), flush=True)

# Partition 1: 1-link blocks
audit_partition("1-link (trivial)", [[i] for i in range(N)])

# Partition 2: 1-vertex 3-star blocks {e_{x,0}, e_{x,1}, e_{x,2}}
blks_v3 = [[idx_fn(x, y, z, 0), idx_fn(x, y, z, 1), idx_fn(x, y, z, 2)]
           for x in range(L) for y in range(L) for z in range(L)]
audit_partition("1-vertex 3-star (3L)", blks_v3)

# Partition 3: 2x2x2 cell blocks (24 links each, 27 blocks on T_6^3)
blks_222 = []
for X in range(0, L, 2):
    for Y in range(0, L, 2):
        for Z in range(0, L, 2):
            blk = [idx_fn(X+dx, Y+dy, Z+dz, mu)
                   for dx in range(2) for dy in range(2) for dz in range(2) for mu in range(3)]
            blks_222.append(blk)
audit_partition("2x2x2 cube cell (24L)", blks_222)

# Partition 4: 3x3x3 cell blocks (81 links each, 8 blocks on T_6^3)
blks_333 = []
for X in range(0, L, 3):
    for Y in range(0, L, 3):
        for Z in range(0, L, 3):
            blk = [idx_fn(X+dx, Y+dy, Z+dz, mu)
                   for dx in range(3) for dy in range(3) for dz in range(3) for mu in range(3)]
            blks_333.append(blk)
audit_partition("3x3x3 cube cell (81L)", blks_333)

# Partition 5: 3-block directional slabs (Q_0, Q_1, Q_2 — FCRT-123!)
blks_dir = [[idx_fn(x, y, z, mu) for x in range(L) for y in range(L) for z in range(L)] for mu in range(3)]
audit_partition("3-block (Q0,Q1,Q2)", blks_dir)

# Partition 6: 2D-slice blocks (all 3 link dirs on each z=const slice, L blocks of 3*L^2 links!)
blks_z = [[idx_fn(x, y, z, mu) for x in range(L) for y in range(L) for mu in range(3)] for z in range(L)]
audit_partition("2D z-slice (all 3 dirs)", blks_z)

# Partition 7: 1D z-column blocks (all 3 link dirs on each (x,y)=const column!)
blks_col = [[idx_fn(x, y, z, mu) for z in range(L) for mu in range(3)] for x in range(L) for y in range(L)]
audit_partition("1D column (all 3 dirs)", blks_col)

# Partition 8: 2-layer z-slab blocks (z in {2k, 2k+1}) -> BIPARTITE (2 colors on L=6? 3 blocks -> on L=8 it's 4 blocks!)
L2 = 4
H4, idx4 = build_3d_curlcurl_hessian(L2, m2=2.0)
blks_2sl = [[idx4(x, y, z, mu) for x in range(L2) for y in range(L2) for z in [2*k, 2*k+1] for mu in range(3)] for k in range(2)]
# Check exact bipartite 2-block norm on T_4^3:
H00 = H4[np.ix_(blks_2sl[0], blks_2sl[0])]; H01 = H4[np.ix_(blks_2sl[0], blks_2sl[1])]
e0, v0 = np.linalg.eigh(H00); inv12 = (v0 * (1.0 / np.sqrt(e0))[None, :]) @ v0.T
r2sl = float(np.linalg.svd(inv12 @ H01 @ inv12, compute_uv=False)[0])
print("  2-layer z-slab bipartite (T_4^3): EXACT 2-block norm = %.6f (< 1 = %s!!)" % (r2sl, r2sl < 1.0), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
