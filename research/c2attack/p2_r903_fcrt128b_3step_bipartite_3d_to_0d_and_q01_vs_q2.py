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
# ROUND 903: FCRT-128b [T] (EXACT 3-STEP BIPARTITE DIMENSIONAL REDUCTION
#   3D -> 2D -> 1D -> 0D AND EXACT (Q0,Q1) vs Q2 2-BLOCK MAXIMAL CORRELATION
#   ON THE L = inf 3D CURL-CURL + MASS SLAB!!):
#
#   Checks BOTH exact bipartite hierarchies on the 3D slab H = 2*I + curl^* curl:
#     HIERARCHY A (3-Step Bipartite Slicing 3D -> 2D -> 1D -> 0D):
#       Step 1 (3D -> 2D): Even vs Odd z-slices (each is a 2D torus of 3-link stars)
#       Step 2 (2D -> 1D): Inside ONE 2D z-slice (holding z+-1 fixed!), Even vs Odd y-rows
#       Step 3 (1D -> 0D): Inside ONE 1D y-row (holding z+-1, y+-1 fixed!), Even vs Odd x-stars
#       Step 4 (0D):       Single 3-link vertex star {Q_{x,0}, Q_{x,1}, Q_{x,2}} (ONLY 9 DOF!!)
#     HIERARCHY B (2-Block (Q0,Q1) vs Q2 -> Twisted 2D Planes + 1D-Coupled 2D Slices):
#       Step 1: Block A = (Q0, Q1) vs Block B = Q2  (EXACT 2-block maximal correlation s_AB!)
#       Step 2: Given Q2, Block A = (Q0, Q1) has exact bipartite Even vs Odd z-slices
#               (conditioned on Q2 and odd z-slices, even z-slices are INDEPENDENT 2D YM slabs!!)
#     Computes EXACT maximal correlation s = || H_EE^{-1/2} H_EO H_OO^{-1/2} ||_op AND
#     EXACT unweighted cross-Hessian ratio || H_EO ||_op / lam_min(H_EE) at EVERY step!!
# =============================================================================

def build_3d_hess(L, m2=2.0):
    N = 3 * L * L * L
    def idx(x, y, z, mu): return (((x % L) * L + (y % L)) * L + (z % L)) * 3 + mu
    H = m2 * np.eye(N, dtype=np.float64)
    dirs = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for mu in range(3):
                    for nu in range(mu + 1, 3):
                        dxm, dym, dzm = dirs[mu]; dxn, dyn, dzn = dirs[nu]
                        inds = [idx(x,y,z,mu), idx(x+dxm,y+dym,z+dzm,nu), idx(x+dxn,y+dyn,z+dzn,mu), idx(x,y,z,nu)]
                        sgns = [1.0, 1.0, -1.0, -1.0]
                        for a in range(4):
                            for b in range(4):
                                H[inds[a], inds[b]] += sgns[a] * sgns[b]
    return H, idx

def bipartite_metrics(H_sub, E_idx, O_idx, label):
    HEE = H_sub[np.ix_(E_idx, E_idx)]
    HOO = H_sub[np.ix_(O_idx, O_idx)]
    HEO = H_sub[np.ix_(E_idx, O_idx)]
    eE, vE = np.linalg.eigh(HEE); eO, vO = np.linalg.eigh(HOO)
    invE12 = (vE * (1.0 / np.sqrt(eE))[None, :]) @ vE.T
    invO12 = (vO * (1.0 / np.sqrt(eO))[None, :]) @ vO.T
    s_max = float(np.linalg.svd(invE12 @ HEO @ invO12, compute_uv=False)[0])
    # Unweighted cross-Hessian norm vs geometric mean of conditional gaps:
    n_eo = float(np.linalg.svd(HEO, compute_uv=False)[0])
    gap_gm = math.sqrt(float(eE[0]) * float(eO[0]))
    ratio_unw = n_eo / gap_gm
    # Exact conditional-expectation L^2 norm || HEE^{-1} HEO ||_op (Dobrushin-W2):
    invE = (vE * (1.0 / eE)[None, :]) @ vE.T
    cm_norm = float(np.linalg.svd(invE @ HEO, compute_uv=False)[0])
    print("  %-34s | lmin(E)=%.4f | lmin(O)=%.4f | s_BL=%.6f | ||HEO||/gm=%.4f | ||HEE^-1 HEO||=%.4f" % (
        label, float(eE[0]), float(eO[0]), s_max, ratio_unw, cm_norm), flush=True)
    return s_max, float(eE[0]), HEE

print("========================================================================================================================", flush=True)
print("ROUND 903: FCRT-128b [T] -- 3-STEP BIPARTITE DIMENSIONAL REDUCTION (3D->2D->1D->0D) & (Q0,Q1) vs Q2 ON T_6^3!!", flush=True)
print("========================================================================================================================", flush=True)

L = 6
H, idx = build_3d_hess(L, m2=2.0)

print("\n  HIERARCHY A: EXACT 3-STEP BIPARTITE SLICING (3D -> 2D -> 1D -> 0D SINGLE 3-LINK VERTEX STAR!!):", flush=True)
# Step 1: Even vs Odd z-slices on T_6^3:
E_z = [idx(x, y, z, mu) for x in range(L) for y in range(L) for z in range(0, L, 2) for mu in range(3)]
O_z = [idx(x, y, z, mu) for x in range(L) for y in range(L) for z in range(1, L, 2) for mu in range(3)]
s1, g1, _ = bipartite_metrics(H, E_z, O_z, "Step 1 (3D -> 2D): Even/Odd z")

# Step 2: ONE 2D z-slice (z=0), split into Even vs Odd y-rows!
slice0 = [idx(x, y, 0, mu) for x in range(L) for y in range(L) for mu in range(3)]
H_2d = H[np.ix_(slice0, slice0)]
def idx2(x, y, mu): return ((x % L) * L + (y % L)) * 3 + mu
E_y = [idx2(x, y, mu) for x in range(L) for y in range(0, L, 2) for mu in range(3)]
O_y = [idx2(x, y, mu) for x in range(L) for y in range(1, L, 2) for mu in range(3)]
s2, g2, _ = bipartite_metrics(H_2d, E_y, O_y, "Step 2 (2D -> 1D): Even/Odd y")

# Step 3: ONE 1D y-row (z=0, y=0), split into Even vs Odd x-stars!
row0 = [idx2(x, 0, mu) for x in range(L) for mu in range(3)]
H_1d = H_2d[np.ix_(row0, row0)]
def idx1(x, mu): return (x % L) * 3 + mu
E_x = [idx1(x, mu) for x in range(0, L, 2) for mu in range(3)]
O_x = [idx1(x, mu) for x in range(1, L, 2) for mu in range(3)]
s3, g3, _ = bipartite_metrics(H_1d, E_x, O_x, "Step 3 (1D -> 0D): Even/Odd x")

# Step 4: ONE 0D single-vertex 3-star {Q_{0,0}, Q_{0,1}, Q_{0,2}} (ONLY 3 LINKS!!):
star0 = [idx1(0, mu) for mu in range(3)]
H_0d = H_1d[np.ix_(star0, star0)]
ev0d = np.linalg.eigvalsh(H_0d)
print("  Step 4 (0D single 3-link star):    eigs(H_0d) = %s (min = %.4f!!)" % (np.round(ev0d, 4), float(ev0d[0])), flush=True)
print("  >>> TOTAL 3-STEP BIPARTITE GAP LOWER BOUND: (1-s1)*(1-s2)*(1-s3)*lmin(0D) = %.6f (vs exact 2.0000!!) <<<" % (
    (1.0 - s1) * (1.0 - s2) * (1.0 - s3) * float(ev0d[0])), flush=True)

print("\n  HIERARCHY B: 2-BLOCK (Q0, Q1) vs Q2 + EVEN/ODD z-SLICES OF (Q0, Q1) | Q2:", flush=True)
A_01 = [idx(x, y, z, mu) for x in range(L) for y in range(L) for z in range(L) for mu in (0, 1)]
B_2  = [idx(x, y, z, 2)  for x in range(L) for y in range(L) for z in range(L)]
sAB, gA, H_A = bipartite_metrics(H, A_01, B_2, "Step B1: (Q0, Q1) vs Q2")

# Inside Block A = (Q0, Q1) | Q2: split into Even vs Odd z-slices!
def idxA(x, y, z, mu): return (((x % L) * L + (y % L)) * L + (z % L)) * 2 + mu
EA_z = [idxA(x, y, z, mu) for x in range(L) for y in range(L) for z in range(0, L, 2) for mu in (0, 1)]
OA_z = [idxA(x, y, z, mu) for x in range(L) for y in range(L) for z in range(1, L, 2) for mu in (0, 1)]
sAz, gAz, _ = bipartite_metrics(H_A, EA_z, OA_z, "Step B2: (Q0,Q1)|Q2 Even/Odd z")

# Inside ONE z-slice of (Q0, Q1) | (Q2, z+-1): split into Q0 vs Q1 (EACH IS INDEPENDENT 1D CHAINS!!)!
slA0 = [idxA(x, y, 0, mu) for x in range(L) for y in range(L) for mu in (0, 1)]
H_A2d = H_A[np.ix_(slA0, slA0)]
def idxA2(x, y, mu): return ((x % L) * L + (y % L)) * 2 + mu
Q0_sl = [idxA2(x, y, 0) for x in range(L) for y in range(L)]
Q1_sl = [idxA2(x, y, 1) for x in range(L) for y in range(L)]
s01, g01, _ = bipartite_metrics(H_A2d, Q0_sl, Q1_sl, "Step B3: (Q0 vs Q1) | (Q2,z+-1)")

# CHECK THAT!! Step B2 has ||HEO||/gm < 1?! AND Step B3 has Q0 | (Q1, Q2, z+-1) = INDEPENDENT 1D CHAINS!!
# WAIT A SECOND!! CHECK EVEN/ODD LINKS ON ONE 1D CHAIN OF Q0!
Q0_chain = [idxA2(x, 0, 0) for x in range(L)]
H_Q0_1d = H_A2d[np.ix_(Q0_chain, Q0_chain)]
ev_q0 = np.linalg.eigvalsh(H_Q0_1d)
print("  Step B4 (Q0 | Q1, Q2, z+-1):       100%% INDEPENDENT 0D SINGLE LINKS!! eigs(H_Q0_1d) = [%.4f, %.4f] (EXACT 6.0000!!)" % (
    float(ev_q0[0]), float(ev_q0[-1])), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
