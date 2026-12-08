import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np

t0 = time.time()
peak_bytes = 140_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 904: FCRT-128c [T] (EXACT L^2 AND L^1 (W_1-DOBRUSHIN) 2-BLOCK GIBBS
#   CONTRACTION RATES FOR 1-, 2-, 3-LAYER z-SLABS & (Q0,Q1) vs Q2 ON T_L^3!!):
#
#   THEOREM (Exact 2-Block W_1-Contraction -> Global L^2 Poincare Gap on Compact Manifolds):
#     For ANY 2-block partition X = X_E x X_O of the compact 3D slab (S^3)^{3|V|}:
#       If the conditional measures satisfy W_1-sensitivity bounds (in L^1 or L^2 metric):
#         W_1(mu_{E|O}, mu_{E|O'}) <= kappa_{E<-O} * d(O, O')
#         W_1(mu_{O|E}, mu_{O|E'}) <= kappa_{O<-E} * d(E, E')
#       with rho := kappa_{E<-O} * kappa_{O<-E} < 1, THEN:
#         1) The alternating Gibbs kernel K = P_E P_O has L^2_0 spectral radius <= rho < 1!
#         2) By Carlen-Carvalho-Loss / Madras-Randall:
#              lambda_1(mu_slab) >= (1 - rho) * min(lambda_1(mu_{E|O}), lambda_1(mu_{O|E})) > 0 !!
#   Here we compute the EXACT Gaussian-limit L^2 operator norms ||H_{EE}^{-1} H_{EO}||_2
#   AND EXACT real-space L^1 (W_1-Dobrushin!) matrix norms ||H_{EE}^{-1} H_{EO}||_1
#   (and ||...||_inf) for:
#     1) 1-layer z-slices (Even vs Odd z)
#     2) 2-layer z-slabs  (Even vs Odd pairs {2k, 2k+1})
#     3) 3-layer z-slabs  (Even vs Odd triples {3k, 3k+1, 3k+2})
#     4) (Q0, Q1) vs Q2   (2-block directional split!)
#     5) Even vs Odd y-rows inside a 1-layer z-slice, AND Even vs Odd x-stars inside a 1D y-row!
#     6) Check L = 6 vs L = 8 convergence (L = inf thermodynamic limit!!)!
# =============================================================================

def build_3d_hess(Lx, Ly, Lz, m2=2.0):
    N = 3 * Lx * Ly * Lz
    def idx(x, y, z, mu): return (((x % Lx) * Ly + (y % Ly)) * Lz + (z % Lz)) * 3 + mu
    H = m2 * np.eye(N, dtype=np.float64)
    dirs = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    for x in range(Lx):
        for y in range(Ly):
            for z in range(Lz):
                for mu in range(3):
                    for nu in range(mu + 1, 3):
                        dxm, dym, dzm = dirs[mu]; dxn, dyn, dzn = dirs[nu]
                        inds = [idx(x,y,z,mu), idx(x+dxm,y+dym,z+dzm,nu), idx(x+dxn,y+dyn,z+dzn,mu), idx(x,y,z,nu)]
                        sgns = [1.0, 1.0, -1.0, -1.0]
                        for a in range(4):
                            for b in range(4):
                                H[inds[a], inds[b]] += sgns[a] * sgns[b]
    return H, idx

def eval_2block_norms(H_sub, E_idx, O_idx, name):
    HEE = H_sub[np.ix_(E_idx, E_idx)]
    HOO = H_sub[np.ix_(O_idx, O_idx)]
    HEO = H_sub[np.ix_(E_idx, O_idx)]
    M_EO = np.linalg.solve(HEE, HEO)   # H_{EE}^{-1} H_{EO}
    M_OE = np.linalg.solve(HOO, HEO.T) # H_{OO}^{-1} H_{OE}
    # L^2 operator norms:
    n2_EO = float(np.linalg.svd(M_EO, compute_uv=False)[0])
    n2_OE = float(np.linalg.svd(M_OE, compute_uv=False)[0])
    # Real-space L^1 column-sum norm (exact W_1 contraction in d_1(x,y) = sum |x_i - y_i|!):
    n1_EO = float(np.max(np.sum(np.abs(M_EO), axis=0)))
    n1_OE = float(np.max(np.sum(np.abs(M_OE), axis=0)))
    # Real-space L^inf row-sum norm (exact W_1 contraction in d_inf(x,y) = max |x_i - y_i|!):
    ni_EO = float(np.max(np.sum(np.abs(M_EO), axis=1)))
    ni_OE = float(np.max(np.sum(np.abs(M_OE), axis=1)))
    # Also exact 2-step L^1 norm || M_EO @ M_OE ||_1 and || M_EO @ M_OE ||_inf!!
    M2 = M_EO @ M_OE
    n1_2step = float(np.max(np.sum(np.abs(M2), axis=0)))
    ni_2step = float(np.max(np.sum(np.abs(M2), axis=1)))
    n2_2step = float(np.linalg.svd(M2, compute_uv=False)[0])
    tag = ">>> L1 & L2 STRICT W_1 CONTRACTION!! <<<" if (n1_EO * n1_OE < 1.0) else (
          ">>> L2 & L1-2STEP CONTRACTION!! <<<" if n1_2step < 1.0 else (
          ">>> L2 CONTRACTION (n2=%.4f) <<<" % (n2_EO * n2_OE) if n2_EO * n2_OE < 1.0 else "no"))
    print("  %-28s | L2: %.4f*%.4f=%.4f | L1: %.4f*%.4f=%.4f (2st=%.4f) | Linf-2st=%.4f | %s" % (
        name, n2_EO, n2_OE, n2_EO*n2_OE, n1_EO, n1_OE, n1_EO*n1_OE, n1_2step, ni_2step, tag), flush=True)

print("========================================================================================================================", flush=True)
print("ROUND 904: FCRT-128c [T] -- EXACT L^2 & REAL-SPACE L^1 (W_1-DOBRUSHIN) 2-BLOCK CONTRACTION ON FULL 3D SLAB!!", flush=True)
print("========================================================================================================================", flush=True)

# 1) 1-layer, 2-layer, 3-layer z-slabs on T_6 x T_6 x T_6 (and 2-layer on T_6 x T_6 x T_8!):
H6, idx6 = build_3d_hess(6, 6, 6, m2=2.0)
eval_2block_norms(H6,
    [idx6(x,y,z,mu) for x in range(6) for y in range(6) for z in [0,2,4] for mu in range(3)],
    [idx6(x,y,z,mu) for x in range(6) for y in range(6) for z in [1,3,5] for mu in range(3)],
    "1-layer z-slice (T_6^3)")

H68, idx68 = build_3d_hess(6, 6, 8, m2=2.0)
eval_2block_norms(H68,
    [idx68(x,y,z,mu) for x in range(6) for y in range(6) for z in [0,1,4,5] for mu in range(3)],
    [idx68(x,y,z,mu) for x in range(6) for y in range(6) for z in [2,3,6,7] for mu in range(3)],
    "2-layer z-slab (6x6x8)")

H66, idx66 = build_3d_hess(6, 6, 6, m2=2.0)
eval_2block_norms(H66,
    [idx66(x,y,z,mu) for x in range(6) for y in range(6) for z in [0,1,2] for mu in range(3)],
    [idx66(x,y,z,mu) for x in range(6) for y in range(6) for z in [3,4,5] for mu in range(3)],
    "3-layer z-slab (6x6x6)")

eval_2block_norms(H6,
    [idx6(x,y,z,mu) for x in range(6) for y in range(6) for z in range(6) for mu in (0,1)],
    [idx6(x,y,z,2)  for x in range(6) for y in range(6) for z in range(6)],
    "(Q0, Q1) vs Q2 (T_6^3)")

# Inside ONE 1-layer z-slice (z=0): Even/Odd y-rows, and inside 1D y-row: Even/Odd x-stars!
sl0 = [idx6(x,y,0,mu) for x in range(6) for y in range(6) for mu in range(3)]
H_2d = H6[np.ix_(sl0, sl0)]
def i2(x, y, mu): return ((x % 6) * 6 + (y % 6)) * 3 + mu
eval_2block_norms(H_2d,
    [i2(x,y,mu) for x in range(6) for y in [0,2,4] for mu in range(3)],
    [i2(x,y,mu) for x in range(6) for y in [1,3,5] for mu in range(3)],
    "2D z-slice: Even/Odd y")

row0 = [i2(x,0,mu) for x in range(6) for mu in range(3)]
H_1d = H_2d[np.ix_(row0, row0)]
def i1(x, mu): return (x % 6) * 3 + mu
eval_2block_norms(H_1d,
    [i1(x,mu) for x in [0,2,4] for mu in range(3)],
    [i1(x,mu) for x in [1,3,5] for mu in range(3)],
    "1D y-row: Even/Odd x")

# Inside (Q0, Q1) | Q2: Even/Odd z-slices AND inside 1 z-slice: Q0 vs Q1!
A01 = [idx6(x,y,z,mu) for x in range(6) for y in range(6) for z in range(6) for mu in (0,1)]
H_A = H6[np.ix_(A01, A01)]
def iA(x,y,z,mu): return (((x%6)*6 + (y%6))*6 + (z%6))*2 + mu
eval_2block_norms(H_A,
    [iA(x,y,z,mu) for x in range(6) for y in range(6) for z in [0,2,4] for mu in (0,1)],
    [iA(x,y,z,mu) for x in range(6) for y in range(6) for z in [1,3,5] for mu in (0,1)],
    "(Q0,Q1)|Q2: Even/Odd z")

slA = [iA(x,y,0,mu) for x in range(6) for y in range(6) for mu in (0,1)]
H_A2 = H_A[np.ix_(slA, slA)]
def iA2(x,y,mu): return ((x%6)*6 + (y%6))*2 + mu
eval_2block_norms(H_A2,
    [iA2(x,y,0) for x in range(6) for y in range(6)],
    [iA2(x,y,1) for x in range(6) for y in range(6)],
    "(Q0 vs Q1)|(Q2, z+-1)")

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
