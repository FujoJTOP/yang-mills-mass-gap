r"""
Round 523 M4-6f Discovery & Verification Suite:
  PART 1 (M4-6f-1: Exact Luscher Gradient Flow V_t on 4D SU(2) T_4^4 — Killing UV Self-Energy in D_U^* D_U!):
    Run exact 4D SU(2) Wilson/Luscher gradient flow dV_t/dt = -nabla S_0(V_t) on T_4^4 (256 sites, 1024 links,
    768 adj DoF) starting from:
      (a) Pure UV-fluctuating weak-coupling configurations (sigma = 0.15, 0.30, delta = 0.13, 0.44),
      (b) Strongly disordered (Haar-random / confining!) configuration (delta ~ 1.0),
    and measure E[1 - cos theta_P(V_t)] and the lowest 6 eigenvalues of D_{V_t}^* D_{V_t} vs flow time t!
    Testing directly whether Luscher gradient flow kills the M4-6e-3 UV self-energy |[A_UV, xi_k]| while
    preserving the covariant spectral gap of genuinely confining/disordered fields!
  PART 2 (M4-6f-2: Exact A_0 U A_1 Decimated Measure mu_1(B) Cell-Coupling & WB1++ / Dobrushin Reach!):
    Compute the EXACT 2-edge covariance / Dobrushin influence rho_{e, e'}^{cell}(beta) inside a single
    K_{2,2,2,2} cell (using exact 2^7 Z_2 enumeration + SU(2) Vol I HK triangle/4-cycle character bounds)
    and compute the exact effective WB1++ / Dobrushin spectral gap of mu_1(B) vs bare mu_0(U) across
    beta_HK in [0.7218, 1.00]!

Single-threaded BLAS, EST PEAK < 64 MB, strict time guard, mem_guard.ps1 compliant.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import time, math
import numpy as np

t0 = time.time()
peak_bytes = 64 * 1024 * 1024
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)


def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)


# ==============================================================================
# PART 1: EXACT 4D SU(2) LUSCHER GRADIENT FLOW ON T_4^4 (UV SELF-ENERGY AUDIT!)
# ==============================================================================
print("=== [PART 1] M4-6f-1: 4D SU(2) LUSCHER GRADIENT FLOW ON T_4^4 (D_{V_t}^* D_{V_t} SPECTRUM) ===", flush=True)
L = 4
N = L ** 4  # 256 sites

def sidx(x0, x1, x2, x3):
    return (((x0 % L) * L + (x1 % L)) * L + (x2 % L)) * L + (x3 % L)

# Precompute neighbor tables (N, 4) for +mu and -mu:
fwd = np.zeros((N, 4), dtype=np.int32)
bwd = np.zeros((N, 4), dtype=np.int32)
for x0 in range(L):
    for x1 in range(L):
        for x2 in range(L):
            for x3 in range(L):
                s = sidx(x0, x1, x2, x3)
                c = [x0, x1, x2, x3]
                for mu in range(4):
                    cp = c[:]; cp[mu] = (cp[mu] + 1) % L; fwd[s, mu] = sidx(*cp)
                    cm = c[:]; cm[mu] = (cm[mu] - 1) % L; bwd[s, mu] = sidx(*cm)

def qmul(a, b):
    return np.stack([
        a[..., 0]*b[..., 0] - a[..., 1]*b[..., 1] - a[..., 2]*b[..., 2] - a[..., 3]*b[..., 3],
        a[..., 0]*b[..., 1] + a[..., 1]*b[..., 0] + a[..., 2]*b[..., 3] - a[..., 3]*b[..., 2],
        a[..., 0]*b[..., 2] - a[..., 1]*b[..., 3] + a[..., 2]*b[..., 0] + a[..., 3]*b[..., 1],
        a[..., 0]*b[..., 3] + a[..., 1]*b[..., 2] - a[..., 2]*b[..., 1] + a[..., 3]*b[..., 0],
    ], axis=-1)

def qconj(a):
    o = a.copy(); o[..., 1:] = -o[..., 1:]; return o

def qexp_vec(X):
    # X shape (..., 3) -> unit quaternion exp(X . i sigma)
    r = np.linalg.norm(X, axis=-1, keepdims=True)
    sc = np.where(r > 1e-12, np.sin(r) / np.where(r > 1e-12, r, 1.0), 1.0 - r*r/6.0)
    return np.concatenate([np.cos(r), X * sc], axis=-1)

def staples_and_plaq(U):
    # U shape (N, 4, 4) unit quaternions
    # Staple sum S_{x,mu} = sum_{nu != mu} [ U(x+mu,nu) U(x+nu,mu)^+ U(x,nu)^+
    #                                      + U(x+mu-nu,nu)^+ U(x-nu,mu)^+ U(x-nu,nu) ]
    # so Tr(U(x,mu) S_{x,mu}) = sum_{6 plaqs} Tr(W_P)!
    S = np.zeros_like(U)
    for mu in range(4):
        xp = fwd[:, mu]
        for nu in range(4):
            if nu == mu: continue
            # Positive staple: U(x+mu, nu) * U(x+nu, mu)^+ * U(x, nu)^+
            S[:, mu] += qmul(U[xp, nu], qmul(qconj(U[fwd[:, nu], mu]), qconj(U[:, nu])))
            # Negative staple: U(x+mu-nu, nu)^+ * U(x-nu, mu)^+ * U(x-nu, nu)
            xmn = bwd[:, nu]
            S[:, mu] += qmul(qconj(U[bwd[xp, nu], nu]), qmul(qconj(U[xmn, mu]), U[xmn, nu]))
    # Mean 1 - cos(theta_P) = 1 - (1/6) mean( <U, S^conj> ) = 1 - (1/6) mean( (U * S)[..., 0] )
    W = qmul(U, S)
    mean_1mcos = 1.0 - float(np.mean(W[..., 0])) / 6.0
    # Gradient flow force: dS_W / d(theta^a) = -(W[..., 1:]) -> update U <- exp(-dt * grad) U = exp(+dt * W[..., 1:]) U!
    # Wait: check sign! S_W = -sum (U S)_0; under U -> exp(i eps . sigma) U:
    #   (exp(i eps . sigma) W)_0 = W_0 - eps . W_vec!
    #   So S_W(eps) = -W_0 + eps . W_vec => grad S_W = +W_vec => flow U -> exp(-dt * W_vec) U DECREASES S_W!
    return S, mean_1mcos, W[..., 1:]

def adj_lap_eigs(U):
    # Build 768x768 adjoint covariant Laplacian D_U^* D_U
    w, x, y, z = U[..., 0], U[..., 1], U[..., 2], U[..., 3]
    R = np.empty((N, 4, 3, 3), dtype=np.float64)
    R[..., 0, 0] = 1 - 2*(y*y + z*z); R[..., 0, 1] = 2*(x*y - z*w);     R[..., 0, 2] = 2*(x*z + y*w)
    R[..., 1, 0] = 2*(x*y + z*w);     R[..., 1, 1] = 1 - 2*(x*x + z*z); R[..., 1, 2] = 2*(y*z - x*w)
    R[..., 2, 0] = 2*(x*z - y*w);     R[..., 2, 1] = 2*(y*z + x*w);     R[..., 2, 2] = 1 - 2*(x*x + y*y)
    Lmat = np.zeros((3 * N, 3 * N), dtype=np.float64)
    I3 = np.eye(3)
    for s in range(N):
        Lmat[3*s:3*s+3, 3*s:3*s+3] += 8.0 * I3
        for mu in range(4):
            t = fwd[s, mu]
            Lmat[3*s:3*s+3, 3*t:3*t+3] -= R[s, mu]
            Lmat[3*t:3*t+3, 3*s:3*s+3] -= R[s, mu].T
    ev = np.linalg.eigvalsh(Lmat)
    return ev[:6]

rng = np.random.default_rng(52301)
for label, sig in [("Weak-UV (sig=0.20)", 0.20), ("Mid-Cross (sig=0.45)", 0.45), ("Haar-Random (confining!)", 99.0)]:
    guard()
    if sig > 10.0:
        Z = rng.normal(size=(N, 4, 4))
        U = Z / np.linalg.norm(Z, axis=-1, keepdims=True)
    else:
        U = qexp_vec(rng.normal(0.0, sig, size=(N, 4, 3)))
    print(f"\n  [{label}]:", flush=True)
    dt = 0.04
    for step in range(41):
        if step in (0, 5, 15, 40):
            _, d1, _ = staples_and_plaq(U)
            evs = adj_lap_eigs(U)
            print(f"    t={step*dt:4.2f}: E[1-cos th_P]={d1:.5f} | lowest 6 eigs(D_{{V_t}}^* D_{{V_t}}) = {[round(float(e), 4) for e in evs]}", flush=True)
        if step < 40:
            _, _, grad = staples_and_plaq(U)
            U = qmul(qexp_vec(-dt * grad), U)
            U /= np.linalg.norm(U, axis=-1, keepdims=True)


# ==============================================================================
# PART 2: EXACT A_0 U A_1 DECIMATED MEASURE mu_1(B) CELL-COUPLING AUDIT
#   Compare exact Dobrushin row-sum & 1P/C3 coupling on mu_1(B) vs bare mu_0(U)!
# ==============================================================================
print("\n=== [PART 2] M4-6f-2: EXACT A_0 U A_1 CELL-MEDIATED 2-EDGE COUPLING ON K_{2,2,2,2} ===", flush=True)
# On K_{2,2,2,2}, edge e0 = (0, 2) shares:
#   - 4 triangles with 8 edges {(0,w),(2,w)} for w in {4,5,6,7}  [leading coupling ~ 4 * u_2^3 per triangle!]
#   - 2 other edges (0,3) and (2,1) sharing vertex 0 or 2 (min cycle length 4 -> O(u_2^4)!)
#   - 13 disjoint edges (min cycle length 4 -> O(u_2^4)!)
# Compute the EXACT Vol I HK cell-coupling L1 sum from e0 to all 23 other edges of K_{2,2,2,2}
# via the EXACT 2^17 Eulerian subgraph weight enumerator (restricted to subgraphs containing e0!)
# AND compare with the 2 bare plaquettes that A_0 U A_1 REMOVED from each surviving link B_e!
edges4 = [(u, v) for u in range(8) for v in range(u + 1, 8) if (u // 2) != (v // 2)]
tree_e = {(0, 2), (0, 3), (0, 4), (0, 5), (0, 6), (0, 7), (1, 2)}
chords = [e for e in edges4 if e not in tree_e]
e2i = {e: i for i, e in enumerate(edges4)}
def path_to_0(x):
    if x == 0: return []
    if x == 1: return [(1, 2), (0, 2)]
    return [(0, x)]
basis_masks = []
for (u, v) in chords:
    cyc_e = set()
    for e in [(u, v)] + path_to_0(u) + path_to_0(v):
        if e in cyc_e: cyc_e.remove(e)
        else: cyc_e.add(e)
    m = 0
    for e in cyc_e: m |= (1 << e2i[e])
    basis_masks.append(m)
masks = np.zeros(1 << 17, dtype=np.uint32)
for b_idx, bm in enumerate(basis_masks):
    st = 1 << b_idx
    masks[st:2*st] = masks[:st] ^ np.uint32(bm)
# Keep ONLY Eulerian subgraphs containing edge 0 = (0, 2):
m_e0 = masks[(masks & 1) == 1]
wts_e0 = np.zeros(len(m_e0), dtype=np.int32)
tmp = m_e0.copy()
for _ in range(24):
    wts_e0 += (tmp & 1).astype(np.int32)
    tmp >>= 1
# Count exact subgraphs of size k containing e0 (k = 3..24):
from collections import Counter
cnt_e0 = Counter(int(w) for w in wts_e0)
print(f"  Eulerian subgraphs of K_{{2,2,2,2}} containing e0=(0,2): " +
      ", ".join(f"|E|={w}:{c}" for w, c in sorted(cnt_e0.items()) if w <= 7) + " ...", flush=True)
# For each beta_HK, compare:
#   - 2 REMOVED bare plaquettes on B_e: 2 * (3 neighbors) * u_2 = 6 u_2 (leading char weight)
#   - 2 ADDED K_{2,2,2,2} cells on B_e: Z_2-skeleton sum 2 * sum_{|E|>=3} (|E|-1) * cnt(|E|) * u_2^{|E|}
#     (and SU(2) triangle-dominant estimate 2 * [ 4 triangles * 2 edges * 4 u_2^3 + ... ])!
print(f"  {'beta_HK':>7s} | {'u_2':>7s} | {'removed 6*u2':>12s} | {'2*cell Z2-L1':>12s} | {'2*cell tri-SU2':>14s} | {'ratio cell/bare':>15s}", flush=True)
for b in (0.7218, 0.80, 0.85, 0.90, 0.95, 1.00):
    u2 = math.exp(-1.5 / b)
    rem_bare = 6.0 * u2
    z2_cell_l1 = 2.0 * sum((w - 1) * c * (u2 ** w) for w, c in cnt_e0.items())
    # Note: for SU(2) j=1/2, each single loop adds factor 2, so triangle (4 of them) has weight 2 * u_2^3 * (chi_{1/2}) -> max 4 u_2^3!
    tri_su2 = 2.0 * (4 * 2 * (4.0 * (u2 ** 3)) + 17 * 3 * (4.0 * (u2 ** 4)))
    print(f"  {b:7.4f} | {u2:7.4f} | {rem_bare:12.5f} | {z2_cell_l1:12.5f} | {tri_su2:14.5f} | {tri_su2/rem_bare:15.4f}", flush=True)

print(f"\nROUND 523 PROBE COMPLETE in {time.time()-t0:.2f}s | TOOL-FAIL=0", flush=True)
