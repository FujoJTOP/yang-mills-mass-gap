"""
Probe 115 (Wall B, Track 2 — NEW IDEA: Local Radius-2 Block Spanning Tree Gauge Fixing
Inside `balaban_proj` Conditional Measure `mu_beta(dU | V)`!):

Key Structural Realization:
  In UNCONDITIONAL 4D SU(2), fixing a spanning tree on T_L^4 creates Wilson lines of length L.
  In the CONDITIONAL measure `mu_beta(dU | V)` of `balaban_proj` (b = 2), EVERY coarse vertex
  `y in 2 Z^4` is already pinned by `V`! Therefore, fixing a **LOCAL radius-2 spanning tree**
  `T_block` connecting the 15 non-coarse fine sites of each `2^4` block to its own corner `y`
  fixes 15 fine links per block to `U_l === I`:
    - 100% EXACT gauge-invariant identity on the full torus T_L^4 (ZERO long-range lines!),
    - Leaves 49 physical links per `2^4` block with ZERO remaining internal gauge zero modes
      (completely annihilating `Theorem WB-NG3` inside `mu_beta(dU | V)`!!)!

PART A: Build the optimal H_4-balanced local BFS spanning tree `T_block` of the 15 internal sites
  inside `{0,1}^4` (all tree paths have length <= 4, wait: in `{0,1}^4` with 15 sites at
  Hamming weight 1, 2, 3, 4 from `(0,0,0,0)`, EVERY site is reached in <= 4 steps — and with
  periodic wrap inside the `2^4` cell? Wait: ONLY links staying INSIDE `{0,1}^4` (i.e. NOT
  wrapping to the NEXT coarse block `y + 2 e_mu`) keep the tree 100% block-local!!
  Check! Every site `(b0,b1,b2,b3) in {0,1}^4` has a unique shortest tree path inside `{0,1}^4`
  to `(0,0,0,0)` by flipping its lowest-index `1` bit to `0` -> EXACTLY 15 links, ALL inside
  `{0,1}^4` (ZERO wrap!), 100% block-local!!).
  Verify on full 4D BZ (`4^4 = 256` Bloch points!):
    1) Exact min_ev(H_tree(k)) across the ENTIRE 4D BZ (at r = 4, 8, 20)!
    2) Exact single-link Glauber gap `min_k min_ev(D^{-1/2} H_tree(k) D^{-1/2})`!
    3) Exact **inter-block vs intra-block** coupling norm of `H_tree` (i.e. if we partition
       `T_L^4` into `2^4` blocks and do **BLOCK-GLAUBER** on the 49 physical links of each
       `2^4` block, what is the exact 4D BZ block-Glauber gap `g_block(FM)` of `mu_beta(dU | V)`?!).
    4) Compare exact tree-gauge link variance `<phi_l^2>_tree` vs Landau-gauge `<phi_l^2>_Landau`!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.linalg import eigh

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 256 * 64 * 64 * 16
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

def sid(x): return ((x[0]%2)*2 + (x[1]%2))*4 + (x[2]%2)*2 + (x[3]%2)
def lid(x, mu): return 4*sid(x) + mu
def step_w(x, mu, d=1):
    nx = list(x); w = [0,0,0,0]; val = nx[mu] + d
    if val >= 2: w[mu] = 1; val -= 2
    elif val < 0: w[mu] = -1; val += 2
    nx[mu] = val; return tuple(nx), tuple(w)
def add_w(w1, w2): return (w1[0]+w2[0], w1[1]+w2[1], w1[2]+w2[2], w1[3]+w2[3])

# Build the 15 block-local spanning tree links inside {0,1}^4 (ZERO boundary wrap!):
# For each site x != (0,0,0,0) in {0,1}^4, flip its FIRST nonzero coordinate mu from 1 -> 0:
# the tree link is (x_parent, mu) where x_parent has x_parent[mu] = 0!
tree_links = set()
for x0 in (0, 1):
    for x1 in (0, 1):
        for x2 in (0, 1):
            for x3 in (0, 1):
                x = [x0, x1, x2, x3]
                if x == [0, 0, 0, 0]: continue
                mu = next(m for m in range(4) if x[m] == 1)
                xp = x.copy(); xp[mu] = 0
                tree_links.add(lid(tuple(xp), mu))
assert len(tree_links) == 15
free_links = [l for l in range(64) if l not in tree_links]
assert len(free_links) == 49
f_idx = {l: i for i, l in enumerate(free_links)}

# Build all 96 fine plaquettes & 4 coarse 7-path averages
plaqs = []
for x0 in range(2):
    for x1 in range(2):
        for x2 in range(2):
            for x3 in range(2):
                x = (x0,x1,x2,x3)
                for mu in range(4):
                    for nu in range(mu+1, 4):
                        xm, wm = step_w(x, mu, +1); xn, wn = step_w(x, nu, +1)
                        plaqs.append([(lid(x,mu),+1,(0,0,0,0)), (lid(xm,nu),+1,wm),
                                      (lid(xn,mu),-1,wn), (lid(x,nu),-1,(0,0,0,0))])
coarse_paths = []
y0 = (0,0,0,0)
for mu in range(4):
    paths = [[(lid(y0,mu),+1,(0,0,0,0)), (lid(step_w(y0,mu,+1)[0],mu),+1,step_w(y0,mu,+1)[1])]]
    for nu in range(4):
        if nu == mu: continue
        for sgn in (+1, -1):
            p = []; cur = y0; wcur = (0,0,0,0)
            if sgn == +1: p.append((lid(cur,nu),+1,wcur)); cur, dw = step_w(cur,nu,+1); wcur = add_w(wcur,dw)
            else: cur, dw = step_w(cur,nu,-1); wcur = add_w(wcur,dw); p.append((lid(cur,nu),-1,wcur))
            p.append((lid(cur,mu),+1,wcur)); cur, dw = step_w(cur,mu,+1); wcur = add_w(wcur,dw)
            p.append((lid(cur,mu),+1,wcur)); cur, dw = step_w(cur,mu,+1); wcur = add_w(wcur,dw)
            if sgn == +1: cur, dw = step_w(cur,nu,-1); wcur = add_w(wcur,dw); p.append((lid(cur,nu),-1,wcur))
            else: p.append((lid(cur,nu),+1,wcur))
            paths.append(p)
    coarse_paths.append(paths)

Nk = 4
ks = [2.0 * math.pi * j / Nk for j in range(Nk)]
bz = [(k0,k1,k2,k3) for k0 in ks for k1 in ks for k2 in ks for k3 in ks]

print("=== PART A: Local Block Spanning-Tree Gauge-Fixed `balaban_proj` Conditional Audit (49 links/block) ===")
print("  r_pin | BZ min_ev(H_tree) | single-link Glauber gap | 2^4-block Glauber gap | beta*<phi^2>_tree (avg/max)")
for r_pin in [4.0, 8.0, 20.0]:
    guard()
    H_grid = np.zeros((Nk, Nk, Nk, Nk, 49, 49), dtype=np.complex128)
    min_ev = 1e9; min_slg = 1e9
    var_acc = np.zeros(49)
    for i0, k0 in enumerate(ks):
        for i1, k1 in enumerate(ks):
            for i2, k2 in enumerate(ks):
                for i3, k3 in enumerate(ks):
                    kv = (k0,k1,k2,k3)
                    def bp(w): return np.exp(1j*(kv[0]*w[0]+kv[1]*w[1]+kv[2]*w[2]+kv[3]*w[3]))
                    H = np.zeros((49, 49), dtype=np.complex128)
                    for pl in plaqs:
                        v = np.zeros(49, dtype=np.complex128)
                        for li, sg, w in pl:
                            if li in f_idx: v[f_idx[li]] += sg * bp(w)
                        H += np.outer(v.conjugate(), v)
                    for paths in coarse_paths:
                        wq = np.zeros(49, dtype=np.complex128)
                        for p in paths:
                            for li, sg, w in p:
                                if li in f_idx: wq[f_idx[li]] += (sg / 7.0) * bp(w)
                        H += r_pin * np.outer(wq.conjugate(), wq)
                    H = 0.5 * (H + H.conj().T)
                    H_grid[i0, i1, i2, i3] = H
                    ev, vec = eigh(H)
                    min_ev = min(min_ev, float(ev[0]))
                    inv_H = vec @ ((1.0 / ev)[:, None] * vec.conj().T)
                    var_acc += np.real(np.diag(inv_H))
    var_acc /= len(bz)
    # Exact real-space diagonal block H_0 = H_R[0,0,0,0] (intra-block 49x49 Hessian!)
    H_R = np.real(np.fft.ifftn(H_grid, axes=(0, 1, 2, 3)))
    H_0 = 0.5 * (H_R[0,0,0,0] + H_R[0,0,0,0].T)
    d_diag = np.diag(H_0)
    sd_inv = 1.0 / np.sqrt(d_diag)
    ev0, vec0 = eigh(H_0)
    H0_inv_half = vec0 @ (np.diag(1.0 / np.sqrt(ev0)) @ vec0.T)
    min_bg = 1e9
    for i0 in range(Nk):
        for i1 in range(Nk):
            for i2 in range(Nk):
                for i3 in range(Nk):
                    Hk = H_grid[i0, i1, i2, i3]
                    # Single-link Glauber: D^{-1/2} H(k) D^{-1/2}
                    M_sl = (sd_inv[:, None] * Hk) * sd_inv[None, :]
                    min_slg = min(min_slg, float(np.linalg.eigvalsh(0.5*(M_sl + M_sl.conj().T))[0]))
                    # 2^4-block Glauber: H_0^{-1/2} H(k) H_0^{-1/2}
                    M_bg = H0_inv_half @ Hk @ H0_inv_half
                    min_bg = min(min_bg, float(np.linalg.eigvalsh(0.5*(M_bg + M_bg.conj().T))[0]))
    # Also check how many neighbor coarse blocks R != 0 have nonzero coupling ||H_R||_op!
    nz_blocks = []
    for d0 in range(Nk):
        for d1 in range(Nk):
            for d2 in range(Nk):
                for d3 in range(Nk):
                    if (d0,d1,d2,d3) == (0,0,0,0): continue
                    nrm = float(np.linalg.norm(H_R[d0,d1,d2,d3], ord=2))
                    if nrm > 1e-10: nz_blocks.append(nrm)
    print(f"  {r_pin:5.1f} | {min_ev:17.5f} | {min_slg:23.5f} | {min_bg:21.5f} | {float(np.mean(var_acc)):.4f} / {float(np.max(var_acc)):.4f}  (nbrs={len(nz_blocks)})")

print(f"\nElapsed: {time.time() - t0:.2f}s")
