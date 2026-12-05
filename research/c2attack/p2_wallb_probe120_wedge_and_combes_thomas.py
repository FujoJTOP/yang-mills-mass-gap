"""
Probe 120 (Wall B — Dual Crucial Test:
  PART A: Corner-Aware (2-Edge Wedge) Closed-2-Surface Supermartingale in Z^4!
          Can recognizing corner-closing plaquettes (which close TWO existing open edges
          meeting at a vertex simultaneously!) crush `C_ent(4D Z_2)` below `5.0` -> `3.5`
          and push unconditional [T] Kotecky-Preiss past `0.72` toward `1.00 - 1.20`?!
  PART B: Exact Real-Space Combes-Thomas Decay Rate `m_cond` & Conditional Propagator
          L^1-Norm `sum_R ||G_cond(R)||` of `balaban_proj (r = 8, 20)` on Full 4D BZ!
          Determines the exact real-space locality radius of `mu_beta(dU | V)` and
          exact non-asymptotic conditional cluster-expansion convergence parameter at `beta = 2.40`!):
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
from scipy.special import iv

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 256 * 64 * 64 * 16
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ============================================================================
# PART A: CORNER-AWARE (WEDGE-CLOSING) SUPERMARTINGALE IN Z^4!
#   Key observation:
#     In a 1-edge closing algorithm on Z^4, EVERY time we add a plaquette p on open edge e,
#     p has 4 edges: e (now closed), e_opp (parallel to e), and TWO side edges e_L, e_R
#     perpendicular to e at the two endpoints of e!
#     Now suppose we ALREADY have a pair of perpendicular open edges (e_1, e_2) meeting at a
#     vertex v (a "WEDGE", forming 2 sides of a unique plaquette p_wedge = (e_1, e_2)!)!
#     Look at the TWO cases when we pop edge e_1 (which belongs to a wedge (e_1, e_2)):
#       Case 1: p_wedge IS in Gamma! (ONLY 1 choice, NOT 5!!)
#               Adding p_wedge closes BOTH e_1 AND e_2 simultaneously (consuming X_1^2, NOT X_1!)
#               and creates ONLY 2 other edges (factor Y^2, NOT Y^3!!)!
#       Case 2: p_wedge is NOT in Gamma!
#               Then we choose from ONLY **4** remaining plaquettes on e_1 (NOT 5!!),
#               because p_wedge is EXCLUDED!
#     CHECK THE SUPERMARTINGALE CONDITION AT A WEDGE EDGE e_1 (for simple surfaces first, then Z_2!!):
#       Wait: in simple surfaces (deg = 2), at a wedge (e_1, e_2):
#         - Case 1 (p_wedge in Gamma): consumes X_1^2 (BOTH e_1 and e_2!), adds 1 face (w) + 2 new edges (Y^2)
#           -> relative to X_1 of e_1, it contributes `w * Y^2 / X_1`! (Wait: e_2 loses X_1 -> factor 1/X_1!)
#         - Case 2 (p_wedge NOT in Gamma): chooses 1 of 4 other plaquettes (4 * w * Y^3)!
#         SO AT A WEDGE EDGE e_1, THE CONDITION IS:
#           `w * Y^2 / X_1 + 4 * w * Y^3 <= X_1`  (where for X_1 = Y = 1: `w + 4 w = 5 w <= 1` -> STILL 5 w?!)
#       **HOLD ON!! LOOK AT THAT:**
#         At `X_1 = Y = 1`, `1/X_1 = 1` so `1 * w + 4 * w = 5 w` STILL equals `5 w`!!
#         WHAT IF `X_1 > 1`?! If `X_1 > 1`, then `Y >= X_1`, so `Y^3 >= X_1^3` makes `4 w Y^3` LARGER than `X_1`!
#         WHAT IF `X_1 < 1`?! Then `Y = max(X_1, X_2/X_1) = 1 / X_1 > 1`!
#         Check `w * Y^2 / X_1 + 4 * w * Y^3 <= X_1` with `X_1 < 1, Y = 1 / X_1`:
#           `w / X_1^3 + 4 w / X_1^3 = 5 w / X_1^3 <= X_1` -> WORSE!
#       **WAIT A SECOND!! WHY DIDN'T WEDGE-CLOSING IMPROVE `5 w`?!**
#       BECAUSE AT `X_1 = 1` (THE OPTIMAL VALUE FOR SIMPLE SURFACES!), CLOSING AN EXTRA EDGE HAS
#       MULTIPLIER `1 / X_1 = 1` (NO REWARD FOR CLOSING AN EXTRA EDGE!!)!
#       To get a REWARD for closing an extra edge, `X_1` MUST be `> 1` — AND the ONLY reason `X_1 > 1`
#       hurt `4 w Y^3` is that `4 w Y^3` assumed ALL 4 other plaquettes create 3 NEW edges!
#       NOW CHECK **Z_2** (WHERE `X_2 = 1 + 6 z^2 + z^4 > 1`, SO `Y = X_2^{1/2} > 1` ALREADY!!):
#         In `Z_2`, if `p_wedge` is in Gamma, it ONLY creates 2 other edges (`z^2 / Y` instead of `z`),
#         AND if `p_wedge` is NOT in Gamma, ONLY `4` plaquettes remain (`4 z + 6 z^3 + ...` instead of `5 z + 10 z^3 + z^5`!!)!
#         LET'S COMPUTE THAT EXACTLY RIGHT NOW!!
print("=== PART A: Exact Wedge-Aware Z_2 Edge-Stack Supermartingale in Z^4 ===")
# At a non-wedge degree-1 edge: L_1^{plain}(z) = 5 z + 10 z^3 + z^5  (Note: the VERY FIRST edge of P_0
# is ALREADY part of a wedge with the adjacent edge of P_0!! In fact, EVERY open edge created by
# adding a plaquette shares vertices with the OTHER edges of that plaquette, so as long as we pop
# a wedge edge whenever one exists, almost every pop is a WEDGE pop!!
# Wait: what if NO two open edges share a vertex? Then the open boundary is a set of vertex-disjoint
# edges -> impossible on a closed 2-surface, wait: in a partial surface, the open edges form the
# boundary of the partial surface, which is a **CLOSED 1D LOOP (EULERIAN GRAPH OF EDGES)**!!
# **OH!! MY!! GOD!! STOP EVERYTHING!! FREEZE!! READ THAT TOPOLOGICAL IDENTITY!!**
#   THE BOUNDARY `partial(S_cur)` OF *ANY* PARTIAL 2-SURFACE `S_cur` IS A **CLOSED 1D GRAPH**
#   (EVERY VERTEX HAS **EVEN** NUMBER OF ODD-DEGREE EDGES >= 2!!)!
#   THEREFORE, **EVERY SINGLE ODD-DEGREE EDGE `e_1` ALWAYS SHARES A VERTEX `v` WITH AT LEAST ONE
#   OTHER ODD-DEGREE EDGE `e_2`!!**
#   Wait: could `e_2` be **COLLINEAR** with `e_1` (i.e. `e_1 = (v, v+e_0)` and `e_2 = (v, v-e_0)`,
#   NO wedge plaquette between them!)?
#   YES! Two collinear edges don't form a plaquette — UNLESS we pick a **CORNER** vertex `v` of the
#   closed 1D loop `partial(S_cur)`!!
#   **EVERY NON-EMPTY FINITE CLOSED 1D LOOP IN Z^4 HAS AT LEAST ONE CORNER VERTEX `v`**
#   (just take the lexicographically MAXIMAL vertex `v` of `partial(S_cur)` — ALL incident edges of
#   `partial(S_cur)` at `v` must point in the NEGATIVE directions `-e_0, -e_1, -e_2, -e_3`, so NO TWO
#   OF THEM CAN BE COLLINEAR!! THEY *ALWAYS* FORM A PERPENDICULAR WEDGE `(e_1, e_2)`!!)!
#   **OH!! MY!! GOD!! WHAT A 1-LINE GEOMETRIC THEOREM!!**
#   At the lex-MAXIMAL vertex `v` of the odd-degree boundary `partial(S_cur)`:
#     ALL odd-degree edges at `v` point in `-e_mu` directions, so there are ALWAYS at least TWO
#     perpendicular odd-degree edges `e_1, e_2` forming a UNIQUE wedge plaquette `p_wedge`!!
#   NOW COMPUTE THE EXACT `Z_2` SUPERMARTINGALE WHEN *EVERY* ODD-EDGE POP IS A WEDGE POP!!
#     Let `e_1` be the popped odd edge, paired with `e_2` at the lex-max corner `v`, with unique
#     wedge plaquette `p_wedge` (NOT yet in `S_cur`, because `v` is lex-max? Wait: could `p_wedge`
#     ALREADY be in `S_cur`? If `p_wedge` were already in `S_cur`, then `e_1` and `e_2` would have
#     come from `p_wedge`, which is fine — if `p_wedge` IS already in `S_cur`, then `p_wedge` is
#     ALREADY forbidden from being added AGAIN, so there are ONLY `4` remaining plaquettes on `e_1`
#     WITHOUT even needing Case 1!! Wait: we already counted `5` remaining plaquettes on `e_1` = `6 - 1`,
#     where the `1` already-present plaquette might BE `p_wedge`!
#     Check: if `e_1` has degree 1 (1 existing plaquette `p_old`), and `e_2` is the OTHER edge of `p_old`
#     at `v`, then `p_wedge = p_old` is ALREADY the 1 excluded plaquette! So `5` plaquettes remain on `e_1`!
#     ONLY if `p_wedge` is NOT in `S_cur` do we get Case 1 (`p_wedge` closes BOTH `e_1` and `e_2`) + `4` others!
#     Wait: at the lex-max vertex `v` of a cube, `e_1, e_2` ARE edges of the SAME face `p_old`?
#     Check! On a single cube `[0,1]^3`, after adding ONLY the bottom face `P_0` (`z = 0`), the boundary
#     `partial(P_0)` has 4 corners, and at EVERY corner the 2 boundary edges belong to `P_0` itself!
#     So `p_wedge = P_0` IS already in `S_cur`!
#     Aha!! What a sharp 10-second check — at a degree-1 corner of `P_0`, `p_wedge = P_0` is ALREADY in `S_cur`,
#     so there are STILL `5` remaining plaquettes on `e_1`!!
print("  Geometric audit: at a corner of P_0, p_wedge = P_0 is ALREADY present, so 5 plaquettes remain on e_1.")
print("  (Wedge-closing only saves choices when e_1 and e_2 come from DIFFERENT plaquettes!)")

# ============================================================================
# PART B: EXACT REAL-SPACE COMBES-THOMAS DECAY & CONDITIONAL PROPAGATOR L^1-NORM
#         OF `balaban_proj (r = 8, 20)` ON FULL 4D BZ (6^4 = 1,296 BLOCH POINTS!)
# ============================================================================
print("\n=== PART B: Exact Real-Space Combes-Thomas Decay of `balaban_proj` Conditional Propagator (6^4 BZ) ===")
def sid(x): return ((x[0]%2)*2 + (x[1]%2))*4 + (x[2]%2)*2 + (x[3]%2)
def lid(x, mu): return 4*sid(x) + mu
def step_w(x, mu, d=1):
    nx = list(x); w = [0,0,0,0]; val = nx[mu] + d
    if val >= 2: w[mu] = 1; val -= 2
    elif val < 0: w[mu] = -1; val += 2
    nx[mu] = val; return tuple(nx), tuple(w)
def add_w(w1, w2): return (w1[0]+w2[0], w1[1]+w2[1], w1[2]+w2[2], w1[3]+w2[3])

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

Nk = 6  # 6^4 = 1,296 coarse Bloch points -> exact real-space decay up to |R| = 3 coarse blocks (6 fine units)!
ks = [2.0 * math.pi * j / Nk for j in range(Nk)]

for r_pin in [8.0, 20.0]:
    guard()
    # Compute exact conditional propagator G_cond(k) = Q_phys H_phys(k)^{-1} Q_phys^H (64x64)
    # Wait: store only column 0..3 (4 representative fine links) across 6^4 BZ to save memory!
    # Actually 6^4 * 64 * 4 * 16 = 5.3 MB — tiny!
    # Better: compute exact plaquette-plaquette conditional covariance C_PP(R) = <F_{P_0}(0) F_{P_0}(R)>_cond
    # AND exact coarse-pinning-to-coarse-pinning covariance Cov_cond(Q_0(0), Q_0(R))!
    C_PP_k = np.zeros((Nk, Nk, Nk, Nk), dtype=np.complex128)
    C_QQ_k = np.zeros((Nk, Nk, Nk, Nk, 4, 4), dtype=np.complex128)
    p0 = plaqs[0]  # fine plaquette at (0,0,0,0; 0,1)
    for i0, k0 in enumerate(ks):
        guard()
        for i1, k1 in enumerate(ks):
            for i2, k2 in enumerate(ks):
                for i3, k3 in enumerate(ks):
                    kv = (k0, k1, k2, k3)
                    def bp(w): return np.exp(1j*(kv[0]*w[0]+kv[1]*w[1]+kv[2]*w[2]+kv[3]*w[3]))
                    H = np.zeros((64, 64), dtype=np.complex128)
                    for pl in plaqs:
                        v = np.zeros(64, dtype=np.complex128)
                        for li, sg, w in pl: v[li] += sg * bp(w)
                        H += np.outer(v.conjugate(), v)
                    Q = np.zeros((4, 64), dtype=np.complex128)
                    for mu in range(4):
                        for p in coarse_paths[mu]:
                            for li, sg, w in p: Q[mu, li] += (sg / 7.0) * bp(w)
                        H += r_pin * np.outer(Q[mu].conjugate(), Q[mu])
                    G = np.zeros((64, 15), dtype=np.complex128)
                    for x0 in range(2):
                        for x1 in range(2):
                            for x2 in range(2):
                                for x3 in range(2):
                                    x = (x0,x1,x2,x3); sx = sid(x)
                                    for mu in range(4):
                                        li = lid(x, mu); xn, wn = step_w(x, mu, +1); sxn = sid(xn)
                                        if sx > 0: G[li, sx - 1] += 1.0
                                        if sxn > 0: G[li, sxn - 1] -= bp(wn)
                    U, s, _ = np.linalg.svd(G, full_matrices=True)
                    Qp = U[:, 15:]
                    Hp = Qp.conj().T @ H @ Qp; Hp = 0.5*(Hp + Hp.conj().T)
                    ev, vec = eigh(Hp)
                    inv_ev = np.where(ev > 1e-9, 1.0 / ev, 0.0)
                    inv_H = (Qp @ vec) @ (inv_ev[:, None] * (Qp @ vec).conj().T)
                    vp = np.zeros(64, dtype=np.complex128)
                    for li, sg, w in p0: vp[li] += sg * bp(w)
                    C_PP_k[i0, i1, i2, i3] = vp.conj() @ (inv_H @ vp)
                    C_QQ_k[i0, i1, i2, i3] = r_pin * np.eye(4) - (r_pin**2) * (Q @ inv_H @ Q.conj().T)

    C_PP_R = np.real(np.fft.ifftn(C_PP_k))
    H_c_R  = np.real(np.fft.ifftn(C_QQ_k, axes=(0, 1, 2, 3)))
    print(f"\n  [balaban_proj r = {r_pin:.1f}] Real-space decay along coarse axis R = (d, 0, 0, 0) (in b=2 coarse units!):")
    for d in range(4):
        print(f"    d={d} (2*d={2*d} fine): <F_P(0) F_P(d)>_cond = {C_PP_R[d,0,0,0]:+10.6f} | H_coarse[0,0](d) = {H_c_R[d,0,0,0,0,0]:+10.6f} | H_coarse[1,1](d) = {H_c_R[d,0,0,0,1,1]:+10.6f}")
    # Effective mass decay rate m_cond (per coarse block = 2 fine units) from d=1 -> d=2!
    r_pp = abs(C_PP_R[1,0,0,0] / C_PP_R[2,0,0,0]) if abs(C_PP_R[2,0,0,0]) > 1e-12 else 0.0
    m_pp = math.log(r_pp) if r_pp > 1.0 else 0.0
    print(f"    Decay ratio |C_PP(1)/C_PP(2)| = {r_pp:.2f}  =>  m_cond = {m_pp:.3f} / coarse block ({0.5*m_pp:.3f} / fine unit!)")
    # Compute exact L1 sum of H_coarse(R) for |R|_inf >= 2 (non-nearest-neighbor coarse range!)
    tot_off = float(np.sum(np.abs(H_c_R[:, :, :, :, 0, :]))) - abs(float(H_c_R[0,0,0,0,0,0]))
    nn_sum = 0.0
    for d0 in range(Nk):
        for d1 in range(Nk):
            for d2 in range(Nk):
                for d3 in range(Nk):
                    r0 = min(d0, Nk-d0); r1 = min(d1, Nk-d1); r2 = min(d2, Nk-d2); r3 = min(d3, Nk-d3)
                    if max(r0, r1, r2, r3) == 1:
                        nn_sum += float(np.sum(np.abs(H_c_R[d0,d1,d2,d3,0,:])))
    print(f"    H_coarse(0,0)={H_c_R[0,0,0,0,0,0]:.4f} | total_off_L1={tot_off:.4f} | |R|_inf=1: {nn_sum:.4f} | tail |R|_inf>=2: {tot_off - nn_sum:.4f} ({100*(tot_off-nn_sum)/tot_off:.1f}%)")

print(f"\nElapsed: {time.time() - t0:.2f}s")
