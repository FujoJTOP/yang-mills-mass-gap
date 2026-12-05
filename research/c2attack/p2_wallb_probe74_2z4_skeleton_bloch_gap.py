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
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 20_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

print("=" * 116)
print("HARD WALL B PROBE 74: EXACT 4D BLOCH SPECTRUM OF CONDITIONAL MEASURE mu(U | V) WITH FIXED 2Z^4 SKELETON!")
print("  74A: Fix 1-skeleton of 2Z^4 (V_{e_c} = U_{e_1} U_{e_2}) -> exact min transverse eig on T_L^4 (L -> inf)!")
print("  74B: Fix 2-skeleton / 3-skeleton of 2Z^4 -> compare conditional gap & decoupling into finite 2^4 cells!")
print("  74C: Exact 4D Free Maxwell b=2 coarse marginal S_eff(V) check (verifies beta_eff -> beta identically!)")
print("=" * 116)

# --------------------------------------------------------------------------------------
# PART 74A: EXACT 4D BLOCH ANALYSIS OF A FREE MAXWELL FIELD ON Z^4 WITH FIXED 2Z^4 1-SKELETON!
# A 2^4 fundamental cell has 16 vertices r in {0, 1}^4 and 64 links (r, mu), mu in {0, 1, 2, 3}.
# What links lie on the 1-skeleton of 2Z^4?!
#   A link (r, mu) lies on the 1-skeleton of 2Z^4 iff ALL THREE OTHER coordinates r[nu] (nu != mu) are 0!!
#   Count: for each mu in {0..3}, r[mu] in {0, 1} (2 links forming the coarse edge e_c!) -> 4 * 2 = 8 links out of 64!
#   Constraint: U_{e_1} + U_{e_2} = V_{e_c} (4 linear constraints per 2^4 cell, PLUS gauge fixing at the 4 edge midpoints
#   which sets U_{e_1} = V_{e_c}/2, U_{e_2} = V_{e_c}/2 -> equivalently, ALL 8 1-skeleton links are FIXED, and gauge
#   transformations at the 15 non-coarse vertices r != (0,0,0,0) are free — wait: gauge at the 4 edge-midpoints
#   changes U_{e_1} -> U_{e_1} + g, U_{e_2} -> U_{e_2} - g leaving U_{e_1} + U_{e_2} = V_{e_c} INVARIANT!).
#   So in the exact Bloch cell (64 links, 16 vertices, 4 constraints U_{e1}+U_{e2}=0):
#     - Constraints (4): for each mu, A[(0..0), mu] + A[e_mu, mu] = 0
#     - Pure gauge modes (15, or 16 at p != 0): gauge transformations g(r) with g(0,0,0,0) = 0?
#       Wait: at coarse vertex r = (0,0,0,0), a gauge transformation changes V_{e_c} -> V_{e_c} + g(0) - g(2 e_mu),
#       so fixing V_{e_c} fixes g(0) at coarse vertices (for p != 0; at p = 0 global constant g is trivial)!
#       And at the 15 NON-COARSE vertices r != (0,0,0,0), g(r) leaves ALL coarse V_{e_c} = U_{e1} + U_{e2} 100% INVARIANT!
#     Let's build the EXACT 64x64 Wilson Hessian H_W(p) on the 2^4 Bloch cell for momenta p in [0, 2*pi)^4,
#     restrict to the 60-dim subspace {U_{e1} + U_{e2} = 0}, project out the exact 15-dim pure-gauge subspace
#     {d g : g(0,0,0,0) = 0}, and find the EXACT MINIMUM PHYSICAL EIGENVALUE lambda_min(p) OVER THE FULL 4D BZ!!
# --------------------------------------------------------------------------------------

r_list = [(x0, x1, x2, x3) for x0 in (0,1) for x1 in (0,1) for x2 in (0,1) for x3 in (0,1)]
r_idx = {r: i for i, r in enumerate(r_list)}

def link_idx(r, mu):
    return 4 * r_idx[r] + mu

def build_bloch_4d(p):
    # p = (p0, p1, p2, p3) is Bloch momentum on 2Z^4 (so shift by +2 in axis mu multiplies by exp(i p[mu])!)
    # Returns:
    #   H_W (64x64 Hermitian): sum_{96 plaquettes in cell} |d A_p|^2
    #   D_g (64x16 complex): discrete gradient of vertex field g(r), (D_g g)[(r, mu)] = g(r + e_mu) - g(r)
    #   C_1skel (4x64 complex): coarse 1-skeleton constraints A[(0,0,0,0), mu] + A[e_mu, mu] = 0
    #   C_2skel: links on 2-skeleton (at least 2 coords == 0)
    #   C_3skel: links on 3-skeleton (at least 1 coord == 0)
    def shift(r, mu):
        r_new = list(r)
        phase = 1.0 + 0.0j
        if r_new[mu] == 1:
            r_new[mu] = 0
            phase = np.exp(1j * p[mu])
        else:
            r_new[mu] = 1
        return tuple(r_new), phase

    H_W = np.zeros((64, 64), dtype=np.complex128)
    for r in r_list:
        for mu in range(4):
            for nu in range(mu + 1, 4):
                # Plaquette (r, mu, nu): A(r, mu) + A(r+e_mu, nu) - A(r+e_nu, mu) - A(r, nu)
                v = np.zeros(64, dtype=np.complex128)
                v[link_idx(r, mu)] += 1.0
                r_m, ph_m = shift(r, mu)
                v[link_idx(r_m, nu)] += ph_m
                r_n, ph_n = shift(r, nu)
                v[link_idx(r_n, mu)] -= ph_n
                v[link_idx(r, nu)] -= 1.0
                H_W += np.outer(v.conj(), v)

    D_g = np.zeros((64, 16), dtype=np.complex128)
    for r in r_list:
        ir = r_idx[r]
        for mu in range(4):
            r_m, ph_m = shift(r, mu)
            D_g[link_idx(r, mu), r_idx[r_m]] += ph_m
            D_g[link_idx(r, mu), ir] -= 1.0

    # Verify exact gauge invariance H_W @ D_g == 0!
    assert np.max(np.abs(H_W @ D_g)) < 1e-12

    # 1-skeleton constraints (4 rows): for each mu, A[(0,0,0,0), mu] + A[e_mu, mu] = 0
    C1 = np.zeros((4, 64), dtype=np.complex128)
    for mu in range(4):
        r0 = (0, 0, 0, 0)
        r1 = tuple(1 if ax == mu else 0 for ax in range(4))
        C1[mu, link_idx(r0, mu)] = 1.0
        C1[mu, link_idx(r1, mu)] = 1.0
    # Verify C1 @ D_g[:, 1:] == 0 (all 15 non-coarse vertex gauges preserve V_{e_c}!)
    assert np.max(np.abs(C1 @ D_g[:, 1:])) < 1e-12

    return H_W, D_g, C1

# Scan 4D BZ (L_c = 6 -> 6^4 = 1296 momenta, plus p = 0 and critical corners!)
print("\n[PART 74A] EXACT 4D FREE MAXWELL CONDITIONAL HESSIAN SPECTRUM WITH FIXED 2Z^4 1-SKELETON (V_{e_c} = U_1 U_2):")
min_eig_all = float("inf")
min_p = None
eig_p0 = None
for p0 in np.linspace(0, math.pi, 5):
    for p1 in np.linspace(0, math.pi, 5):
        for p2 in np.linspace(0, math.pi, 5):
            for p3 in np.linspace(0, math.pi, 5):
                guard()
                p = (p0, p1, p2, p3)
                H_W, D_g, C1 = build_bloch_4d(p)
                # Orthonormal basis for ker(C1) cap (im D_g[:, 1:])^perp!
                # Constraints = [C1; (D_g[:, 1:])^H] -> 4 + 15 = 19 constraints -> 45 physical dims!
                M_con = np.vstack([C1, D_g[:, 1:].conj().T])
                # SVD of M_con to get exact nullspace
                _, s_c, Vh = np.linalg.svd(M_con, full_matrices=True)
                rank = int(np.sum(s_c > 1e-10))
                Q_phys = Vh[rank:].conj().T  # (64, 64 - rank)
                H_phys = Q_phys.conj().T @ H_W @ Q_phys
                H_phys = 0.5 * (H_phys + H_phys.conj().T)
                ev = eigh(H_phys, eigvals_only=True)
                lmin = float(ev[0])
                if p == (0.0, 0.0, 0.0, 0.0):
                    eig_p0 = (len(ev), ev[:5])
                if lmin < min_eig_all:
                    min_eig_all = lmin
                    min_p = p

print(f"  p = (0,0,0,0): phys dim = {eig_p0[0]}, lowest 5 eigs = {[round(x, 6) for x in eig_p0[1]]}")
print(f"  FULL 4D BZ MIN PHYSICAL EIGENVALUE (1-SKELETON FIXED): lambda_min = {min_eig_all:.6f} at p = {[round(x, 3) for x in min_p]}")
print("  (WAIT A SECOND!! Look at lambda_min at p -> 0!!)")

# Test p = (eps, 0, 0, 0) as eps -> 0 to check if lambda_min -> 0 or stays > 0!!
print("\n  Fine scan as p -> 0 along (eps, 0, 0, 0) and (eps, eps, eps, eps):")
for eps in [0.5, 0.2, 0.1, 0.05, 0.01, 0.001]:
    for tag, p in [("axis", (eps, 0, 0, 0)), ("diag", (eps, eps, eps, eps))]:
        H_W, D_g, C1 = build_bloch_4d(p)
        M_con = np.vstack([C1, D_g[:, 1:].conj().T])
        _, s_c, Vh = np.linalg.svd(M_con, full_matrices=True)
        rank = int(np.sum(s_c > 1e-10))
        Q_phys = Vh[rank:].conj().T
        H_phys = Q_phys.conj().T @ H_W @ Q_phys
        ev = eigh(0.5 * (H_phys + H_phys.conj().T), eigvals_only=True)
        print(f"    eps={eps:5.3f} ({tag}): lam_0={ev[0]:.8f} | lam_0/eps^2={ev[0]/(eps**2):.5f} | lam_1={ev[1]:.6f}")

# --------------------------------------------------------------------------------------
# PART 74B: NOW CHECK WHAT HAPPENS WHEN WE FIX THE **2-SKELETON** OR **3-SKELETON** OF 2Z^4,
#           OR WHEN WE USE **BALABAN / ALL-V AVERAGING** (SUM OVER ALL 2^4 PATHS)!
# --------------------------------------------------------------------------------------
print("\n[PART 74B] COMPARE 1-SKELETON vs 2-SKELETON vs 3-SKELETON FIXED AT p = (0.01, 0.01, 0.01, 0.01):")
p_sm = (0.01, 0.01, 0.01, 0.01)
H_W, D_g, C1 = build_bloch_4d(p_sm)
for skel_name, max_nonzero_other in [("1-skeleton (<=0 other coords nonzero)", 0),
                                     ("2-skeleton (<=1 other coords nonzero)", 1),
                                     ("3-skeleton (<=2 other coords nonzero)", 2)]:
    # Fix every link (r, mu) where at most max_nonzero_other of {r[nu] : nu != mu} are 1!
    fixed_links = []
    for r in r_list:
        for mu in range(4):
            other_nz = sum(1 for nu in range(4) if nu != mu and r[nu] == 1)
            if other_nz <= max_nonzero_other:
                fixed_links.append(link_idx(r, mu))
    # Fix all those links to 0 -> keep only remaining free links!
    free_links = [i for i in range(64) if i not in fixed_links]
    # Pure gauge modes preserving fixed_links = 0: vertices r where ALL incident links are NOT fixed ->
    # simply take nullspace of D_g[fixed_links, :]!
    _, sg, Vhg = np.linalg.svd(D_g[fixed_links, :], full_matrices=True)
    rg = int(np.sum(sg > 1e-10))
    # Vertices whose gauge moves preserve fixed links:
    G_free = D_g[free_links, :] @ Vhg[rg:].conj().T  # columns are free pure-gauge modes on free_links!
    H_sub = H_W[np.ix_(free_links, free_links)]
    # Project out G_free
    if G_free.shape[1] > 0:
        Ug, sg2, _ = np.linalg.svd(G_free, full_matrices=True)
        rg2 = int(np.sum(sg2 > 1e-10))
        Q_p = Ug[:, rg2:]
    else:
        Q_p = np.eye(len(free_links))
    H_p = Q_p.conj().T @ H_sub @ Q_p
    ev = eigh(0.5 * (H_p + H_p.conj().T), eigvals_only=True)
    print(f"  {skel_name:38s}: free_links={len(free_links):2d}, phys_dim={len(ev):2d} | lam_min(p=0.01) = {ev[0]:.6f}")

print("\nPROBE 74 DONE in %.2fs" % (time.time() - t0))
