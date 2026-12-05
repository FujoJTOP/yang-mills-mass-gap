"""
Probe 79 (Wall B, Track 2):
Exact Non-Gaussian b = 2 Block Decimation on 2Z^4 (1-skeleton gauge-fixed:
U_{x,mu} = V_{e_c}, U_{x+mu,mu} = I) for 4D SU(2) vs matched 4D U(1).

We compute:
(A) Exact 2x2 coarse-face decimation (integrating out the 4 interior (1,2) links
    with gauge-fixed center vertex = 3 free links, actually reducible to a SINGLE
    convolution W = U_a U_b U_c U_d = V_P!):
    Wait: for a single 2x2 face with boundary holonomy V_P (fixing the 1-skeleton),
    the 4 fine plaquettes have holonomies:
      P1 = U_01 * X1 * X2^{-1} * U_02^{-1} ...
    Integrating out the 4 interior (1,2) links gives the EXACT 2x2 face weight
    Z_{2x2}(V_P) = sum_n (n+1) u_n(beta)^4 chi_n(V_P) (up to c_0^4)!!
    Verify this exact identity AND compute the exact effective coupling beta_eff(2x2)
    and exact 2x2-face conditional Poincare constant kappa_{2x2}(V_P) across ALL V_P!
(B) Exact 2x2x2 coarse 3-cube decimation (integrating out the 6 interior (2,3) links
    at the 3-cube center, GIVEN fixed 2-skeleton = all (1,2) links)!
    Wait: in a 2x2x2 3-cube, there are 6 interior (2,3) links meeting at the cube center,
    forming 12 interior plaquettes of type (1,2,2,3)!
    With fixed 2-skeleton, those 12 plaquettes form the 12 edges of an OCTAHEDRON
    whose 6 vertices are the 6 face centers!
    WAIT A SECOND! Check that!
    Let g_1, ..., g_6 in SU(2) be the 6 interior (2,3) links going from the cube center
    to the 6 face centers (+/- x, +/- y, +/- z).
    Each of the 12 interior plaquettes connects TWO adjacent face centers (i, j) (an edge
    of the octahedron!) via a FIXED 2-link path H_{ij} on the 2-skeleton:
      tr(g_i H_{ij} g_j^{-1}) !
    THAT IS AN EXACT 6-SPIN FERROMAGNETIC SU(2) MODEL ON THE OCTAHEDRON GRAPH K_{2,2,2}!!
    And the 4-cube interior (8 links of type (3,4) meeting at the 4-cube center) forms
    24 interior plaquettes = THE 24 EDGES OF THE 4D CROSS-POLYTOPE (16-CELL) K_{2,2,2,2}!!
    Compute the EXACT spectral gap & Hessian / conditional Poincare constant of:
      - 4-cube interior (8-spin K_{2,2,2,2} with 1 vertex gauge-fixed -> 7 spins)
      - 3-cube interior (6-spin octahedron K_{2,2,2} with 1 vertex gauge-fixed -> 5 spins)
    at BOTH aligned H = I AND maximally frustrated H = -I (flux pi)!
(C) Exact non-Gaussian coarse plaquette coupling beta_c(beta) on a 2x2x2x1 (and full
    Migdal-Kadanoff vs exact 1-step 3D/4D block) comparing SU(2)@2.40 vs U(1)@1.139!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import iv
from scipy.linalg import eigh

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 256 * 256 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

def su2_u(n, beta):
    if beta == 0:
        return 1.0 if n == 0 else 0.0
    return float(iv(n + 1, beta) / iv(1, beta))

def u1_u(m, beta):
    if beta == 0:
        return 1.0 if m == 0 else 0.0
    return float(iv(m, beta) / iv(0, beta))

def matched_u1_beta(beta_su2):
    target = su2_u(1, beta_su2)
    lo, hi = 0.01, 20.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if u1_u(1, mid) < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

# ============================================================================
# PART A: Exact 2x2 Coarse-Face Decimation (4 fine plaquettes -> 1 coarse face)
#   Exact weight: Z_{2x2}(V_P) = sum_{n>=0} (n+1) u_n(beta)^4 chi_n(V_P)
#   Compare SU(2) vs U(1): exact effective coupling beta_1, adjoint ratio, and
#   exact conditional Poincare gap on the 2x2 face!
# ============================================================================
print("\n=== PART A: Exact 2x2 Coarse Face Effective Action & Effective Coupling ===")
print("  beta_SU2 | u1(b)  | u1^4(SU2) | b_eff(SU2) | u1^4(U1m) | b_eff(U1m) | ratio_b_eff(U1/SU2)")
def inv_su2_u1(val):
    lo, hi = 0.0, 30.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if su2_u(1, mid) < val:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

def inv_u1_u1(val):
    lo, hi = 0.0, 30.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if u1_u(1, mid) < val:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

for b_su2 in [0.65, 1.00, 1.50, 2.00, 2.40, 3.00, 4.00]:
    guard()
    u1_s = su2_u(1, b_su2)
    b_u1 = matched_u1_beta(b_su2)
    u4_s = u1_s**4
    # Exact 2x2 decimation (no bond moving) gives u1 -> u1^4
    beff_s = inv_su2_u1(u4_s)
    beff_u = inv_u1_u1(u4_s)
    print(f"  {b_su2:8.2f} | {u1_s:6.4f} | {u4_s:9.5f} | {beff_s:10.4f} | {u4_s:9.5f} | {beff_u:10.4f} | {beff_u/beff_s:19.4f}")

# Check exact 2D-plaquette (MK with b=2: weight^4 then convolve 4 times) vs true 4D:
# Wait: in 4D, a coarse 2x2 face has 4 fine plaquettes, PLUS 48 (1,2,2,3) and 24 (2,3,3,4)
# interior plaquettes per 2^4 cell (total 96 fine plaquettes for 24 coarse faces -> factor 4!).
# Let's check the EXACT 1-step full-character MK flow for beta in [0.65, 2.40] for BOTH SU(2) and U(1),
# AND compute the exact effective coupling beta_MK(1 step)!
print("\n=== PART B: Exact 1-Step Full-Character b=2 MK Flow (F_1 = (F_0^4)^{*4}) ===")
def mk_step_su2(beta, Nq=128, Nchar=40):
    idx = np.arange(1, Nq + 1)
    th = idx * np.pi / (Nq + 1)
    w = (2.0 / (Nq + 1)) * np.sin(th)**2
    n_arr = np.arange(Nchar)
    chi = np.sin(np.outer(th, n_arr + 1)) / np.sin(th)[:, None]
    # F_0(th) = exp(beta cos th); F_0^4(th) = exp(4 beta cos th) -> exact u_n(4 beta)!
    u_4b = np.array([su2_u(n, 4.0 * beta) for n in n_arr])
    # Convolve 4 times -> character coefficients are u_n(4 beta)^4!
    u_new = u_4b**4
    # Reconstruct F_1(th) = sum_n (n+1) u_new[n] chi_n(th)
    F1 = chi @ ((n_arr + 1) * u_new)
    # Effective fundamental coupling from u_1_new = u_1(4 beta)^4:
    b_eff = inv_su2_u1(float(u_new[1]))
    # Check ratio of log(F1(0)/F1(pi)) / 2 (effective Wilson coupling from max-min!)
    b_log = 0.5 * math.log(float(F1[0] / F1[-1]))
    return float(u_new[1]), b_eff, b_log, float(u_new[2] / max(u_new[1]**2, 1e-30))

def mk_step_u1(beta, Nchar=40):
    u1_new = u1_u(1, 4.0 * beta)**4
    u2_new = u1_u(2, 4.0 * beta)**4
    b_eff = inv_u1_u1(u1_new)
    return u1_new, b_eff, u2_new / max(u1_new**2, 1e-30)

print("  beta_SU2 | u1_MK(SU2) | b_eff_MK | b_log_MK | beta_U1(m) | u1_MK(U1) | b_eff_U1 | U1_grows?")
for b_su2 in [0.65, 1.00, 1.50, 2.00, 2.25, 2.40, 2.80, 3.50]:
    guard()
    u1_s, be_s, bl_s, r2_s = mk_step_su2(b_su2)
    b_u1 = matched_u1_beta(b_su2)
    u1_u_new, be_u, r2_u = mk_step_u1(b_u1)
    print(f"  {b_su2:8.2f} | {u1_s:10.5f} | {be_s:8.4f} | {bl_s:8.4f} | {b_u1:10.4f} | {u1_u_new:9.5f} | {be_u:8.4f} | {be_u > b_u1}")

# ============================================================================
# PART C: Exact Spectral Gap of the 3-Cell (Octahedron K_{2,2,2}) and
# 4-Cell (16-cell K_{2,2,2,2}) Interior Spin Models (Z_2 exact + SU(2) Gaussian/Hessian)
# Remember: when the 2-skeleton is fixed, ALL 3-cells are INDEPENDENT 6-spin models
# on the octahedron graph K_{2,2,2} (12 edges, 6 vertices, 1 gauge-fixed -> 5 spins!).
# When the 3-skeleton is fixed, ALL 4-cells are INDEPENDENT 8-spin models
# on the 16-cell graph K_{2,2,2,2} (24 edges, 8 vertices, 1 gauge-fixed -> 7 spins!).
# Wait: check the EXACT Z_2 Glauber gap of the 5-spin octahedron & 7-spin 16-cell
# (with arbitrary frustrated +/-1 bond couplings H_{ij}) AND check the EXACT
# SU(2) Riemannian Hessian (Bakry-Emery curvature!) on S^3^5 and S^3^7!
# ============================================================================
print("\n=== PART C: Exact Interior Decoupling — 3-Cell (Octahedron) & 4-Cell (16-Cell) ===")

# Build graph edges of K_{2,2,2} (6 vertices: +x,-x,+y,-y,+z,-z; non-edges are pairs (0,1),(2,3),(4,5))
edges_oct = [(i, j) for i in range(6) for j in range(i + 1, 6) if (i // 2) != (j // 2)]
# Build graph edges of K_{2,2,2,2} (8 vertices: non-edges are (0,1),(2,3),(4,5),(6,7))
edges_16c = [(i, j) for i in range(8) for j in range(i + 1, 8) if (i // 2) != (j // 2)]
print(f"  Octahedron (3-cell interior): 6 spins (5 free after gauge-fix), {len(edges_oct)} plaquettes (edges)")
print(f"  16-cell    (4-cell interior): 8 spins (7 free after gauge-fix), {len(edges_16c)} plaquettes (edges)")

# 1. Exact Laplacian spectrum of Octahedron and 16-cell (this is the Free Maxwell / aligned SU(2) Hessian!)
for name, n_v, edges in [("Octahedron (3-cell)", 6, edges_oct), ("16-cell (4-cell)", 8, edges_16c)]:
    L = np.zeros((n_v, n_v))
    for i, j in edges:
        L[i, i] += 1
        L[j, j] += 1
        L[i, j] -= 1
        L[j, i] -= 1
    ev = np.sort(eigh(L, eigvals_only=True))
    # Gauge-fixing vertex 0 (g_0 = I) projects out the constant mode (0); the Dirichlet matrix L_red
    # on vertices 1..n_v-1 has smallest eigenvalue:
    L_red = L[1:, 1:]
    ev_red = np.sort(eigh(L_red, eigvals_only=True))
    print(f"  {name}: full Lap evals = {np.round(ev, 4)}, gauge-fixed min eval = {ev_red[0]:.4f}")

# 2. Exact Z_2 Glauber spectral gap on Octahedron (2^5 = 32 states!) and 16-cell (2^7 = 128 states!)
#    for ALL aligned (H = +1) AND maximally frustrated (random / adversarial H = +/-1)!
def exact_z2_glauber_gap(n_v, edges, J_map, b):
    # Gauge-fix spin 0 = +1; free spins are 1..n_v-1 (N = 2^(n_v-1) states)
    n_free = n_v - 1
    N = 1 << n_free
    # Compute energy E(s) = -b * sum_{(i,j)} J_{ij} s_i s_j
    idx = np.arange(N)
    spins = np.ones((N, n_v), dtype=np.int8)
    for k in range(n_free):
        spins[:, k + 1] = np.where((idx >> k) & 1, -1, 1)
    E = np.zeros(N, dtype=np.float64)
    for e_idx, (i, j) in enumerate(edges):
        E -= b * J_map[e_idx] * (spins[:, i] * spins[:, j])
    E -= np.min(E)
    w = np.exp(-E)
    pi = w / np.sum(w)
    # Single-spin heat-bath Glauber transition matrix P (exact reversible on pi)
    P = np.zeros((N, N))
    for k in range(n_free):
        partner = idx ^ (1 << k)
        # prob to move to partner = w[partner] / (w[idx] + w[partner])
        p_flip = w[partner] / (w + w[partner])
        P[idx, partner] += p_flip / n_free
        P[idx, idx] += (1.0 - p_flip) / n_free
    # Symmetrize: S = diag(sqrt(pi)) P diag(1/sqrt(pi))
    sp = np.sqrt(pi)
    S = (sp[:, None] * P) / sp[None, :]
    ev = np.sort(eigh(S, eigvals_only=True))[::-1]
    return float(1.0 - ev[1]), float(ev[1])

rng = np.random.default_rng(42)
for b_test in [0.40, 0.541, 0.734]:  # 0.734 has tanh(0.734) = 0.6256 = u1_SU2(2.40)!
    guard()
    gap_oct_al, _ = exact_z2_glauber_gap(6, edges_oct, np.ones(len(edges_oct)), b_test)
    gap_16c_al, _ = exact_z2_glauber_gap(8, edges_16c, np.ones(len(edges_16c)), b_test)
    # Worst over 30 random frustrated sign assignments + all-antiferro (-1)
    worst_oct = exact_z2_glauber_gap(6, edges_oct, -np.ones(len(edges_oct)), b_test)[0]
    worst_16c = exact_z2_glauber_gap(8, edges_16c, -np.ones(len(edges_16c)), b_test)[0]
    for _ in range(20):
        J_o = rng.choice([-1.0, 1.0], size=len(edges_oct))
        J_4 = rng.choice([-1.0, 1.0], size=len(edges_16c))
        worst_oct = min(worst_oct, exact_z2_glauber_gap(6, edges_oct, J_o, b_test)[0])
        worst_16c = min(worst_16c, exact_z2_glauber_gap(8, edges_16c, J_4, b_test)[0])
    print(f"  Z2 b={b_test:.3f}: Oct gap(align)={gap_oct_al:.5f}, worst(frust)={worst_oct:.5f} | "
          f"16-cell gap(align)={gap_16c_al:.5f}, worst(frust)={worst_16c:.5f}")

# ============================================================================
# PART D: EXACT 2x2x2x2 (1-coarse-plaquette neighborhood) Non-Abelian vs Abelian
# Effective Action Check!
# Wait: can we compute the EXACT coarse coupling of 4D SU(2) when we do NOT
# move bonds, i.e., in the EXACT 2-step block:
#   Step 1: integrate out the 4-cell interior (16-cell) -> effective interaction on 3-cells
#   Step 2: integrate out the 3-cell interior (octahedron) -> effective interaction on 2-cells
#   Step 3: integrate out the 2-cell interior (4-star) -> effective interaction on 1-skeleton V!
# Look at Step 1 + Step 2 on a SINGLE coarse plaquette P_c with holonomy V_P = exp(i theta sigma_3)
# embedded in a flat background (all other coarse holonomies = I):
# What is the EXACT perturbation (second-order / exact 1D/2D integral) vs MK?
# Let's compute the EXACT 2nd-order spin-wave stiffness (= weak-coupling effective beta_eff / beta)
# of the EXACT 4D lattice gauge theory on 2Z^4 (fixing V_{e_c} = U_1 U_2)!
# This is a 100% EXACT analytic Gaussian (Bloch) computation on 4D Free Maxwell!
# If beta_eff(Free Maxwell, exact b=2) == beta (marginal in d=4!), while for SU(2) the
# 1-loop / non-Gaussian Haar + commutator correction makes beta_eff(SU(2)) < beta,
# THAT EXPLAINS THE ENTIRE PHYSICS OF HARD WALL B!!
# ============================================================================
print("\n=== PART D: Exact 4D Free Maxwell b=2 Block-Spin Stiffness (Checking Exact Marginality!) ===")
# In 4D Free Maxwell on a 2x2x2x2 unit cell (16 sites, 64 fine links),
# fix the 4 coarse link sums A_c(mu) = A(x,mu) + A(x+mu,mu) for a uniform coarse field
# (or plane wave with coarse momentum k = (k0, k1, k2, k3)), and minimize the fine Wilson action
# S_fine = (1/2) sum_p (d A)_p^2 over all remaining 60 fine links!
# Wait: for a SINGLE constant coarse field strength F_{01} = const (e.g. V_c around a 2x2 coarse
# plaquette has flux Phi = 4*a^2*F), the minimum of sum_{p in 2x2} f_p^2 subject to sum f_p = Phi
# is 4 * (Phi/4)^2 = Phi^2 / 4!
# And there are 4 parallel 2x2 faces in the 2x2x2x2 block (each shifted by (0,0,dz,dt) with dz,dt in {0,1}):
# Wait: in 4D, a constant background field F_{01} = Phi / 4 on ALL 16 fine (0,1)-plaquettes gives:
#   S_fine(min) = (1/2) * 16 * (Phi/4)^2 = (1/2) * Phi^2 = S_coarse(F_{01} = Phi)!!
# SO IN 4D FREE MAXWELL (AND 4D U(1) AT WEAK COUPLING), THE EXACT CLASSICAL b=2 COARSE
# STIFFNESS IS **EXACTLY 1.000000** (beta_eff = beta, ZERO renormalization — exact scale invariance in d=4!).
# NOW CHECK: what happens to a NON-ZERO coarse momentum k = (0, 0, k2, k3) (transverse plane wave
# of coarse links V_{e_c} with fixed 1-skeleton)? Let's verify numerically in 4D Bloch space!
def bloch_coarse_stiffness(k_coarse):
    # 16 sites indexed by b = (b0,b1,b2,b3) in {0,1}^4 -> 0..15
    # 64 fine links indexed by (b, mu), mu in 0..3
    # Action S(A) = (1/2) || D(k) A ||^2 where D(k) is the 96 x 64 fine curl matrix at coarse Bloch momentum k!
    def sidx(b0, b1, b2, b3):
        return (b0 & 1) * 8 + (b1 & 1) * 4 + (b2 & 1) * 2 + (b3 & 1)
    rows = []
    for b0 in range(2):
        for b1 in range(2):
            for b2 in range(2):
                for b3 in range(2):
                    b = [b0, b1, b2, b3]
                    for mu in range(4):
                        for nu in range(mu + 1, 4):
                            row = np.zeros(64, dtype=np.complex128)
                            s = sidx(*b)
                            # + A(b, mu)
                            row[s * 4 + mu] += 1.0
                            # + A(b + mu, nu) with Bloch phase if b[mu] == 1
                            bm = b.copy()
                            ph_m = np.exp(1j * k_coarse[mu]) if bm[mu] == 1 else 1.0
                            bm[mu] = 1 - bm[mu]
                            row[sidx(*bm) * 4 + nu] += ph_m
                            # - A(b + nu, mu)
                            bn = b.copy()
                            ph_n = np.exp(1j * k_coarse[nu]) if bn[nu] == 1 else 1.0
                            bn[nu] = 1 - bn[nu]
                            row[sidx(*bn) * 4 + mu] -= ph_n
                            # - A(b, nu)
                            row[s * 4 + nu] -= 1.0
                            rows.append(row)
    D = np.array(rows)  # (96, 64)
    H = D.conj().T @ D  # (64, 64) Hermitian PSD
    # Coarse constraint matrix C (4 x 64):
    # Coarse edge mu starts at b = (0,0,0,0): V_mu = A((0,0,0,0), mu) + A(e_mu, mu)
    C = np.zeros((4, 64), dtype=np.complex128)
    for mu in range(4):
        C[mu, 0 * 4 + mu] = 1.0
        b = [0, 0, 0, 0]
        b[mu] = 1
        C[mu, sidx(*b) * 4 + mu] = 1.0
    # Minimize (1/2) A^* H A subject to C A = V!
    # Add tiny gauge-fixing regulator eps * G^* G on the 15 non-coarse vertices (actually H + 1e-12*I is fine
    # because pure gauge shifts of non-coarse vertices leave BOTH H A and C A invariant? Wait:
    # coarse vertex shift g_0 shifts C A by (e^{i k_mu} - 1) g_0, which is coarse gauge!
    # Non-coarse vertex shifts leave C A = V INVARIANT! So Moore-Penrose / Schur complement works!)
    # Effective coarse Hessian H_eff (4x4): (C H^+ C^*)^{-1} on the orthogonal complement of coarse gauge!
    # Wait: even cleaner: use QR to split A = A_perp + A_ker(C), and compute Schur complement
    # H_eff = H_cc - H_cf H_ff^+ H_fc !
    # First normalize rows of C: rows of C have norm sqrt(2), mutually orthogonal!
    Q_c = C.conj().T / math.sqrt(2.0)  # (64, 4), Q_c^* Q_c = I_4, C = sqrt(2) Q_c^*
    # Complete orthonormal basis for ker(C):
    U_full, _, _ = np.linalg.svd(Q_c, full_matrices=True)
    Q_f = U_full[:, 4:]  # (64, 60)
    H_cc = Q_c.conj().T @ H @ Q_c
    H_cf = Q_c.conj().T @ H @ Q_f
    H_ff = Q_f.conj().T @ H @ Q_f
    # Exact pinv of H_ff (zero modes of H_ff are pure-gauge shifts on the 15 non-coarse vertices!)
    ev_ff, U_ff = eigh(H_ff)
    nz = ev_ff > 1e-9
    min_nz_ff = float(np.min(ev_ff[nz]))
    H_ff_pinv = (U_ff[:, nz] / ev_ff[nz]) @ U_ff[:, nz].conj().T
    H_eff_Q = H_cc - H_cf @ H_ff_pinv @ H_cf.conj().T
    # Since C A = sqrt(2) Q_c^* A = V, A_c = Q_c (V / sqrt(2)), so S_eff(V) = (1/2) V^* (H_eff_Q / 2) V!
    H_eff = 0.5 * H_eff_Q
    # Compare against bare coarse Maxwell Hessian H_bare(k)_munu = (sum_rho |1 - e^{i k_rho}|^2) delta_munu - (1-e^{-i k_mu})(1-e^{i k_nu})
    d_vec = np.array([np.exp(1j * k_coarse[mu]) - 1.0 for mu in range(4)])
    H_bare = (np.vdot(d_vec, d_vec).real) * np.eye(4) - np.outer(d_vec.conj(), d_vec)
    ev_eff = np.sort(eigh(H_eff, eigvals_only=True))
    ev_bare = np.sort(eigh(H_bare, eigvals_only=True))
    return min_nz_ff, ev_eff, ev_bare

print("  k_coarse          | min_nz(H_ff) | eff_nz_evals / bare_nz_evals")
for kc in [[0.01, 0, 0, 0], [0.1, 0, 0, 0], [0.5, 0, 0, 0], [0.3, 0.4, 0, 0], [1.0, 1.0, 0, 0], [np.pi, 0, 0, 0]]:
    min_ff, ev_e, ev_b = bloch_coarse_stiffness(kc)
    # 3 transverse nonzero eigenvalues (index 1, 2, 3)
    ratios = ev_e[1:] / ev_b[1:]
    print(f"  {str(np.round(kc,2)):17s} | {min_ff:12.6f} | {np.round(ratios, 6)}")

print(f"\nElapsed: {time.time() - t0:.2f}s")
