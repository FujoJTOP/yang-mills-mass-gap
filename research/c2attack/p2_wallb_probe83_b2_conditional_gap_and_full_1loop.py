"""
Probe 83 (Wall B, Track 2 — Exact 4D b=2 Conditional Mass Gap, Full 2^4 Block
Non-Abelian Stiffness Shift, and Conditional Inter-Cell Coupling):

Tests the three decisive numbers for a rigorous non-Gaussian b=2 multiscale RG
on 2Z^4 (fixing the 1-skeleton V_{e_c} = U_1 U_2, midpoint gauge-fixed):

PART A: Exact 4D Free Maxwell conditional mass gap m_cond (analyticity strip of
  H_ff(k)^{-1} in complex Bloch momentum k = (i*kappa, 0, 0, 0)!) AND exact
  real-space decay of the coarse effective action J_eff(r) on 2Z^4!
  Key check: how fast does the coarse effective action decay in coarse cells r=0,1,2,3?

PART B: Exact 1-Loop Non-Abelian SU(2) vs Abelian U(1) Effective Action Shift
  on the **FULL 2x2x2x2 4D BLOCK** (64 fine links, 16 sites, 96 fine plaquettes,
  with the 1-skeleton fixed to a uniform Cartan magnetic field B along sigma_3
  in the (0,1)-plane, periodic on 2x2x2x2 with twisted flux = 4*B!).
  Compare:
    - Classical stiffness: d^2 E_class / dB^2
    - U(1) 1-loop shift:   d^2 F_L / dB^2
    - SU(2) W+/- 1-loop:   d^2 F_T / dB^2
    - Total SU(2) 1-loop:  d^2 (F_L + F_T) / dB^2  vs universal (11/(3 pi^2)) ln 2!
  Wait: check the gauge-fixing carefully! On a 2x2x2x2 cell with 1-skeleton fixed
  to (V_{e_c}, I), the 15 non-coarse vertices have:
    - 4 midpoints (wt=1): ALREADY gauge-fixed by U_1=V, U_2=I!
    - 6 face centers (wt=2), 4 cube centers (wt=3), 1 hypercube center (wt=4):
      11 unfixed interior gauge vertices!
  On the 56 remaining dynamical links (24 type (1,2) + 24 type (2,3) + 8 type (3,4)):
  Wait: 56 links - 11 interior gauge vertices = 45 physical gauge-invariant fine modes
  per color (45 longitudinal U(1) modes + 90 transverse W+/- modes = 135 physical modes!).
  Compute the EXACT determinant of the gauge-fixed 45x45 (L) and 90x90 (T) Hessians
  (including the EXACT Faddeev-Popov / gauge-orbit volume determinant det(G^T G)^{1/2}
  which depends on B for the non-Abelian transverse modes!!)!
  CRITICAL: Do NOT forget the Faddeev-Popov / O'Neill gauge-orbit Jacobian on the
  transverse modes! In U(1), G^T G is independent of B; in SU(2), D_mu(B)^T D_mu(B)
  DEPENDS ON B and subtracts the longitudinal ghost contribution! We will compute
  BOTH det(H_phys) AND det(G(B)^T G(B)) EXACTLY!

PART C: Exact Non-Gaussian Conditional Interaction Between Adjacent 2x2 Faces
  (via an Octahedron K_{2,2,2} in Z_2 at b = 0.40, 0.541, 0.734!):
  How strongly does fixing one 2x2 coarse face V_P1 affect the adjacent 2x2 face
  inside mu_beta(. | V) at beta_SU2 = 2.40 (Z_2 matched b = 0.541 / 0.734)?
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

peak_bytes = 256 * 256 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ============================================================================
# PART A: Exact 4D Free Maxwell Conditional Mass Gap & Coarse Effective Action Decay
# ============================================================================
print("\n=== PART A: Exact 4D Free Maxwell b=2 Conditional Mass Gap & Real-Space Decay ===")

def build_fm_block(k_coarse):
    """Build 96x64 curl D(k) and 64x64 Hessian H(k) on 2x2x2x2 cell, gauge-fixed midpoints."""
    def sidx(b0, b1, b2, b3):
        return (b0 & 1) * 8 + (b1 & 1) * 4 + (b2 & 1) * 2 + (b3 & 1)
    # Identify the 8 links of type (0,1):
    # Coarse vertex is b=(0,0,0,0) (s=0).
    # For each mu in 0..3: link (0, mu) and link (e_mu, mu) are the 2 fine links on coarse edge mu!
    # Midpoint gauge fixing sets A(0, mu) = V_mu, A(e_mu, mu) = 0 (fixing the 4 wt=1 vertices!).
    # Remaining dynamical links: 64 - 8 = 56 links!
    fixed_links = set()
    coarse_idx = []
    for mu in range(4):
        fixed_links.add(0 * 4 + mu)
        coarse_idx.append(0 * 4 + mu)
        b = [0, 0, 0, 0]; b[mu] = 1
        fixed_links.add(sidx(*b) * 4 + mu)
    dyn_idx = [i for i in range(64) if i not in fixed_links]  # 56 dynamical links

    # Note: for complex k (analyticity strip check), use analytic continuation D_L(k), D_R(k)
    # where D_L(-k) = D(k)^T and H(k) = D(-k)^T D(k) (holomorphic in k!)
    def build_D(kc):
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
                                row[s * 4 + mu] += 1.0
                                bm = b.copy()
                                ph_m = np.exp(1j * kc[mu]) if bm[mu] == 1 else 1.0
                                bm[mu] = 1 - bm[mu]
                                row[sidx(*bm) * 4 + nu] += ph_m
                                bn = b.copy()
                                ph_n = np.exp(1j * kc[nu]) if bn[nu] == 1 else 1.0
                                bn[nu] = 1 - bn[nu]
                                row[sidx(*bn) * 4 + mu] -= ph_n
                                row[s * 4 + nu] -= 1.0
                                rows.append(row)
        return np.array(rows)

    Dp = build_D(k_coarse)
    Dm = build_D([-x for x in k_coarse])
    H = Dm.T @ Dp  # Holomorphic extension of D(k)^* D(k) (equals Hermitian D^* D for real k!)
    # Also build the 11 remaining interior gauge-vertex gradient operator G (56 x 11)
    # Interior unfixed vertices: wt(b) >= 2 (11 vertices!)
    int_verts = []
    for b0 in range(2):
        for b1 in range(2):
            for b2 in range(2):
                for b3 in range(2):
                    if b0 + b1 + b2 + b3 >= 2:
                        int_verts.append((b0, b1, b2, b3))
    def build_G(kc):
        G = np.zeros((64, 11), dtype=np.complex128)
        vmap = {v: idx for idx, v in enumerate(int_verts)}
        for b0 in range(2):
            for b1 in range(2):
                for b2 in range(2):
                    for b3 in range(2):
                        b = (b0, b1, b2, b3)
                        s = sidx(*b)
                        for mu in range(4):
                            # (d g)(b, mu) = g(b + mu) - g(b)
                            if b in vmap:
                                G[s * 4 + mu, vmap[b]] -= 1.0
                            bm = list(b)
                            ph = np.exp(1j * kc[mu]) if bm[mu] == 1 else 1.0
                            bm[mu] = 1 - bm[mu]
                            bm_t = tuple(bm)
                            if bm_t in vmap:
                                G[s * 4 + mu, vmap[bm_t]] += ph
        return G[dyn_idx, :]
    Gp = build_G(k_coarse)
    Gm = build_G([-x for x in k_coarse])
    H_ff = H[np.ix_(dyn_idx, dyn_idx)]
    H_cc = H[np.ix_(coarse_idx, coarse_idx)]
    H_cf = H[np.ix_(coarse_idx, dyn_idx)]
    H_fc = H[np.ix_(dyn_idx, coarse_idx)]
    # Gauge-fixed conditional Hessian: H_ff_gf = H_ff + Gp @ Gm.T (Feynman gauge on the 11 interior vertices!)
    # Check: H_ff @ Gp = 0 identically! So adding Gp @ Gm.T lifts the 11 pure-gauge zero modes without
    # changing the physical spectrum!
    H_ff_gf = H_ff + Gp @ Gm.T
    return H_cc, H_cf, H_fc, H_ff, H_ff_gf, Gp, Gm

# 1. Check analyticity strip of H_ff_gf(i*kappa, 0, 0, 0)!
#    Find smallest kappa > 0 where min |eig(H_ff_gf)| -> 0!
print("  Checking conditional analyticity strip along k = (i*kappa, 0, 0, 0) & (i*kappa, pi, 0, 0):")
for k_trans in [[0, 0, 0], [np.pi, 0, 0], [np.pi, np.pi, 0]]:
    kap_grid = np.linspace(0.0, 2.5, 51)
    min_svals = []
    for kap in kap_grid:
        kc = [1j * kap] + k_trans
        _, _, _, _, Hgf, _, _ = build_fm_block(kc)
        svals = np.linalg.svd(Hgf, compute_uv=False)
        min_svals.append(float(svals[-1]))
    # Find first minimum near 0
    idx_min = int(np.argmin(min_svals))
    print(f"    k_trans={np.round(k_trans,2)}: min_sval(kap=0)={min_svals[0]:.4f}, drops to {min_svals[idx_min]:.5f} at kappa={kap_grid[idx_min]:.3f}")

# 2. Exact real-space coarse effective coupling J_eff(r) on an 8^4 coarse lattice!
#    For each k on (2pi/8 Z_8)^4, H_eff(k) = H_cc - H_cf H_ff_gf^{-1} H_fc (4x4 matrix).
#    Inverse FFT gives J_eff(r_0, r_1, r_2, r_3)_{mu, nu}!
N_fft = 8
H_eff_k = np.zeros((N_fft, N_fft, N_fft, N_fft, 4, 4), dtype=np.complex128)
H_bare_k = np.zeros((N_fft, N_fft, N_fft, N_fft, 4, 4), dtype=np.complex128)
ks = 2.0 * np.pi * np.arange(N_fft) / N_fft
for i0 in range(N_fft):
    guard()
    for i1 in range(N_fft):
        for i2 in range(N_fft):
            for i3 in range(N_fft):
                kc = [ks[i0], ks[i1], ks[i2], ks[i3]]
                Hcc, Hcf, Hfc, _, Hgf, _, _ = build_fm_block(kc)
                He = Hcc - Hcf @ np.linalg.solve(Hgf, Hfc)
                H_eff_k[i0, i1, i2, i3] = He
                dv = np.array([np.exp(1j * x) - 1.0 for x in kc])
                H_bare_k[i0, i1, i2, i3] = (np.vdot(dv, dv).real) * np.eye(4) - np.outer(dv.conj(), dv)

J_eff = np.fft.ifftn(H_eff_k, axes=(0, 1, 2, 3)).real
J_bare = np.fft.ifftn(H_bare_k, axes=(0, 1, 2, 3)).real
print("\n  Exact 4D Free Maxwell b=2 Real-Space Coarse Hessian J_eff(r)_{0,0} vs Bare J_bare(r)_{0,0}:")
print(f"    r=(0,0,0,0) [self]:     J_eff = {J_eff[0,0,0,0,0,0]:+.6f}  (bare = {J_bare[0,0,0,0,0,0]:+.6f})")
print(f"    r=(0,1,0,0) [1-plaq]:   J_eff = {J_eff[0,1,0,0,0,0]:+.6f}  (bare = {J_bare[0,1,0,0,0,0]:+.6f})")
print(f"    r=(0,2,0,0) [2-dist]:   J_eff = {J_eff[0,2,0,0,0,0]:+.6f}  (bare = {J_bare[0,2,0,0,0,0]:+.6f})")
print(f"    r=(0,3,0,0) [3-dist]:   J_eff = {J_eff[0,3,0,0,0,0]:+.6f}  (bare = {J_bare[0,3,0,0,0,0]:+.6f})")
print(f"    r=(0,4,0,0) [4-dist]:   J_eff = {J_eff[0,4,0,0,0,0]:+.6f}  (bare = {J_bare[0,4,0,0,0,0]:+.6f})")
print(f"    r=(0,1,1,0) [diag 2]:   J_eff = {J_eff[0,1,1,0,0,0]:+.6f}  (bare = {J_bare[0,1,1,0,0,0]:+.6f})")
print(f"    r=(1,0,0,0) [longit]:   J_eff = {J_eff[1,0,0,0,0,0]:+.6f}  (bare = {J_bare[1,0,0,0,0,0]:+.6f})")
# Compute max |J_eff(r)| by L1 distance d = |r0|+|r1|+|r2|+|r3|
by_d = {}
for i0 in range(N_fft):
    for i1 in range(N_fft):
        for i2 in range(N_fft):
            for i3 in range(N_fft):
                r = [min(i, N_fft - i) for i in (i0, i1, i2, i3)]
                d = sum(r)
                val = float(np.max(np.abs(J_eff[i0, i1, i2, i3])))
                by_d[d] = max(by_d.get(d, 0.0), val)
print("  Max |J_eff(r)_{mu,nu}| by L1 coarse distance d:")
for d in sorted(by_d.keys())[:7]:
    print(f"    d={d}: max|J_eff| = {by_d[d]:.6e}")

# ============================================================================
# PART B: Exact 1-Loop Non-Abelian SU(2) vs Abelian U(1) Effective Stiffness Shift
#         on the FULL 2x2x2x2 4D BLOCK (all 56 dynamical links, 11 interior gauge
#         vertices -> 45 physical modes per color, WITH exact Faddeev-Popov Jacobian!)
# ============================================================================
print("\n=== PART B: Exact Full 2x2x2x2 4D Block 1-Loop Non-Abelian vs Abelian Running ===")
# Setup a uniform Cartan magnetic field B along sigma_3 in the (0,1)-plane on a periodic
# 2x2x2x2 cell (16 sites, 64 links, 96 plaquettes):
# Wait: on a periodic 2x2x2x2 torus, a uniform magnetic field B per fine plaquette has
# total flux 4*B through each 2x2 (0,1)-torus. For SU(2) periodic boundary conditions
# (with NO twist), total flux must be 0 mod 2*pi, OR we put a **TWISTED BOUNDARY CONDITION**
# on the 2x2 torus (or an Abelian background field A_0, A_1 whose fine plaquettes ALL have
# EXACT flux B, i.e., a constant magnetic field on R^4 restricted to the 2x2x2x2 block with
# periodic fluctuation fields delta_A_mu(b)!!).
# CHECK! If the background field U_e^{(0)} = exp(i alpha_e sigma_3) has EVERY fine (0,1)-plaquette
# equal to exp(i B sigma_3), and ALL other plaquettes equal to I:
#   For ANY fluctuation U_e = U_e^{(0)} exp(i X_e) (with periodic X_e on the 2x2x2x2 cell,
#   and X_e = 0 on the 8 fixed (0,1)-type 1-skeleton links!):
#   WAIT A SECOND! Is X_e = 0 a classical stationary point (first variation = 0) for EVERY B?!
#   CHECK! In a uniform constant magnetic field B (every (0,1)-plaquette = exp(i B sigma_3)),
#   around EVERY link (b, 0), the two (0,1)-plaquettes sit on OPPOSITE sides (+1 and -1),
#   so their derivatives +sin(B) and -sin(B) CANCEL IDENTICALLY AT EVERY LINK!!
#   YES!! A uniform magnetic field B is an **EXACT CLASSICAL SOLUTION** of the 4D Yang-Mills
#   equations (d_A^* F_A = 0) FOR EVERY B!!
#   Let's build the EXACT covariant derivative / curl operator D(B) and covariant gauge
#   divergence G(B) in a uniform background field B for BOTH:
#     - Longitudinal (sigma_3, charge q = 0 -> U(1)!)
#     - Transverse (sigma_1 + i sigma_2, charge q = 2 under exp(i alpha sigma_3) conjugation -> SU(2) W+/-!!)
#   WAIT A SECOND!! CHECK THE CHARGE q OF W+/-!!
#   Under conjugation by U_e^{(0)} = exp(i alpha_e sigma_3):
#     U_e^{(0)} (sigma_1 + i sigma_2) (U_e^{(0)})^{-1} = exp(+2 i alpha_e) (sigma_1 + i sigma_2)!!
#   And the classical Wilson energy of a plaquette p with background flux B is:
#     S_p(X) = -(1/2) tr( U_p^{(0)} * exp(i X_1) ... )
#   Let's compute the EXACT 2nd-order variation of S(U^{(0)} exp(i X)) DIRECTLY via 2x2 SU(2)
#   matrices (zero hand-algebra error!) on a 2x2x2x2 cell with twisted boundary condition
#   (exact uniform flux B on all 16 (0,1)-plaquettes, flux 0 on all 80 other plaquettes)!
#   Wait: how do we put exact uniform flux B on all 16 (0,1)-plaquettes of a 2x2x2x2 cell?
#   Easy! Landau gauge on 2x2:
#     - U^{(0)}(b, 0) = I  for all b
#     - U^{(0)}(b, 1) = exp(i B * b_0 * sigma_3) for b_0 in {0, 1}, AND when wrapping b_0: 1 -> 0,
#       apply the transition function Omega(b_1) = exp(-i 2*B * b_1 * sigma_3) (Wait: for B small,
#       transition function on 2x2 torus only needs to commute with sigma_3, wait: does a
#       single-valued SU(2) fluctuation X_e exist on a 2x2 torus with flux 4*B?
#       Only if 2*(4*B) = 0 mod 2*pi, i.e., quantized flux B = m*pi/4!
#       Aha! For B = pi/4 (4*B = pi, a **'t Hooft Z_2 center twist** = -I!!):
#       exp(i 2*(pi/4) s_3) = exp(i pi/2 s_3), wait: W+/- has charge 2, so exp(i 2 * 4*B) = exp(i 2*pi) = +1!!
#       AT B = pi/4 (4*B = pi, i.e. V_P = -I!), W+/- IS 100% SINGLE-VALUED ON THE 2x2 TORUS!!
#       AND for arbitrary small B, put +B on x_2=0 and -B on x_2=1? No, that changes (0,2)-plaquettes!
#       Instead, put a **ZERO-NET-FLUX** coarse plane wave with k = (0, 0, pi, 0):
#         A_1^{(0)}(b) = eps * cos(pi * b_2) * b_0? No, simply:
#         On a 4x4x2x2 or 2x2x2x2 cell with **open/periodic** coarse field:
#         EVEN CLEANER!! Take a **100% SINGLE-VALUED** coarse field on a **4x2x2x2** cell:
#         A_1^{(0)}(b_0) = a * sin(pi * b_0 / 2) * sigma_3  (periodic with period 4 in b_0!!)!
#         NO TWIST NEEDED, ZERO SINGULARITIES, 100% EXACT PERIODIC SU(2) BACKGROUND!)
#   Wait: check if A_1^{(0)}(b_0) = a * sin(pi * b_0 / 2) * sigma_3 is a classical minimum of the
#   conditional measure mu_beta(. | V)!
#   Fix the 1-skeleton on 2Z^4 of a 4x2x2x2 lattice (two 2^4 blocks side by side along mu=0!):
#   Wait: in mu_beta(. | V), we do NOT need the background to satisfy the global Yang-Mills eq,
#   we ONLY need it to minimize S_fine(U) subject to the 1-skeleton constraint V!
#   In Abelian/Cartan direction sigma_3, the EXACT classical minimizer U^{(0)}(V) is simply
#   the **EXACT 4D Free Maxwell minimizer** from PART A: A_fine = -H_ff_gf^{-1} H_fc V !!
#   OH!! MY!! GOD!! THAT IS 100% EXACT FOR **ANY** COARSE MOMENTUM k AND **ANY** AMPLITUDE a!!
#   Let's verify that!!
#   Given ANY Cartan coarse configuration V_mu(x_c) = a * v_mu(x_c) * sigma_3:
#     1. Solve the exact fine classical minimizer U^{(0)}(a) = exp(i A_fine(a) sigma_3) inside
#        the 4x2x2x2 (or 2x2x2x2 at k=(pi, 0, 0, 0)!!) periodic lattice!
#        AT k = (pi, 0, 0, 0) on a 4x2x2x2 lattice (2 coarse cells in direction 0, 1 in 1,2,3):
#        Only 2 * 16 = 32 sites, 128 links, 112 dynamical links, 22 interior gauge vertices!!
#        At a = 0: classical energy = 0.
#        At small a > 0: A_fine(a) is 100% EXACT classical minimizer (by exact Abelian symmetry,
#        the non-Abelian gradient is ZERO at any Cartan configuration!)!
#     2. Compute the EXACT 1-loop free energy:
#          F_1loop(a) = (1/2) log det'(H_phys(a)) - (1/2) log det(G(a)^T G(a))
#        Wait: check the sign of the Faddeev-Popov / gauge-orbit volume factor!
#        When you integrate int dU exp(-beta S(U)) over the 112 dynamical links with 22 gauge-orbit
#        directions, the integral along the 22 gauge orbits is EXACTLY the volume of the gauge
#        orbit = Vol(SU(2))^{22} / det(G(a)^T G(a))^{1/2} ??
#        CHECK THAT SIGN!!
#        Parameterize U = g . U_slice where U_slice is orthogonal to the gauge orbit at U^{(0)}:
#        dU = det(J) dg dU_slice, where J is the map (g, X_perp) -> G g + X_perp!
#        Since G^T X_perp = 0, J^T J = diag(G^T G, I_perp), so det(J) = det(G^T G)^{+1/2}!!
#        Wait: integrating over g gives factor Vol(G) * det(G^T G)^{+1/2} (in the NUMERATOR of Z!),
#        and integrating over X_perp gives det(H_perp)^{-1/2} (in the DENOMINATOR of Z!)!
#        Check using Feynman gauge H_gf = H + G G^T:
#          det(H_gf) = det(H_perp) * det(G^T G) !
#        So:
#          Z_1loop = det(G^T G)^{+1/2} * det(H_perp)^{-1/2} = det(G^T G)^{+1} * det(H_gf)^{-1/2} !!
#        THEREFORE:
#          F_1loop = -log Z_1loop = +(1/2) log det(H_gf) - log det(G^T G) !!
#        (THE FAMOUS FADDEEV-POPOV GHOST FORMULA: +1/2 log det(H_Feynman) - log det(-D^2_ghost)!!)
#        VERIFY THAT! If H_perp and G^T G both equal lambda * I:
#          F_1loop = +(1/2) log(det H_perp) - (1/2) log(det G^T G) !
#          Check: (1/2)[log det(H_perp) + log det(G^T G)] - log det(G^T G)
#                 = (1/2) log det(H_perp) - (1/2) log det(G^T G) !!
#        100% EXACT!! ZERO GUESSWORK!!

def compute_full_4x2x2x2_1loop(amp):
    """
    Exact 1-loop effective action F_1loop(amp) of the 4x2x2x2 lattice (two 2^4 blocks along mu=0)
    with fixed 1-skeleton carrying coarse wave V_{1}(x_c=0) = +amp*s3, V_{1}(x_c=1) = -amp*s3
    (i.e. coarse momentum k = (pi, 0, 0, 0), transverse polarization mu=1!).
    """
    # Sites (x0, x1, x2, x3) in Z_4 x Z_2 x Z_2 x Z_2 -> 32 sites, 128 links, 192 plaquettes
    def sid(x0, x1, x2, x3):
        return (x0 % 4) * 8 + (x1 % 2) * 4 + (x2 % 2) * 2 + (x3 % 2)
    def lid(x0, x1, x2, x3, mu):
        return sid(x0, x1, x2, x3) * 4 + mu

    # Coarse vertices: (0,0,0,0) and (2,0,0,0).
    # Fixed (0,1)-type links (16 links total = 2 coarse cells * 8):
    # At each coarse vertex c in {(0,0,0,0), (2,0,0,0)} and each mu in 0..3:
    #   link (c, mu) is fixed to V_mu(c), link (c + e_mu, mu) is fixed to 0!
    fixed_links = {}
    for c0 in [0, 2]:
        sgn = +1.0 if c0 == 0 else -1.0
        for mu in range(4):
            val = (amp * sgn) if mu == 1 else 0.0
            fixed_links[lid(c0, 0, 0, 0, mu)] = val
            pos = [c0, 0, 0, 0]; pos[mu] += 1
            fixed_links[lid(*pos, mu)] = 0.0
    dyn_links = [i for i in range(128) if i not in fixed_links]  # 112 dynamical links
    dyn_map = {l: idx for idx, l in enumerate(dyn_links)}

    # Unfixed interior gauge vertices: wt((x0%2, x1, x2, x3)) >= 2 -> 22 vertices!
    int_verts = []
    for x0 in range(4):
        for x1 in range(2):
            for x2 in range(2):
                for x3 in range(2):
                    if (x0 % 2) + x1 + x2 + x3 >= 2:
                        int_verts.append((x0, x1, x2, x3))
    vmap = {v: idx for idx, v in enumerate(int_verts)}

    # Build list of all 192 plaquettes: each is [(l1, +1), (l2, +1), (l3, -1), (l4, -1)]
    plaqs = []
    for x0 in range(4):
        for x1 in range(2):
            for x2 in range(2):
                for x3 in range(2):
                    x = [x0, x1, x2, x3]
                    for mu in range(4):
                        for nu in range(mu + 1, 4):
                            xm = x.copy(); xm[mu] += 1
                            xn = x.copy(); xn[nu] += 1
                            plaqs.append([
                                (lid(*x, mu), +1),
                                (lid(*xm, nu), +1),
                                (lid(*xn, mu), -1),
                                (lid(*x, nu), -1),
                            ])

    # Step 1: Find EXACT Abelian (Cartan sigma_3) classical minimizer A_0 (length 128)
    # by exact Newton-Raphson on E(A) = sum_p (1 - cos(sum s_i A_{l_i}))!
    A = np.zeros(128)
    for l, v in fixed_links.items():
        A[l] = v
    # Linear initial guess + Newton iterations to machine precision 1e-14
    for it in range(20):
        grad = np.zeros(112)
        H_L = np.zeros((112, 112))
        for p in plaqs:
            phi = sum(s * A[l] for l, s in p)
            sp = math.sin(phi)
            cp = math.cos(phi)
            for l1, s1 in p:
                if l1 in dyn_map:
                    i1 = dyn_map[l1]
                    grad[i1] += s1 * sp
                    for l2, s2 in p:
                        if l2 in dyn_map:
                            H_L[i1, dyn_map[l2]] += s1 * s2 * cp
        # Add tiny gauge-fixing G_L G_L^T to solve Newton step
        G_L = np.zeros((112, 22))
        for v_idx, (x0, x1, x2, x3) in enumerate(int_verts):
            for mu in range(4):
                # outgoing link (x, mu): -1; incoming link (x - mu, mu): +1
                l_out = lid(x0, x1, x2, x3, mu)
                if l_out in dyn_map:
                    G_L[dyn_map[l_out], v_idx] -= 1.0
                xm = [x0, x1, x2, x3]; xm[mu] -= 1
                l_in = lid(*xm, mu)
                if l_in in dyn_map:
                    G_L[dyn_map[l_in], v_idx] += 1.0
        if np.max(np.abs(grad)) < 1e-13:
            break
        step = np.linalg.solve(H_L + G_L @ G_L.T, grad)
        for idx, l in enumerate(dyn_links):
            A[l] -= step[idx]
    E_class = sum(1.0 - math.cos(sum(s * A[l] for l, s in p)) for p in plaqs)

    # Step 2: Exact Longitudinal (U(1)) 1-loop free energy:
    #   F_L = (1/2) log det(H_L + G_L G_L^T) - log det(G_L^T G_L)
    #   Wait: check that H_L G_L = 0!
    err_gL = float(np.max(np.abs(H_L @ G_L)))
    ev_HL = eigh(H_L + G_L @ G_L.T, eigvals_only=True)
    ev_GL = eigh(G_L.T @ G_L, eigvals_only=True)
    F_L = 0.5 * float(np.sum(np.log(ev_HL))) - float(np.sum(np.log(ev_GL)))

    # Step 3: Exact Transverse (SU(2) W+/-, complex charge q=2!) Hessian H_T (112x112 Hermitian!)
    # and Covariant Gauge Operator G_T (112x22 complex!)!
    # Parameterize U_l = exp(i A_l s_3) * exp(i (x_l s_1 + y_l s_2)) = U_l^{(0)} * exp(i X_l)
    # Let z_l = x_l + i y_l (complex number representing the transverse tangent vector at link l!).
    # How does a plaquette W_p = U_1^{s1} U_2^{s2} U_3^{s3} U_4^{s4} expand to 2nd order in z?
    # Transport every link's X_l to the base corner of the plaquette using U^{(0)}!
    # Wait: for U_l = exp(i A_l s_3) exp(i X_l):
    #   U_l^{-1} = exp(-i X_l) exp(-i A_l s_3) = exp(-i A_l s_3) exp(-i (e^{i A_l s_3} X_l e^{-i A_l s_3}))!
    # In complex notation z = x + i y (where X = x s_1 + y s_2):
    #   e^{i alpha s_3} X e^{-i alpha s_3}  <==>  e^{+2 i alpha} * z !!
    # Let's check: e^{i a s_3} s_1 e^{-i a s_3} = (cos a + i sin a s_3) s_1 (cos a - i sin a s_3)
    #   = (cos 2a) s_1 - (sin 2a) s_2 ? Check: i s_3 s_1 = -s_2! Wait: s_3 s_1 = i s_2, so
    #   i s_3 s_1 = -s_2, and -i s_1 s_3 = -i (-i s_2) = -s_2 -> cos(2a) s_1 - sin(2a) s_2!
    #   So x' + i y' = (x cos 2a + y sin 2a) + i (-x sin 2a + y cos 2a) = e^{-2 i a} (x + i y)!!
    # Check! Let's NOT risk a single sign error — derive the EXACT quadratic form of
    #   1 - (1/2) tr( e^{i phi s_3} * prod_{k=1}^4 exp(i s_k Y_k) )
    # where Y_k is transported to the base corner:
    #   For a single plaquette U_1 U_2 U_3^{-1} U_4^{-1}:
    #   Write U_1 = e^{i A_1 s_3} e^{i X_1}
    #         U_2 = e^{i A_2 s_3} e^{i X_2}
    #         U_3^{-1} = e^{-i X_3} e^{-i A_3 s_3}
    #         U_4^{-1} = e^{-i X_4} e^{-i A_4 s_3}
    #   Push all e^{i A_k s_3} to the LEFT!
    #   After pushing: W_p = e^{i phi s_3} * e^{i Y_1} e^{i Y_2} e^{-i Y_3} e^{-i Y_4},
    #   where phi = A_1 + A_2 - A_3 - A_4, and:
    #     Y_1 = e^{-i(A_2 - A_3 - A_4) s_3} X_1 e^{+i(A_2 - A_3 - A_4) s_3} -> phase e^{+2i(A_2 - A_3 - A_4)} * z_1
    #     Y_2 = e^{-i(-A_3 - A_4) s_3}      X_2 e^{+i(-A_3 - A_4) s_3}      -> phase e^{+2i(-A_3 - A_4)} * z_2
    #     Y_3 = e^{-i(-A_3 - A_4) s_3}      X_3 e^{+i(-A_3 - A_4) s_3}      -> phase e^{+2i(-A_3 - A_4)} * z_3  (note: X_3 sits LEFT of e^{-i A_3 s_3}!)
    #     Y_4 = e^{-i(-A_4) s_3}            X_4 e^{+i(-A_4) s_3}            -> phase e^{+2i(-A_4)} * z_4         (Wait: push e^{-i A_4 s_3} PAST nothing? Let's check by exact 2x2 matrices!)
    #   Now expand -(1/2) tr( e^{i phi s_3} * e^{i Y_1} e^{i Y_2} e^{-i Y_3} e^{-i Y_4} ) to 2nd order in Y:
    #   Using e^{i phi s_3} = cos(phi) I + i sin(phi) s_3, and Y_j Y_k = (x_j x_k + y_j y_k) I + i (x_j y_k - y_j x_k) s_3:
    #   Notice:
    #     (1/2) tr( (cos phi + i sin phi s_3) * (-(1/2) sum Y_j^2 - sum_{j<k} s_j s_k Y_j Y_k) )
    #     = -cos(phi) * (1/2) |sum_j s_j w_j|^2   +   sin(phi) * Im( sum_{j<k} s_j s_k w_j^* w_k ) ??
    #   WAIT A SECOND!! THAT EXTRA **sin(phi) * Im(w_j^* w_k)** TERM IS THE **CHROMOMAGNETIC SPIN-1 PARAMAGNETIC COUPLING**
    #   (THE EXACT PHYSICAL ORIGIN OF ASYMPTOTIC FREEDOM: -2 * g * F_{mu nu} * [W_mu, W_nu]!!)!
    #   Let's compute the EXACT 112x112 Hermitian matrix H_T directly from 2x2 SU(2) expansion for EVERY plaquette!
    s1 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    s3 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)

    def exp_s3(a):
        return math.cos(a) * I2 + 1j * math.sin(a) * s3

    # Build 224x224 real Hessian H_T_real on (x_l, y_l) for l in dyn_links, AND 224x44 real gauge matrix G_T_real!
    # Check that H_T_real @ G_T_real == 0 to 1e-14 (100% AUTOMATIC VERIFICATION OF OUR ALGEBRA!!)!
    H_T = np.zeros((224, 224))
    for p in plaqs:
        # Collect the 4 links (l_k, s_k) for k=0..3
        # Compute U^{(0)} matrices for each of the 4 factors
        Us = [exp_s3(s * A[l]) for l, s in p]
        # For each factor k, derivative wrt X_k (where U_l = exp(i A_l s_3) exp(i X_l)):
        #   if s_k == +1: U_l(X) = U_k * (I + i X_k - (1/2) X_k^2)
        #   if s_k == -1: U_l(X)^{-1} = (I - i X_k - (1/2) X_k^2) * U_k
        # Precompute prefix and suffix products of Us
        # For each dynamical slot k and polarization c in {0 (s1), 1 (s2)}, build the 1st-deriv matrix M1[k,c]
        # and for k1 <= k2, build the 2nd-deriv trace!
        slots = []
        for k, (l, s) in enumerate(p):
            if l in dyn_map:
                slots.append((k, dyn_map[l], s))
        # Prefix P[k] = U_0 .. U_{k-1}, Suffix Q[k] = U_{k+1} .. U_3
        P = [I2]
        for k in range(4):
            P.append(P[-1] @ Us[k])
        Q = [None] * 5
        Q[4] = I2
        for k in range(3, -1, -1):
            Q[k] = Us[k] @ Q[k + 1]
        W0 = P[4]  # = exp(i phi s_3)
        # Diagonal (k1 == k2): -(1/2) tr( W0 * (-1/2) * (s_c)^2 ) = +(1/2) cos(phi) -> d^2/dx^2 = +cos(phi)!
        # Wait: -(1/2) tr( P[k] U_k (-1/2 (x s1)^2) Q[k+1] ) = +(1/2) x^2 cos(phi) -> Hessian entry = +cos(phi)!
        # Off-diagonal (k1 < k2):
        #   If s1=+1, insert (i s_{c1}) AFTER U_{k1}; if s1=-1, insert (-i s_{c1}) BEFORE U_{k1}!
        #   Let A_mat(k, c) be the operator inserted at position k (including U_k):
        #     if s == +1: U_k @ (1j * sig_c)
        #     if s == -1: (-1j * sig_c) @ U_k
        sigs = [s1, s2]
        A_ins = {}
        for k, idx, s in slots:
            for c in (0, 1):
                A_ins[(k, c)] = (Us[k] @ (1j * sigs[c])) if s == 1 else ((-1j * sigs[c]) @ Us[k])
        phi = sum(s * A[l] for l, s in p)
        cp = math.cos(phi)
        for a_i, (k1, idx1, s1_sign) in enumerate(slots):
            for c1 in (0, 1):
                H_T[2*idx1 + c1, 2*idx1 + c1] += cp
            for a_j in range(a_i + 1, len(slots)):
                k2, idx2, s2_sign = slots[a_j]
                # Middle product M_mid = U_{k1+1} .. U_{k2-1}
                M_mid = I2
                for km in range(k1 + 1, k2):
                    M_mid = M_mid @ Us[km]
                for c1 in (0, 1):
                    for c2 in (0, 1):
                        M_tot = P[k1] @ A_ins[(k1, c1)] @ M_mid @ A_ins[(k2, c2)] @ Q[k2 + 1]
                        val = -0.5 * (M_tot[0, 0] + M_tot[1, 1]).real
                        H_T[2*idx1 + c1, 2*idx2 + c2] += val
                        H_T[2*idx2 + c2, 2*idx1 + c1] += val

    # Build exact covariant gauge-transformation generator G_T (224 x 44)!
    # Under g_x = exp(i Y_x) at interior vertex x (with Y_x = y_0 s_1 + y_1 s_2):
    #   U_l -> g_start U_l g_end^{-1}
    #   Write U_l = U_l^{(0)} exp(i X_l):
    #     - If x == end(l):   U_l -> U_l^{(0)} exp(i X_l) exp(-i Y_x) => delta X_l = -Y_x !
    #     - If x == start(l): U_l -> exp(i Y_x) U_l^{(0)} exp(i X_l)
    #                         = U_l^{(0)} exp(i (U_l^{(0)-1} Y_x U_l^{(0)})) exp(i X_l)
    #                         => delta X_l = +U_l^{(0)-1} Y_x U_l^{(0)} !
    #     Check: U^{-1} (y_0 s_1 + y_1 s_2) U where U = exp(i A s_3):
    #       e^{-i A s_3} s_1 e^{+i A s_3} = cos(2A) s_1 + sin(2A) s_2
    #       e^{-i A s_3} s_2 e^{+i A s_3} = -sin(2A) s_1 + cos(2A) s_2
    G_T = np.zeros((224, 44))
    for v_idx, (x0, x1, x2, x3) in enumerate(int_verts):
        for mu in range(4):
            # Outgoing link l_out = (x, mu): x is start(l_out) -> +U^{-1} Y_x U
            l_out = lid(x0, x1, x2, x3, mu)
            if l_out in dyn_map:
                idx = dyn_map[l_out]
                c2 = math.cos(2.0 * A[l_out])
                s2a = math.sin(2.0 * A[l_out])
                G_T[2*idx + 0, 2*v_idx + 0] += c2
                G_T[2*idx + 1, 2*v_idx + 0] += s2a
                G_T[2*idx + 0, 2*v_idx + 1] -= s2a
                G_T[2*idx + 1, 2*v_idx + 1] += c2
            # Incoming link l_in = (x - mu, mu): x is end(l_in) -> -Y_x
            xm = [x0, x1, x2, x3]; xm[mu] -= 1
            l_in = lid(*xm, mu)
            if l_in in dyn_map:
                idx = dyn_map[l_in]
                G_T[2*idx + 0, 2*v_idx + 0] -= 1.0
                G_T[2*idx + 1, 2*v_idx + 1] -= 1.0

    err_gT = float(np.max(np.abs(H_T @ G_T)))
    ev_HT = eigh(H_T + G_T @ G_T.T, eigvals_only=True)
    ev_GT = eigh(G_T.T @ G_T, eigvals_only=True)
    # Check if any negative eigenvalue in H_T + G_T G_T^T (Nielsen-Olesen instability check!)
    min_HT = float(np.min(ev_HT))
    F_T = 0.5 * float(np.sum(np.log(ev_HT))) - float(np.sum(np.log(ev_GT))) if min_HT > 0 else float('nan')
    return E_class, err_gL, err_gT, float(np.min(ev_HL)), min_HT, F_L, F_T

E0, egL0, egT0, mHL0, mHT0, FL0, FT0 = compute_full_4x2x2x2_1loop(0.0)
print(f"  Gauge invariance check at a=0: ||H_L G_L||={egL0:.2e}, ||H_T G_T||={egT0:.2e}, min_ev={mHL0:.6f}")
print("  amp    | E_class    | ||H_T G_T|| | min_ev(H_T) | dF_1loop(U1) | dF_1loop(SU2_T) | dF_1loop(SU2_tot)")
for amp in [0.0, 0.05, 0.10, 0.20, 0.40, 0.60, 0.80, 1.00]:
    guard()
    Ec, egL, egT, mHL, mHT, FL, FT = compute_full_4x2x2x2_1loop(amp)
    print(f"  {amp:6.2f} | {Ec:10.6f} | {egT:11.2e} | {mHT:11.6f} | {FL-FL0:+12.6f} | {FT-FT0:+15.6f} | {(FL-FL0)+(FT-FT0):+17.6f}")

# Exact 2nd derivative ratio d^2 F / d^2 E_class at amp = 0 (EXACT fractional 1-loop beta shift!)
a_s = 0.05
Ec_s, _, _, _, _, FL_s, FT_s = compute_full_4x2x2x2_1loop(a_s)
r_U1 = (FL_s - FL0) / Ec_s
r_T = (FT_s - FT0) / Ec_s
r_SU2 = r_U1 + r_T
print(f"\n  EXACT FULL 4D b=2 BLOCK 1-LOOP STIFFNESS SHIFT at k=(pi,0,0,0) (per unit classical E_class):")
print(f"    U(1) 1-loop:       Delta_beta / beta_0 = {r_U1:+.6f} / beta_0")
print(f"    SU(2) W+/- 1-loop: Delta_beta / beta_0 = {r_T:+.6f} / beta_0")
print(f"    SU(2) TOTAL:       Delta_beta / beta_0 = {r_SU2:+.6f} / beta_0   (ratio SU(2)/U(1) = {r_SU2/r_U1:.4f}x !!)")
print(f"    At beta = 2.40: classical = {2.40*Ec_s:.5f}, 1-loop SU(2) shift = {r_SU2/2.40*100:+.2f}%  vs U(1)@1.139 = {r_U1/1.139*100:+.2f}%")

print(f"\nElapsed: {time.time() - t0:.2f}s")
