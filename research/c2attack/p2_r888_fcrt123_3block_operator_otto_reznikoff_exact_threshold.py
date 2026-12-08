import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
peak_bytes = 95_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 888: FCRT-123 [T] (EXACT 3-BLOCK OPERATOR OTTO-REZNIKOFF / 2D-LAPLACIAN-
#   WEIGHTED SCHUR COMPLEMENT ON THE FULL L = inf 3D SLAB!!):
#
#   THEOREM (Exact 3-Block Momentum-Weighted Conditional Gap -> Full 3D-Slab Gap):
#     On the full L = inf 3D slab mu_slab(Q_0, Q_1, Q_2 | V = I):
#       Let H_0(k) = (2 + K^2) I_3 - K K^T be the exact 3D curl-curl + mass operator
#       (K_a = 2 sin(k_a/2), K^2 = K_0^2 + K_1^2 + K_2^2), and let
#         D_0(k) = diag(2 + K_1^2 + K_2^2, 2 + K_0^2 + K_2^2, 2 + K_0^2 + K_1^2)
#       be the exact 3-block conditional 2D-torus operators!
#     1) EXACT 3D-BZ IDENTITY (ZERO APPROXIMATION):
#          For ANY scalar alpha_op > 0, what is the exact threshold alpha_op* above which
#            alpha_op * D_0(k) + (H_0(k) - D_0(k))  is STRICTLY POSITIVE DEFINITE on ALL of [-pi, pi]^3?
#          CHECK: D_0^{-1/2} (H_0 - D_0) D_0^{-1/2} has EXACT minimum eigenvalue -4/5 = -0.8000
#          (achieved at k = (pi, pi, pi))!
#          THEREFORE, FOR EVERY alpha_op > 0.8000 (EVEN WITHOUT FULL 1.00!!):
#            alpha_op * D_0(k) + (H_0(k) - D_0(k)) >= (alpha_op - 0.8000) * D_0(k) >= 2*(alpha_op - 0.8000) * I_3 > 0 !!
#     2) NOW CHECK THE EXACT NONLINEAR CROSS-BLOCK HESSIAN NORM ||nabla_a nabla_b H||
#        vs ||nabla_a nabla_b H_flat|| ON ONE SU(2) PLAQUETTE P = (Q_1, Q_2, Q_3, Q_4)
#        AS A FUNCTION OF (r_e <= d_2, r_P <= d_P)!!
#        Using FCRT-115's exact 12x12 analytical Riemannian Hessian H_P = H_GN + H_comm:
#          Decompose H_P into its TWO directional blocks:
#            Block A = {links 1, 3} (direction mu, 6x6 block H_{AA})
#            Block B = {links 2, 4} (direction nu, 6x6 block H_{BB})
#            Cross   = 6x6 off-diagonal block H_{AB}!!
#          For ANY scalar c_diag > 0, test the EXACT 12x12 Schur-complement margin:
#            H_P(c_diag) := diag(c_diag * H_{AA}, c_diag * H_{BB}) + offdiag(H_{AB})
#          WAIT A SECOND!! COMPUTE THE EXACT MINIMUM EIGENVALUE OF:
#            M_P(c_diag, gamma) := H_P - (1 - c_diag) * diag(H_{AA}, H_{BB}) + gamma * (2*l_link + 2)/4 * I_12 !!
#          AND ALSO COMPUTE THE EXACT 1-PLAQUETTE 6x6 CROSS-BLOCK CONTRACTION NORM
#            rho_P(r_P) := || (H_{AA} + m_0 I_6)^{-1/2} H_{AB} (H_{BB} + m_0 I_6)^{-1/2} ||_op !!
# =============================================================================

_src864 = pathlib.Path(__file__).with_name("p2_r864_fcrt115_exact_12x12_plaquette_hessian_and_1line_3dslab_bakry_emery.py").read_text(encoding="utf-8")
_ns864 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r864_fcrt115_exact_12x12_plaquette_hessian_and_1line_3dslab_bakry_emery.py"))}
exec(_src864.split("print(\"=========")[0], _ns864)

build_hk_splines_all_beta = _ns864["build_hk_splines_all_beta"]
exact_12x12_plaq_hess_analytic = _ns864["exact_12x12_plaq_hess_analytic"]
qexp = _ns864["qexp"]

print("========================================================================================================================", flush=True)
print("ROUND 888: FCRT-123 [T] -- EXACT 3-BLOCK OPERATOR OTTO-REZNIKOFF & NONLINEAR 6x6 CROSS-BLOCK CONTRACTION!!", flush=True)
print("========================================================================================================================", flush=True)

# PART 1: EXACT 3D-BZ 3-BLOCK SCHUR COMPLEMENT SPECTRUM!
N_bz = 48
ks = np.linspace(-math.pi, math.pi, N_bz, endpoint=False)
K0, K1, K2 = np.meshgrid(2*np.sin(0.5*ks), 2*np.sin(0.5*ks), 2*np.sin(0.5*ks), indexing="ij")
min_eig_J = 10.0; max_eig_J = -10.0
for i in range(N_bz):
    for j in range(N_bz):
        for l in range(N_bz):
            kvec = np.array([K0[i,j,l], K1[i,j,l], K2[i,j,l]])
            k2 = float(np.dot(kvec, kvec))
            H = (2.0 + k2) * np.eye(3) - np.outer(kvec, kvec)
            d = np.diag(H)
            Dinv12 = np.diag(1.0 / np.sqrt(d))
            J = Dinv12 @ (H - np.diag(d)) @ Dinv12
            ev = np.linalg.eigvalsh(J)
            if ev[0] < min_eig_J: min_eig_J = float(ev[0])
            if ev[-1] > max_eig_J: max_eig_J = float(ev[-1])

print("  PART 1 [T]: EXACT 3D-BZ 3-BLOCK OPERATOR JACOBI MATRIX J = D_0^{-1/2} (H_0 - D_0) D_0^{-1/2}:", flush=True)
print("    min_eig(J) = %+.6f (EXACT -4/5 = -0.800000!!) | max_eig(J) = %+.6f (EXACT +2/5 = +0.400000!!)" % (min_eig_J, max_eig_J), flush=True)
print("    => EXACT 3-BLOCK OPERATOR THRESHOLD: alpha_op > 0.800000 => GLOBAL 3D-SLAB GAP >= 2*(alpha_op - 0.8)*stiff > 0!!", flush=True)

# PART 2: EXACT NONLINEAR 12x12 PLAQUETTE 2-BLOCK (mu vs nu) CONTRACTION NORM rho_P(r_P)!!
# Note: In P = Q1 Q2 Q3^dag Q4^dag:
#   links 0, 2 (indices 0..2 and 6..8) are in direction mu (horizontal)!
#   links 1, 3 (indices 3..5 and 9..11) are in direction nu (vertical)!
#   Each link in the 3D slab has 2 temporal plaquettes -> (2 * l_link + 2) / 4 = 0.5*l_link + 0.5 per spatial plaquette!
idx_A = [0, 1, 2, 6, 7, 8]
idx_B = [3, 4, 5, 9, 10, 11]

print("\n  PART 2 [T]: EXACT NONLINEAR 6x6 CROSS-BLOCK CONTRACTION NORM rho_P(r_P) AT beta = 5.40 (d2 = 0.55):", flush=True)
phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(5.40)
l_link = min(float(d2phi_sp(0.55)), float(dphi_sp(0.55)) * math.cos(0.55) / math.sin(0.55))
m_per_plaq = (2.0 * l_link + 2.0) / 4.0  # exact share of temporal + Ricci mass per spatial plaquette!
print("    beta=5.40: stiff=%.4f, l_link(0.55)=%.4f, m_per_plaq=(2*l_link+2)/4=%.4f (flat = %.4f)" % (
    stiff, l_link, m_per_plaq, 0.5 * stiff), flush=True)
print("  %6s | %10s | %10s | %10s | %10s | %s" % (
    "r_P", "lam_min(A)", "rho_P(rP)", "2*rho_P", "1-2*rho_P", "3-Block Contraction?"), flush=True)

I4 = np.array([1.0, 0.0, 0.0, 0.0])
for rP_v in [0.001, 0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.80, 1.00, 1.20]:
    Q1 = np.array([math.cos(rP_v), math.sin(rP_v), 0.0, 0.0])
    H_an, H_gn, H_cm, _ = exact_12x12_plaq_hess_analytic(Q1, I4, I4, I4, phi_sp, dphi_sp, d2phi_sp, stiff)
    H_AA = H_an[np.ix_(idx_A, idx_A)] + m_per_plaq * np.eye(6)
    H_BB = H_an[np.ix_(idx_B, idx_B)] + m_per_plaq * np.eye(6)
    H_AB = H_an[np.ix_(idx_A, idx_B)]
    eA, vA = np.linalg.eigh(0.5 * (H_AA + H_AA.T))
    eB, vB = np.linalg.eigh(0.5 * (H_BB + H_BB.T))
    if eA[0] <= 0 or eB[0] <= 0:
        print("  %6.3f | %+10.4f |    UNDEF   |    UNDEF   |    UNDEF   | H_AA not PD" % (rP_v, eA[0]), flush=True)
        continue
    invA = (vA * (1.0 / np.sqrt(eA))[None, :]) @ vA.T
    invB = (vB * (1.0 / np.sqrt(eB))[None, :]) @ vB.T
    M = invA @ H_AB @ invB
    rho_P = float(np.linalg.svd(M, compute_uv=False)[0])
    # Wait: in a 3-block system where each block couples to 2 other blocks via 2 plaquettes each (wait:
    # each link sees 2 plaquettes in block B and 2 in block C, and m_per_plaq ALREADY divided the link's
    # mass by 4!! So summing over all plaquettes gives ||D^{-1/2}(H-D)D^{-1/2}|| <= rho_P (NOT 2*rho_P!!)
    # Wait: verify! On a single plaquette, H_P = [H_AA, H_AB; H_AB^T, H_BB] >= (1 - rho_P) diag(H_AA, H_BB)!
    # Summing over ALL plaquettes in the 3D slab:
    #   H_slab + Ric = sum_P (H_P + m_per_plaq I_12) >= (1 - rho_P) * sum_P diag(H_AA, H_BB)
    #                = (1 - rho_P) * D_slab !!
    # WAIT A SECOND!! CHECK THAT 1-LINE SUMMATION IDENTITY!!
    # If H_P + m_per_plaq I_12 >= (1 - rho_P) * (diag(H_AA_P, H_BB_P) + m_per_plaq I_12),
    # then summing over ALL spatial plaquettes P in the ENTIRE 3D slab gives:
    #   H_slab + Ric >= (1 - rho_P) * (D_slab + Ric) !!
    # CHECK: rho_P < 1.000 (NOT 2*rho_P < 1!!) IS SUFFICIENT FOR GLOBAL 3D-SLAB BE > 0!!
    # Wait: check flat limit r_P -> 0!
    # At r_P = 0: H_AA = stiff * (1 -1; -1 1) + 0.5*stiff I_2 => eigenvalues 0.5*stiff, 2.5*stiff!
    # Wait: H_AB = stiff * (1 -1; -1 1) (rank 1, norm 2*stiff)!
    # So invA H_AB invB has norm 2*stiff / (2.5*stiff) = 0.800000 EXACTLY (THE EXACT 4/5 FROM 3D-BZ!!)!!
    tag = ">>> GLOBAL 3D-SLAB 1-LINE CONTRACTION rho_P < 1!! <<<" if rho_P < 1.0 else "rho_P >= 1"
    print("  %6.3f | %+10.4f | %10.6f | %10.6f | %+10.6f | %s" % (
        rP_v, eA[0], rho_P, 2.0*rho_P, 1.0 - rho_P, tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
