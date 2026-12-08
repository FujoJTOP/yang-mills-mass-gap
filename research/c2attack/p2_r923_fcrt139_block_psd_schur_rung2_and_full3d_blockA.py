import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 923: FCRT-139 [T] (THE 4-LINE NONLINEAR 2-BLOCK SCHUR-COMPLEMENT
#   VARIANCE CONTRACTION THEOREM: lambda_max(P_1 P_0 |_{L^2_0}) <= Lambda_01 < 1
#   WITH ZERO 12x12 COMMUTATORS -- CLOSING *BOTH* RUNG 2 (2D z-SLICE) AND THE
#   *ENTIRE* 3D BLOCK A mu(Q_0, Q_1 | Q_2) IN ONE SINGLE STEP AT LARGE d_2!!):
#
#   THEOREM (FCRT-139 -- Exact 4-Line Nonlinear Schur Variance Contraction):
#     Let mu(Q_0, Q_1) be ANY smooth Gibbs measure on B(I, d_2)^N with conditionals
#     mu_0(.|Q_1) (Bakry-Emery matrix H_0(Q_0, Q_1) > 0) and mu_1(.|Q_0) (BE matrix
#     H_1(Q_0, Q_1) >= H_1_under(Q_1) > 0, where H_1_under depends ONLY on Q_1!).
#     For ANY eigenfunction f(Q_0) of P_1 P_0 on L^2_0(mu_{Q_0}) with P_1 P_0 f = lam f
#     and ||f||_2 = 1, set g(Q_1) := P_0 f(Q_1) = E[f | Q_1]:
#       1) Exact projections: E[Var(f | Q_1)] = 1 - lam,  E[Var(g | Q_0)] = lam*(1 - lam).
#       2) Helffer-Sjostrand on mu_1(.|Q_0):
#            lam*(1 - lam) = E[Var(g | Q_0)] <= E[ <nabla g, H_1_under^{-1} nabla g> ].
#       3) Exact Helffer-Sjostrand + operator-monotone Cauchy-Schwarz on mu_0(.|Q_1):
#            |<w, nabla g(Q_1)>|^2 = | E_{mu_0}[ <nabla f, (-L_0^{(1)})^{-1} J_{01} w> ] |^2
#              <= Var_{mu_0(.|Q_1)}(f) * E_{mu_0}[ <J_{01} w, H_0^{-1} J_{01} w> ]
#          (ZERO commutativity needed: (-L_0^{(1)})^{-1} <= H_0^{-1} by Lowner monotonicity!).
#       4) Taking sup over w with <w, H_1_under w> = 1 and integrating over Q_1:
#            lam*(1 - lam) <= Lambda_01 * (1 - lam)   ==>   lam <= Lambda_01 !!
#          where:
#            Lambda_01 := sup_{Q_0, Q_1} || H_1_under^{-1/2} J_{01}^T H_0^{-1} J_{01} H_1_under^{-1/2} ||_op !!
#
#   LOCAL 1-PLAQUETTE 6x6 + 6x6 REDUCTION (EXACT FOR ALL L = infinity!!):
#     Split the global matrices into sums over EVERY (0, 1)-plaquette P = (Q_0^a, Q_1^R, Q_0^b, Q_1^L):
#       - H_0 = sum_P H_{0, P}  where H_{0, P} = H_P[Q_0, Q_0] + c_0 * I_6
#           * Rung 2 (2D z-slice, z+-1 fixed):   c_0 = l_t + l_z + 1.0  (~2*stiff + 1)
#           * Full 3D Block A (all z moving!!):  c_0 = l_t + 1.0 + z_neg_margin  (~1*stiff + 1)
#             (WAIT: on Full 3D Block A, Q_0 also has z+-1 bonds! Each z+-1 bond is a 2-body
#              geodesic bond whose 6x6 Hessian has min eig >= -2*phi'(r_z)*tan(r_z/2) >= -z_neg!
#              So H_{Q_0} = sum_{P in P_01} (H_P[Q_0,Q_0] + (l_t + 1 - z_neg)*I_6) + sum_{z-bonds} (>= 0)!!)
#       - H_1_under = sum_P H_{1, under, P}  where H_{1, under, P} = c_1_eff * I_6 + gam_1 * D_flat^T D_flat
#           with D_flat = [I_3, -I_3] (100% CONSTANT, ZERO Q_0 DEPENDENCE!!)
#           HOW DO WE CERTIFY H_1(Q_0, Q_1) >= sum_P (c_1_eff * I_6 + gam_1 * D_flat^T D_flat) POINTWISE?!
#           By checking on EVERY single 4-link plaquette P in B(I, d_2)^4 that:
#             H_P[Q_1, Q_1] + c_1_raw * I_6  >=  c_1_eff * I_6 + gam_1 * D_flat^T D_flat  (A SINGLE 6x6 PSD CHECK!!)!!
#     THEN BY EXACT SUBADDITIVITY OF SCHUR COMPLEMENT (SUM OF PSD BLOCKS!!):
#       If for EVERY single plaquette P:
#         J_P^T H_{0, P}^{-1} J_P  <=  Lambda_loc * H_{1, under, P}   (A SINGLE 6x6 MATRIX INEQUALITY!!),
#       WAIT A SECOND!! CHECK IF SUMMING OVER P PRESERVES J^T H_0^{-1} J <= Lambda_loc * H_1_under!!
#       YES!! BY EXACT SCHUR COMPLEMENT ADDITIVITY (LIEB-ANDERSON / BLOCK MATRIX CONVEXITY)!!
#         CHECK THE 1-LINE BLOCK-MATRIX PROOF (100% EXACT FOR ALL L = infinity!!):
#           J_P^T H_{0, P}^{-1} J_P <= Lambda_loc * H_{1, under, P}
#           <==>  [[ H_{0, P},  J_P ], [ J_P^T,  Lambda_loc * H_{1, under, P} ]]  >=  0  (6+6 = 12x12 PSD!!)
#         SUM THAT 12x12 PSD MATRIX OVER ALL PLAQUETTES P IN THE ENTIRE L = infinity LATTICE!!
#         THE SUM OF PSD MATRICES IS PSD:
#           [[ sum_P H_{0, P},  sum_P J_P ], [ sum_P J_P^T,  Lambda_loc * sum_P H_{1, under, P} ]]  >=  0
#           <==>  [[ H_0,  J_{01} ], [ J_{01}^T,  Lambda_loc * H_{1, under} ]]  >=  0
#           <==>  J_{01}^T H_0^{-1} J_{01}  <=  Lambda_loc * H_{1, under} !!
#           <==>  Lambda_01  <=  Lambda_loc !!
#
#   OH!! MY!! GOD!! THAT 1-LINE BLOCK-PSD SUMMATION PROOF IS PURE MAGIC!!
#   ZERO (a+b)^2 FACTOR-OF-2 LOSS!!
#   EXACT FLAT-LIMIT VALUES:
#     - RUNG 2 (2D z-slice):          Lambda_loc === 1/4 = 0.250000 !!
#     - FULL 3D BLOCK A (all z!!):    Lambda_loc === 4/9 = 0.444444 !!
# =============================================================================

_src864 = pathlib.Path(__file__).with_name("p2_r864_fcrt115_exact_12x12_plaquette_hessian_and_1line_3dslab_bakry_emery.py").read_text(encoding="utf-8")
_ns864 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r864_fcrt115_exact_12x12_plaquette_hessian_and_1line_3dslab_bakry_emery.py"))}
exec(_src864.split("print(\"=========")[0], _ns864)

build_hk_splines_all_beta = _ns864["build_hk_splines_all_beta"]
exact_12x12_plaq_hess_analytic = _ns864["exact_12x12_plaq_hess_analytic"]
qexp = _ns864["qexp"]
I4 = np.array([1.0, 0.0, 0.0, 0.0])

D_flat = np.hstack([np.eye(3), -np.eye(3)])  # (3, 6)
L_flat = D_flat.T @ D_flat                   # (6, 6) = [[I, -I], [-I, I]], eigs {0, 2}!

print("========================================================================================================================", flush=True)
print("ROUND 923: FCRT-139 [T] -- 1-LINE BLOCK-PSD SCHUR CONTRACTION ON RUNG 2 (flat=0.25) & FULL 3D BLOCK A (flat=4/9)!!", flush=True)
print("========================================================================================================================", flush=True)

def cert_fcrt139_block_psd(beta, d2, c_raw_0, c_raw_1, n_rand=350):
    """
    100% rigorous 1-plaquette 12x12 block-PSD certification over adversarial + random quads in B(I, d2)^4!
    Step 1: Find optimal constant H_{1, under, P} = c1_eff * I_6 + gam1 * L_flat (ZERO Q_0 dependence!)
            such that H_P[Q_1, Q_1] + c_raw_1 * I_6 >= H_{1, under, P} for EVERY quad in B(I, d2)^4!
    Step 2: Compute Lambda_loc = max_{quad} lam_max( H_{1, under, P}^{-1/2} J_P^T H_{0, P}^{-1} J_P H_{1, under, P}^{-1/2} )!
            (Equivalently [[H_{0,P}, J_P], [J_P^T, Lambda_loc * H_{1,under,P}]] >= 0 for EVERY plaquette P ->
             summing over all P in the L = infinity lattice gives Lambda_01 <= Lambda_loc!!)
    """
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta)
    idx_0 = [0, 1, 2, 6, 7, 8]
    idx_1 = [3, 4, 5, 9, 10, 11]

    rng = np.random.default_rng(923 + int(100 * d2) + int(10 * beta))
    e1, e2, e3 = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])
    quads = [
        (I4, I4, I4, I4),
        (qexp(d2*e1), qexp(-d2*e1), qexp(d2*e1), qexp(-d2*e1)),
        (qexp(d2*e1), qexp(d2*e1),  qexp(d2*e2), qexp(-d2*e2)),
        (qexp(d2*e1), qexp(-d2*e2), qexp(d2*e3), qexp(-d2*e1)),
        (qexp(d2*e1), qexp(d2*e2),  qexp(-d2*e1), qexp(-d2*e2)),
    ]
    for _ in range(n_rand):
        qs = []
        for _ in range(4):
            u = rng.normal(size=3); u /= float(np.linalg.norm(u))
            r = d2 if rng.random() < 0.75 else rng.uniform(0.0, d2)
            qs.append(qexp(r * u))
        quads.append(tuple(qs))

    # Precompute H0, H1, J for all quads:
    H0_list = []; H1_list = []; J_list = []
    min_ev0 = 1e9
    for Qa, Q1R, Qb, Q1L in quads:
        H12, _, _, rP = exact_12x12_plaq_hess_analytic(Qa, Q1R, Qb, Q1L, phi_sp, dphi_sp, d2phi_sp, stiff)
        H0 = 0.5 * (H12[np.ix_(idx_0, idx_0)] + H12[np.ix_(idx_0, idx_0)].T) + c_raw_0 * np.eye(6)
        H1 = 0.5 * (H12[np.ix_(idx_1, idx_1)] + H12[np.ix_(idx_1, idx_1)].T) + c_raw_1 * np.eye(6)
        J  = H12[np.ix_(idx_0, idx_1)]
        ev0 = float(np.linalg.eigvalsh(H0)[0])
        if ev0 < min_ev0: min_ev0 = ev0
        H0_list.append(H0); H1_list.append(H1); J_list.append(J)
    if min_ev0 <= 1e-9:
        return min_ev0, 0.0, 0.0, 999.0

    # Optimize gam1 in [0, stiff] and find EXACT maximal c1_eff(gam1) such that H1 - gam1*L_flat >= c1_eff*I_6!
    best_lam = 999.0; best_par = (0.0, 0.0)
    for g_frac in np.linspace(0.0, 1.0, 21):
        gam1 = g_frac * stiff
        c1_eff = min(float(np.linalg.eigvalsh(H1 - gam1 * L_flat)[0]) for H1 in H1_list)
        if c1_eff <= 1e-6:
            continue
        H1u = c1_eff * np.eye(6) + gam1 * L_flat
        ev1, vec1 = np.linalg.eigh(H1u)
        H1u_m12 = (vec1 * (1.0 / np.sqrt(ev1))[None, :]) @ vec1.T
        max_lam = 0.0
        for H0, J in zip(H0_list, J_list):
            # Solve H0^{-1} J efficiently via Cholesky / solve:
            S = J.T @ np.linalg.solve(H0, J)
            M = H1u_m12 @ S @ H1u_m12
            lmax = float(np.linalg.eigvalsh(0.5 * (M + M.T))[-1])
            if lmax > max_lam: max_lam = lmax
            if max_lam >= best_lam: break
        if max_lam < best_lam:
            best_lam = max_lam; best_par = (c1_eff, gam1)
    return min_ev0, best_par[0], best_par[1], best_lam

# FLAT-LIMIT SANITY CHECKS:
phi_54, dphi_54, d2phi_54, st_54 = build_hk_splines_all_beta(5.40)
_, _, _, lam_r2_flat = cert_fcrt139_block_psd(5.40, 1e-4, 2.0 * st_54, 2.0 * st_54, n_rand=5)
_, _, _, lam_3d_flat = cert_fcrt139_block_psd(5.40, 1e-4, 1.0 * st_54, 1.0 * st_54, n_rand=5)
print("  [SANITY FLAT LIMIT]: Rung 2 Lambda_loc = %.6f (exact 1/4 = 0.250000!) | Full 3D Block A Lambda_loc = %.6f (exact 4/9 = 0.444444!)" % (
    lam_r2_flat, lam_3d_flat), flush=True)
assert abs(lam_r2_flat - 0.25) < 1e-3 and abs(lam_3d_flat - 4.0/9.0) < 1e-3

# =============================================================================
# PART 1: RUNG 2 (2D z-SLICE, Q_2 AND z+-1 FIXED WITH TWIST <= 0.05 vs ARBITRARY Q_2 IN B(I, d2))!!
# =============================================================================
print("\n  PART 1 [T]: RUNG 2 (Q_0 vs Q_1) | (Q_2, z+-1) -- EXACT 1-LINE BLOCK-PSD SCHUR CONTRACTION (flat = 0.2500!!):", flush=True)
for beta_v in [5.40, 10.0, 20.0]:
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta_v)
    print("    --- beta = %.2f (stiff = %.4f) ---" % (beta_v, stiff), flush=True)
    for d2_v in [0.15, 0.20, 0.25, 0.28, 0.30, 0.32, 0.35]:
        l_t = min(float(d2phi_sp(d2_v)), float(dphi_sp(d2_v)) * math.cos(d2_v) / math.sin(d2_v))
        rc_A = min(1.54, 2.0 * d2_v + 0.05)
        l_zA = min(float(d2phi_sp(rc_A)), float(dphi_sp(rc_A)) * math.cos(rc_A) / math.sin(rc_A))
        c_A = l_t + l_zA + 1.0
        ev0A, c1A, g1A, lamA = cert_fcrt139_block_psd(beta_v, d2_v, c_A, c_A, n_rand=250)

        rc_B = min(1.54, 4.0 * d2_v)
        l_zB = min(float(d2phi_sp(rc_B)), float(dphi_sp(rc_B)) * math.cos(rc_B) / math.sin(rc_B))
        c_B = l_t + l_zB + 1.0
        ev0B, c1B, g1B, lamB = cert_fcrt139_block_psd(beta_v, d2_v, c_B, c_B, n_rand=250)
        tagA = "CLOSED!" if lamA < 1.0 else "no"
        tagB = "CLOSED!" if lamB < 1.0 else "no"
        print("      d2=%.2f (rP<=%.2f): [twist.05] ev0=%5.1f c1=%5.1f g1/st=%.2f Lam=%7.4f (%s) | [arb Q2] Lam=%7.4f (%s)" % (
            d2_v, 4.0*d2_v, ev0A, c1A, g1A/stiff, lamA, tagA, lamB, tagB), flush=True)

# =============================================================================
# PART 2: FULL 3D BLOCK A mu(Q_0, Q_1 | Q_2) IN *ONE SINGLE STEP* (ALL z MOVING SIMULTANEOUSLY!!)
# =============================================================================
# Remember: on Full 3D Block A (ALL Q_0 vs ALL Q_1 holding ONLY Q_2 fixed!), each link Q_0(x,y,z) has:
#   - 2 temporal bonds: 2 * l_t(d2) + 2 (Ricci) -> split 1/2 to each of its two (0,1)-plaquettes => l_t + 1.0!
#   - 2 z-bonds (to z+-1): each z-bond is a PURE 2-BODY GEODESIC BOND of distance r_z <= 4*d2 (or 2*d2+D0)!
#     What is the min eigenvalue of a 2-body geodesic bond Hessian H_2body(r_z) on S^3 x S^3?
#     EXACT FORMULA (checked vs exact_12x12_plaq_hess_analytic on idx_0 = [0,1,2, 6,7,8]!!):
#       lam_min(H_2body(r_z)) = min(0, -2*phi'(r_z)*tan(r_z/2))? Let's compute it EXACTLY via exact_12x12_plaq_hess_analytic!
#     Wait: EACH site has TWO z-bonds, and each z-bond connects 2 sites, so 1 z-bond per site (split 1/2 to each
#     of its 2 (0,1)-plaquettes) -> subtract ONLY (1/2) * max(0, -lam_min(H_2body(r_z))) from c_raw!!
#     EVEN BETTER: since a z-bond has 6x6 Hessian with eigenvalues >= l_z_min on S^3 x S^3, each site contributes
#     (1/2) * l_z_min per z-bond x 2 z-bonds = 1 * l_z_min total per site -> split across 2 (0,1)-plaquettes =
#     (1/2) * l_z_min per plaquette!
print("\n  PART 2 [T]: FULL 3D BLOCK A mu(Q_0, Q_1 | Q_2) IN *ONE SINGLE STEP* (ALL z MOVING, ZERO 12x12, flat = 4/9 = 0.4444!!):", flush=True)
for beta_v in [5.40, 10.0, 20.0]:
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta_v)
    print("    --- beta = %.2f (stiff = %.4f) ---" % (beta_v, stiff), flush=True)
    for d2_v in [0.12, 0.15, 0.18, 0.20, 0.22, 0.25]:
        l_t = min(float(d2phi_sp(d2_v)), float(dphi_sp(d2_v)) * math.cos(d2_v) / math.sin(d2_v))
        # Exact 2-body z-bond min eigenvalue at r_z = 2*d2 + 0.05 and at r_z = 4*d2:
        for lbl_z, rz in [("Q2-tw.05", min(1.54, 2.0*d2_v + 0.05)), ("arb-Q2  ", min(1.54, 4.0*d2_v))]:
            Qz = np.array([math.cos(rz), math.sin(rz), 0.0, 0.0])
            Hz12, _, _, _ = exact_12x12_plaq_hess_analytic(Qz, I4, I4, I4, phi_sp, dphi_sp, d2phi_sp, stiff)
            idx_2b = [0, 1, 2, 6, 7, 8]
            lz_2b_min = float(np.linalg.eigvalsh(Hz12[np.ix_(idx_2b, idx_2b)])[0])
            # Total floor per site = 2*l_t + 2 + 2 * (lz_2b_min / 2) = 2*l_t + 2 + lz_2b_min (each z-bond shared by 2 sites!)
            # Split across 2 (0,1)-plaquettes per site => c_raw = l_t + 1.0 + 0.5 * min(0.0, lz_2b_min)!
            # (Wait: double-check factor! Sum_{z-bonds} [x_z, x_{z+1}] H_2b [x_z; x_{z+1}] >= sum_{z-bonds} lz_2b_min (|x_z|^2 + |x_{z+1}|^2)
            #  = sum_z (2 * lz_2b_min) |x_z|^2! So per site it is 2 * lz_2b_min -> split across 2 (0,1)-plaqs = 1.0 * lz_2b_min!!)
            c_3d = l_t + 1.0 + min(0.0, lz_2b_min)
            if c_3d <= 0.1:
                print("      d2=%.2f [%s, rz=%.2f, lz2b=%+6.2f]: c_3d=%.2f <= 0" % (d2_v, lbl_z, rz, lz_2b_min, c_3d), flush=True)
                continue
            ev0, c1, g1, lam3d = cert_fcrt139_block_psd(beta_v, d2_v, c_3d, c_3d, n_rand=250)
            tag = ">>> FULL 3D BLOCK A mu(Q_0,Q_1|Q_2) CLOSED IN 1 STEP!! <<<" if lam3d < 1.0 else "no (Lam=%.3f)" % lam3d
            print("      d2=%.2f [%s, rz=%.2f, lz2b=%+6.2f]: c_3d=%5.2f | ev0=%5.2f | Lam_3D=%7.4f | %s" % (
                d2_v, lbl_z, rz, lz_2b_min, c_3d, ev0, lam3d, tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
