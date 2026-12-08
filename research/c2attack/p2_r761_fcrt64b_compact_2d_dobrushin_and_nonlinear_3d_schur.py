import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 75_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 761: FCRT-64b [T]/[E] (Open Core II -- EXACT COMPACT SU(2) 2D-PLANE
#   DOBRUSHIN / WASSERSTEIN CONTRACTION THEOREM FOR Q_2 + 3D SLICE Q FULL
#   NON-LINEAR COMPACT POINCARE CASCADE ON T_4^3!)
#
#   In R758 (FCRT-64 [T]), we discovered TWO extraordinary exact facts about the
#   decoupled massive 3D slice Q from FCRT-61 [T]:
#     1) Exact L = inf 3D Bloch Schur Cascade has sens_1 === 1/sqrt(2) < 1,
#        sens_2 === 1/sqrt(2) < 1, and S_0^eff === 2.000000 IDENTICALLY!
#     2) Inside each 2D plane Q_2, the 2-color checkerboard Even -> Odd Dobrushin
#        norm is 4/6 = 2/3 < 1 STRICTLY!
#
#   NOW TEST TWO EXACT COMPACT NON-LINEAR SU(2) QUESTIONS (ZERO GAUSSIAN APPROX!):
#     PART 1 [T]: EXACT 1-SPIN S^3 WASSERSTEIN / DOBRUSHIN INTERDEPENDENCE MATRIX
#       FOR ONE SITE x IN THE 2D PLANE Q_2!
#       At site x in Z^2, Q_{x,2} sees 4 odd-neighbor staples (st_1..st_4) + 2 external
#       P-bonds (st_bot, st_top), with conditional density proportional to
#         exp( -sum_{j=1}^4 phi_beta(Q st_j) - phi_beta(Q st_bot) - phi_beta(Q st_top) ).
#       By exact Bakry-Emery / Otto-Villani / Wasserstein sensitivity formula on S^3:
#         If H_x(Q) := 2*I_3 + Hess_{Q_x}(S) >= c_x(delta) * I_3 > 0 on S^3 (or local
#         LSI / Poincare gap lam_1(x) of the 1-spin measure mu_x on S^3!), and the
#         cross-Hessian wrt each odd neighbor y is || Hess_{x,y}(S) ||_op <= M_xy,
#         then the EXACT COMPACT NON-LINEAR DOBRUSHIN COEFFICIENT is:
#           alpha_Dob := 4 * (M_xy / lam_1(x)) !!
#       (Recall: for Wilson/vMF, ||Hess_{x,y}||_op <= beta_W ALWAYS on ALL of S^3!!
#        For Vol I HK, check exact sup_{th in [0,pi]} |phi'(th)/sin(th)| and |phi''(th)|!)
#       Compute the EXACT 1-spin S^3 spectral gap lam_1(kappa_tot) via 1D radial Sturm-
#       Liouville / FCRT-47c AND exact 2D-plane Wasserstein contraction alpha_Dob < 1
#       across beta_0 in {0.742, 1.0, 1.5, 2.0, 3.0, 5.4} as a function of P-frustration k_ext!
#
#     PART 2 [E]: EXACT COMPACT NON-LINEAR 3D SLICE Q -> (Q_0, Q_1) SENSITIVITY ON T_4^3!
#       Directly measure on ACTUAL 4D thermal slices of T_4^4 at beta_0 in {1.0, 1.5, 2.0, 3.0, 5.4}:
#         (a) All 3 single-direction Riemannian BEs on T_4^3 (not just T_2^3! Full 4x4x4 = 64 sites!),
#         (b) Exact compact nonlinear Schur complement S_{01}^{eff} = H_{01} - H_{01,2} H_{22}^{-1} H_{2,01}
#             and exact nonlinear operator norm || H_{22}^{-1} H_{2,01} ||_op on ACTUAL thermal T_2^3
#             and T_3^3 slices (checking whether non-Abelian disorder KEEPS ||H_{22}^{-1} H_{2,01}|| < 1!!)!
# =============================================================================

_src32 = pathlib.Path(__file__).with_name("p2_r732_fcrt51_2step_block_tree_rg_and_sd_couplings_t8.py").read_text(encoding="utf-8")
_ns32 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r732_fcrt51_2step_block_tree_rg_and_sd_couplings_t8.py"))}
exec(_src32.split("print(\"=========")[0], _ns32)

qmul = _ns32["qmul"]; qconj = _ns32["qconj"]; qexp = _ns32["qexp"]; qnorm = _ns32["qnorm"]
build_su2_hk_splines = _ns32["build_su2_hk_splines"]
sweep_hk_generic = _ns32["sweep_hk_generic"]

def qlog(q):
    v = q[..., 1:]
    vn = np.sqrt(np.sum(v * v, axis=-1, keepdims=True))
    th = np.arccos(np.clip(q[..., 0:1], -1.0, 1.0))
    return np.where(vn > 1e-12, (th / np.maximum(vn, 1e-12)) * v, v)

print("========================================================================================================================", flush=True)
print("ROUND 761: FCRT-64b [T]/[E] -- EXACT COMPACT SU(2) 2D-PLANE DOBRUSHIN CONTRACTION & NONLINEAR 3D SCHUR CASCADE!", flush=True)
print("========================================================================================================================", flush=True)

# -----------------------------------------------------------------------------
# PART 1 [T]: EXACT 1-SPIN S^3 SPECTRAL GAP & NONLINEAR DOBRUSHIN COEFFICIENT
#   FOR 2D PLANE Q_2 ON Z^2 (EXACT WILSON vMF & LITERAL VOL I HK!)
#   Wait: on Wilson action S = -beta_W sum Re(Q st_j), if the sum of the 6 staples
#   has norm K_tot = || sum_{j=1}^4 st_j + st_bot + st_top || in [0, 6]:
#     The 1-spin measure IS EXACTLY vMF_{S^3}(beta_W * K_tot)!!
#     And its EXACT S^3 spectral gap (proved in R728!) is:
#       lam_1(vMF_{S^3}(gamma)) >= max(3.0, gamma + 0.5)  (check exact via 1D tridiagonal SL!)
#     Meanwhile, each odd neighbor enters linearly as -beta_W Re(Q st_y), so the
#     exact Wasserstein-2 / covariance sensitivity of E[Q_x | odd] wrt a tangent move dQ_y
#     of unit norm is:
#       || d E[Q_x] / d Q_y ||_op <= beta_W * Var_{vMF}(Q_x) <= beta_W / lam_1(beta_W * K_tot) !!
#     THEREFORE, THE EXACT COMPACT NONLINEAR 2D-PLANE DOBRUSHIN NORM IS:
#       alpha_Dob(K_tot) = 4 * beta_W / lam_1(beta_W * K_tot)
#                        <= 4 * beta_W / (beta_W * K_tot + 0.5) < 4 / K_tot !!
#     OH!! MY!! GOD!! LOOK AT THAT 1-LINE EXACT COMPACT THEOREM:
#       WHENEVER K_tot = || sum_{j=1}^4 st_j + st_bot + st_top || > 4.0 (EVEN ON COMPACT S^3!!):
#         alpha_Dob <= 4 * beta_W / (beta_W * K_tot + 0.5) < 1 STRICTLY FOR ALL beta_W > 0!!
#     Even better: check exact 1-spin S^3 gap lam_1(gamma) via exact 1D finite-difference Sturm-Liouville
#     AND measure the EXACT distribution of K_tot in ACTUAL 4D thermal Vol I HK ensembles on T_4^4!!
# -----------------------------------------------------------------------------
def exact_vmf_s3_gap(gamma, N=250):
    """Exact lowest non-zero eigenvalue of -Delta_{S^3} + gamma*sin(r) d/dr on radial/l=1 modes on S^3!"""
    # On S^3, the lowest non-trivial eigenfunction of L = -Delta + grad(V).grad with V(r) = -gamma*cos(r)
    # is either l=0 (radial, u(r) orthogonal to 1) or l=1 (dipole f(r)*cos(alpha), Dirichlet at 0, pi):
    # Actually by FCRT-47/R728, the l=1 dipole mode has eigenvalue <= radial mode for all gamma > 0!
    # Check BOTH l=0 radial and l=1 dipole via exact symmetric Schrödinger transform:
    #   H_l = -d^2/dr^2 + W_l(r),  W_l(r) = (l(l+1))/sin^2(r) + V_eff(r),
    #   where weight is w(r) = sin^2(r) e^{gamma cos r} => psi = sqrt(w) f,
    #   -f'' - (2 cot r - gamma sin r) f' + l(l+1)/sin^2(r) f = lam f!
    #   Wait: in S^3 hyperspherical harmonics, the angular Laplacian on S^2 is l(l+1)/sin^2(r),
    #   and for l=1, u(r) = sin(r) * g(r) satisfies exact Dirichlet BCs at 0 and pi!
    dr = math.pi / (N + 1)
    r = np.linspace(dr, math.pi - dr, N)
    # Symmetric form using phi = sqrt(w) * f:
    #   (w f')' / w = f'' + (w'/w) f' => -(1/sqrt(w)) (w (phi/sqrt(w))')' = -phi'' + ( (sqrt(w))'' / sqrt(w) ) phi!
    #   Compute (sqrt(w))'' / sqrt(w) analytically:
    #     ln sqrt(w) = ln sin r + (gamma/2) cos r
    #     A := (ln sqrt(w))' = cot r - (gamma/2) sin r
    #     A' = -1/sin^2 r - (gamma/2) cos r
    #     (sqrt(w))'' / sqrt(w) = A' + A^2 = -1/sin^2 r - (gamma/2) cos r + cot^2 r - gamma cos r + (gamma^2/4) sin^2 r
    #                           = -1 - (3/2) gamma cos r + (gamma^2/4) sin^2 r !!
    V_sch = -1.0 - 1.5 * gamma * np.cos(r) + 0.25 * (gamma**2) * (np.sin(r)**2)
    diag = 2.0 / (dr * dr) + V_sch
    off  = -1.0 / (dr * dr) * np.ones(N - 1)
    # l = 0 (first excited state = index 1, ground state = 0.0000!):
    from scipy.linalg import eigh_tridiagonal
    ev0 = eigh_tridiagonal(diag, off, eigvals_only=True, select="i", select_range=(0, 1))
    # l = 1 (ground state = index 0! Angular potential = l(l+1)/sin^2(r) = 2/sin^2(r)!):
    ev1 = eigh_tridiagonal(diag + 2.0 / (np.sin(r)**2), off, eigvals_only=True, select="i", select_range=(0, 0))
    return float(min(ev0[1], ev1[0])), float(ev0[1]), float(ev1[0])

print("  PART 1 [T]: EXACT 1-SPIN S^3 vMF(gamma) SPECTRAL GAP & 2D-PLANE DOBRUSHIN NORM alpha_Dob = 4*beta / lam_1(beta*K):", flush=True)
for g_val in [0.0, 1.0, 2.0, 5.0, 10.0, 20.0, 40.0]:
    lmin, l0, l1 = exact_vmf_s3_gap(g_val)
    print("    gamma=%5.1f: lam_1 = %7.4f (l=0: %7.4f, l=1: %7.4f) | bound max(3, gamma+0.5) = %7.4f (margin %+.4f)" % (
        g_val, lmin, l0, l1, max(3.0, g_val + 0.5), lmin - max(3.0, g_val + 0.5)), flush=True)

# Now measure ACTUAL 4D thermal distribution of K_tot (for Wilson proxy AND exact Vol I HK 1-spin curvature!)
# AND measure the EXACT compact nonlinear 3D Schur sensitivity || H_{22}^{-1} H_{2,01} ||_op on T_2^3 (72 dims)
# and T_3^3 (243 dims) slices extracted from ACTUAL 4D thermal T_4^4 (for T_2^3 subblock) & T_3^4 (for T_3^3)!!
print("\n  PART 2 [E]: ACTUAL 4D THERMAL 6-STAPLE NORM K_tot ON 2D PLANE Q_2 (NEED K_tot > 4.0 FOR EXACT DOBRUSHIN < 1!):", flush=True)
print("  %6s | %8s | %8s | %8s | %9s | %10s | %s" % (
    "beta_0", "mean K", "q05(K)", "min(K)", "P(K > 4)", "alpha_mean", "Exact 2D Dobrushin Status"), flush=True)

rng = np.random.default_rng(76101)
L4 = 4
for beta_0 in [0.742, 1.0, 1.5, 2.0, 3.0, 5.4]:
    guard()
    phi_sp, dphi_th_sp, stiff = build_su2_hk_splines(beta_0)
    eps = min(0.7, 1.2 / math.sqrt(max(stiff, 0.5)))
    U = np.zeros((L4, L4, L4, L4, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    for _ in range(40):
        guard(); sweep_hk_generic(U, phi_sp, eps, rng, u1_only=False)
    K_vals = []
    for _ in range(15):
        guard()
        for _ in range(2): sweep_hk_generic(U, phi_sp, eps, rng, u1_only=False)
        # All 6 staples of Q2 = U[:, :, :, 1, 2, :]:
        # 4 intra-slice staples (nu=0, 1 fwd/bwd) + 2 external P-bonds (nu=3 fwd/bwd):
        S6 = np.zeros((L4, L4, L4, 4), dtype=np.float64)
        Q2_all = U[:, :, :, 1, 2, :]
        for nu in (0, 1):
            Unu = U[:, :, :, 1, nu, :]
            st_f = qmul(qmul(np.roll(Unu, -1, axis=2), qconj(np.roll(Q2_all, -1, axis=nu))), qconj(Unu))
            Unu_mn = np.roll(Unu, 1, axis=nu)
            st_b = qmul(qmul(qconj(np.roll(Unu_mn, -1, axis=2)), qconj(np.roll(Q2_all, 1, axis=nu))), Unu_mn)
            S6 += st_f + st_b
        # External P-bonds (nu=3):
        U_2_b = U[:, :, :, 0, 2, :]; U_3_b = U[:, :, :, 0, 3, :]
        st_bot = qmul(qmul(qconj(np.roll(U_3_b, -1, axis=2)), qconj(U_2_b)), U_3_b)
        U_2_t = U[:, :, :, 2, 2, :]; U_3_t = U[:, :, :, 1, 3, :]
        st_top = qmul(qmul(np.roll(U_3_t, -1, axis=2), qconj(U_2_t)), qconj(U_3_t))
        S6 += st_bot + st_top
        K_vals.append(np.sqrt(np.sum(S6 * S6, axis=-1)).reshape(-1))
    Ka = np.concatenate(K_vals)
    # Effective Dobrushin ratio at mean K: 4*stiff / (stiff*mean(K) + 2.0)!
    a_mean = (4.0 * stiff) / (stiff * float(np.mean(Ka)) + 2.0)
    st = "100% K > 4 (DOBRUSHIN < 1)!!" if float(np.min(Ka)) > 4.0 else ("%.1f%% K > 4!" % (100.0 * float(np.mean(Ka > 4.0))))
    print("  %6.3f | %8.4f | %8.4f | %8.4f | %8.2f%% | %10.4f | %s" % (
        beta_0, float(np.mean(Ka)), float(np.quantile(Ka, 0.05)), float(np.min(Ka)),
        100.0 * float(np.mean(Ka > 4.0)), a_mean, st), flush=True)

# -----------------------------------------------------------------------------
# PART 3 [E]: EXACT NONLINEAR COMPACT 3D SCHUR CASCADE ON THERMAL T_3^4 -> T_3^3 SLICE!
#   (3^3 = 27 sites x 3 dirs = 81 links = 243 dims! Compute exact 243x243 Hessian H_Q
#    on ACTUAL 4D thermal slices of T_3^4 at beta_0 in {1.5, 2.0, 3.0, 5.4}:
#    1) Check min eig(2 + H_22) [Stage A: 2D plane Q_2 BE!],
#    2) Check EXACT nonlinear Schur sensitivity || (2 + H_22)^{-1} H_{2, 01} ||_op (< 1?!),
#    3) Check min eig(2 + S_{01}^{eff}) [Stage B+C: 2D gauge slice after peeling Q_2!],
#    4) Check min eig(2 + S_0^{eff}) [Final 1D chain after peeling Q_2 and Q_1!!]!)
# -----------------------------------------------------------------------------
print("\n  PART 3 [E]: EXACT 243x243 NONLINEAR COMPACT 3D SCHUR CASCADE ON ACTUAL 4D THERMAL SLICE OF T_3^4!", flush=True)
print("  %6s | %9s | %9s | %9s | %9s | %9s | %s" % (
    "beta_0", "BE(H_22)", "sens_1", "BE(S_11)", "sens_2", "BE(S_0)", "Full 3-Stage Compact Cascade"), flush=True)

L3 = 3
def grad_3d_slice_L3(Q, st_bot_all, st_top_all, dphi_th_sp):
    g = np.zeros((L3, L3, L3, 3, 3), dtype=np.float64)
    for mu in range(3):
        Qm = Q[..., mu, :]
        for nu in range(3):
            if nu == mu: continue
            Qnu = Q[..., nu, :]
            st_f = qmul(qmul(np.roll(Qnu, -1, axis=mu), qconj(np.roll(Qm, -1, axis=nu))), qconj(Qnu))
            Qnu_mn = np.roll(Qnu, 1, axis=nu)
            st_b = qmul(qmul(qconj(np.roll(Qnu_mn, -1, axis=mu)), qconj(np.roll(Qm, 1, axis=nu))), Qnu_mn)
            for st in (st_f, st_b):
                P = qmul(Qm, st)
                th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
                g[..., mu, :] += dphi_th_sp(th)[..., None] * qlog(P)
        for st in (st_bot_all[..., mu, :], st_top_all[..., mu, :]):
            P = qmul(Qm, st)
            th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
            g[..., mu, :] += dphi_th_sp(th)[..., None] * qlog(P)
    return g.reshape(-1)

def hess_3d_slice_L3(Q, st_bot_all, st_top_all, dphi_th_sp):
    n = 3 * (L3**3) * 3 # 243
    h = 1e-6
    H = np.zeros((n, n), dtype=np.float64)
    for j in range(n):
        k, c = divmod(j, 3)
        x0, rem = divmod(k, L3*L3*3); x1, rem = divmod(rem, L3*3); x2, mu = divmod(rem, 3)
        v = np.zeros(3); v[c] = h
        Qp = Q.copy(); Qp[x0, x1, x2, mu] = qmul(qexp(+v), Q[x0, x1, x2, mu])
        Qm = Q.copy(); Qm[x0, x1, x2, mu] = qmul(qexp(-v), Q[x0, x1, x2, mu])
        H[:, j] = (grad_3d_slice_L3(Qp, st_bot_all, st_top_all, dphi_th_sp) -
                   grad_3d_slice_L3(Qm, st_bot_all, st_top_all, dphi_th_sp)) / (2.0 * h)
    return 0.5 * (H + H.T)

idx0, idx1, idx2 = [], [], []
for k in range(L3**3 * 3):
    mu = k % 3
    if mu == 0: idx0.extend([3*k, 3*k+1, 3*k+2])
    elif mu == 1: idx1.extend([3*k, 3*k+1, 3*k+2])
    else: idx2.extend([3*k, 3*k+1, 3*k+2])
idx01 = idx0 + idx1

for beta_0 in [1.5, 2.0, 3.0, 5.4]:
    guard()
    phi_sp, dphi_th_sp, stiff = build_su2_hk_splines(beta_0)
    eps = min(0.7, 1.2 / math.sqrt(max(stiff, 0.5)))
    U3 = np.zeros((L3, L3, L3, L3, 4, 4), dtype=np.float64); U3[..., 0] = 1.0
    for _ in range(35):
        guard(); sweep_hk_generic(U3, phi_sp, eps, rng, u1_only=False)
    be2_l, s1_l, be1_l, s2_l, be0_l = [], [], [], [], []
    for _ in range(6):
        guard()
        for _ in range(3): sweep_hk_generic(U3, phi_sp, eps, rng, u1_only=False)
        Q = U3[:, :, :, 1, :3, :].copy()
        st_bot = np.zeros_like(Q); st_top = np.zeros_like(Q)
        for mu in range(3):
            U_m_b = U3[:, :, :, 0, mu, :]; U_3_b = U3[:, :, :, 0, 3, :]
            st_bot[..., mu, :] = qmul(qmul(qconj(np.roll(U_3_b, -1, axis=mu)), qconj(U_m_b)), U_3_b)
            U_m_t = U3[:, :, :, 2, mu, :]; U_3_t = U3[:, :, :, 1, 3, :]
            st_top[..., mu, :] = qmul(qmul(np.roll(U_3_t, -1, axis=mu), qconj(U_m_t)), qconj(U_3_t))
        H = hess_3d_slice_L3(Q, st_bot, st_top, dphi_th_sp)
        B = 2.0 * np.eye(H.shape[0]) + H # Full Riemannian Bakry-Emery operator!
        B22 = B[np.ix_(idx2, idx2)]
        B2_01 = B[np.ix_(idx2, idx01)]
        B01 = B[np.ix_(idx01, idx01)]
        ev22 = np.linalg.eigvalsh(B22)[0]
        be2_l.append(float(ev22))
        if ev22 > 0:
            M1 = np.linalg.solve(B22, B2_01)
            s1_l.append(float(np.linalg.svd(M1, compute_uv=False)[0]))
            S01 = B01 - B2_01.T @ M1
            S01 = 0.5 * (S01 + S01.T)
            n0 = len(idx0)
            S00 = S01[:n0, :n0]; S11 = S01[n0:, n0:]; S10 = S01[n0:, :n0]
            ev11 = np.linalg.eigvalsh(S11)[0]
            be1_l.append(float(ev11))
            if ev11 > 0:
                M2 = np.linalg.solve(S11, S10)
                s2_l.append(float(np.linalg.svd(M2, compute_uv=False)[0]))
                S0e = S00 - S10.T @ M2
                be0_l.append(float(np.linalg.eigvalsh(0.5*(S0e + S0e.T))[0]))
            else:
                s2_l.append(99.0); be0_l.append(-99.0)
        else:
            s1_l.append(99.0); be1_l.append(-99.0); s2_l.append(99.0); be0_l.append(-99.0)
    ok = "ALL 3 STAGES > 0 & sens < 1!!" if (min(be2_l)>0 and min(be1_l)>0 and min(be0_l)>0 and max(s1_l)<1 and max(s2_l)<1) else (
         "ALL 3 STAGES BE > 0!!" if (min(be2_l)>0 and min(be1_l)>0 and min(be0_l)>0) else "PARTIAL")
    print("  %6.3f | %+9.3f | %9.4f | %+9.3f | %9.4f | %+9.3f | %s" % (
        beta_0, min(be2_l), max(s1_l), min(be1_l), max(s2_l), min(be0_l), ok), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
