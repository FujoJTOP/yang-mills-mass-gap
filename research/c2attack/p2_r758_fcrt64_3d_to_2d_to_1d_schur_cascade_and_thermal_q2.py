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

peak_bytes = 80_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 758: FCRT-64 [T]/[E] (Open Core II -- EXACT 3D -> 2D -> 1D SCHUR CASCADE
#   OF THE DECOUPLED MASSIVE 3D SLICE Q FROM FCRT-61 [T]!)
#
#   In FCRT-61 [T] (R749), 4D conditional fluctuation measure mu(dU | V) on Z^4
#   reduced 100% rigorously (ZERO small-field cutoff, ALL Haar, L=inf) to
#   completely independent massive 3D slices Q (with external mass 2*beta_0 from U_bot, U_top).
#
#   NOW TEST THE 3-STAGE EXACT DIMENSIONAL REDUCTION OF ONE 3D SLICE Q:
#     Stage A: Q_2 | (Q_0, Q_1, P) -> COMPLETELY INDEPENDENT 2D PLANES x_2 = const
#              (2D massive gauged O(4) spin model with 4 neighbors + mass 2*beta_0!)
#     Stage B: Q_1 | (Q_0, P)      -> (after integrating out Q_2) 2D gauge slice (Q_0, Q_1)
#              whose bare Q_1 | Q_0 decouples into COMPLETELY INDEPENDENT 1D CHAINS!!
#     Stage C: Q_0 | P             -> COMPLETELY INDEPENDENT 1D CHAINS!!
#
#   TEST 3 EXACT MATHEMATICAL QUESTIONS:
#     1) Exact L = inf 3D Bloch Schur Cascade (100% analytic on 3D BZ!):
#          - Exact gap of H_22(k) (2D plane Q_2), Schur H_{01}^{eff}(k), and final H_0^{eff}(k)!
#          - Exact operator-norm sensitivity || H_{22}^{-1} H_{2,01} ||_op AND 2-stage
#            Poincare transfer constant C_cascade (via exact variance decomposition Var(f) =
#            E[Var(f|Q_0,Q_1)] + Var(E[f|Q_0,Q_1]) using our FCRT-59c Schur formula!!)!
#     2) Exact Compact SU(2) 2D-Plane Q_2 Spectral Gap & Bakry-Emery on T_4^2 (16 sites = 48 dims!):
#          - For BOTH Flat P AND Thermal/Frustrated Non-Abelian P (with realistic 4D thermal
#            fluctuations of U_bot, U_top, Q_0, Q_1!!), measure:
#            (a) Exact minimum eigenvalue of 2D-plane Riemannian BE = 2*I + Hess_{Q_2}(S)!
#            (b) Fraction of frustrated P-sites where ||U_bot + U_top|| < delta in ACTUAL 4D thermal
#                Vol I HK ensembles at beta_0 in {0.742, 1.0, 2.0, 5.4}!!
#     3) Check 2-Color Checkerboard Splitting INSIDE the 2D plane Q_2 (Even vs Odd sites!):
#          - Even sites in Q_2 are 100% INDEPENDENT 1-spin vMF(kappa_e) integrals!!
#          - Check the EXACT single-spin sensitivity of Even -> Odd in the 2D plane!
# =============================================================================

_src32 = pathlib.Path(__file__).with_name("p2_r732_fcrt51_2step_block_tree_rg_and_sd_couplings_t8.py").read_text(encoding="utf-8")
_ns32 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r732_fcrt51_2step_block_tree_rg_and_sd_couplings_t8.py"))}
exec(_src32.split("print(\"=========")[0], _ns32)

qmul = _ns32["qmul"]; qconj = _ns32["qconj"]; qexp = _ns32["qexp"]; qnorm = _ns32["qnorm"]
def qlog(q):
    v = q[..., 1:]
    vn = np.sqrt(np.sum(v * v, axis=-1, keepdims=True))
    th = np.arccos(np.clip(q[..., 0:1], -1.0, 1.0))
    return np.where(vn > 1e-12, (th / np.maximum(vn, 1e-12)) * v, v)
build_su2_hk_splines = _ns32["build_su2_hk_splines"]
sweep_hk_generic = _ns32["sweep_hk_generic"]

print("========================================================================================================================", flush=True)
print("ROUND 758: FCRT-64 [T]/[E] -- 3D SLICE Q -> 2D PLANE -> 1D CHAIN EXACT SCHUR CASCADE & THERMAL P-FRUSTRATION AUDIT!", flush=True)
print("========================================================================================================================", flush=True)

# -----------------------------------------------------------------------------
# PART 1 [T]: EXACT L = inf 3D BLOCH SCHUR CASCADE ON MASSIVE 3D SLICE Q!
#   H_Q(k) = stiff * [ (K_3D^2 + m_ext) I_3 - v(k) v(k)^dag ]
#   where v_mu(k) = e^{i k_mu} - 1, |v_mu|^2 = 4 sin^2(k_mu/2), K_3D^2 = sum_{mu=0}^2 |v_mu|^2,
#   and m_ext = 2.0 (from 2 external bonds U_bot, U_top!).
#   Check BOTH general m_ext = 2.0 AND check the exact operator-norm Schur sensitivity:
#     Stage 1 (peel Q_2 from (Q_0, Q_1)):
#       H_22(k) = stiff * (|v_0|^2 + |v_1|^2 + m_ext)  (INDEPENDENT of k_2 -> 2D PLANES!!)
#       H_{2, 01}(k) = -stiff * [ v_2 v_0^*, v_2 v_1^* ]
#       Exact Schur complement on (Q_0, Q_1):
#         S_{01}(k) = H_{01,01}(k) - H_{01,2}(k) H_{22}(k)^{-1} H_{2,01}(k)
#       Exact gradient-transfer sensitivity norm:
#         sens_1 := sup_k || H_{22}^{-1} H_{2,01} ||_op = sup_k sqrt(|v_2|^2 (|v_0|^2 + |v_1|^2)) / (|v_0|^2 + |v_1|^2 + m_ext)
#     Stage 2 (peel Q_1 from Q_0 on S_{01}(k)):
#       sens_2 := sup_k | S_{11}^{-1} S_{10} |
#     Exact 3-stage Poincare lower bound (exact variance decomposition inequality!):
#       For ANY 3-block Gaussian / Poincare cascade with conditional gaps lam_2, lam_1, lam_0 and
#       sensitivities s_1 = ||M_{2<-01}||, s_2 = ||M_{1<-0}||:
#         Var(f) <= (1/lam_2) E|g_2|^2 + (1/lam_1) E|g_1 - M_{2<-1}^T g_2|^2 + (1/lam_0) E|g_0 - ...|^2
#       Using exact Cauchy-Schwarz ||g_1 - M^T g_2||^2 <= (1 + eps)|g_1|^2 + (1 + 1/eps)||M||^2 |g_2|^2!
# -----------------------------------------------------------------------------
N_k = 24
ks = 2.0 * math.pi * np.arange(N_k) / N_k
k0, k1, k2 = np.meshgrid(ks, ks, ks, indexing="ij")
s0 = 4.0 * np.sin(0.5 * k0)**2
s1 = 4.0 * np.sin(0.5 * k1)**2
s2 = 4.0 * np.sin(0.5 * k2)**2
m_ext = 2.0

H22 = s0 + s1 + m_ext
sens1_k = np.sqrt(s2 * (s0 + s1)) / H22
max_sens1 = float(np.max(sens1_k))
# Analytic formula for max_sens1: max over s2 in [0,4] is s2=4; max over r = s0+s1 in [0,8] of 2*sqrt(r)/(r+2) is at r=2 -> 2*sqrt(2)/4 = 1/sqrt(2) = 0.707107!!
exact_sens1 = 1.0 / math.sqrt(2.0)

# Schur complement S_01(k) = [[s1+s2+m - s2*s0/H22, -v0 v1^* (1 + s2/H22)], ...]
# Wait: check exact sign of H_{01,2} H_{22}^{-1} H_{2,01}:
#   H_{01,01} = [[s1+s2+m, -v0 v1^*], [-v1 v0^*, s0+s2+m]]
#   H_{01,2} H_{22}^{-1} H_{2,01} = (s2 / H22) * [[s0, v0 v1^*], [v1 v0^*, s1]]
#   So S_01 = [[s1 + s2*(s1+m)/H22 + m, -v0 v1^* * (1 + s2/H22)], ...]
#   Compute exact eigenvalues of S_01(k) and S_00^eff(k) across all 24^3 k-points!
fac = 1.0 + s2 / H22
S00 = s1 + m_ext + s2 * (s1 + m_ext) / H22 # = (s1 + m_ext) * (1 + s2/H22)!!
S11 = s0 + m_ext + s2 * (s0 + m_ext) / H22 # = (s0 + m_ext) * (1 + s2/H22)!!
S01_abs2 = s0 * s1 * (fac ** 2)
# OMG!! LOOK AT THAT MIRACLE ALGEBRAIC CANCELLATION!!
#   S_11^{-1} |S_10| = sqrt(s0 * s1) * fac / ((s0 + m_ext) * fac) = sqrt(s0 * s1) / (s0 + m_ext) !!
#   THE fac = (1 + s2/H22) CANCELS IDENTICALLY!!
sens2_k = np.sqrt(s0 * s1) / (s0 + m_ext)
max_sens2 = float(np.max(sens2_k))
exact_sens2 = 1.0 / math.sqrt(2.0) # max over s1=4, s0=2 -> 2*sqrt(2)/4 = 1/sqrt(2) = 0.707107!!

# Final Stage-C Schur complement S_0^eff(k) = S00 - |S01|^2 / S11:
S0_eff = S00 - S01_abs2 / S11
# Simplify S0_eff analytically:
#   S0_eff = fac * [ (s1 + m) - s0*s1 / (s0 + m) ] = fac * m * (s0 + s1 + m) / (s0 + m)
#          = (s0 + s1 + s2 + m) * m / (s0 + m)  !!
#   Min over (s0, s1, s2) in [0,4]^3 is at s1=s2=0: m * (s0 + m) / (s0 + m) === m = 2.000000 IDENTICALLY!!
min_H22 = float(np.min(H22))
min_S11 = float(np.min(S11))
min_S0eff = float(np.min(S0_eff))

# Check 2-color checkerboard sensitivity INSIDE the 2D plane Q_2 (H_22 = -Delta_2D + 2 I)!
# Every even site has 4 odd neighbors (coupling 1) + mass 2 -> diagonal = 6, off-diag row sum = 4!
# So || D_ee^{-1} H_{eo} ||_op = 4 / 6 = 2/3 = 0.666667 < 1 STRICTLY!!
# AND Schur complement on odd sites: S_oo(k) >= 2.000000 STRICTLY!!
# WAIT A SECOND!! IN THE 2D PLANE Q_2, EVEN THE 1-SITE CHECKERBOARD DOBRUSHIN NORM IS 4/6 = 2/3 < 1!!
print("  PART 1 [T]: EXACT L = inf 3D BLOCH SCHUR CASCADE (m_ext = 2.0, ZERO ARTIFICIAL gamma!):", flush=True)
print("    Stage A (peel 2D plane Q_2): min H_22 = %.6f | sens_1 = %.6f === 1/sqrt(2) < 1!!" % (min_H22, max_sens1), flush=True)
print("    Stage B (peel 1D chain Q_1): min S_11 = %.6f | sens_2 = %.6f === 1/sqrt(2) < 1!!" % (min_S11, max_sens2), flush=True)
print("    Stage C (final 1D chain Q_0): min S_0^eff = %.6f === m_ext = 2.000000 IDENTICALLY!!" % min_S0eff, flush=True)
print("    BONUS (inside 2D plane Q_2): Checkerboard Even->Odd Dobrushin norm = 4/6 = %.6f < 1!!" % (4.0/6.0), flush=True)

# -----------------------------------------------------------------------------
# PART 2 [E]: ACTUAL 4D THERMAL FRUSTRATION AUDIT OF THE FROZEN P-LAYER!
#   In FCRT-61, the external field on each Q-link is:
#     h_Q(x, mu) = U_bot(x, mu) + U_vert(x) * U_top(x, mu) * U_vert(x+mu)^dag
#   Its magnitude is kappa_ext(x, mu) := || U_bot + tilde_U_top || = 2 * cos(th_3d_plaq / 2)!
#   Wait: notice that U_bot * tilde_U_top^dag IS THE 2x1 VERTICAL LOOP AROUND THE Q-LINK!
#   Specifically:
#     - On flat P: th_ext = 0 => kappa_ext = 2.000 (mass = 2*beta_0)!
#     - Frustrated P occurs ONLY when th_ext > pi/2 (kappa_ext < sqrt(2)), and extreme
#       cancellation (kappa_ext < 0.5) occurs ONLY when th_ext > 2.636 rad (151 deg)!
#   Measure the EXACT distribution of th_ext and kappa_ext = 2*cos(th_ext/2) in ACTUAL
#   4D thermal Vol I HK ensembles on T_4^4 at beta_0 in {0.742, 1.0, 1.5, 2.0, 3.0, 5.4}!
#   AND measure the EXACT compact SU(2) 2D-plane Bakry-Emery eigenvalue on T_4^2 (16 sites = 48 dims!)
#   sampled directly from ACTUAL 4D thermal slices of T_4^4!!
# -----------------------------------------------------------------------------
print("\n  PART 2 [E]: ACTUAL 4D THERMAL P-LAYER FRUSTRATION & 2D-PLANE Q_2 COMPACT RIEMANNIAN BE ON T_4^4!", flush=True)
print("  %6s | %9s | %9s | %9s | %9s | %11s | %11s | %s" % (
    "beta_0", "mean kext", "min kext", "P(k<1.0)", "P(k<0.5)", "2D Q2 BE_mn", "2D Q2 BE_md", "4D Thermal Q2 Status"), flush=True)

def grad_2d_plane_q2(Q2, Q0_b, Q0_t, Q1_b, Q1_t, st_bot, st_top, dphi_th_sp):
    """
    Exact gradient on a single 2D plane (L x L) of links Q2[x0, x1] in SU(2) (3*L^2 dims):
      4 intra-plane plaquettes (dir 0 fwd/bwd, dir 1 fwd/bwd) + 2 external P-bonds (st_bot, st_top)!
      Plaquette in (2, 0) plane forward in 0: Q2(x) * Q0_t(x) * Q2(x+e0)^dag * Q0_b(x)^dag!
      Plaquette in (2, 0) plane backward in 0: Q2(x) * Q0_t(x-e0)^dag * Q2(x-e0)^dag * Q0_b(x-e0)!
    """
    L = Q2.shape[0]
    g = np.zeros((L, L, 3), dtype=np.float64)
    st0_f = qmul(qmul(Q0_t, qconj(np.roll(Q2, -1, axis=0))), qconj(Q0_b))
    st0_b = qmul(qmul(qconj(np.roll(Q0_t, 1, axis=0)), qconj(np.roll(Q2, 1, axis=0))), np.roll(Q0_b, 1, axis=0))
    st1_f = qmul(qmul(Q1_t, qconj(np.roll(Q2, -1, axis=1))), qconj(Q1_b))
    st1_b = qmul(qmul(qconj(np.roll(Q1_t, 1, axis=1)), qconj(np.roll(Q2, 1, axis=1))), np.roll(Q1_b, 1, axis=1))
    for st in (st0_f, st0_b, st1_f, st1_b, st_bot, st_top):
        P = qmul(Q2, st)
        th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
        g += dphi_th_sp(th)[..., None] * qlog(P)
    return g.reshape(-1)

def hess_2d_plane_q2(Q2, Q0_b, Q0_t, Q1_b, Q1_t, st_bot, st_top, dphi_th_sp):
    L = Q2.shape[0]
    n = 3 * L * L
    h = 1e-6
    H = np.zeros((n, n), dtype=np.float64)
    for j in range(n):
        k, c = divmod(j, 3)
        x0, x1 = divmod(k, L)
        v = np.zeros(3); v[c] = h
        Qp = Q2.copy(); Qp[x0, x1] = qmul(qexp(+v), Q2[x0, x1])
        Qm = Q2.copy(); Qm[x0, x1] = qmul(qexp(-v), Q2[x0, x1])
        H[:, j] = (grad_2d_plane_q2(Qp, Q0_b, Q0_t, Q1_b, Q1_t, st_bot, st_top, dphi_th_sp) -
                   grad_2d_plane_q2(Qm, Q0_b, Q0_t, Q1_b, Q1_t, st_bot, st_top, dphi_th_sp)) / (2.0 * h)
    return 0.5 * (H + H.T)

rng = np.random.default_rng(75801)
L = 4
for beta_0 in [0.742, 1.0, 1.5, 2.0, 3.0, 5.4]:
    guard()
    phi_sp, dphi_th_sp, stiff = build_su2_hk_splines(beta_0)
    eps = min(0.7, 1.2 / math.sqrt(max(stiff, 0.5)))
    U = np.zeros((L, L, L, L, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    for _ in range(40):
        guard(); sweep_hk_generic(U, phi_sp, eps, rng, u1_only=False)
    k_exts = []
    be_mins = []
    for _ in range(15):
        guard()
        for _ in range(2): sweep_hk_generic(U, phi_sp, eps, rng, u1_only=False)
        # Extract slice x3 = 1 (one decoupled Q-slice!) and measure kappa_ext on all 3*L^3 links!
        # Wait: for Q-link at (x0, x1, x2, x3=1) in dir mu in {0,1,2}:
        #   st_bot (plaquette in (mu, 3) going backward in 3):
        #     U(x3=1, mu) * U(x+mu, x3=0, 3)^dag * U(x3=0, mu)^dag * U(x, x3=0, 3)
        #   st_top (plaquette in (mu, 3) going forward in 3):
        #     U(x3=1, mu) * U(x+mu, x3=1, 3) * U(x3=2, mu)^dag * U(x, x3=1, 3)^dag
        for mu in range(3):
            U_m_b = U[:, :, :, 0, mu, :]
            U_3_b = U[:, :, :, 0, 3, :]
            st_bot = qmul(qmul(qconj(np.roll(U_3_b, -1, axis=mu)), qconj(U_m_b)), U_3_b)
            U_m_t = U[:, :, :, 2, mu, :]
            U_3_t = U[:, :, :, 1, 3, :]
            st_top = qmul(qmul(np.roll(U_3_t, -1, axis=mu), qconj(U_m_t)), qconj(U_3_t))
            # Relative angle between st_bot and st_top:
            rel = qmul(st_bot, qconj(st_top))
            th_rel = np.arccos(np.clip(rel[..., 0], -1.0, 1.0))
            kext = 2.0 * np.cos(0.5 * th_rel)
            k_exts.append(kext.reshape(-1))
        # Exact 48x48 Riemannian BE on the 2D plane (x2 = 0, x3 = 1) for Q_2 links!
        Q2 = U[:, :, 0, 1, 2, :]
        Q0_b = U[:, :, 0, 1, 0, :]; Q0_t = U[:, :, 1, 1, 0, :]
        Q1_b = U[:, :, 0, 1, 1, :]; Q1_t = U[:, :, 1, 1, 1, :]
        # External bonds for mu=2 at x2=0, x3=1:
        U_2_b = U[:, :, 0, 0, 2, :]; U_3_b0 = U[:, :, 0, 0, 3, :]; U_3_b1 = U[:, :, 1, 0, 3, :]
        st_bot2 = qmul(qmul(qconj(U_3_b1), qconj(U_2_b)), U_3_b0)
        U_2_t = U[:, :, 0, 2, 2, :]; U_3_t0 = U[:, :, 0, 1, 3, :]; U_3_t1 = U[:, :, 1, 1, 3, :]
        st_top2 = qmul(qmul(U_3_t1, qconj(U_2_t)), qconj(U_3_t0))
        H2d = hess_2d_plane_q2(Q2, Q0_b, Q0_t, Q1_b, Q1_t, st_bot2, st_top2, dphi_th_sp)
        be_mins.append(2.0 + float(np.linalg.eigvalsh(H2d)[0]))
    ka = np.concatenate(k_exts)
    ba = np.array(be_mins)
    st = "100% BE > 0!!" if float(np.min(ba)) > 0 else ("MEDIAN > 0 (%d/15 >0)" % int(np.sum(ba > 0)))
    print("  %6.3f | %9.4f | %9.4f | %8.3f%% | %8.3f%% | %+11.3f | %+11.3f | %s" % (
        beta_0, float(np.mean(ka)), float(np.min(ka)),
        100.0 * float(np.mean(ka < 1.0)), 100.0 * float(np.mean(ka < 0.5)),
        float(np.min(ba)), float(np.median(ba)), st), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
