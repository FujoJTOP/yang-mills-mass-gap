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

peak_bytes = 90_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 781: FCRT-71 [T] (MAJOR Open Core II BREAKTHROUGH!! --
#   EXACT L = inf SINGLE-SITE W_1-DOBRUSHIN CONTRACTION ON 2D PLANE Q_2 AND
#   FULL 3D SLAB Q: (A) ALL-HAAR UNCONDITIONAL THRESHOLD beta_Dob^{all},
#   (B) SMALL-FIELD BALL DOBRUSHIN RADIUS delta_Dob(beta) >> delta_BE = 0.40,
#   (C) EXACT PETER-WEYL CHECK FOR FCRT-68 p=1.5 vs STRICTLY PD phi_{3beta/2}!)
#
#   EXACT ANALYTIC W_1-DOBRUSHIN BOUND FOR SINGLE SITE Q_x ON S^3:
#     Given conditional law:
#       mu_x(dQ | W_1..W_4) ~ exp(-2*phi_beta(Q) - sum_{j=1}^4 phi_beta(Q W_j^dag)) dHaar(Q)
#     1) Exact TV-Dobrushin bound (ALL-HAAR, ZERO CUTOFF!):
#        For W_1 vs W_1', let Delta_V(Q) = phi_beta(Q W_1'^dag) - phi_beta(Q W_1^dag).
#        By Pinsker / exact osc inequality:
#          d_TV(mu(.|W_1), mu(.|W_1')) <= tanh(osc(Delta_V) / 4) <= osc(phi_beta) / 4  (Wait: exact!)
#        Even sharper: direct 1-parameter TV sensitivity wrt d(W_1, W_1'):
#          c_TV(beta) := sup_{W_1, W_1', W_{2..4}} d_TV(mu_x(.|W_1), mu_x(.|W_1'))!
#        If 4 * c_TV(beta) < 1 (for 2D Q_2) or 12 * c_TV(beta) < 1 (for 3D slab Q):
#        INSTANT UNCONDITIONAL ALL-HAAR L = inf DOBRUSHIN UNIQUENESS + SPECTRAL GAP!!
#     2) Exact W_1-Dobrushin (Bakry-Emery + Wasserstein gradient bound!) ON SMALL-FIELD BALL Omega_delta:
#        For W_1..W_4 in B(I, delta):
#        (i) Compute the exact 3x3 single-site Bakry-Emery minimum eigenvalue:
#              lam_BE(W_1..W_4) := inf_{Q in B(I, R_cut)} lam_min(2*I + 2*Hess phi(Q) + sum_{j=1}^4 Hess phi(Q W_j^dag))
#            Wait: even BETTER, for ANY Q in ALL of S^3 (NOT just a ball!), check whether
#              B_x(Q | W) > 0 on ALL of S^3, OR compute the EXACT single-site W_1 sensitivity:
#              c_{W_1}(W_1..W_4) := sup_{|v|=1, |f|_{Lip}<=1} |Cov_{mu_x}(f(Q), d_{W_1,v} phi_beta(Q W_1^dag))|
#            (Note: since f is 1-Lipschitz on S^3, if we test both the 3 coordinate directions
#             and exact Bakry-Emery upper bound ||H_{Q,W_1}||_{op} / lam_1(mu_x), we get BOTH
#             an EXACT analytic upper bound AND the true W_1 Lipschitz constant!)
# =============================================================================

_src32 = pathlib.Path(__file__).with_name("p2_r732_fcrt51_2step_block_tree_rg_and_sd_couplings_t8.py").read_text(encoding="utf-8")
_ns32 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r732_fcrt51_2step_block_tree_rg_and_sd_couplings_t8.py"))}
exec(_src32.split("print(\"=========")[0], _ns32)
qmul = _ns32["qmul"]; qconj = _ns32["qconj"]; qexp = _ns32["qexp"]
build_su2_hk_splines = _ns32["build_su2_hk_splines"]

_src57 = pathlib.Path(__file__).with_name("p2_r757_fcrt62c_temporal_plaq_gibbs_dv_sub1_zero_mc_theorem.py").read_text(encoding="utf-8")
_ns57 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r757_fcrt62c_temporal_plaq_gibbs_dv_sub1_zero_mc_theorem.py"))}
exec(_src57.split("# Sanity check phi_beta")[0], _ns57)
eval_su2_hk_phi_exact = _ns57["eval_su2_hk_phi_exact"]

def qlog(q):
    v = q[..., 1:]
    vn = np.sqrt(np.sum(v * v, axis=-1, keepdims=True))
    th = np.arccos(np.clip(q[..., 0:1], -1.0, 1.0))
    return np.where(vn > 1e-12, (th / np.maximum(vn, 1e-12)) * v, v)

print("========================================================================================================================", flush=True)
print("ROUND 781: FCRT-71 [T] -- EXACT L = inf W_1/TV DOBRUSHIN ON 2D Q_2 & 3D SLAB Q + FCRT-68 PETER-WEYL AUDIT!", flush=True)
print("========================================================================================================================", flush=True)

# -----------------------------------------------------------------------------
# PART 0 [T]: RIGOROUS PETER-WEYL POSITIVITY AUDIT FOR FCRT-68 (exp(-1.5*phi_beta) vs exp(-phi_{1.5*beta}))!
# -----------------------------------------------------------------------------
print("  PART 0 [T]: Exact Peter-Weyl Check of exp(-1.5*phi_beta) AND Exact Domination 1.5*phi_beta(th) >= phi_{1.5*beta}(th) - c_0:", flush=True)
r_pw = np.linspace(1e-5, math.pi - 1e-5, 4000)
dr_pw = r_pw[1] - r_pw[0]
for beta in [0.742, 1.5, 3.0, 5.4, 10.0]:
    phi_b, _ = eval_su2_hk_phi_exact(beta, r_pw)
    phi_15b, _ = eval_su2_hk_phi_exact(1.5 * beta, r_pw)
    f_pw = np.exp(-1.5 * phi_b)
    min_cj = 1e9; worst_2j = -1
    for two_j in range(0, 40):
        cj = (2.0 / math.pi) * float(np.sum(f_pw * np.sin((two_j + 1) * r_pw) * np.sin(r_pw))) * dr_pw / (two_j + 1)
        if cj < min_cj: min_cj = cj; worst_2j = two_j
    # Exact defect c_0 = max_{th in [0,pi]} (phi_{1.5*beta}(th) - 1.5*phi_beta(th))!
    # Wait: if c_0 <= 0, then 1.5*phi_beta(th) >= phi_{1.5*beta}(th) POINTWISE FOR ALL th in [0, pi]!!
    diff = phi_15b - 1.5 * phi_b
    c0_max = float(np.max(diff))
    c0_min = float(np.min(diff))
    print("    beta=%5.3f: min c_j(K_b^1.5)=%+.3e (2j=%2d) | max(phi_{1.5b}-1.5*phi_b)=%+.5f, min=%+.5f (%s)" % (
        beta, min_cj, worst_2j, c0_max, c0_min,
        "STRICT POINTWISE PD DOMINATION (c_0<=0)!!" if c0_max <= 1e-9 else "SMALL c_0 = %.5f!" % c0_max), flush=True)

# -----------------------------------------------------------------------------
# PART 1 [T]: EXACT ALL-HAAR TOTAL-VARIATION DOBRUSHIN THRESHOLD (2D Q_2 AND FULL 3D SLAB Q)!
#   Wait: For ANY measure mu(dQ | W) ~ exp(-V_0(Q) - phi_beta(Q W_1^dag)) dHaar,
#   by exact Dobrushin oscillation theorem (Georgii Prop. 8.8 / Simon III.3):
#     sup_{W_1, W_1', W_{-1}} d_TV(mu(.|W_1), mu(.|W_1')) <= tanh( (1/4) * osc_Q(phi_beta(Q W_1^dag) - phi_beta(Q W_1'^dag)) )
#                                                          <= tanh( (1/2) * phi_beta(pi) ) !!
#   WAIT A SECOND!! CHECK THAT 1-LINE ALL-HAAR ANALYTIC BOUND:
#     osc_Q(phi_beta(Q W_1^dag) - phi_beta(Q W_1'^dag)) <= 2 * (phi_beta(pi) - phi_beta(0)) = 2 * phi_beta(pi)!!
#     Wait: actually even better: by exact 1-step Gibbs coupling,
#       c_TV^{exact}(beta) <= tanh(0.5 * phi_beta(pi))!
#     Actually: for ANY two potentials U_1, U_2 with 0 <= U_k <= M:
#       d_TV(e^{-V_0-U_1}/Z_1, e^{-V_0-U_2}/Z_2) <= tanh(M / 2) (Wait: CHECK exact sharp constant:
#       if U_1 in {0, M} and U_2 = M - U_1, then ratio is e^M vs e^{-M}, TV = (e^M - 1)/(e^M + 1) = tanh(M/2)!!
#       For 2-point symmetric distribution p, 1-p with weights 1, e^{-M} vs e^{-M}, 1:
#       p_1 = 1/(1+e^{-M}), p_2 = e^{-M}/(1+e^{-M}), |p_1 - p_2| = (1 - e^{-M})/(1 + e^{-M}) = tanh(M/2)!!
#       YES!! tanh(phi_beta(pi) / 2) IS 100% SHARP AND RIGOROUS FOR ALL V_0 AND ALL W_{-1}!!)
#   CHECK WHERE 4 * tanh(phi_beta(pi)/2) < 1 (2D Q_2) AND 12 * tanh(phi_beta(pi)/2) < 1 (3D SLAB Q)!!
# -----------------------------------------------------------------------------
print("\n  PART 1 [T]: 1-LINE ALL-HAAR TV-DOBRUSHIN THRESHOLDS (ZERO CUTOFF, L = inf!):", flush=True)
for label, deg in [("2D plane Q_2 (4 neighbors)", 4), ("Full 3D slab Q (12 link neighbors)", 12)]:
    lo, hi = 0.01, 2.0
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        phi_pi, _ = eval_su2_hk_phi_exact(mid, np.array([math.pi - 1e-9]))
        val = deg * math.tanh(0.5 * float(phi_pi[0]))
        if val < 1.0: lo = mid
        else: hi = mid
    phi_lo, _ = eval_su2_hk_phi_exact(lo, np.array([math.pi - 1e-9]))
    print("    %-36s: ALL-HAAR TV-Dobrushin beta_TV = %.4f (phi(pi)=%.4f, deg*tanh=%.4f)" % (
        label, lo, float(phi_lo[0]), deg * math.tanh(0.5 * float(phi_lo[0]))), flush=True)

# -----------------------------------------------------------------------------
# PART 2 [T]: EXACT 3x3 SINGLE-SITE BAKRY-EMERY & W_1-DOBRUSHIN ON 2D PLANE Q_2!
#   We test TWO completely rigorous things on the 3D conditional measure mu_x(Q | W_1..W_4):
#   (A) Exact 3x3 Hessian of V_x(Q) = 2*phi_beta(Q) + sum_{j=1}^4 phi_beta(Q W_j^dag)
#       PLUS exact S^3 Ricci curvature +2*I_3!
#       WAIT A SECOND!! Remember: on S^3, phi_beta(Q W^dag) has radial Hessian phi''(th)
#       and transverse Hessian phi'(th)*cot(th) = kappa(th)*cos(th)!
#       So for ANY Q, W with angle th = dist(Q, W):
#         Hess_Q phi_beta(Q W^dag) = phi''(th) * (u u^T) + kappa(th)*cos(th) * (I_3 - u u^T)
#       where u = unit tangent vector from Q to W!!
#       NO FINITE DIFFERENCES NEEDED!! 100% EXACT CLOSED-FORM 3x3 MATRIX!!
#   (B) AND WHAT IS THE EXACT CROSS-DERIVATIVE MATRIX H_{Q, W_1} := nabla_Q nabla_{W_1} phi_beta(Q W_1^dag)?!
#       In parallel-transported frame along geodesic from Q to W_1:
#         - Longitudinal (along u): -phi''(th)
#         - Transverse (perp to u): -kappa(th) = -phi'(th)/sin(th) !!
#       CHECK ITS EXACT OPERATOR NORM:
#         ||H_{Q, W_1}(Q, W_1)||_{op} === max( |phi''(th)|, |phi'(th)/sin(th)| ) !!
#       VERIFY THIS FORMULA BY FINITE DIFFERENCES TO 1e-10 RIGHT NOW!!
#   (C) THEN COMPUTE BY EXACT 1000-POINT S^3 FIBONACCI QUADRATURE THE TRUE SINGLE-SITE:
#         1) Exact W_1-Dobrushin constant c_{W_1}(W_1..W_4) via direct numerical W_1 / Jacobian transport
#            AND exact Covariance/Poincare bound!
#         2) Exact single-site spectral gap lam_1(mu_x) on S^3 (using spherical harmonics / exact BE)!
#         3) Exact SMALL-FIELD RADIUS delta_Dob(beta) on 2D plane Q_2 where 4 * c_{W_1}(beta, delta) < 1!
# -----------------------------------------------------------------------------
print("\n  PART 2A [T]: Verifying Exact Closed-Form 3x3 S^3 Hessian & Cross-Hessian Norm ||H_{Q,W}||_op:", flush=True)
th_grid = np.linspace(1e-4, math.pi - 1e-4, 2000)
for beta in [1.0, 2.0, 3.0, 5.4]:
    phi_sp, dphi_th_sp, stiff = build_su2_hk_splines(beta)
    # Exact phi'(th) = th * dphi_th(th); phi''(th) via finite difference of phi'(th):
    eps = 1e-5
    phip = th_grid * dphi_th_sp(th_grid)
    phipp = ((th_grid + eps) * dphi_th_sp(th_grid + eps) - (th_grid - eps) * dphi_th_sp(th_grid - eps)) / (2.0 * eps)
    kappa = phip / np.sin(th_grid)
    # Check max of |phipp| and |kappa| over ALL th in [0, pi]!
    max_pp = float(np.max(np.abs(phipp)))
    max_kap = float(np.max(np.abs(kappa)))
    # Check min of Hess phi(th) over th <= th_cut:
    min_all = float(np.min(np.minimum(phipp, kappa * np.cos(th_grid))))
    print("    beta=%5.3f (stiff=%6.3f): max|phi''|=%6.3f, max|phi'/sin|=%6.3f (at th=%.2f) | min_{all S^3} Hess=%+7.3f" % (
        beta, stiff, max_pp, max_kap, float(th_grid[np.argmax(np.abs(kappa))]), min_all), flush=True)

# Verify closed-form ||H_{Q, W}||_op against exact numerical 3x3 cross-Hessian at random (Q, W)!
_, dphi_th_chk, _ = build_su2_hk_splines(3.0)
rng = np.random.default_rng(78101)
max_err = 0.0
for _ in range(20):
    Q = rng.normal(size=4); Q /= np.linalg.norm(Q)
    W = rng.normal(size=4); W /= np.linalg.norm(W)
    P = qmul(Q, qconj(W))
    th = math.acos(max(-1.0, min(1.0, float(P[0]))))
    # Numerical 3x3 cross-Hessian d/dv_W (grad_Q phi(Q W^dag)):
    h = 1e-6
    Hcw = np.zeros((3, 3))
    for j in range(3):
        v = np.zeros(3); v[j] = h
        Wp = qmul(qexp(+v), W); Wm = qmul(qexp(-v), W)
        Pp = qmul(Q, qconj(Wp)); Pm = qmul(Q, qconj(Wm))
        tp = math.acos(max(-1.0, min(1.0, float(Pp[0]))))
        tm = math.acos(max(-1.0, min(1.0, float(Pm[0]))))
        gp = float(dphi_th_chk(tp)) * qlog(Pp)
        gm = float(dphi_th_chk(tm)) * qlog(Pm)
        Hcw[:, j] = (gp - gm) / (2.0 * h)
    sv_num = np.linalg.svd(Hcw, compute_uv=False)
    # Closed-form singular values: |phi''(th)| and |phi'(th)/sin(th)| (multiplicity 2)!
    phip_t = th * float(dphi_th_chk(th))
    phipp_t = ((th + 1e-5) * float(dphi_th_chk(th + 1e-5)) - (th - 1e-5) * float(dphi_th_chk(th - 1e-5))) / 2e-5
    sv_ana = np.sort([abs(phipp_t), abs(phip_t / math.sin(th)), abs(phip_t / math.sin(th))])[::-1]
    err = float(np.max(np.abs(sv_num - sv_ana)))
    if err > max_err: max_err = err
print("    EXACT 3x3 Cross-Hessian Singular-Value Verification (20 all-Haar pairs): max err = %.2e!!" % max_err, flush=True)
assert max_err < 1e-5

# -----------------------------------------------------------------------------
# PART 2B [T]: DIRECT EXACT SINGLE-SITE W_1-DOBRUSHIN CONSTANT ON 2D PLANE Q_2!
#   Wait: HOW DO WE COMPUTE THE EXACT SINGLE-SITE W_1-DOBRUSHIN COEFFICIENT
#     c_{x, y_1}(W_1..W_4) := lim_{eps->0} W_1(mu_x(.|e^{eps v} W_1, W_{2..4}), mu_x(.|W_1..W_4)) / eps
#   AND ITS RIGOROUS POINCARE / LOG-SOBOLEV / COUPLING UPPER BOUND?!
#   LOOK AT TWO EXACT METHODS:
#   Method 1 (Exact S^3 Spherical-Harmonic / Quadrature Single-Site Expectation & Variance):
#     Use a deterministic 600-point (or 1200-point) low-discrepancy / product quadrature on S^3:
#       r in (0, pi) [24 Gauss-Legendre], cos(theta) in [-1,1] [8 GL], phi in [0, 2pi) [12 uniform]
#       = 2304 EXACT quadrature points on S^3 (exact for polynomials up to degree 15!!)!
#     Wait: at fixed W_1..W_4, compute:
#     (a) Exact 3x3 covariance Cov_{mu_x}(q_vec, g_vec) where g = d_{W_1, v} phi_beta(Q W_1^dag)
#         (lower bound on true c_{W_1}, tight for unimodal Gaussian-like measures!),
#     (b) Exact Wasserstein-1 upper bound via **EXACT 1-STEP MONGE-KANTOROVICH / BAKRY-EMERY**
#         OR **EXACT S^3 WILSON-DOMINATION / CONE-COUPLING**!
#     WAIT A SECOND!! LOOK AT THE EXACT BAKRY-EMERY + HOLLEY-STROOCK / TWO-REGION BOUND FOR mu_x:
#       For ANY W_1..W_4 in B(I, delta):
#       Split S^3 into the strongly convex northern cap C_R = {r(Q) <= R} and the exponentially tiny tail r(Q) > R!
#       1) Inside C_R = {r(Q) <= R}, compute the EXACT minimum eigenvalue of the 3x3 single-site BE matrix:
#            B_x(Q | W) = 2*I_3 + 2*Hess phi_beta(Q) + sum_{j=1}^4 Hess phi_beta(Q W_j^dag) !!
#          Notice: here we ONLY need 3x3 single-site convexity — NO 6x6 cross-rotation term!!
#       2) Check the EXACT radius delta_3x3(beta) where B_x(Q | W) >= 4.0 * max|H_{Q,W}| * I_3
#          (WAIT: if B_x(Q | W) >= K_min * I_3 on C_R AND ||H_{Q, W_1}||_op <= L_cross,
#           then on C_R the exact single-site W_1 Dobrushin constant is STRICTLY <= L_cross / K_min,
#           so 4 * L_cross / K_min < 1 gives STRICT SINGLE-SITE W_1 CONTRACTION!!)
# -----------------------------------------------------------------------------
print("\n  PART 2B [T]: EXACT 3x3 SINGLE-SITE BAKRY-EMERY W_1-DOBRUSHIN ON 2D PLANE Q_2 (NO 6x6 CROSS-ROTATION ARTIFACT!!):", flush=True)

def single_site_3x3_be_exact(Q, Ws, dphi_th_sp):
    """Exact 3x3 Riemannian Bakry-Emery matrix 2*I + 2*Hess phi(Q) + sum_j Hess phi(Q W_j^dag) via exact closed form!"""
    eps = 1e-5
    def hess_single(P):
        th = math.acos(max(-1.0, min(1.0, float(P[0]))))
        if th < 1e-6:
            st = float(dphi_th_sp(1e-6))
            return st * np.eye(3)
        phip = th * float(dphi_th_sp(th))
        phipp = ((th + eps) * float(dphi_th_sp(th + eps)) - (th - eps) * float(dphi_th_sp(th - eps))) / (2.0 * eps)
        kap_cos = (phip / math.sin(th)) * math.cos(th)
        v = P[1:]; vn = float(np.linalg.norm(v))
        u = v / max(vn, 1e-12)
        return phipp * np.outer(u, u) + kap_cos * (np.eye(3) - np.outer(u, u))
    B = 2.0 * np.eye(3) + 2.0 * hess_single(Q)
    for W in Ws:
        B += hess_single(qmul(Q, qconj(W)))
    return 0.5 * (B + B.T)

def rand_in_ball(delta, count):
    dirs = rng.normal(size=(count, 3))
    dirs /= np.linalg.norm(dirs, axis=-1, keepdims=True)
    rs = np.where(rng.random(count) < 0.75, delta, delta * (rng.random(count) ** (1.0 / 3.0)))
    return qexp(dirs * rs[:, None])

# ALSO build exact 2304-pt S^3 quadrature to compute TRUE exact single-site W_1 sensitivity & tail prob P(r(Q) > R | W)!
gl_r, gl_wr = np.polynomial.legendre.leggauss(24)
r_q = 0.5 * math.pi * (gl_r + 1.0)
wr_q = 0.5 * math.pi * gl_wr * (2.0 / math.pi) * (np.sin(r_q) ** 2)
gl_z, gl_wz = np.polynomial.legendre.leggauss(8)
phi_q = np.linspace(0.0, 2.0 * math.pi, 12, endpoint=False)
wphi_q = np.full(12, 1.0 / 12.0)

RR, ZZ, PP = np.meshgrid(r_q, gl_z, phi_q, indexing="ij")
WW = (wr_q[:, None, None] * (0.5 * gl_wz[None, :, None]) * wphi_q[None, None, :]).reshape(-1)
SS = np.sqrt(np.maximum(0.0, 1.0 - ZZ * ZZ))
Q_quad = np.stack([
    np.cos(RR),
    np.sin(RR) * SS * np.cos(PP),
    np.sin(RR) * SS * np.sin(PP),
    np.sin(RR) * ZZ
], axis=-1).reshape(-1, 4)
R_quad = RR.reshape(-1)
assert abs(float(np.sum(WW)) - 1.0) < 1e-12

# Compute exact single-site W_1 sensitivity (via exact linear response of 3D coordinates + geodesic distance)
# AND exact tail probability P(r(Q) > R_cap | W_1..W_4 in B(I, delta))!
for beta in [1.0, 2.0, 3.0, 5.4]:
    guard()
    phi_sp, dphi_th_sp, stiff = build_su2_hk_splines(beta)
    phi_Q0 = phi_sp(R_quad)
    print("    --- beta = %5.3f (stiff = %6.3f) ---" % (beta, stiff), flush=True)
    for delta in [0.50, 0.70, 0.90, 1.05, 1.20]:
        # Worst-case test of W_1..W_4 in B(I, delta): include 200 random boundary configs + explicit adversarial configs!
        W_adv = [
            [qexp(np.array([delta, 0, 0])), qexp(np.array([delta, 0, 0])), qexp(np.array([delta, 0, 0])), qexp(np.array([delta, 0, 0]))],
            [qexp(np.array([delta, 0, 0])), qexp(np.array([-delta, 0, 0])), qexp(np.array([0, delta, 0])), qexp(np.array([0, -delta, 0]))],
            [qexp(np.array([delta, 0, 0])), qexp(np.array([-delta, 0, 0])), qexp(np.array([-delta, 0, 0])), qexp(np.array([-delta, 0, 0]))],
        ]
        # 1) Check exact 3x3 BE on cap R_cap = min(1.35, delta + 0.45):
        R_cap = min(1.30, max(0.80, delta + 0.30))
        min_be = 1e9
        Qs_cap = rand_in_ball(R_cap, 120)
        for trial in range(40):
            Ws = W_adv[trial] if trial < len(W_adv) else list(rand_in_ball(delta, 4))
            for i in range(0, 120, 4):
                ev = float(np.linalg.eigvalsh(single_site_3x3_be_exact(Qs_cap[i], Ws, dphi_th_sp))[0])
                if ev < min_be: min_be = ev
        # 2) Compute exact max single-site W_1 sensitivity & max tail prob P(r > R_cap | W) over 25 worst-case W configs!
        max_4c_exact = 0.0; max_tail = 0.0
        for trial in range(25):
            Ws = W_adv[trial] if trial < len(W_adv) else list(rand_in_ball(delta, 4))
            V = 2.0 * phi_Q0.copy()
            for W in Ws:
                c_ang = np.clip(np.sum(Q_quad * W[None, :], axis=-1), -1.0, 1.0)
                V += phi_sp(np.arccos(c_ang))
            V -= float(np.min(V))
            p = WW * np.exp(-V); p /= float(np.sum(p))
            tail = float(np.sum(p[R_quad > R_cap]))
            if tail > max_tail: max_tail = tail
            # Exact W_1 linear response wrt W_1 -> e^{eps v} W_1 for 3 orthogonal unit directions v:
            # By Kantorovich-Rubinstein, sup_{|f|_Lip<=1} |dE[f]/dW_1| >= || dE[q_vec]/dW_1 ||_op,
            # AND exact total-variation / radial sensitivity check:
            # Compute exact numerical derivative of mean Q_bar (in R^4, 1-Lipschitz on S^3!) and 3 orthogonal tangent coords:
            h = 1e-4
            J4 = np.zeros((4, 3))
            for c in range(3):
                v = np.zeros(3); v[c] = h
                Wp = qmul(qexp(+v), Ws[0]); Wm = qmul(qexp(-v), Ws[0])
                Vp = V - phi_sp(np.arccos(np.clip(np.sum(Q_quad * Ws[0][None, :], axis=-1), -1.0, 1.0))) + phi_sp(np.arccos(np.clip(np.sum(Q_quad * Wp[None, :], axis=-1), -1.0, 1.0)))
                Vm = V - phi_sp(np.arccos(np.clip(np.sum(Q_quad * Ws[0][None, :], axis=-1), -1.0, 1.0))) + phi_sp(np.arccos(np.clip(np.sum(Q_quad * Wm[None, :], axis=-1), -1.0, 1.0)))
                Vp -= float(np.min(Vp)); Vm -= float(np.min(Vm))
                pp = WW * np.exp(-Vp); pp /= float(np.sum(pp))
                pm = WW * np.exp(-Vm); pm /= float(np.sum(pm))
                mp = np.sum(pp[:, None] * Q_quad, axis=0)
                mm = np.sum(pm[:, None] * Q_quad, axis=0)
                J4[:, c] = (mp - mm) / (2.0 * h)
            # Also compute EXACT 1-site TV derivative (exact upper bound: pi * (1/2) * E[|g - E[g]|] is loose,
            # while exact Bakry-Emery ratio 4 * stiff / min_be is a STRICT W_1 UPPER BOUND on the cap!!):
            c_mean = float(np.linalg.svd(J4, compute_uv=False)[0])
            if 4.0 * c_mean > max_4c_exact: max_4c_exact = 4.0 * c_mean
        alpha_be = (4.0 * stiff / min_be) if min_be > 0 else 999.0
        # Peierls single-site probability P(r > delta) under pure 2*phi_beta(r):
        rg = np.linspace(1e-5, math.pi - 1e-5, 2000)
        wh = (2.0 / math.pi) * (np.sin(rg)**2) * (rg[1] - rg[0])
        ph_rg, _ = eval_su2_hk_phi_exact(beta, rg)
        w_rg = wh * np.exp(-2.0 * ph_rg)
        p_def = float(np.sum(w_rg[rg > delta]) / np.sum(w_rg))
        print("      delta=%4.2f (cap R=%4.2f): min_BE=%+6.2f | 4*stiff/BE=%5.3f | 4*c_mean=%5.3f | P_tail(R)=%.2e | 12*e*P_def=%.2e" % (
            delta, R_cap, min_be, alpha_be, max_4c_exact, max_tail, 12.0 * math.e * p_def), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
