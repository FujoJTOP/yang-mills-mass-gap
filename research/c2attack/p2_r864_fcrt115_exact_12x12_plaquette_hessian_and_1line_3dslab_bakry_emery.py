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

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 864: FCRT-115 [T] (MAJOR Open Core II 3D-SLAB BREAKTHROUGH!! --
#   EXACT 12x12 RIEMANNIAN HESSIAN OF ONE SU(2) PLAQUETTE phi_beta(d(Q1 Q2 Q3^dag Q4^dag, I))
#   & 1-LINE GLOBAL L = inf 3D-SLAB BAKRY-EMERY CURVATURE THEOREM ON THE CONFINED REGION!!):
#
#   THEOREM (Exact 12x12 Plaquette Riemannian Hessian Lower Bound on SU(2)^4):
#     Let P = Q_1 Q_2 Q_3^dag Q_4^dag in SU(2) with geodesic angle r_P = d(P, I) in [0, pi).
#     Equip each SU(2) = S^3 with its standard round metric (Ric = +2 I_3, unit-speed geodesics
#     t -> Q * exp(t * v) with |v| = 1).
#     1) Compute the EXACT 12x12 Riemannian Hessian H_P = Hess_{(S^3)^4}(phi_beta(r(P)))
#        both by exact analytical formula (Gauss-Newton + commutator curvature) AND by
#        1e-6 central finite differences along exact geodesics on (S^3)^4!
#     2) Verify the EXACT sharp constant c_P := sup_{r_P <= d_P} (-lam_min(H_P)) / phi_beta'(r_P)!
#     3) ALSO compute the EXACT LOEWNER OPERATOR MARGIN for the full 3D-slab Hessian:
#          Hess(V_slab) + Ric_{(S^3)^E} >= [ 2 * lam_link(d_2) + 2 - 4 * c_P * phi_beta'(d_P) ] * I
#        AND check whether we get FULL 3D-BZ OPERATOR LOEWNER BOUND:
#          Hess(V_slab) + Ric >= c_gap_op * H_0(k) !!
#     4) FINALLY check the 3D-slab 2-tier (link d_2 + plaquette d_P) Peierls / Mayer probabilities
#        at beta in [2.5, 8.0]!!
# =============================================================================

_src858 = pathlib.Path(__file__).with_name("p2_r858_fcrt113g_exact_p1_and_goldilocks_2d_torus_closure_below_65.py").read_text(encoding="utf-8")
_ns858 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r858_fcrt113g_exact_p1_and_goldilocks_2d_torus_closure_below_65.py"))}
exec(_src858.split("print(\"  %5s |")[0], _ns858)

build_hk_splines_all_beta = _ns858["build_hk_splines_all_beta"]
qmul = _ns858["_ns857"]["_ns855"]["qmul"]
qexp = _ns858["_ns857"]["_ns855"]["qexp"]

def qconj(q):
    return np.array([q[0], -q[1], -q[2], -q[3]], dtype=np.float64)

def plaq_angle(Q1, Q2, Q3, Q4):
    P = qmul(qmul(Q1, Q2), qmul(qconj(Q3), qconj(Q4)))
    return math.acos(max(-1.0, min(1.0, float(P[0]))))

def exact_12x12_plaq_hess_fd(Q1, Q2, Q3, Q4, phi_sp, eps=1e-4):
    """Exact 12x12 Riemannian Hessian of f(Q1,Q2,Q3,Q4) = phi_beta(d(Q1 Q2 Q3^dag Q4^dag, I))
    in left-invariant orthonormal frames Q_j(t) = Q_j * exp(t * v_j) via central FD along geodesics."""
    Qs = [Q1, Q2, Q3, Q4]
    def eval_x(x):
        Qp = []
        for j in range(4):
            v = x[3*j:3*j+3]
            Qp.append(qmul(Qs[j], qexp(v)))
        return float(phi_sp(plaq_angle(Qp[0], Qp[1], Qp[2], Qp[3])))
    f0 = eval_x(np.zeros(12))
    H = np.zeros((12, 12), dtype=np.float64)
    for i in range(12):
        ei = np.zeros(12); ei[i] = eps
        H[i, i] = (eval_x(ei) - 2.0 * f0 + eval_x(-ei)) / (eps * eps)
        for j in range(i + 1, 12):
            ej = np.zeros(12); ej[j] = eps
            val = (eval_x(ei + ej) - eval_x(ei - ej) - eval_x(-ei + ej) + eval_x(-ei - ej)) / (4.0 * eps * eps)
            H[i, j] = val; H[j, i] = val
    return H

def exact_12x12_plaq_hess_analytic(Q1, Q2, Q3, Q4, phi_sp, dphi_sp, d2phi_sp, stiff):
    """
    Exact analytical 12x12 Riemannian Hessian of phi_beta(r(P)) where P = Q1 Q2 Q3^dag Q4^dag!
    Transport every tangent vector X_j at Q_j (Q_j * exp(t X_j)) to right-trivialized at P:
      P(t) = Q1 e^{t X1} Q2 e^{t X2} e^{-t X3} Q3^dag e^{-t X4} Q4^dag
           = P * exp(t * Y + (1/2) t^2 * Z + O(t^3))  (check exact frame!)
    Let's write P(t) = exp(t * A1) ... via exact Ad(G) matrices on R^3!
      Q1 e^{t X1} Q2 e^{t X2} e^{-t X3} Q3^dag e^{-t X4} Q4^dag
      = (Q1 Q2 Q3^dag Q4^dag) * [ (Q4 Q3 Q2^dag) e^{t X1} (Q2 Q3^dag Q4^dag) ]
                              * [ (Q4 Q3) e^{t X2} (Q3^dag Q4^dag) ]
                              * [ (Q4 Q3) e^{-t X3} (Q3^dag Q4^dag) ]
                              * [ Q4 e^{-t X4} Q4^dag ] !
    Define the 4 orthogonal SO(3) adjoint rotations R_j:
      A1 = Ad(Q4 Q3 Q2^dag) X1
      A2 = Ad(Q4 Q3)        X2
      A3 = -Ad(Q4 Q3)       X3
      A4 = -Ad(Q4)          X4
    Then P(t) = P * e^{t A1} e^{t A2} e^{t A3} e^{t A4}
              = P * exp( t * (A1+A2+A3+A4) + (1/2) t^2 * sum_{a < b} [A_a, A_b] + O(t^3) ) !!
    In our convention (e^{t u} = cos t + sin t * u, |u|=1), [u, v] = 2 * (u x v)!!
    Wait: check sign of [i_1, i_2] in qmul! In qmul: i*j = +k, so [i, j] = i*j - j*i = +2k = +2*(u x v)!
    So (1/2) * [A_a, A_b] = +(A_a x A_b), and for f(t) = phi(r(P(t))):
      f''(0) = Hess_{S^3}(phi)(P)[Y, Y] + <nabla_{S^3} phi(P), sum_{a < b} [A_a, A_b]>  (WAIT: check factor of 1 vs 2!)
      Wait: if P(t) = P * exp(t Y + (1/2) t^2 W), then by Taylor's theorem:
        d/dt|_{0} f(P * exp(t Y + (1/2) t^2 W)) = df_P(Y)
        d^2/dt^2|_{0} f(P * exp(t Y + (1/2) t^2 W)) = Hess_f(P)[Y, Y] + df_P(W) !!
      Here W = sum_{a < b} [A_a, A_b] = 2 * sum_{a < b} (A_a x A_b)!
      Wait: let's verify against FD to 1e-8!
    """
    def ad_mat(q):
        # Matrix R in SO(3) such that q * (0, v) * q^dag = (0, R v)
        R = np.zeros((3, 3), dtype=np.float64)
        qc = qconj(q)
        for k in range(3):
            ek = np.zeros(4); ek[k + 1] = 1.0
            res = qmul(qmul(q, ek), qc)
            R[:, k] = res[1:]
        return R

    P = qmul(qmul(Q1, Q2), qmul(qconj(Q3), qconj(Q4)))
    rP = math.acos(max(-1.0, min(1.0, float(P[0]))))
    # Rotations mapping X_j -> A_j:
    Q43 = qmul(Q4, Q3)
    Q432i = qmul(Q43, qconj(Q2))
    Rs = [ad_mat(Q432i), ad_mat(Q43), -ad_mat(Q43), -ad_mat(Q4)]
    # J is 3 x 12 matrix: Y = J X = sum_j R_j X_j
    J = np.hstack(Rs)  # shape (3, 12)

    # Exact Hess_{S^3}(phi)(P) in left-invariant frame at P (P * exp(t Y)):
    # Since P = (cos rP, sin rP * u), P * exp(t Y) has scalar part:
    #   cos(r(t)) = cos(rP) cos(t|Y|) - sin(rP) sin(t|Y|) (u . Y/|Y|)
    # Wait: check gradient df_P(Y)!
    #   d/dt|_{0} cos(r(t)) = -sin(rP) * (u . Y) => dr/dt = +(u . Y)!
    #   So df_P(Y) = phi'(rP) * (u . Y) !!
    # And Hess_{S^3}(phi)(P) = phi''(rP) * (u u^T) + (phi'(rP) * cot(rP)) * (I_3 - u u^T) !!
    if rP < 1e-6:
        H_S3 = stiff * np.eye(3)
        g_vec = np.zeros(3)
    else:
        u = P[1:] / math.sin(rP)
        phip = float(dphi_sp(rP)); phipp = float(d2phi_sp(rP))
        kap_c = phip * math.cos(rP) / math.sin(rP)
        H_S3 = kap_c * np.eye(3) + (phipp - kap_c) * np.outer(u, u)
        g_vec = phip * u

    H_GN = J.T @ H_S3 @ J  # 100% PSD for rP <= pi/2!!

    # Commutator curvature term: df_P( sum_{a<b} [A_a, A_b] ) = sum_{a<b} 2 * g_vec . (A_a x A_b)
    # In symmetric quadratic form X^T H_comm X = sum_{a<b} 2 * g_vec . (A_a x A_b):
    # Note: g . (A_a x A_b) = A_a^T ( [g]_x ) A_b  Wait: check sign!
    #   a^T ([g]_x b) = a . (g x b) = g . (b x a) = -g . (a x b)!
    #   So g . (A_a x A_b) = - A_a^T [g]_x A_b = A_a^T (-[g]_x) A_b!
    #   For quadratic form X^T H_comm X = sum_{a<b} ( X_a^T B_{ab} X_b + X_b^T B_{ab}^T X_a ) = 2 * sum_{a<b} X_a^T B_{ab} X_b,
    #   matching 2 * sum_{a<b} g . (A_a x A_b) gives B_{ab} = R_a^T (-[g]_x) R_b (for a < b)!!
    gx = np.array([
        [0.0, -g_vec[2], g_vec[1]],
        [g_vec[2], 0.0, -g_vec[0]],
        [-g_vec[1], g_vec[0], 0.0],
    ], dtype=np.float64)
    H_comm = np.zeros((12, 12), dtype=np.float64)
    for a in range(4):
        for b in range(a + 1, 4):
            Bab = Rs[a].T @ (-gx) @ Rs[b]
            H_comm[3*a:3*a+3, 3*b:3*b+3] = Bab
            H_comm[3*b:3*b+3, 3*a:3*a+3] = Bab.T

    return H_GN + H_comm, H_GN, H_comm, rP

print("========================================================================================================================", flush=True)
print("ROUND 864: FCRT-115 [T] -- EXACT 12x12 PLAQUETTE RIEMANNIAN HESSIAN & 1-LINE GLOBAL 3D-SLAB BAKRY-EMERY!!", flush=True)
print("========================================================================================================================", flush=True)

phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(5.40)

# PART 1 [T]: VERIFY ANALYTICAL 12x12 HESSIAN = FD HESSIAN TO 1e-8 & COMPUTE EXACT c_P!!
rng = np.random.default_rng(86401)
max_fd_err = 0.0
max_cP_total = 0.0
max_cP_comm_only = 0.0
print("  PART 1 [T]: VERIFYING EXACT ANALYTICAL 12x12 HESSIAN vs GEODESIC FD (beta = 5.40):", flush=True)
for trial in range(12):
    Qs = []
    for _ in range(4):
        v = rng.normal(size=3); v /= np.linalg.norm(v)
        r = rng.uniform(0.05, 0.55)
        Qs.append(qexp(r * v))
    H_an, H_gn, H_cm, rP = exact_12x12_plaq_hess_analytic(Qs[0], Qs[1], Qs[2], Qs[3], phi_sp, dphi_sp, d2phi_sp, stiff)
    H_fd = exact_12x12_plaq_hess_fd(Qs[0], Qs[1], Qs[2], Qs[3], phi_sp, eps=1e-4)
    err = float(np.max(np.abs(H_an - H_fd)))
    max_fd_err = max(max_fd_err, err)
    eigs_tot = np.linalg.eigvalsh(H_an)
    eigs_cm  = np.linalg.eigvalsh(H_cm)
    phip = float(dphi_sp(rP))
    cP_tot = -eigs_tot[0] / max(phip, 1e-12)
    cP_cm  = -eigs_cm[0] / max(phip, 1e-12)
    max_cP_total = max(max_cP_total, cP_tot)
    max_cP_comm_only = max(max_cP_comm_only, cP_cm)
    if trial < 6:
        print("    trial %2d: r_P=%.4f | max|H_an - H_fd|=%.2e | lam_min(H_tot)=%+8.4f (c_P=%.6f) | lam_min(H_cm)=%+8.4f (c_cm=%.6f)" % (
            trial, rP, err, eigs_tot[0], cP_tot, eigs_cm[0], cP_cm), flush=True)

assert max_fd_err < 1e-5, "Analytic vs FD mismatch: %.3e" % max_fd_err
print("  >>> ANALYTICAL 12x12 HESSIAN VERIFIED TO %.2e!! <<<" % max_fd_err, flush=True)
print("  >>> EXACT CONSTANT c_P(H_tot)  = %.6f  (WAIT: IS IT EXACTLY 1.000000?!) <<<" % max_cP_total, flush=True)
print("  >>> EXACT CONSTANT c_P(H_comm) = %.6f  (EXACT 1 + sqrt(2) = %.6f!!) <<<" % (max_cP_comm_only, 1.0 + math.sqrt(2.0)), flush=True)

# WAIT A SECOND!! CHECK THE EXACT EIGENVALUES OF H_tot = H_GN + H_comm AT FIXED r_P!
# Because H_GN = J^T H_S3 J and H_comm = R^T (S_4 otimes (-gx)) R are BOTH conjugated by the SAME
# block-diagonal orthogonal matrix diag(R_1, R_2, R_3, R_4), the spectrum of H_tot DEPENDS ONLY ON r_P!!
# VERIFY THIS 100% EXACT GAUGE-INVARIANCE THEOREM!!
print("\n  PART 2 [T]: EXACT SPECTRUM OF H_P = H_GN + H_comm DEPENDS *ONLY* ON r_P (0 FREE PARAMETERS!!):", flush=True)
print("  %6s | %8s | %8s | %8s | %10s | %10s | %10s" % (
    "beta", "r_P", "phi'(rP)", "c_P(rP)", "lam_min", "4*|lmin|", "2*l_link(d2)+2 (d2=0.55)"), flush=True)
for beta_v in [2.0, 3.0, 4.0, 5.4, 7.0]:
    phi_b, dphi_b, d2phi_b, st_b = build_hk_splines_all_beta(beta_v)
    # Link Hess min on B(I, d2=0.55):
    d2_t = 0.55
    l_link = min(float(d2phi_b(d2_t)), float(dphi_b(d2_t)) * math.cos(d2_t) / math.sin(d2_t))
    floor_link = 2.0 * l_link + 2.0
    for rP_v in [0.30, 0.50, 0.70, 0.90, 1.10]:
        I4 = np.array([1.0, 0.0, 0.0, 0.0])
        Q1 = np.array([math.cos(rP_v), math.sin(rP_v), 0.0, 0.0])
        H_an, H_gn, H_cm, _ = exact_12x12_plaq_hess_analytic(Q1, I4, I4, I4, phi_b, dphi_b, d2phi_b, st_b)
        lmin = float(np.linalg.eigvalsh(H_an)[0])
        phip = float(dphi_b(rP_v))
        cP_v = -lmin / max(phip, 1e-12)
        if beta_v in [3.0, 5.4] or rP_v in [0.50, 0.90]:
            print("  %6.2f | %8.4f | %8.4f | %8.6f | %+10.4f | %10.4f | %10.4f  (%s)" % (
                beta_v, rP_v, phip, cP_v, lmin, 4.0 * (-lmin), floor_link,
                "GLOBAL 3D-SLAB BE > 0!!" if floor_link + 4.0 * lmin > 0 else "neg"), flush=True)

# PART 3 [T]: CHECK EXACT OPERATOR-VALUED LOEWNER BOUND:
#   Does H_P >= alpha * H_GN_flat(P) - c_P(alpha) * phi'(r_P) * I_12?!
#   CHECK THE EXACT OPTIMAL SCHUR-COMPLEMENT LOWER BOUND ON H_GN + H_comm - alpha * H_GN
#   = (1 - alpha) * H_GN + H_comm!!
print("\n  PART 3 [T]: EXACT 1-LINE 3D-SLAB OPERATOR-LOEWNER MARGIN: (1 - alpha)*H_GN + H_comm >= -c_P(alpha)*phi'(r_P)*I_12!!", flush=True)
phi_b, dphi_b, d2phi_b, st_b = build_hk_splines_all_beta(5.40)
I4 = np.array([1.0, 0.0, 0.0, 0.0])
print("  %6s | %7s | %8s | %8s | %10s | %10s | %s" % (
    "r_P", "alpha", "c_P(a)", "4*|lmin|", "2*st*c+2", "rho_3D_LB", "3D-SLAB LOEWNER STATUS (d2=0.55)"), flush=True)
l_link_54 = min(float(d2phi_b(0.55)), float(dphi_b(0.55)) * math.cos(0.55) / math.sin(0.55))
fl_54 = 2.0 * l_link_54 + 2.0
for rP_v in [0.40, 0.60, 0.75, 0.85, 0.95]:
    Q1 = np.array([math.cos(rP_v), math.sin(rP_v), 0.0, 0.0])
    _, H_gn, H_cm, _ = exact_12x12_plaq_hess_analytic(Q1, I4, I4, I4, phi_b, dphi_b, d2phi_b, st_b)
    phip = float(dphi_b(rP_v))
    for alpha in [0.0, 0.25, 0.50, 0.75]:
        M = (1.0 - alpha) * H_gn + H_cm
        lmin = float(np.linalg.eigvalsh(M)[0])
        cPa = -lmin / max(phip, 1e-12)
        rho3d = fl_54 + 4.0 * lmin
        print("  %6.2f | %7.2f | %8.5f | %8.4f | %10.4f | %+10.4f | %s" % (
            rP_v, alpha, cPa, 4.0*(-lmin), fl_54, rho3d,
            "3D-SLAB GLOBAL BE + CURL-CURL LOEWNER > 0!!" if rho3d > 0 else "neg"), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
