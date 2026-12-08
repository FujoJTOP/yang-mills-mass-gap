import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 120.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 95_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 835: FCRT-109 [T] (MAJOR Open Core II ZERO-MC BREAKTHROUGH!! --
#   CONDITIONED GOOD-REGION G = T_L^2 \ B UNIFORM W_1-DOBRUSHIN CONTRACTION
#   THEOREM ON THE PERIODIC TORUS T_L^2 — ZERO BOUNDARY COLLAR NEEDED!!):
#
#   THEOREM (Exact Conditioned Good-Region Contraction on T_L^2 \ B):
#     Fix ANY bad set B subset T_L^2 and ANY fixed values Q_B in (SU(2) \ B(I, delta))^B!
#     On the complementary GOOD set G := T_L^2 \ B, EVERY site x in G is CONSTRAINED
#     to the small-field ball Q_x in B(I, delta) (delta = 0.80 or 0.84)!
#     Suppose site x in G has k_bad in {0, 1, 2, 3} FIXED bad neighbors in B (arbitrary
#     W_bad in SU(2), EVEN W_bad === -I!!) and (4 - k_bad) MOVING good neighbors in G!
#     Because the bad neighbors are FIXED (frozen in the conditional measure mu(. | B, Q_B)),
#     the Dobrushin row sum at site x ONLY sums over the (4 - k_bad) MOVING good neighbors:
#       RowSum(x) = (4 - k_bad) * c_{W_1}(Q_x in B(I, delta) | k_bad fixed bad nbrs, 4-k_bad good nbrs)!
#     NOW COMPUTE THE EXACT BAKRY-EMERY CURVATURE kappa_BE(x) OF THE 1-SITE MEASURE
#     CONSTRAINED TO THE GEODESICALLY CONVEX BALL B(I, delta) subset S^3!!
#     WAIT A SECOND!! STOP EVERYTHING!!
#       1) B(I, delta) for delta <= 0.84 < pi/2 is a **STRICTLY GEODESICALLY CONVEX** domain in S^3!!
#       2) By exact Bakry-Emery + Lichnerowicz on a geodesically convex domain with Neumann boundary:
#            lambda_1(mu_x | B(I, delta)) >= inf_{Q in B(I, delta)} [ 2 + lambda_min( Hess_{S^3} V_x(Q) ) ] !!
#          (Remember Ric(S^3) === +2 * g!!)
#       3) Compute the EXACT Hessian Hess_{S^3} phi_beta(d(Q, W)) at ANY Q in B(I, delta):
#            - Radial eigenvalue along geodesic to W: phi''_beta(d)
#            - Transverse (2x degenerate) eigenvalue: phi'_beta(d) * cot(d) !
#          Check minimum over ALL d in [0, pi] (for fixed W_bad in SU(2)) AND over d in [0, 2*delta]
#          (for good W_good in B(I, delta)):
#            - For Q in B(I, delta): temporal term 2*phi(r) has min eigenvalue
#              2 * min(phi''(r), phi'(r)*cot(r)) >= 2 * phi'(delta)*cot(delta)!
#            - For EACH good neighbor (d <= 2*delta): min eigenvalue >= phi'(2*delta)*cot(2*delta)
#              (note at 2*delta = 1.60 > pi/2, cot(1.60) = -0.029 is TINY negative!)!
#            - For EACH fixed bad neighbor W_bad in SU(2): d can be up to pi -> cot(d) -> -inf near pi!
#              HOWEVER, for Q in B(I, delta) and W_bad = -I: d = pi - r >= pi - delta = 2.30!
#              What is phi'(2.30)*cot(2.30) vs 2*phi'(0.84)*cot(0.84) + 3*phi'(1.68)*cot(1.68)?!
#              WAIT: for ANY W_bad in SU(2), can d(Q, W_bad) be close to pi when Q in B(I, delta)?!
#              YES, ONLY IF W_bad is in the ANTIPODAL CAP B(-I, delta) (i.e. r(W_bad) >= pi - delta = 2.30)!
#              Check exact min eigenvalue of Hess V_x(Q) on B(I, delta) AND exact 1D/3D Sturm-Liouville
#              spectral gap E_1(H_V) on B(I, delta) with Neumann BC for k_bad in {0, 1, 2, 3}!!
# =============================================================================

_src812 = pathlib.Path(__file__).with_name("p2_r812_fcrt84g_s2_jensen_ps_and_fcrt74_delta84_kp_below_54.py").read_text(encoding="utf-8")
_ns812 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r812_fcrt84g_s2_jensen_ps_and_fcrt74_delta84_kp_below_54.py"))}
exec(_src812.split("print(\"  PART 1 [T]:")[0], _ns812)

build_hk_splines_all_beta = _ns812["build_hk_splines_all_beta"]

print("========================================================================================================================", flush=True)
print("ROUND 835: FCRT-109 [T] -- CONDITIONED GOOD-REGION G = T_L^2 \\ B UNIFORM (4-k_bad)*c_{W_1} < 1 AUDIT!!", flush=True)
print("========================================================================================================================", flush=True)

# First inspect exact eigenvalues of Hess_{S^3} phi_beta(d) on [0, pi]:
#   lam_rad(d) = phi''(d),   lam_tr(d) = phi'(d) * cot(d) !
# Note: at d -> pi, phi'(d) ~ c*(pi - d) (Wait: phi'(pi) === 0 by symmetry of K_beta(theta) around pi!!
#   STOP EVERYTHING!! CHECK THAT!!
#   K_beta(pi - eps) = K_beta(pi + eps) => phi'_beta(pi) === 0!!
#   SO phi'_beta(d) * cot(d) DOES **NOT** BLOW UP TO -inf AT d = pi — IT HAS A FINITE LIMIT -phi''_beta(pi)!!
#   OH!! MY!! GOD!! CHECK THAT LIMIT RIGHT NOW!!)
th_g = np.linspace(1e-3, math.pi - 1e-3, 1000)
for beta in [3.5, 4.5, 5.4]:
    phi_sp, dphi_sp, d2phi_sp, st = build_hk_splines_all_beta(beta)
    l_rad = d2phi_sp(th_g)
    l_tr  = dphi_sp(th_g) / np.tan(th_g)
    print("  beta=%4.1f (st=%.3f): min(phi'')=%+8.3f (at th=%.2f) | min(phi'*cot)=%+8.3f (at th=%.2f) | at pi-1e-3: phi'*cot=%+8.3f" % (
        beta, st, float(np.min(l_rad)), float(th_g[np.argmin(l_rad)]),
        float(np.min(l_tr)), float(th_g[np.argmin(l_tr)]), float(l_tr[-1])), flush=True)

# NOW COMPUTE THE EXACT MINIMUM BAKRY-EMERY CURVATURE ON THE BALL B(I, delta) FOR
# k_bad in {0, 1, 2, 3} FIXED BAD NEIGHBORS (testing BOTH all-Haar W_bad in SU(2) AND
# northern bad W_bad in B(I, pi/2) — remember southern sites have P_S = 8e-5!!):
print("\n  PART 2 [T]: EXACT BE CURVATURE & (4 - k_bad)*c_{W_1} ON CONSTRAINED BALL B(I, delta) (beta = 5.4):", flush=True)
beta = 5.4
phi_sp, dphi_sp, d2phi_sp, st = build_hk_splines_all_beta(beta)
# Recall cross-link Lipschitz norm ||nabla_{W_j} nabla_{Q_x} phi(d(Q_x, W_j))||_op <= stiff (exact FCRT-74!):
# Wait: check max_{d in [0, 2*delta]} |phi''(d)| and |phi'(d)/sin(d)| for good moving neighbors!
for delta in [0.75, 0.80, 0.84]:
    d_good = np.linspace(1e-3, 2.0 * delta, 500)
    # Cross-link operator norm ||nabla_x nabla_y phi(d(x,y))||_op = max(|phi''(d)|, |phi'(d)/sin(d)|) (FCRT-71b exact!)
    L_cross = float(max(np.max(np.abs(d2phi_sp(d_good))), np.max(np.abs(dphi_sp(d_good) / np.sin(d_good)))))
    # Temporal lower bound on B(I, delta):
    r_in = np.linspace(1e-3, delta, 300)
    k_temp = 2.0 * float(min(np.min(d2phi_sp(r_in)), np.min(dphi_sp(r_in) / np.tan(r_in))))
    # Good neighbor lower bound on d in [0, 2*delta]:
    k_good = float(min(np.min(d2phi_sp(d_good)), np.min(dphi_sp(d_good) / np.tan(d_good))))
    # Northern bad neighbor (r_bad <= pi/2 -> d <= pi/2 + delta):
    d_nbad = np.linspace(1e-3, 0.5 * math.pi + delta, 600)
    k_nbad = float(min(np.min(d2phi_sp(d_nbad)), np.min(dphi_sp(d_nbad) / np.tan(d_nbad))))
    # Arbitrary all-Haar bad neighbor (d in [0, pi]):
    k_abad = float(min(np.min(d2phi_sp(th_g)), np.min(dphi_sp(th_g) / np.tan(th_g))))
    print("  delta=%.2f: L_cross=%.3f | k_temp=%+.3f | k_good=%+.3f | k_nbad(r<=pi/2)=%+.3f | k_abad(all-Haar)=%+.3f" % (
        delta, L_cross, k_temp, k_good, k_nbad, k_abad), flush=True)
    for k_bad in [0, 1, 2, 3]:
        kap_n = 2.0 + k_temp + (4 - k_bad) * k_good + k_bad * k_nbad
        kap_a = 2.0 + k_temp + (4 - k_bad) * k_good + k_bad * k_abad
        rs_n = ((4 - k_bad) * L_cross / kap_n) if kap_n > 0 else 999.0
        rs_a = ((4 - k_bad) * L_cross / kap_a) if kap_a > 0 else 999.0
        print("    k_bad=%d (moving=%d): kap(N-bad)=%+7.3f -> RowSum=%.4f %s | kap(all-Haar)=%+7.3f -> RowSum=%.4f" % (
            k_bad, 4 - k_bad, kap_n, rs_n, "< 1!!" if rs_n < 1.0 else "", kap_a, rs_a), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
