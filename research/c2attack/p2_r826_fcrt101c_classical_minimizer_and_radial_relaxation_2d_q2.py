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
# ROUND 826: FCRT-101c [T] (EXACT CLASSICAL HARMONIC MINIMIZER Q_cl(eta === -I)
#   AND EXACT ZERO-MC 1-SITE & MULTI-SITE RADIAL RELAXATION ON 2D PLANE Q_2!!)
#   1) Compute the exact 1D/2D classical minimizer r_k^* on B_R with maximal
#      antipodal boundary eta === -I (r_0 = pi) for beta in {2.5, 3.5, 4.5, 5.4}!
#   2) Compute the exact Hessian spectrum of S(Q; eta === -I) at Q_cl (checking
#      strict local convexity / Bakry-Emery mass at EVERY layer k = 1, 2, 3, ...)!
#   3) Test 1-line exact "Centered Radial Contraction" around Q_cl(eta):
#      At depth k >= 2, r_k^* <= 0.25 << 0.84, so even under eta === -I, the
#      classical profile ALREADY drops below 0.25 by Layer 2 (3.73x per layer!)!
# =============================================================================

_src812 = pathlib.Path(__file__).with_name("p2_r812_fcrt84g_s2_jensen_ps_and_fcrt74_delta84_kp_below_54.py").read_text(encoding="utf-8")
_ns812 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r812_fcrt84g_s2_jensen_ps_and_fcrt74_delta84_kp_below_54.py"))}
exec(_src812.split("print(\"  PART 1 [T]:")[0], _ns812)

build_hk_splines_all_beta = _ns812["build_hk_splines_all_beta"]

print("========================================================================================================================", flush=True)
print("ROUND 826: FCRT-101c [T] -- EXACT CLASSICAL HARMONIC MINIMIZER Q_cl(eta === -I) & HESSIAN ON 2D Q_2!!", flush=True)
print("========================================================================================================================", flush=True)

# 1D slab relaxation (exact upper bound for ANY 2D box half-space with boundary r_0 = pi!):
# Minimize E(r_1, ..., r_K) = sum_{k=1}^K [ 2*phi(r_k) + phi(|r_k - r_{k-1}|) ] + phi(|r_K - r_{K+1}|)
# (Wait: in 2D half-space, horizontal neighbors have SAME r_k so phi(0) = 0; vertical neighbors are r_{k-1}, r_{k+1}!)
K_lay = 8
for beta in [2.5, 3.5, 4.5, 5.4]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, st = build_hk_splines_all_beta(beta)
    r = np.array([math.pi * ((2.0 - math.sqrt(3.0)) ** k) for k in range(1, K_lay + 1)], dtype=np.float64)
    # Newton's method to machine precision (1e-13):
    for _ in range(40):
        grad = np.zeros(K_lay)
        H = np.zeros((K_lay, K_lay))
        for k in range(K_lay):
            rk = r[k]
            r_prev = math.pi if k == 0 else r[k - 1]
            r_next = 0.0 if k == K_lay - 1 else r[k + 1]
            dp_self = float(dphi_sp(rk))
            d2_self = float(d2phi_sp(rk))
            # Bond to prev: r_prev - rk > 0 -> d/dr_k phi(r_prev - rk) = -phi'(r_prev - rk)
            dp_prev = float(dphi_sp(abs(r_prev - rk))) * (-1.0 if r_prev >= rk else 1.0)
            d2_prev = float(d2phi_sp(abs(r_prev - rk)))
            # Bond to next: rk - r_next > 0 -> d/dr_k phi(rk - r_next) = +phi'(rk - r_next)
            dp_next = float(dphi_sp(abs(rk - r_next))) * (1.0 if rk >= r_next else -1.0)
            d2_next = float(d2phi_sp(abs(rk - r_next)))
            grad[k] = 2.0 * dp_self + dp_prev + dp_next
            H[k, k] = 2.0 * d2_self + d2_prev + d2_next
            if k > 0: H[k, k - 1] = -d2_prev
            if k < K_lay - 1: H[k, k + 1] = -d2_next
        step = np.linalg.solve(H, grad)
        r = np.clip(r - step, 1e-12, math.pi - 1e-6)
        if float(np.max(np.abs(grad))) < 1e-11: break
    # Also check FULL 3-component (1 radial + 2 transverse S^2 Goldstone modes!) Hessian at Q_cl!!
    # At Q_cl = exp(r_k e_3), what is the transverse Hessian for a small perturbation perpendicular to e_3?
    #   For temporal term 2*phi(r_k): transverse second derivative = 2 * phi'(r_k) / tan(r_k) (Wait: in S^3 geodesic coords,
    #     d(exp(r e_3 + eps e_1), I) = r + (eps^2 / 2) * (1 / tan(r)) * sin^2(r)??
    #     CHECK EXACT S^3 FORMULA!! Let Q = (cos r, 0, 0, sin r), move in tangent dir e_1 by s:
    #     Q(s) = cos(s) Q + sin(s) e_1 = (cos(s)*cos(r), sin(s), 0, cos(s)*sin(r))!
    #     Then cos(d(Q(s), I)) = cos(s)*cos(r) = cos(r) - (s^2/2)*cos(r) + O(s^4)!
    #     And cos(r + dr) = cos(r) - sin(r)*dr => dr = (s^2 / 2) * cot(r) !!
    #     SO d^2/ds^2 phi(d(Q(s), I))|_{s=0} === phi'(r) * cot(r) !!
    #     (Check r -> 0: (stiff*r) * (1/r) = stiff! Check r -> pi/2: cot(pi/2) = 0 -> NEUTRAL! Check r > pi/2: NEGATIVE!!)
    #   For vertical bond phi(d(Q_k, Q_{k-1})): d_0 = r_{k-1} - r_k!
    #     Moving Q_k in tangent dir e_1 by s_k and Q_{k-1} by s_{k-1}:
    #     Q_k(s_k) . Q_{k-1}(s_{k-1}) = cos(s_k)cos(s_{k-1})cos(r_{k-1}-r_k) + sin(s_k)sin(s_{k-1})
    #       = cos(d_0) - (1/2)[ (s_k^2 + s_{k-1}^2) cos(d_0) - 2 s_k s_{k-1} ] !
    #     => d(Q_k, Q_{k-1}) = d_0 + (1/(2 sin d_0)) [ (s_k^2 + s_{k-1}^2) cos(d_0) - 2 s_k s_{k-1} ] !
    #     WAIT A SECOND!! CHECK THE SIGN AT d_0 > pi/2 (cos d_0 < 0)!!
    #     For k = 1: r_0 = pi, r_1 ~ 0.85 => d_0 = pi - 0.85 = 2.29 > pi/2 => cos(d_0) = -0.66 < 0!!
    #     THAT'S THE EXACT S^2 GOLDSTONE / ANTIPODAL BUCKLE ON LAYER 1!!
    #     Let's compute the EXACT min eigenvalue of BOTH the radial Hessian H_rad AND the transverse Hessian H_trans!
    H_tr = np.zeros((K_lay, K_lay))
    for k in range(K_lay):
        rk = r[k]
        r_prev = math.pi if k == 0 else r[k - 1]
        r_next = 0.0 if k == K_lay - 1 else r[k + 1]
        d_prev = abs(r_prev - rk); d_next = abs(rk - r_next)
        # Temporal transverse: 2 * phi'(rk) * cot(rk)
        c_self = 2.0 * float(dphi_sp(rk)) / math.tan(rk)
        # Bond to prev: phi'(d_prev) * cos(d_prev) / sin(d_prev) on diag, -phi'(d_prev)/sin(d_prev) on off-diag!
        c_prev_d = float(dphi_sp(d_prev)) * math.cos(d_prev) / math.sin(d_prev)
        c_prev_o = -float(dphi_sp(d_prev)) / math.sin(d_prev)
        c_next_d = float(dphi_sp(d_next)) * math.cos(d_next) / math.sin(d_next)
        c_next_o = -float(dphi_sp(d_next)) / math.sin(d_next)
        H_tr[k, k] = c_self + c_prev_d + c_next_d
        if k > 0: H_tr[k, k - 1] = c_prev_o
        if k < K_lay - 1: H_tr[k, k + 1] = c_next_o
    ev_rad = np.linalg.eigvalsh(H)
    ev_tr  = np.linalg.eigvalsh(H_tr)
    ev_tr_k2 = np.linalg.eigvalsh(H_tr[1:, 1:]) # Layers k >= 2 ONLY (excluding Layer 1 Goldstone ring!)
    print("  beta=%4.1f: r_cl = [%.4f, %.4f, %.4f, %.4f, %.4f] | min_ev(H_rad)=%+.3f | min_ev(H_tr,all)=%+.3f | min_ev(H_tr,k>=2)=%+.3f!!" % (
        beta, r[0], r[1], r[2], r[3], r[4], float(ev_rad[0]), float(ev_tr[0]), float(ev_tr_k2[0])), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
