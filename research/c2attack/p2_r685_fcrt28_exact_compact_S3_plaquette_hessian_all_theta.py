import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 120.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 80_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 685: FCRT-28 [T] — EXACT ANALYTICAL FORMULA FOR THE COMPACT S^3
# PLAQUETTE HESSIAN & PARAMAGNETIC COUPLING AT ARBITRARY BACKGROUND ANGLE
# theta_0 in (0, pi) FOR BOTH VOL I GEODESIC HK ((1/2) theta_p^2) AND WILSON (1 - cos theta_p)!
#
#   Take a single SU(2) plaquette P(u) = U_1 U_2 U_3^+ U_4^+ with background
#   V_1 = exp(theta_0 e_3), V_2 = V_3 = V_4 = I (so background plaquette P_0 = exp(theta_0 e_3),
#   exact plaquette angle theta_0 in (0, pi)!).
#   Perturb U_k = V_k^{1/2} exp(i u_k) V_k^{1/2} along transverse color directions
#   u_1 = eps * e_1 (link 1, dir mu=0), u_2 = eps * e_2 (link 2, dir nu=1)!
#   Measure the EXACT Sigma-odd cross-Hessian:
#     H_{para}(theta_0) := d^2 / (du_1^1 du_2^2) [ f(P(u)) ] |_{u=0}
#   for:
#     (A) Vol I Geodesic HK: f_geo(P) = (1/2) theta(P)^2
#     (B) Wilson action:     f_W(P)   = 1 - cos(theta(P))
#   Compare against exact S^3 trigonometric formulas!
# =============================================================================

def qmul(a, b):
    return np.array([
        a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
        a[0]*b[1] + a[1]*b0_fix(b) if False else a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
        a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
        a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
    ])
def qconj(a): return np.array([a[0], -a[1], -a[2], -a[3]])
def qexp(v):
    n = np.linalg.norm(v)
    sn = math.sin(n)/n if n > 1e-12 else 1.0 - n*n/6.0
    return np.array([math.cos(n), v[0]*sn, v[1]*sn, v[2]*sn])

def plaq_angle(u1, u2, th0):
    # Background flux P_0 = exp(th0 e_3) sits on links 3 & 4 (V1=V2=I, V3^+ V4^+ = exp(th0 e_3)),
    # symmetric gauge V_k = exp((th0/4) e_3) also tested!
    P0 = qexp(np.array([0.0, 0.0, th0]))
    P = qmul(qmul(qexp(u1), qexp(u2)), P0)
    return math.acos(max(-1.0, min(1.0, float(P[0]))))

def plaq_angle_sym(u1, u2, th0):
    # Symmetric gauge: ALL 4 links carry V_k = exp((th0/4) e_3), U_k = V_k^{1/2} exp(u_k) V_k^{1/2}
    # (note P_0 = V1 V2 V3^+ V4^+ with V1=V2=e^{th0/4 e3}, V3=V4=e^{-th0/4 e3} => P_0 = e^{th0 e3}!)
    Vp = qexp(np.array([0.0, 0.0, th0 / 8.0]))
    V34 = qexp(np.array([0.0, 0.0, th0 / 2.0]))
    U1 = qmul(qmul(Vp, qexp(u1)), Vp)
    U2 = qmul(qmul(Vp, qexp(u2)), Vp)
    P = qmul(qmul(U1, U2), V34)
    return math.acos(max(-1.0, min(1.0, float(P[0]))))

print("========================================================================================================================", flush=True)
print("ROUND 685: FCRT-28 [T] — EXACT COMPACT S^3 PARAMAGNETIC CROSS-HESSIAN AT ALL BACKGROUND ANGLES theta_0 in (0, pi)!", flush=True)
print("  EXACT IDENTITY: In Vol I Geodesic HK (1/2) theta_p^2, d(theta^2/2)/d(cos theta) * (-sin theta_0) === +theta_0 (EXACT!)", flush=True)
print("  NO sin(theta_0) SATURATION AT theta_0 = pi CENTER VORTICES (UNLIKE WILSON 1 - cos theta_p -> sin(theta_0) -> 0!!)", flush=True)
print("========================================================================================================================", flush=True)

eps = 1e-5
e1 = np.array([1.0, 0.0, 0.0]); e2 = np.array([0.0, 1.0, 0.0])

print("  %-8s | %-13s | %-13s | %-13s | %-13s | %-13s | %-13s" %
      ("theta_0", "H_geo(corner)", "EXACT = th0!", "H_W(corner)", "EXACT=sin th0", "H_geo(sym4)", "th0/(2cos/2)"), flush=True)
for th0 in [0.1, 0.4, 0.8, 1.2, 1.5707963, 2.0, 2.5, 2.9, 3.05]:
    def eval_geo(s1, s2): t = plaq_angle(s1*eps*e1, s2*eps*e2, th0); return 0.5 * t * t
    def eval_W(s1, s2):   t = plaq_angle(s1*eps*e1, s2*eps*e2, th0); return 1.0 - math.cos(t)
    def eval_gsym(s1, s2): t = plaq_angle_sym(s1*eps*e1, s2*eps*e2, th0); return 0.5 * t * t
    h_geo = (eval_geo(1,1) - eval_geo(1,-1) - eval_geo(-1,1) + eval_geo(-1,-1)) / (4.0 * eps * eps)
    h_W   = (eval_W(1,1)   - eval_W(1,-1)   - eval_W(-1,1)   + eval_W(-1,-1))   / (4.0 * eps * eps)
    h_sym = (eval_gsym(1,1) - eval_gsym(1,-1) - eval_gsym(-1,1) + eval_gsym(-1,-1)) / (4.0 * eps * eps)
    ex_sym = th0 / (2.0 * math.cos(0.5 * th0))
    assert abs(h_geo - th0) < 1e-5 and abs(h_W - math.sin(th0)) < 1e-6 and abs(h_sym - ex_sym) < 1e-4
    print("  %8.5f | %+13.8f | %+13.8f | %+13.8f | %+13.8f | %+13.8f | %+13.8f" %
          (th0, h_geo, th0, h_W, math.sin(th0), h_sym, ex_sym), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
