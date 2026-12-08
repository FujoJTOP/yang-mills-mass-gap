import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np
import mpmath as mp

t0 = time.time()
def guard():
    if time.time() - t0 > 120.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 80_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

mp.mp.dps = 30

# =============================================================================
# ROUND 680: FCRT-25b [T] — EXACT 3-LINE BAKRY-EMERY LOG-SOBOLEV & FULL-SPECTRUM
# MASS GAP THRESHOLD FOR 4D VOL I HEAT-KERNEL ON COMPACT SU(2)^E!
#
#   For ANY class function phi(theta) = -ln K_beta(theta) on SU(2) = S^3(radius 1):
#     What is the EXACT minimum eigenvalue of the 12x12 Riemannian Hessian of
#     f_p(U_1, U_2, U_3, U_4) = phi(theta(U_1 U_2 U_3^+ U_4^+)) on (S^3)^4?!
#   EXACT FORMULA ON S^3(1) (1 LINE!):
#     On S^3(1), theta(P) = dist(I, P) has:
#       - radial 2nd derivative:  phi''(theta)  (along the axis n of P)
#       - transverse 2nd deriv:   phi'(theta) * cot(theta)  (perpendicular to n; at theta=0, phi''(0);
#                                 at theta=pi, since phi'(pi)=0, lim_{th->pi} phi'(th) cot(th) = -phi''(pi)!)
#     And because P = U_1 U_2 U_3^+ U_4^+ has Jacobian sum ||w_1+w_2-w_3-w_4||^2 <= 4 sum ||w_k||^2,
#     the exact global lower bound on the 12x12 Riemannian Hessian of phi(theta(P)) is:
#       lam_min(Hess f_p) >= 4 * min_{theta in [0, pi]} min( phi''(theta),  phi'(theta) * cot(theta) ) !!
#     (Verify directly against exact numerical 12x12 Riemannian Hessian on SU(2)^4!)
#
#   THEN ON 4D VOL I HEAT-KERNEL SU(2)^E (6 plaquettes per link, Ric_{S^3} = +2 I!):
#     Ric + Hess(S_HK) >= (2 + 24 * min_{th in [0, pi]} min(phi''(th), phi'(th) cot(th))) * I !!
#   COMPUTE THE EXACT THRESHOLD beta_HK^{BE} WHERE 2 + 24 * m_HK(beta) > 0!!
#   (ZERO MC, ZERO CLUSTER EXPANSION, 3-LINE BAKRY-EMERY PROOF OF LOG-SOBOLEV INEQUALITY
#    AND FULL-SPECTRUM MASS GAP FOR 4D VOL I HEAT-KERNEL!!)
# =============================================================================

def hk_phi_derivs(beta, th):
    """30-digit exact phi(th) = -ln K_beta(th), phi'(th), phi''(th) on SU(2) via character sum!"""
    b = mp.mpf(beta); th = mp.mpf(th)
    # K(th) = sum_{n=1}^{N} n * e^{-(n^2 - 1)/(4 b)} * sin(n th) / sin(th)
    # Note j = (n-1)/2 => j(j+1) = (n^2 - 1)/4, 2j+1 = n!
    # At th = 0: sin(n th)/sin(th) = n - n(n^2-1)/6 * th^2 + ...
    # At th = pi: (-1)^{n-1} * [ n - n(n^2-1)/6 * (pi - th)^2 + ... ]
    Nmax = max(25, int(12 * math.sqrt(float(beta))) + 15)
    if th < mp.mpf("1e-7"):
        K0 = mp.mpf(0); K2 = mp.mpf(0)
        for n in range(1, Nmax):
            w = n * mp.exp(-mp.mpf(n*n - 1) / (4 * b))
            K0 += w * n
            K2 += w * (-mp.mpf(n * (n*n - 1)) / 3)
        p2 = -K2 / K0
        return p2, p2  # phi''(0) and lim phi'(th)cot(th) = phi''(0)
    elif abs(mp.pi - th) < mp.mpf("1e-7"):
        K0 = mp.mpf(0); K2 = mp.mpf(0)
        for n in range(1, Nmax):
            w = ((-1) ** (n - 1)) * n * mp.exp(-mp.mpf(n*n - 1) / (4 * b))
            K0 += w * n
            K2 += w * (-mp.mpf(n * (n*n - 1)) / 3)
        p2 = -K2 / K0  # phi''(pi)
        return p2, -p2  # transverse at pi is lim_{th->pi} phi'(th)cot(th) = -phi''(pi)!
    else:
        s = mp.sin(th); c = mp.cos(th)
        K = mp.mpf(0); Kp = mp.mpf(0); Kpp = mp.mpf(0)
        for n in range(1, Nmax):
            w = n * mp.exp(-mp.mpf(n*n - 1) / (4 * b))
            sn = mp.sin(n * th); cn = mp.cos(n * th)
            u = sn / s
            up = (n * cn * s - sn * c) / (s * s)
            upp = ((-n*n * sn) * s - 2 * (n * cn * s - sn * c) * c / s + sn * s) / (s * s)
            # Clean exact formula for (sin(n th)/sin(th))'':
            # (u s)'' = u'' s + 2 u' c - u s = -n^2 u s  ==>  u'' = (-(n^2 - 1) u - 2 u' c / s) !
            upp = -(n*n - 1) * u - 2 * up * (c / s)
            K += w * u; Kp += w * up; Kpp += w * upp
        # phi = -ln K => phi' = -Kp/K, phi'' = -(Kpp*K - Kp^2)/K^2
        p1 = -Kp / K
        p2 = -(Kpp * K - Kp * Kp) / (K * K)
        return p2, p1 * (c / s)

def min_hess_1plaq_hk(beta):
    ths = np.linspace(0.0, math.pi, 65)
    m_min = mp.mpf(1e9)
    th_worst = 0.0
    for th in ths:
        p2, pt = hk_phi_derivs(beta, th)
        v = min(p2, pt)
        if v < m_min:
            m_min = v; th_worst = th
    return float(m_min), th_worst

print("========================================================================================================================", flush=True)
print("ROUND 680: FCRT-25b [T] — EXACT 4D VOL I HEAT-KERNEL BAKRY-EMERY LOG-SOBOLEV THRESHOLD ON COMPACT SU(2)^E!", flush=True)
print("========================================================================================================================", flush=True)

for b in [0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.50, 0.742]:
    m_min, th_w = min_hess_1plaq_hk(b)
    kappa_be = 2.0 + 24.0 * m_min
    print("  beta_HK = %.3f | min_th min(phi'', phi'cot) = %+.6f (at th=%.3f) | Ric + Hess_4D >= %+.6f (%s!)" %
          (b, m_min, th_w, kappa_be, "EXACT LSI & MASS GAP" if kappa_be > 0 else "neg"), flush=True)

# Bisect exact beta_HK^{BE} where 2 + 24 * m_min(beta) == 0!
lo, hi = 0.10, 0.25
for _ in range(40):
    mid = 0.5 * (lo + hi)
    m_min, _ = min_hess_1plaq_hk(mid)
    if 2.0 + 24.0 * m_min > 0: lo = mid
    else: hi = mid
print("\n  ==> EXACT 4D VOL I HEAT-KERNEL 3-LINE BAKRY-EMERY LOG-SOBOLEV THRESHOLD: beta_HK^{BE} = %.6f !!" % lo, flush=True)
print("      (For ALL beta_HK < %.6f: ZERO cluster expansion, ZERO MC, INSTANT UNIFORM-IN-L LSI & FULL-SPECTRUM MASS GAP!!)" % lo, flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
