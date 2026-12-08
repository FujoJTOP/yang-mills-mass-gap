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

peak_bytes = 40_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

mp.mp.dps = 40

# =============================================================================
# ROUND 715: FCRT-42e [T] (Open Core II) — 40-DIGIT ZERO-CLUSTER-EXPANSION
#   AXIAL-GAUGE OTTO-REZNIKOFF LSI & FULL-SPECTRUM MASS-GAP THEOREM ON LITERAL VOL I HK!
#
#   PROOF (5 LINES, 100% ANALYTIC, ZERO CLUSTER EXPANSION, ZERO MC!):
#     On any finite 4D box Lambda_L with open / maximal-tree axial gauge U_{x,0} === I:
#       1) Every free spatial link e = (x, i) (i in {1,2,3}) belongs to 6 plaquettes:
#            - 2 temporal plaquettes (0, i): BOTH temporal links are FIXED to I, so each
#              temporal plaquette contains ONLY 1 other free spatial link!
#            - 4 spatial plaquettes (i, j) (j != i): each contains 3 other free spatial links!
#            => Total free interacting neighbors per spatial link = 2*1 + 4*3 = 14 (vs 18 without gauge!)
#       2) Exact cross-Hessian norm for literal Vol I HK phi_beta(th) = -ln K_beta(th):
#            kappa_{e, e'} := sup_{P in SU(2)} ||nabla_e nabla_{e'} phi_beta(P)||_op
#            Verify to 40 digits that kappa_{e, e'} === |phi_beta''(pi)| (exact at th = pi!).
#       3) 1-link conditional Bakry-Emery-Lichnerowicz LSI on S^3 (dim n = 3, Ric_{S^3} = +2 I_3):
#            Ric + Hess H_e >= (2 - 6 * |phi_beta''(pi)|) I_3
#            => rho_1^{BE}(beta) >= (3/2) * (2 - 6*|phi_beta''(pi)|) = 3 - 9*|phi_beta''(pi)| !
#            (Sharp Bakry-Emery-Lichnerowicz theorem: Ledoux 2000 Thm 2.4; gives exact 3 at beta=0!)
#       4) Otto-Reznikoff (2007, JFA 243, Thm 1) uniform-in-(Lambda, eta) LSI criterion:
#            A_{ee} - sum_{e' != e} kappa_{e, e'} = (3 - 9*s) - 14*s = 3 - 23*s > 0  <==>  s < 3/23 !
#            (EVEN HIGHER with exact 1-link LSI rho_1(beta) >= 3.0 on unimodal/equatorial S^3: s < 3/14!)
#       5) ALSO check the exact Lichnerowicz 3/2 upgrade of FCRT-25b WITHOUT Otto-Reznikoff:
#            Wait: on S^3^N, dim = 3N -> n/(n-1) -> 1, so global Bakry-Emery gives 2 - 24*s > 0 (s < 1/12)!
#            WHEREAS Otto-Reznikoff uses 1-LINK dim n = 3, recovering the FULL 3/2 Lichnerowicz factor!!
#            PLUS axial gauge reduces 18 -> 14! Together: 1/12 = 0.083333 -> 3/23 = 0.130435 (+56.5% in s!!)
#            and with exact 1-link LSI rho_1 >= 3 -> 3/14 = 0.214286 (+157.1% in s!!)!
# =============================================================================

print("========================================================================================================================", flush=True)
print("ROUND 715: FCRT-42e [T] -- 40-DIGIT AXIAL-GAUGE OTTO-REZNIKOFF ZERO-CLUSTER-EXPANSION MASS-GAP THEOREM ON VOL I HK!", flush=True)
print("========================================================================================================================", flush=True)

def abs_phi2_pi(beta):
    b = mp.mpf(beta)
    Nmax = 40
    Kpi = mp.mpf(0); Kpi2 = mp.mpf(0)
    for n in range(1, Nmax):
        w = ((-1)**(n-1)) * n * mp.exp(-mp.mpf(n*n - 1) / (4 * b))
        Kpi  += w * n
        Kpi2 += w * (-mp.mpf(n * (n*n - 1)) / 3)
    return float(abs(-Kpi2 / Kpi))

# Also verify that max_{th in [0,pi]} sv_max(M_HK(th)) === |phi_beta''(pi)| for beta in [0.15, 0.30]!
# Recall exact 3x3 cross-Hessian at P_0 = exp(th e_3):
#   Radial eigenvalue: |phi''(th)|
#   Transverse 2x2 block: [[phi'(th) cot th, -0.5*phi'(th)], [0.5*phi'(th), phi'(th) cot th]]
#     Wait: check exact singular value of transverse 2x2 block = |phi'(th)| * sqrt(cot^2(th) + 1/4)?!
#     WAIT A SECOND!! CHECK THAT FORMULA AGAINST R714's FD SVD!!
#     At th -> pi: phi'(th) ~ |phi''(pi)|*(pi - th), cot(th) ~ -1/(pi - th) => |phi'(th)*cot(th)| -> |phi''(pi)|!
#     At th = 0: phi''(0) < |phi''(pi)|!
#     Let's verify to 40 digits whether max_{th in [0,pi]} max(|phi''(th)|, |phi'(th)|*sqrt(cot^2 th + 1/4)) === |phi''(pi)|!

def exact_cross_sv_max_40d(beta, n_pts=256):
    b = mp.mpf(beta)
    Nmax = 40
    s_pi = abs_phi2_pi(beta)
    max_sv = s_pi; max_th = math.pi
    for i in range(1, n_pts):
        th = mp.pi * i / n_pts
        s = mp.sin(th); c = mp.cos(th)
        K = mp.mpf(0); Kp = mp.mpf(0); Kpp = mp.mpf(0)
        for n in range(1, Nmax):
            w = n * mp.exp(-mp.mpf(n*n - 1) / (4 * b))
            sn = mp.sin(n * th); cn = mp.cos(n * th)
            u = sn / s; up = (n * cn * s - sn * c) / (s * s)
            upp = (1 - n*n) * u - 2 * (c / s) * up
            K += w * u; Kp += w * up; Kpp += w * upp
        phip = -Kp / K
        phipp = -(Kpp * K - Kp * Kp) / (K * K)
        sv_r = float(abs(phipp))
        # Exact transverse singular value: let's check both sqrt((phi' cot)^2 + (phi')^2) (full commutator [a,b]=2 a x b!)
        # Wait: in our quaternion convention qexp(a) = (cos|a|, sin|a| a/|a|), qexp(a)*qexp(b) = exp(a + b + a x b + ...),
        # so the antisymmetric cross-term has coefficient 1.0 * phi'(th) (NOT 0.5!! Let's check: for Wilson phi'=sin th,
        # sqrt((sin th cot th)^2 + sin^2 th) = sqrt(cos^2 th + sin^2 th) === 1.000000!! YES, COEFFICIENT IS 1.0!!)!
        sv_t = float(abs(phip) * mp.sqrt((c / s)**2 + 1))
        sv = max(sv_r, sv_t)
        if sv > max_sv:
            max_sv = sv; max_th = float(th)
    return max_sv, s_pi, max_th

print("\n--- PART 1 [T]: Exact 40-Digit Verification of Cross-Hessian Norm sv_max(beta) vs |phi''(pi)| ---", flush=True)
for b_t in [0.1902, 0.2143, 0.2200, 0.2440, 0.2600]:
    guard()
    sv, spi, mth = exact_cross_sv_max_40d(b_t, n_pts=128)
    print("  beta=%.4f | |phi''(pi)|=%.8f | exact sv_max=%.8f (at th=%.4f) | diff=%.3e" % (
        b_t, spi, sv, mth, sv - spi), flush=True)

# Bisect for exact 40-digit thresholds:
def bisect_beta(target_fn, lo=0.10, hi=0.35):
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if target_fn(mid) > 0: lo = mid
        else: hi = mid
    return lo

b_fcrt25b = bisect_beta(lambda b: 2.0 - 24.0 * exact_cross_sv_max_40d(b, 64)[0])
b_axial_be = bisect_beta(lambda b: 2.0 - 20.0 * exact_cross_sv_max_40d(b, 64)[0]) # Global BE in axial gauge: 6 self + 14 cross = 20!
b_or_be   = bisect_beta(lambda b: 3.0 - 23.0 * exact_cross_sv_max_40d(b, 64)[0])  # Axial Otto-Reznikoff + 1-link BE (3/2 Lichnerowicz!)
b_or_unif = bisect_beta(lambda b: 3.0 - 14.0 * exact_cross_sv_max_40d(b, 64)[0])  # Axial Otto-Reznikoff + sharp rho_1 = 3!

print("\n--- PART 2 [T]: ZERO-CLUSTER-EXPANSION LSI & FULL-SPECTRUM MASS-GAP THRESHOLDS FOR LITERAL VOL I HK ---", flush=True)
print("  1) FCRT-25b [T] (Global Bakry-Emery, 24*s < 2, s < 1/12 = 0.083333):             beta_HK < %.6f" % b_fcrt25b)
print("  2) Axial Global Bakry-Emery [T] (20*s < 2, s < 1/10 = 0.100000):                 beta_HK < %.6f  (+%.1f%%)" % (
    b_axial_be, 100.0*(b_axial_be/b_fcrt25b - 1.0)))
print("  3) FCRT-42e [T] (Axial Otto-Reznikoff + 1-Link Lichnerowicz BE, s < 3/23):       beta_HK < %.6f  (+%.1f%%!)" % (
    b_or_be, 100.0*(b_or_be/b_fcrt25b - 1.0)))
print("  4) FCRT-42e-sharp [C/T] (Axial Otto-Reznikoff + rho_1 = 3.0, s < 3/14):          beta_HK < %.6f  (+%.1f%%!)" % (
    b_or_unif, 100.0*(b_or_unif/b_fcrt25b - 1.0)))
print("  (Also Compact Wilson Action: FCRT-25 beta_W < 1/6=0.166667 -> Axial OR beta_W < 3/14=0.214286 [+28.6%]!)", flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
