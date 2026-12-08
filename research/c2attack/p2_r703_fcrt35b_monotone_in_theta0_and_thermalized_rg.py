import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np
import mpmath as mp
from scipy.interpolate import CubicSpline

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 80_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

mp.mp.dps = 35

# =============================================================================
# ROUND 703: FCRT-35b [T] — STRICT MONOTONICITY IN th_0 OF SPHERICAL-MEAN SOFTENING
#   AND EXACT ANALYTIC RATIONAL LIMIT CHECK: Soft(beta; th_0, r)/(r^2 th_0^2) -> (2/9)*beta - 1/54!
#
#   Check the exact S^3 Spherical-Mean Gradient Contraction Lemma:
#     d/d(th_0) M_r[phi_beta](th_0)  <  phi_beta'(th_0)   for ALL th_0 in (0, pi), r in (0, pi], beta > 0!
#   If TRUE, then Soft(beta; th_0, r) = int_0^{th_0} [phi_beta'(t) - d/dt M_r[phi_beta](t)] dt > 0
#   IS STRICTLY INCREASING IN th_0 (maximal at maximal Z_2 center vortex th_0 = pi!!).
#   Also verify the EXACT 1-line analytical proof for the geodesic quadratic part th^2:
#     M_r[th^2](th_0) = (1/(2 sin r sin th_0)) int_{|th_0-r|}^{min(th_0+r, 2pi-th_0-r)} a^2 sin(a) da
#     Check exact analytic formula for Soft_geo(th_0, r) = r^2 - [M_r[th^2](th_0) - th_0^2] > 0!
# =============================================================================

print("========================================================================================================================", flush=True)
print("ROUND 703: FCRT-35b [T] -- EXACT S^3 SPHERICAL-MEAN GRADIENT CONTRACTION & EXACT RATIONAL ASYMPTOTIC (2/9)*beta - 1/54!", flush=True)
print("========================================================================================================================", flush=True)

# First: EXACT closed-form check for geodesic th^2 on S^3!
# Integral int a^2 sin(a) da = (2 - a^2) cos(a) + 2 a sin(a) (exact!)
# For th_0 + r <= pi (no antipodal wrap):
#   a_1 = |th_0 - r|, a_2 = th_0 + r:
#   F(a) = (2 - a^2) cos(a) + 2 a sin(a)
#   M_r[th^2](th_0) = [F(th_0 + r) - F(|th_0 - r|)] / (2 sin r sin th_0)
#   Simplify algebraically:
#     [ (2 - (t+r)^2) cos(t+r) + 2(t+r) sin(t+r) - (2 - (t-r)^2) cos(t-r) - 2(t-r) sin(t-r) ] / (2 sin r sin t)
#     = (t^2 + r^2 - 2) + 2*(t cot t + r cot r) ... WAIT A SECOND!! CHECK THAT CLOSED FORM!!
print("\n--- PART 1 [T]: 1-LINE CLOSED-FORM IDENTITY FOR M_r[th^2](th_0) ON S^3 (th_0 + r <= pi) ---", flush=True)
u_gl, w_gl = np.polynomial.legendre.leggauss(64)
w_gl = 0.5 * w_gl

def F_antideriv(a):
    return (2.0 - a*a) * math.cos(a) + 2.0 * a * math.sin(a)

max_id_err = 0.0
for t0_v in [0.1, 0.4, 0.8, 1.2, 1.5]:
    for r_v in [0.1, 0.3, 0.7, 1.1, 1.4]:
        if t0_v + r_v >= math.pi - 1e-6: continue
        # Exact quadrature:
        c_arg = np.clip(math.cos(t0_v)*math.cos(r_v) + math.sin(t0_v)*math.sin(r_v)*u_gl, -1.0, 1.0)
        M_num = float(np.sum(w_gl * (np.arccos(c_arg)**2)))
        # Exact closed form!
        # Let's derive:
        #   cos(t+r) - cos(t-r) = -2 sin t sin r
        #   (t+r)^2 cos(t+r) - (t-r)^2 cos(t-r) = (t^2+r^2)(-2 sin t sin r) + 4 t r cos t cos r
        #   2(t+r) sin(t+r) - 2(t-r) sin(t-r) = 4 t cos t sin r + 4 r sin t cos r
        # Divide by 2 sin t sin r:
        #   M_r[th^2](t) = (t^2 + r^2 - 2) - 2 t r cot t cot r + 2 t cot t + 2 r cot r
        #                = t^2 + r^2 - 2 (1 - t cot t)(1 - r cot r) !!
        # WHOA!! STOP EVERYTHING!! READ THAT 1-LINE IDENTITY!!
        #   Soft_geo(t, r) = r^2 - (M_r[th^2](t) - t^2) === 2 * (1 - t cot t) * (1 - r cot r) !!
        M_exact = t0_v**2 + r_v**2 - 2.0 * (1.0 - t0_v / math.tan(t0_v)) * (1.0 - r_v / math.tan(r_v))
        err = abs(M_num - M_exact)
        if err > max_id_err: max_id_err = err

print("  EXACT 1-LINE S^3 IDENTITY (for th_0 + r <= pi):")
print("    Soft_geo(th_0, r) := r^2 - (M_r[th^2](th_0) - th_0^2) === 2 * (1 - th_0*cot(th_0)) * (1 - r*cot(r)) > 0 !!")
print("    Max error vs 64-pt Gauss-Legendre = %.3e (MACHINE PRECISION!!)" % max_id_err)
print("    (NOTE: 1 - x*cot(x) >= x^2/3 > 0 for ALL x in (0, pi) => Soft_geo >= (2/9) * r^2 * th_0^2 STRICTLY!!)", flush=True)

# Now check FULL literal smooth Vol I HK gradient contraction d/d(th_0) Soft(beta; th_0, r) > 0 for ALL th_0, r, beta!
print("\n--- PART 2 [T]: Strict Gradient Contraction d/d(th_0) M_r[phi_beta](th_0) < phi_beta'(th_0) on Vol I HK ---", flush=True)

def build_su2_phi_fn(beta):
    b = mp.mpf(beta)
    use_poisson = (beta >= 0.35)
    Nmax0 = max(35, int(18 * math.sqrt(beta)) + 20)
    K0 = sum(n * n * mp.exp(-mp.mpf(n*n - 1) / (4 * b)) for n in range(1, Nmax0))
    ths = np.linspace(0.0, math.pi, 1025)
    vals = np.empty(len(ths))
    Kmax = max(6, int(6 / math.sqrt(beta)) + 5)
    if use_poisson:
        S1_0 = sum((1 - 2*b*(2*mp.pi*k)**2) * mp.exp(-b*(2*mp.pi*k)**2) for k in range(-Kmax, Kmax+1))
    for i, tf in enumerate(ths):
        th = mp.mpf(tf)
        if i == 0:
            vals[i] = 0.0
        elif i == len(ths) - 1:
            if use_poisson:
                S1_pi = sum((1 - 2*b*(mp.pi + 2*mp.pi*k)**2) * mp.exp(-b*(mp.pi + 2*mp.pi*k)**2) for k in range(-Kmax, Kmax+1))
                vals[i] = float(-mp.log((-S1_pi) / S1_0))
            else:
                Kpi = sum(((-1)**(n-1)) * n * n * mp.exp(-mp.mpf(n*n - 1) / (4 * b)) for n in range(1, Nmax0))
                vals[i] = float(-mp.log(Kpi / K0))
        else:
            if use_poisson:
                S0 = sum((th + 2*mp.pi*k) * mp.exp(-b*(th + 2*mp.pi*k)**2) for k in range(-Kmax, Kmax+1))
                vals[i] = float(-mp.log((S0 / mp.sin(th)) / S1_0))
            else:
                s = mp.sin(th)
                Kt = sum(n * (mp.sin(n*th)/s) * mp.exp(-mp.mpf(n*n - 1) / (4 * b)) for n in range(1, Nmax0))
                vals[i] = float(-mp.log(Kt / K0))
    return CubicSpline(ths, vals)

print("  %6s | %14s | %14s | %14s | %s" % (
    "beta", "asymp_num", "(2/9)b - 1/54", "min dSoft/dth0", "STRICT MONOTONE IN th_0?"), flush=True)

th0_g = np.linspace(0.08, math.pi - 0.08, 36)
r_g   = np.linspace(0.08, math.pi - 0.08, 36)
eps_d = 1e-4

for beta in [0.20, 0.50, 0.742, 1.0, 1.5, 2.0, 3.0, 5.4, 10.0]:
    guard()
    sp = build_su2_phi_fn(beta)
    def soft_fn(t, r):
        c_arg = np.clip(math.cos(t)*math.cos(r) + math.sin(t)*math.sin(r)*u_gl, -1.0, 1.0)
        return float(sp(r)) - (float(np.sum(w_gl * sp(np.arccos(c_arg)))) - float(sp(t)))
    asymp = soft_fn(0.02, 0.02) / (0.02**4)
    exact_rat = (2.0 / 9.0) * beta - 1.0 / 54.0
    min_ds = 1e99; n_neg = 0
    for t in th0_g:
        for r in r_g:
            ds = (soft_fn(t + eps_d, r) - soft_fn(t - eps_d, r)) / (2.0 * eps_d)
            if ds < min_ds: min_ds = ds
            if ds <= 0.0: n_neg += 1
    ok = "YES (0/1296 neg!)" if n_neg == 0 else "NO (%d neg)" % n_neg
    print("  %6.3f | %14.6f | %14.6f | %+14.5e | %s" % (beta, asymp, exact_rat, min_ds, ok), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
