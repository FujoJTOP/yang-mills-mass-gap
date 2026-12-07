import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 200000 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

rng = np.random.default_rng(5592026)
violations = 0

# ==============================================================================
# PART 1: EXACT 1D CHEBYSHEV-HYPERBOLIC DETERMINANT IDENTITIES (ALL L, ALL mu > 0)
# prod_{k=0}^{L-1} (4 sin^2(pi*k/L) + 4 sinh^2(mu/2)) == 4 sinh^2(L*mu/2)
# prod_{k=0}^{L-1} (4 sin^2(pi*(k+1/2)/L) + 4 sinh^2(mu/2)) == 4 cosh^2(L*mu/2)
# ==============================================================================
max_pbc_err = 0.0
max_apbc_err = 0.0
max_ratio_err = 0.0
for L in [2, 3, 4, 6, 8, 12, 16]:
    guard()
    k = np.arange(L, dtype=np.float64)
    s0 = 4.0 * (np.sin(math.pi * k / L) ** 2)
    sh = 4.0 * (np.sin(math.pi * (k + 0.5) / L) ** 2)
    for mu in [0.05, 0.2, 0.5, 1.0, 2.0]:
        lam = 4.0 * (math.sinh(0.5 * mu) ** 2)
        lpbc = float(np.sum(np.log(s0 + lam)))
        lapbc = float(np.sum(np.log(sh + lam)))
        exact_pbc = math.log(4.0 * (math.sinh(0.5 * L * mu) ** 2))
        exact_apbc = math.log(4.0 * (math.cosh(0.5 * L * mu) ** 2))
        e1 = abs(lpbc - exact_pbc) / max(1.0, abs(exact_pbc))
        e2 = abs(lapbc - exact_apbc) / max(1.0, abs(exact_apbc))
        # Ratio log: lapbc - lpbc == 2 * ln((1 + e^{-L*mu}) / (1 - e^{-L*mu}))
        r = math.exp(-L * mu)
        exact_diff = 2.0 * math.log((1.0 + r) / (1.0 - r))
        diff = lapbc - lpbc
        e3 = abs(diff - exact_diff) / max(1.0, abs(exact_diff))
        max_pbc_err = max(max_pbc_err, e1)
        max_apbc_err = max(max_apbc_err, e2)
        max_ratio_err = max(max_ratio_err, e3)
        # Check exact two-sided exponential bound: 4*r <= diff <= 4*r/(1-r)
        if e1 > 1e-12 or e2 > 1e-12 or e3 > 1e-12:
            violations += 1
        if diff < 4.0 * r - 1e-12 or diff > 4.0 * r / (1.0 - r) + 1e-12:
            violations += 1

print("PART 1 (1D Chebyshev-hyperbolic det identities & 4r<=dLogDet<=4r/(1-r)): pbc_err=%.2e apbc_err=%.2e ratio_err=%.2e viol=%d" %
      (max_pbc_err, max_apbc_err, max_ratio_err, violations))

# ==============================================================================
# PART 2: EXACT 4D MASSIVE AD-APBC vs PBC EXPONENTIAL COLLAPSE UNDER MASS GAP m > 0
# ==============================================================================
print("PART 2 (4D massive Ad-APBC vs PBC log-det collapse at m = 0.50 & m = 1.00 across L = 4..12):")
for m_mass in [0.50, 1.00]:
    m2 = m_mass * m_mass
    mu0 = 2.0 * math.asinh(0.5 * m_mass)
    for L in [4, 6, 8, 10, 12]:
        guard()
        n = np.arange(L, dtype=np.float64)
        s0 = 4.0 * (np.sin(math.pi * n / L) ** 2)
        sh = 4.0 * (np.sin(math.pi * (n + 0.5) / L) ** 2)
        l0 = s0[:, None, None, None] + s0[None, :, None, None] + s0[None, None, :, None] + s0[None, None, None, :] + m2
        l1 = s0[:, None, None, None] + sh[None, :, None, None] + s0[None, None, :, None] + s0[None, None, None, :] + m2
        l2 = sh[:, None, None, None] + s0[None, :, None, None] + s0[None, None, :, None] + s0[None, None, None, :] + m2
        l3 = sh[:, None, None, None] + sh[None, :, None, None] + s0[None, None, :, None] + s0[None, None, None, :] + m2
        # Channel a=1: exact 0.5*(ln det(l1) - ln det(l0)) <= 2 * L^3 * e^{-mu0*L} / (1 - e^{-mu0*L})
        d1 = 0.5 * float(np.sum(np.log(l1)) - np.sum(np.log(l0)))
        d2 = 0.5 * float(np.sum(np.log(l2)) - np.sum(np.log(l0)))
        d3 = 0.5 * float(np.sum(np.log(l3)) - np.sum(np.log(l0)))
        d_tot = d1 + d2 + d3
        r0 = math.exp(-mu0 * L)
        ub_1 = 2.0 * (L ** 3) * r0 / (1.0 - r0)
        # Note for channel 3: APBC in BOTH x_0 and x_1 -> apply APBC step twice (x_0 then x_1) => <= 2 * ub_1!
        # Wait: check d3 <= d1 + d2 (even tighter: d3 <= ub_1 * 2)!
        ub_tot = 4.0 * ub_1
        if d1 < -1e-12 or d1 > ub_1 + 1e-12 or d_tot > ub_tot + 1e-12:
            violations += 1
        print("  m=%.2f L=%2d | d1=%.3e d3=%.3e d_tot=%.3e <= ub_tot=%.3e (mu0=%.4f)" %
              (m_mass, L, d1, d3, d_tot, ub_tot, mu0))

print("M4-7O VERDICT: %s (VIOLATIONS=%d)" % ("PASS" if violations == 0 else "FAIL", violations))
assert violations == 0, "VIOLATIONS DETECTED"
