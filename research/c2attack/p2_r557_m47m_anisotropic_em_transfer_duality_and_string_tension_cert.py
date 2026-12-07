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

rng = np.random.default_rng(5572026)
violations = 0

# ==============================================================================
# PART 1: EXACT TANH(F_tw/2) IDENTITY & 2r <= F_tw <= 2r/(1-r) SANDWICH
# ==============================================================================
max_tanh_err = 0.0
min_lb_slack = 1e9
min_ub_slack = 1e9
for _ in range(500):
    guard()
    zp = float(rng.uniform(1.0, 100.0))
    r  = float(rng.uniform(1e-6, 0.99))
    zm = zp * r
    z0 = zp + zm
    ztw = zp - zm
    ftw = -math.log(ztw / z0)
    err = abs(r - math.tanh(0.5 * ftw))
    max_tanh_err = max(max_tanh_err, err)
    lb_s = ftw - 2.0 * r
    ub_s = (2.0 * r / (1.0 - r)) - ftw
    min_lb_slack = min(min_lb_slack, lb_s)
    min_ub_slack = min(min_ub_slack, ub_s)
    if err > 1e-13 or lb_s < -1e-13 or ub_s < -1e-13:
        violations += 1

print("PART 1 (tanh(F_tw/2) & 2r<=F_tw<=2r/(1-r) sandwich): trials=500 tanh_err=%.3e lb_slack=%.3e ub_slack=%.3e viol=%d" %
      (max_tanh_err, min_lb_slack, min_ub_slack, violations))

# ==============================================================================
# PART 2: PSD LOG-CONVEXITY (2k-DOUBLING) & DIMENSION-FREE SPECTRAL-GAP DECAY
# ==============================================================================
max_logconv_viol = 0.0
max_decay_viol = 0.0
for _ in range(300):
    guard()
    dim_p = int(rng.integers(2, 18))
    dim_m = int(rng.integers(2, 18))
    lam_p = float(rng.uniform(1.0, 5.0))
    gap_r = float(rng.uniform(0.1, 0.95))
    lam_m = lam_p * gap_r
    m_el  = -math.log(gap_r)
    mu = np.concatenate([[lam_p], rng.uniform(0.0, lam_p, size=dim_p - 1)])
    nu = np.concatenate([[lam_m], rng.uniform(0.0, lam_m, size=dim_m - 1)])
    # Check Cauchy-Schwarz log-convexity: (sum a^(m+n))^2 <= (sum a^(2m)) * (sum a^(2n))
    for m_exp, n_exp in [(1, 2), (2, 3), (1, 4), (3, 5)]:
        for arr in [mu, nu]:
            lhs = float(np.sum(arr ** (m_exp + n_exp))) ** 2
            rhs = float(np.sum(arr ** (2 * m_exp))) * float(np.sum(arr ** (2 * n_exp)))
            if lhs > rhs * (1.0 + 1e-12):
                violations += 1
                max_logconv_viol = max(max_logconv_viol, lhs - rhs)
    # Check dimension-free exponential decay bound:
    # Z_-(L0+k) / Z_+(L0+k) <= (Z_-(L0) / lam_p^L0) * exp(-m_el * k)
    for L0 in [2, 4]:
        zp_L0 = float(np.sum(mu ** L0))
        zm_L0 = float(np.sum(nu ** L0))
        c_L0 = zm_L0 / (lam_p ** L0)
        for k in [1, 2, 4, 8]:
            zp_k = float(np.sum(mu ** (L0 + k)))
            zm_k = float(np.sum(nu ** (L0 + k)))
            ratio = zm_k / zp_k
            bound = c_L0 * math.exp(-m_el * k)
            if ratio > bound * (1.0 + 1e-12):
                violations += 1
                max_decay_viol = max(max_decay_viol, ratio - bound)

print("PART 2 (PSD log-convexity & dimension-free spectral decay): trials=300 viol=%d" % violations)

# ==============================================================================
# PART 3: TRANSVERSE x_2 MAGNETIC TRANSFER MATRIX SANDWICH & STRING TENSION DICHOTOMY
# ==============================================================================
for _ in range(300):
    guard()
    dim0 = int(rng.integers(2, 16))
    dimt = int(rng.integers(2, 16))
    a_max = float(rng.uniform(1.0, 5.0))
    b_max = a_max * float(rng.uniform(0.1, 0.999))
    m_mag = -math.log(b_max / a_max)
    alpha = np.concatenate([[a_max], rng.uniform(0.0, a_max, size=dim0 - 1)])
    beta_v = np.concatenate([[b_max], rng.uniform(0.0, b_max, size=dimt - 1)])
    for L2 in [2, 4, 8]:
        z0 = float(np.sum(alpha ** L2))
        ztw = float(np.sum(beta_v ** L2))
        if ztw >= z0:
            continue  # only check F_tw >= 0 sector (always holds in gauge theory)
        ftw = -math.log(ztw / z0)
        # Exact sandwich:
        # m_mag * L2 - ln(ztw / b_max^L2) <= F_tw(L2) <= m_mag * L2 + ln(z0 / a_max^L2)
        lb = m_mag * L2 - math.log(ztw / (b_max ** L2))
        ub = m_mag * L2 + math.log(z0 / (a_max ** L2))
        if ftw < lb - 1e-12 or ftw > ub + 1e-12:
            violations += 1

print("PART 3 (Transverse x_2 magnetic sandwich): trials=300 viol=%d" % violations)

# ==============================================================================
# PART 4: LIVE SU(2) vs COMPACT U(1) ELECTRIC-FLUX RATIO r_el = tanh(F_tw/2) COMPARISON
# ==============================================================================
# From R548 Vol I HK exact T_2^4 -> T_3^4 crossover data + R555 M4-7k compact U(1) lower bound:
su2_data = [
    (1.50, 1.3005, 0.1877),
    (2.00, 2.8183, 0.9906),
]
print("PART 4 (SU(2) Vol I HK vs Compact U(1) electric-flux ratio r_el = tanh(F_tw/2)):")
for beta, f2, f3 in su2_data:
    r2 = math.tanh(0.5 * f2)
    r3 = math.tanh(0.5 * f3)
    # Compact U(1) Coulomb phase: F_tw >= 2*beta (free Maxwell exact = 2*beta) -> r_el >= tanh(beta)
    r_u1 = math.tanh(beta)
    print("  beta=%.2f | SU(2) T_2^4->T_3^4: F_tw %.4f->%.4f, r_el %.4f->%.4f (drop %.2fx) | U(1) Coulomb r_el >= %.4f" %
          (beta, f2, f3, r2, r3, r2 / r3, r_u1))
    if not (r3 < r2 and r3 < r_u1):
        violations += 1

print("M4-7M VERDICT: %s (VIOLATIONS=%d)" % ("PASS" if violations == 0 else "FAIL", violations))
assert violations == 0, "VIOLATIONS DETECTED"
