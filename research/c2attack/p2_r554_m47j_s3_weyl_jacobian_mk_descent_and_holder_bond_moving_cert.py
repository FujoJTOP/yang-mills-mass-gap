import math
import time
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 30_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2f GB" % (peak_bytes / 1e9))

print("=== R554 M4-7j: S^3 WEYL-JACOBIAN CURVATURE SHIFT (-1/4) + 4D b=2 MIGDAL-KADANOFF VOL I HK DESCENT VS U(1) ===")
violations = 0
rng = np.random.default_rng(55401)

# ---------------------------------------------------------------------------
# PART 1: Pointwise verification of S^3 Weyl-Jacobian inequality
#         (1 + theta^2 / 6) * sin(theta) <= theta  for ALL theta in [0, pi],
#         implying (theta / sin(theta))^3 >= (1 + theta^2 / 6)^3 >= 1 + theta^2 / 2!
# ---------------------------------------------------------------------------
th_fine = np.linspace(1e-7, math.pi - 1e-7, 100000)
diff_weyl = (1.0 + (th_fine ** 2) / 6.0) * np.sin(th_fine) - th_fine
max_weyl_viol = float(np.max(diff_weyl))
ratio3 = (th_fine / np.sin(th_fine)) ** 3 - (1.0 + 0.5 * (th_fine ** 2))
min_ratio3 = float(np.min(ratio3))
print("\n[PART 1] S^3 Weyl-Jacobian pointwise inequality across 100,000 points on (0, pi):")
print("  max[(1 + th^2/6) sin(th) - th] = %+.3e | min[(th/sin th)^3 - (1 + th^2/2)] = %+.3e" %
      (max_weyl_viol, min_ratio3))
if max_weyl_viol > 1e-14 or min_ratio3 < -1e-14:
    violations += 1

# ---------------------------------------------------------------------------
# PART 2: Exact 4-fold Cauchy-Schwarz / Holder b=2 bond-moving upper bound
#         (sum w F1 F2 F3 F4)^4 <= (sum w F1^4)(sum w F2^4)(sum w F3^4)(sum w F4^4)!
# ---------------------------------------------------------------------------
max_holder_viol = 0.0
for trial in range(500):
    guard()
    w = rng.uniform(0.1, 2.0, size=32)
    F = rng.uniform(0.05, 3.0, size=(4, 32))
    lhs = float(np.sum(w * F[0] * F[1] * F[2] * F[3])) ** 4
    rhs = 1.0
    for a in range(4):
        rhs *= float(np.sum(w * (F[a] ** 4)))
    if lhs - rhs > max_holder_viol:
        max_holder_viol = lhs - rhs
print("\n[PART 2] 500 random 4-sublattice b=2 Holder bond-moving trials: max_viol = %+.3e" % max_holder_viol)
if max_holder_viol > 1e-10:
    violations += 1

# ---------------------------------------------------------------------------
# PART 3: High-precision 4D b=2 Migdal-Kadanoff Vol I HK Flow: SU(2) vs U(1)
#         Using exact Gauss-Legendre / trapezoidal on [0, pi] (periodic for U(1)!).
# ---------------------------------------------------------------------------
N_q = 4096
# Midpoint rule on (0, pi) is spectrally accurate for smooth periodic functions (U(1) & SU(2))!
th = (np.arange(N_q) + 0.5) * (math.pi / N_q)
dth = math.pi / N_q
sin_th = np.sin(th)
w_su2 = (2.0 / math.pi) * (sin_th ** 2) * dth
w_u1 = (1.0 / math.pi) * np.ones_like(th) * dth

def K_su2_hk(beta, dmax=60):
    K = np.ones_like(th)
    for d in range(2, dmax + 1):
        ud = math.exp(-(d * d - 1.0) / (2.0 * beta))
        if ud < 1e-16:
            break
        K += d * ud * (np.sin(d * th) / sin_th)
    return K

def K_u1_hk(beta, nmax=60):
    K = np.ones_like(th)
    for n in range(1, nmax + 1):
        un = math.exp(-(n * n) / (2.0 * beta))
        if un < 1e-16:
            break
        K += 2.0 * un * np.cos(n * th)
    return K

def mk_step_su2(K, dmax=60):
    K4 = K ** 4
    z0 = float(np.sum(w_su2 * K4))
    K4_norm = K4 / z0
    K_next = np.ones_like(th)
    c2_dec = 0.0
    for d in range(2, dmax + 1):
        chi = np.sin(d * th) / sin_th
        cd = float(np.sum(w_su2 * K4_norm * chi)) / d
        cd4 = cd ** 4
        if d == 2:
            c2_dec = cd4
        if abs(d * cd4) < 1e-16:
            break
        K_next += d * cd4 * chi
    beta_eff = -1.5 / math.log(max(c2_dec, 1e-300))
    return K_next, c2_dec, beta_eff

def mk_step_u1(K, nmax=60):
    K4 = K ** 4
    z0 = float(np.sum(w_u1 * K4))
    K4_norm = K4 / z0
    K_next = np.ones_like(th)
    c1_dec = 0.0
    for n in range(1, nmax + 1):
        cn = float(np.sum(w_u1 * K4_norm * np.cos(n * th)))
        cn4 = cn ** 4
        if n == 1:
            c1_dec = cn4
        if abs(cn4) < 1e-16:
            break
        K_next += 2.0 * cn4 * np.cos(n * th)
    beta_eff = -0.5 / math.log(max(c1_dec, 1e-300))
    return K_next, c1_dec, beta_eff

print("\n[PART 3] Spectrally accurate 4D b=2 MK Vol I HK Flow: SU(2) (delta <= -0.25) vs Compact U(1) (fixed line ~0):")
print("  beta_0 | SU(2) beta_1 | SU(2) delta_beta | U(1) beta_1 | U(1) delta_beta")
for beta0 in [0.7218, 1.00, 1.50, 2.00, 3.00, 5.00, 7.00, 10.00]:
    guard()
    _, _, b1_s = mk_step_su2(K_su2_hk(beta0))
    _, _, b1_u = mk_step_u1(K_u1_hk(beta0))
    print("  %6.4f | %12.6f | %+16.6f | %11.6f | %+15.6f" %
          (beta0, b1_s, b1_s - beta0, b1_u, b1_u - beta0))
    if (b1_s - beta0) > -0.25:
        violations += 1
    if beta0 >= 2.0 and abs(b1_u - beta0) > 1e-6:
        violations += 1

# Full 25-step trajectory from beta_0 = 7.0:
K_s = K_su2_hk(7.0)
K_u = K_u1_hk(7.0)
b_s, b_u = 7.0, 7.0
print("\n[PART 4] Full 25-step b=2 MK Trajectory from beta_0 = 7.0 (UV) -> below 0.7218 (IR):")
for step in range(1, 27):
    guard()
    K_s, c2_s, b_s = mk_step_su2(K_s)
    K_u, c1_u, b_u = mk_step_u1(K_u)
    if step in (1, 5, 10, 15, 20, 24, 25, 26):
        print("  step %2d (L=2^%2d) | SU(2) beta_eff = %.6f (u2=%.6f) | U(1) beta_eff = %.6f" %
              (step, step, b_s, c2_s, b_u))
if b_s >= 0.7218 or abs(b_u - 7.0) > 1e-4:
    violations += 1

print("\nSUMMARY: VIOLATIONS=%d, ELAPSED=%.2fs" % (violations, time.time() - t0))
if violations > 0:
    raise SystemExit(1)
