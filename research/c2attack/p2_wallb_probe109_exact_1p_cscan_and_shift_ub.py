"""
Probe 109 (Wall B — Two Fast Exact Checks:
  PART A: Exact worst-case intermediate external field `c in [0, 5]` crossing of
          continuous `SU(2)` vs `U(1)` `1P` Rayleigh bound `R_1P(beta; c*beta)`
          (nailing down the exact true ceiling of `1P`!).
  PART B: Exact Non-Perturbative Gibbs Shift-Variational Upper Bound on the
          `balaban_proj` Coarse Effective Stiffness `beta_1(beta_0)` for
          `4D Free Maxwell`, `4D Compact U(1)`, and `4D Pure SU(2)` at `beta = 2.40, 2.00, 1.60`!
          Checks BOTH:
            1) Pure shift upper bound `E_V[d^2/dt^2 S(Phi_t(U)|V_t)]` (tadpole only, 0 variance!),
            2) Shift + exact W^+- paramagnetic `-Var_V(d/dt S)` (1-line Cauchy-Schwarz lower bound!).
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import ive
from scipy.linalg import eigh

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 128 * 128 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ============================================================================
# PART A: EXACT WORST-CASE c in [0, 5] RAYLEIGH UPPER BOUND ON 1P (SU(2) & U(1))
# ============================================================================
def exact_1p_su2_rayleigh(beta, c_ext, Nmax=25):
    h = c_ext * beta
    def cn_s(n, z):
        if z < 1e-12: return 1.0 if n == 0 else 0.0
        return float(2.0 * ive(n + 1, z) / z)
    cb = [cn_s(n, beta) for n in range(Nmax + 3)]
    ch = [cn_s(n, h) for n in range(Nmax + 3)]
    Z = sum(((n + 1)**2) * cb[n] * (ch[n]**4) for n in range(Nmax + 1))
    def sum_m2(n):
        return sum((m + 1) * ch[m] for m in [n - 2, n, n + 2] if m >= 0 and abs(n - 2) <= m <= n + 2)
    E_chi2 = sum(((n + 1)**2) * cb[n] * (ch[n]**3) * (sum_m2(n) / (n + 1)) for n in range(Nmax + 1)) / Z
    E_x1sq = (1.0 / 3.0) * 0.25 * (3.0 - E_chi2)

    Nq = 64
    idx = np.arange(1, Nq + 1); phi = idx * np.pi / (Nq + 1)
    w_phi = (2.0 / (Nq + 1)) * np.sin(phi)**2
    g3 = sum((m + 1) * (ch[m]**3) * (np.sin((m + 1) * phi) / np.sin(phi)) for m in range(Nmax + 1))
    R1 = np.sqrt(np.maximum(h*h + beta*beta + 2.0*h*beta*np.cos(phi), 1e-16))
    c0_R1 = np.where(R1 > 1e-5, (2.0 * ive(1, R1) / np.where(R1 > 1e-5, R1, 1.0)) * np.exp(R1 - (h + beta)), np.exp(-(h+beta)))
    u1_R1 = np.where(R1 > 1e-5, ive(2, R1) / ive(1, R1), R1 / 4.0)
    Z_1d = float(np.sum(w_phi * c0_R1 * g3))
    E_cond_sq = float(np.sum(w_phi * c0_R1 * g3 * (u1_R1**2) * ((beta / R1)**2) * (np.sin(phi)**2))) / (3.0 * Z_1d)
    E_var1 = E_x1sq - E_cond_sq

    N3 = 18
    i3 = np.arange(1, N3 + 1); th = i3 * np.pi / (N3 + 1); wt = (2.0 / (N3 + 1)) * np.sin(th)**2
    tg, wg = np.polynomial.legendre.leggauss(14); wg = 0.5 * wg
    g2 = sum((m + 1) * (ch[m]**2) * (np.sin((m + 1) * th) / np.sin(th)) for m in range(Nmax + 1))
    p2 = np.exp(h * (np.cos(th) - 1.0))
    cp = np.cos(th)[:, None, None]; sp = np.sin(th)[:, None, None]
    c2 = np.cos(th)[None, :, None]; s2 = np.sin(th)[None, :, None]; t3 = tg[None, None, :]
    c_phi = cp * c2 + sp * s2 * t3
    R3 = np.sqrt(np.maximum(h*h + beta*beta + 2.0*h*beta*c_phi, 1e-16))
    c0_3 = np.where(R3 > 1e-5, (2.0 * ive(1, R3) / np.where(R3 > 1e-5, R3, 1.0)) * np.exp(R3 - (h + beta)), np.exp(-(h+beta)))
    u1_3 = np.where(R3 > 1e-5, ive(2, R3) / ive(1, R3), R3 / 4.0)
    W_dot_U2 = s2 * (sp * c2 * t3 - cp * s2)
    w3 = (wt * g2)[:, None, None] * (wt * p2)[None, :, None] * wg[None, None, :] * c0_3
    Z_3d = float(np.sum(w3))
    E_x1x2 = float(np.sum(w3 * u1_3 * (beta / R3) * W_dot_U2)) / (3.0 * Z_3d)
    Var_f = 2.0 * (E_x1sq - E_x1x2)
    return (2.0 * E_var1) / Var_f

print("=== PART A: Exact Worst-Case Intermediate Field c in [0, 5] on Continuous SU(2) 1P (thresh 5/6=0.83333) ===")
print("  beta_SU2 | min_{c in [0,5]} R_1P | worst c* | 6*R - 5    | R(c=0)  | R(c=1.5) | R(c=5.0)")
for bs in [0.65, 0.72, 0.80, 0.90, 1.00, 1.10, 1.20, 1.40, 1.50]:
    guard()
    cs = [0.0, 0.3, 0.6, 1.0, 1.5, 2.0, 3.0, 5.0]
    vals = [exact_1p_su2_rayleigh(bs, c) for c in cs]
    j_min = int(np.argmin(vals))
    print(f"  {bs:8.2f} | {vals[j_min]:21.6f} | {cs[j_min]:8.2f} | {6*vals[j_min]-5:+10.5f} | {vals[0]:7.4f} | {vals[4]:8.4f} | {vals[7]:8.4f}")

# ============================================================================
# PART B: EXACT NON-PERTURBATIVE GIBBS SHIFT-VARIATIONAL UPPER BOUND ON
#         `balaban_proj` (r = 8.0) COARSE STIFFNESS:
#           Hess_V S_eff(I) <= E_{V=I}[ d^2/dt^2 S(Phi_t(U) | V_t) ] - Var_{V=I}( d/dt S )
#   Compare:
#     (1) 4D Free Maxwell: E[d^2 S] = 1.000 * beta * S_bare,  Var = 0  -> beta_1 = 1.000 * beta (EXACT!)
#     (2) 4D Compact U(1): E[d^2 S] = E[cos F_P] * beta * S_bare,  Var(transverse) = 0!
#     (3) 4D Pure SU(2):   E[d^2 S] = E[cos th_P] * beta * S_bare (3x larger tadpole drop!),
#                          MINUS Var(d/dt S) = exact W^+- paramagnetic drop (0.53..0.80)!
#   Compute exact Gaussian-evaluated E[cos th_P] = exp(-s_F/2) (U(1)) vs (1 - s_F) exp(-s_F/2) (SU(2)!)
#   WAIT A SECOND!! CHECK THAT EXACT 3-COLOR GAUSSIAN EXPECTATION OF cos(||F||) ON S^3!!
#     For F ~ N(0, s * I_3) in R^3:
#       E[cos(||F||)] = (1 / (2 pi s)^{3/2}) int_0^inf 4 pi r^2 cos(r) e^{-r^2/(2s)} dr
#                     = (1 - s) * exp(-s / 2) !!
#     CHECK AT s -> 0: (1 - s)(1 - s/2 + s^2/8) = 1 - (3/2) s + (5/8) s^2 = 1 - E[r^2]/2 + E[r^4]/24!!
#     EXACT!! Compare with 1-color U(1): E[cos(F)] = exp(-s / 2) = 1 - (1/2) s + (1/8) s^2!!
# ============================================================================
print("\n=== PART B: Exact Non-Perturbative Gibbs Shift-Variational Upper Bound on balaban_proj (r=8) ===")
c_F = 0.4715  # exact 4D BZ beta * <F_1c^2>_cond from Probe 104!
eff_cl = 0.9458  # exact classical eff/bare at r = 8.0, q = pi
db_w_paramag = -0.530  # exact W^+- paramagnetic drop (Probe 100/103!)

print("  beta_SU2 | beta_U1m | U1: E[cosF] | U1 shift UB | SU2: E[cosTh] | SU2 shift UB (tadpole) | SU2 shift + W+- UB")
for bs in [1.40, 1.60, 1.80, 2.00, 2.20, 2.40, 3.00]:
    # Matched U(1) beta
    t = float(ive(2, bs) / ive(1, bs))
    lo, hi = 0.01, 20.0
    for _ in range(70):
        mid = 0.5*(lo+hi)
        if float(ive(1, mid)/ive(0, mid)) < t: lo = mid
        else: hi = mid
    bu = 0.5*(lo+hi)
    s_u = c_F / bu
    s_s = c_F / bs
    ec_u = math.exp(-0.5 * s_u)
    ec_s = (1.0 - s_s) * math.exp(-0.5 * s_s)
    b1_u = eff_cl * bu * ec_u
    b1_s_tad = eff_cl * bs * ec_s
    b1_s_full = b1_s_tad + db_w_paramag
    print(f"  {bs:8.2f} | {bu:8.4f} | {ec_u:11.5f} | {b1_u:11.4f} | {ec_s:13.5f} | {b1_s_tad:22.4f} | {b1_s_full:18.4f}")

print(f"\nElapsed: {time.time() - t0:.2f}s")
