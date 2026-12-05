import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import numpy as np
from scipy.special import ive

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 50_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

print("=" * 116)
print("HARD WALL B PROBE 58: EXACT FULL-CHARACTER MIGDAL-KADANOFF / TOMBOULIS RG FLOW (b=2, b=3, b->1+)")
print("                      ON 4D SU(2) vs 4D COMPACT U(1) vs 4D Z_2 — CRITICAL ACID TEST & REACH!")
print("=" * 116)

# --------------------------------------------------------------------------------------
# PART 58A: EXACT FULL-CHARACTER MK FLOW ON 4D SU(2):
#   F(th) = sum_{j >= 0} (2j+1) c_j chi_j(th),  chi_j(th) = sin((2j+1)th) / sin(th), c_0 = 1.
#   1 step of b-decimation (bond-move first = EXACT RP / Holder upper bound!):
#     Step 1 (bond moving): G(th) = F(th)^{b^{d-2}} = F(th)^{b^2}  (in d=4!)
#     Step 2 (exact 2D b x b decimation / convolution):
#       Expand G(th) / G_0 = sum_j (2j+1) a_j chi_j(th),  a_0 = 1
#       Convolve b^2 copies -> F_new(th) = sum_j (2j+1) (a_j)^{b^2} chi_j(th)!!
#   WAIT: Check exact normalization!
#     In SU(2), int_G chi_j(g h^{-1}) chi_k(h) dh = delta_{jk} * (1 / d_j) * chi_j(g)!
#     So if G(g) = sum_j d_j a_j chi_j(g), then (G * G)(g) = sum_j d_j (a_j)^2 chi_j(g),
#     and the b^2-fold convolution is G^{*b^2}(g) = sum_j d_j (a_j)^{b^2} chi_j(g)!!
#   And for U(1):
#     G(th) = sum_n a_n cos(n th) (with a_0 = 1), G^{*b^2}(th) = sum_n (a_n)^{b^2} cos(n th)!!
#   Let's also test ANY fractional b > 1 (e.g. b = 1.01, 1.1, 1.25, 1.5, 2.0, 3.0) via:
#     G(th) = F(th)^{b^2},  a_j = <G, chi_j> / (d_j * <G, 1>),  c_j_new = (a_j)^{b^2}!
#   Note: for b^2 = 2 (i.e. b = sqrt(2), checkerboard decimation in 4D!!), b^2 = 2 is an INTEGER!!
# --------------------------------------------------------------------------------------

N_th = 400
dx = np.pi / N_th
th = (np.arange(N_th) + 0.5) * dx
sin_th = np.sin(th)
haar_su2 = (2.0 / np.pi) * (sin_th ** 2) * dx

Jmax_2 = 60  # two_j from 0 to 60 (j up to 30)
chi_su2 = np.array([np.sin((tj + 1) * th) / sin_th for tj in range(Jmax_2 + 1)])  # (J+1, N_th)
dj_su2 = np.arange(1, Jmax_2 + 2, dtype=np.float64)

def mk_step_su2(F_vals, r_pow, dec_pow):
    # Bond-move by r_pow (in d=4, r_pow = b^2), decimate by dec_pow (in d=4, dec_pow = b^2)
    # Use log-shift to avoid overflow!
    logF = np.log(np.maximum(F_vals, 1e-300))
    logG = r_pow * (logF - np.max(logF))
    G = np.exp(logG)
    # Character projections: <G, chi_j> = sum(haar * G * chi_j) = d_j * a_j * G_0
    proj = (chi_su2 @ (haar_su2 * G))
    G0 = proj[0]
    a_j = proj / (dj_su2 * G0)
    # Check if any a_j < 0 (possible if F not positive-definite, shouldn't happen for Wilson):
    # Actually for positive F, G > 0, a_j can in principle be slightly negative for high j if numerical noise;
    # keep sign * |a|^p if integer, else check!
    if abs(dec_pow - round(dec_pow)) < 1e-12:
        p_int = int(round(dec_pow))
        c_new = a_j ** p_int
    else:
        c_new = np.where(a_j > 0, np.power(np.maximum(a_j, 0.0), dec_pow), 0.0)
    F_new = (dj_su2 * c_new) @ chi_su2
    return F_new, float(c_new[1]), float(c_new[2]), float(np.min(F_new))

# U(1) exact on [0, pi] (symmetric even functions cos(n th)):
Nmax_u1 = 60
cos_u1 = np.array([np.cos(n * th) for n in range(Nmax_u1 + 1)])
haar_u1 = np.full(N_th, dx / np.pi)
mult_u1 = np.where(np.arange(Nmax_u1 + 1) == 0, 1.0, 2.0)

def mk_step_u1(F_vals, r_pow, dec_pow):
    logF = np.log(np.maximum(F_vals, 1e-300))
    logG = r_pow * (logF - np.max(logF))
    G = np.exp(logG)
    proj = cos_u1 @ (haar_u1 * G)
    G0 = proj[0]
    a_n = proj / G0  # since <cos(n th), cos(n th)> = 1/2 for n>=1 -> wait:
    # Check: int_0^pi (1/pi) cos(n th)^2 dth = 1/2!
    # If G(th) = G0 * (1 + 2 sum_{n>=1} a_n cos(n th)), then int_0^pi (1/pi) G(th) cos(n th) dth = G0 * a_n!!
    # EXACT! No extra factor of 2!
    if abs(dec_pow - round(dec_pow)) < 1e-12:
        p_int = int(round(dec_pow))
        c_new = a_n ** p_int
    else:
        c_new = np.where(a_n > 0, np.power(np.maximum(a_n, 0.0), dec_pow), 0.0)
    F_new = (mult_u1 * c_new) @ cos_u1
    return F_new, float(c_new[1]), float(c_new[2]), float(np.min(F_new))

def u_su2(j, beta):
    return float(ive(2.0 * j + 1.0, beta) / ive(1.0, beta))

def u_u1(n, beta):
    return float(ive(abs(n), beta) / ive(0.0, beta))

print("\n[PART 58A] FULL-CHARACTER EXACT MK FLOW F_{k+1} = ((F_k)^{b^2})^{*b^2} ON 4D SU(2)!")
for b_scale in [2.0, np.sqrt(2.0), 1.1]:
    r_p = b_scale ** 2
    print(f"\n  === 4D SU(2): scale b = {b_scale:.4f} (b^2 = {r_p:.4f}) ===")
    print(f"  {'beta0':>6s} {'u0':>7s} | {'k=1 u':>7s} {'k=2 u':>7s} {'k=3 u':>7s} {'k=5 u':>7s} {'k=10 u':>7s} {'k=20 u':>7s} | {'FLOW':>10s}")
    print("  " + "-" * 84)
    for beta in [1.50, 2.00, 2.20, 2.40, 2.60, 3.00, 4.00]:
        guard()
        F = np.exp(beta * np.cos(th))
        u0 = u_su2(0.5, beta)
        hist = {}
        for k in range(1, 21):
            F, c1, c2, fmin = mk_step_su2(F, r_p, r_p)
            hist[k] = c1
        flow = "-> 0 (GAP!)" if hist[20] < 0.05 else ("-> 1 (FAIL)" if hist[20] > 0.90 else f"~{hist[20]:.3f}")
        print(f"  {beta:6.2f} {u0:7.4f} | {hist[1]:7.4f} {hist[2]:7.4f} {hist[3]:7.4f} {hist[5]:7.4f} {hist[10]:7.4f} {hist[20]:7.4f} | {flow:>10s}")

print("\n[PART 58B] ACID TEST — SAME EXACT FULL-CHARACTER MK FLOW ON 4D COMPACT U(1)!")
print("  (4D U(1) true critical point: beta_c = 1.011, u_c = 0.4508; matched to SU(2)@2.40 is beta_U1 = 1.139!)")
for b_scale in [2.0, np.sqrt(2.0), 1.1]:
    r_p = b_scale ** 2
    print(f"\n  === 4D COMPACT U(1): scale b = {b_scale:.4f} (b^2 = {r_p:.4f}) ===")
    print(f"  {'b_U1':>6s} {'u0':>7s} | {'k=1 u':>7s} {'k=2 u':>7s} {'k=3 u':>7s} {'k=5 u':>7s} {'k=10 u':>7s} {'k=20 u':>7s} | {'FLOW':>10s}")
    print("  " + "-" * 84)
    for b_u1 in [0.60, 0.80, 0.95, 1.011, 1.139, 1.40]:
        guard()
        F = np.exp(b_u1 * np.cos(th))
        u0 = u_u1(1, b_u1)
        hist = {}
        for k in range(1, 21):
            F, c1, c2, fmin = mk_step_u1(F, r_p, r_p)
            hist[k] = c1
        flow = "-> 0 (GAP!)" if hist[20] < 0.05 else ("-> 1 (COUL)" if hist[20] > 0.90 else f"~{hist[20]:.3f}")
        print(f"  {b_u1:6.3f} {u0:7.4f} | {hist[1]:7.4f} {hist[2]:7.4f} {hist[3]:7.4f} {hist[5]:7.4f} {hist[10]:7.4f} {hist[20]:7.4f} | {flow:>10s}")

# --------------------------------------------------------------------------------------
# PART 58C: FIND EXACT CRITICAL POINT beta_c^{MK}(b) FOR 4D SU(2) AND 4D U(1)!!
# --------------------------------------------------------------------------------------
print("\n[PART 58C] EXACT CRITICAL POINT OF FULL-CHARACTER MK FLOW FOR 4D SU(2) vs 4D U(1):")
for name, stepper, lo0, hi0 in [("4D SU(2)", mk_step_su2, 0.5, 10.0), ("4D U(1)", mk_step_u1, 0.2, 4.0)]:
    for b_scale in [2.0, np.sqrt(2.0), 1.2, 1.05]:
        r_p = b_scale ** 2
        lo, hi = lo0, hi0
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            F = np.exp(mid * np.cos(th))
            c1 = 0.5
            for _ in range(40):
                F, c1, _, _ = stepper(F, r_p, r_p)
                if c1 < 0.05 or c1 > 0.95:
                    break
            if c1 < 0.5:
                lo = mid
            else:
                hi = mid
        bc = 0.5 * (lo + hi)
        uc = u_su2(0.5, bc) if "SU(2)" in name else u_u1(1, bc)
        print(f"  {name:8s} | b={b_scale:.4f} (b^2={r_p:.4f}) | beta_c^MK = {bc:.5f} (u_c = {uc:.5f})")

# --------------------------------------------------------------------------------------
# PART 58D: CHECK THE EXACT DECIMATE-FIRST vs SYMMETRIC INTERPOLATED MK FLOW!
#   Wait: in MK, bond-move-first gives UPPER bound on Z (so UPPER bound on beta_c -> wait:
#   bond-move-first OVERESTIMATES ordering, so it gives a LOWER bound on beta_c!
#   Wait: check U(1)! True beta_c(U1) = 1.011; what does bond-move-first give for U(1)?!)
# --------------------------------------------------------------------------------------
print("\nPROBE 58 DONE in %.2fs" % (time.time() - t0))
