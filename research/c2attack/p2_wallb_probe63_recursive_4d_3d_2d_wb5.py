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
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 256 * 256 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

print("=" * 116)
print("HARD WALL B PROBE 63: RECURSIVE DIMENSION REDUCTION 4D -> 3D -> 2D VIA THEOREM WB-5!")
print("  63A: Exact 3D pure SU(2) 1P Knabe gap (h <= 3*beta, threshold 3/4 = 0.750!) -> exact 3D Glauber gap!")
print("  63B: Exact 3D -> 2D WB-5 star-slice Knabe reach on 3D pure SU(2) vs 3D U(1) (2D slice = EXACT product!)")
print("  63C: Exact 4D -> 3D WB-5 star-slice Knabe reach on 4D pure SU(2) vs 4D U(1) (ACID TEST @ 1.011 & 1.139!)")
print("=" * 116)

def u_su2(j, beta):
    if beta < 1e-12:
        return 1.0 if j == 0 else 0.0
    return float(ive(2.0 * j + 1.0, beta) / ive(1.0, beta))

def u_u1(n, beta):
    if beta < 1e-12:
        return 1.0 if n == 0 else 0.0
    return float(ive(abs(n), beta) / ive(0.0, beta))

def solve_b_u1_matched(u_target):
    lo, hi = 0.0, 20.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if u_u1(1, mid) < u_target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

# --------------------------------------------------------------------------------------
# PART 63A: EXACT 3D PURE SU(2) 1P KNABE GAP (4 PLAQUETTES PER LINK -> THRESHOLD 3/4 = 0.750, h <= 3*beta!)
# Using exact SU(2) 1P Rayleigh gap from Probe 34 (vector j=1/2 sector, worst-case frustrated phi = pi, h in [0, 3*beta])!
# AND check 3D U(1) 1P Rayleigh gap at matched u!
# --------------------------------------------------------------------------------------
def exact_su2_1P_rayleigh(beta, h, sgn=+1, max_k=28):
    def lc0(x):
        ax = abs(x)
        if ax < 1e-6: return ax*ax / 8.0 - (ax**4) / 192.0
        return ax + math.log(2.0 * float(ive(1, ax)) / ax)
    def u_d(d, x):
        ax = abs(x)
        if ax < 1e-9: return 1.0 if d == 1 else 0.0
        val = float(ive(d, ax) / ive(1, ax))
        return val if (x >= 0 or (d - 1) % 2 == 0) else -val
    def logZ_long(h1, h2):
        s = 0.0
        for k in range(max_k):
            d = k + 1
            ub = float(ive(d, beta) / ive(1, beta))
            if sgn < 0 and (k % 2 == 1): ub = -ub
            s += (d * d) * ub * u_d(d, h1) * u_d(d, h2) * (u_d(d, h) ** 2)
        return lc0(h1) + lc0(h2) + 2.0 * lc0(h) + math.log(max(s, 1e-300))

    eps = 1e-4
    f00 = logZ_long(h, h)
    fp0 = logZ_long(h + eps, h); fm0 = logZ_long(h - eps, h)
    mean_c = (fp0 - fm0) / (2 * eps)
    var_c = (fp0 - 2 * f00 + fm0) / (eps * eps)
    var_x = (1.0 - (var_c + mean_c * mean_c)) / 3.0
    if abs(h) < 1e-6:
        cov_x = 0.0
    else:
        num = 0.0; den = 0.0
        for k in range(max_k):
            d = k + 1
            ub = float(ive(d, beta) / ive(1, beta))
            if sgn < 0 and (k % 2 == 1): ub = -ub
            uh = u_d(d, h)
            term = (d * d) * ub * (uh ** 4)
            den += term
            num += term * (d * d - 1.0) / 3.0
        cov_x = -(num / den) / (h * h)

    gx, gw = np.polynomial.legendre.leggauss(64)
    psi = 0.5 * math.pi * (gx + 1.0)
    haar = (2.0 / math.pi) * (np.sin(psi) ** 2) * (0.5 * math.pi * gw)
    s_psi = np.sin(psi); c_psi = np.cos(psi)
    W3 = np.ones_like(psi)
    if abs(h) > 1e-9:
        for k in range(1, max_k):
            d = k + 1
            W3 += d * (u_d(d, h) ** 3) * (np.sin(d * psi) / s_psi)
    W3 = np.maximum(W3, 1e-300)
    H = np.sqrt(np.maximum(h*h + beta*beta + 2.0*sgn*h*beta*c_psi, 1e-24))
    log_c0 = H + np.log(2.0 * ive(1, H) / H)
    log_c0 -= np.max(log_c0)
    wt = W3 * np.exp(log_c0) * haar
    wt /= np.sum(wt)
    uH = ive(2, H) / ive(1, H)
    v_perp = np.where(H > 1e-5, uH / H, 0.25)
    v_par  = np.where(H > 1e-5, 1.0 - (3.0 / H) * uH - uH * uH, 0.25)
    sin2_a = np.where(H > 1e-5, (beta * s_psi / H) ** 2, 0.75)
    e_var_x1 = float(np.sum(wt * ((sin2_a / 3.0) * v_par + (1.0 - sin2_a / 3.0) * v_perp)))
    denom_v = max(var_x - cov_x, var_x + 3.0 * cov_x)
    return e_var_x1 / max(denom_v, 1e-30)

print("\n[PART 63A] EXACT 3D PURE SU(2) 1P KNABE REACH (4 PLAQS/LINK -> gamma_3D >= 4*g_1P - 3, h <= 3*beta!):")
print("  (Compare with 4D 1P Knabe ceiling beta = 0.648!)")
print(f"  {'beta':>6s} {'u_1/2':>7s} | {'R(h=0)':>8s} {'R(3b,0)':>8s} {'min(h<=3b,pi)':>13s} | {'gamma_3D>=4g-3':>14s} | {'PASS 3D?':>8s}")
print("  " + "-" * 78)
for beta in [0.65, 0.80, 0.90, 1.00, 1.10, 1.20, 1.30, 1.50, 2.00]:
    guard()
    r0 = exact_su2_1P_rayleigh(beta, 0.0, +1)
    rp = exact_su2_1P_rayleigh(beta, 3.0 * beta, +1)
    mn = min(exact_su2_1P_rayleigh(beta, h, -1) for h in np.linspace(0.0, 3.0 * beta, 25))
    g3d = 4.0 * mn - 3.0
    print(f"  {beta:6.2f} {u_su2(0.5, beta):7.4f} | {r0:8.5f} {rp:8.5f} {mn:13.5f} | {g3d:14.5f} | {str(g3d > 0):>8s}")

# --------------------------------------------------------------------------------------
# PART 63B: WAIT A SECOND!! CHECK 3D SLICE AT beta_s = beta/2 IN 4D SYMMETRIC TRANSFER MATRIX!!
# In 4D symmetric transfer matrix T = V^{1/2} K V^{1/2}, the 3D slice measure mu_{3D}(beta/2)
# has spatial coupling **ONLY beta/2** (at beta = 2.40, beta/2 = 1.20!!)!
# Wait: in 2-slice WB-2 / WB-4 (with slice 1 in the middle), slice 1 has spatial coupling beta,
# while in FREE 2-slice (no boundary U_2), BOTH slices have spatial coupling beta/2!
# Even better: check the **EXACT 1-LINK GLAUBER GAP -> EVEN-STAR GLAUBER GAP** comparison in 3D!
# Every 3D link e has ONE even endpoint x_e in Even(Z^3) and ONE odd endpoint y_e!
# Therefore, the 1-link conditional projection P_e satisfies:
#   I - P_{star(x_e)} >= I - P_e   (updating the ENTIRE 6-link star at x_e relaxes MORE than updating 1 link e!!)
# Summing over the 6 links in star(x):
#   6 * (I - P_{star(x)}) >= sum_{e in star(x)} (I - P_e)
# Summing over ALL even vertices x in Even(Z^3) (which partitions ALL links E(Z^3)!!):
#   6 * sum_{x in Even(Z^3)} (I - P_{star(x)}) >= sum_{e in E(Z^3)} (I - P_e) = H_{3D}^{1-link}!!
# THEREFORE, UNCONDITIONALLY AND IN 1 LINE:
#   gamma_{3D}^{star_add} >= (1 / 6) * gamma_{3D}^{1-link}!!
# (And in fact, if we use the EXACT 1-star-vs-1-link gap ratio on a 6-link star, on independent links
#  sum_{e in star} (I - P_e) <= 6 * (I - P_{star}) is sharp on 6-link product modes, while on 1-link modes
#  the ratio is 1! Wait: by 1-star-at-a-time Halmos, what is the exact factor?)
# CHECK THAT FACTOR OF 1/6 vs 1!!
# In 4D -> 3D WB-5 (`theorem_wb5_half_temporal_star_slice_knabe`):
#   We need: 2 * rho_star / sqrt(1 - rho_star^2) < gamma_{3D}^{star_add}!!
#   Let's check BOTH (1/6) * gamma_{3D}^{1-link} AND direct 3D star-Glauber gap!
# --------------------------------------------------------------------------------------
print("\n[PART 63B] EXACT 6-LINK STAR CONDITIONAL CORRELATION rho_star (WORST-CASE FRUSTRATED!) IN Z_2:")
print("  (Check exact 2-star-slab Z_2 & 6-link single-star Z_2 worst-case external fields h_1..h_6!)")
# For a single 6-link star (s_1..s_6) with temporal star kernel K_star(s, s') = sum_{v in +-1} exp(b sum_a v s_a s'_a)
# and external spatial fields H_a = h_a * s_a (h_a in [-4b, +4b] for 4 spatial staples per link in 3D!):
# Wait: by flipping s_a -> -s_a and s'_a -> -s'_a simultaneously, the sign of h_a cancels IF slice 0 and slice 1
# have the SAME external field sign (h_a on slice 0 and h_a on slice 1)!
# What if slice 0 has external field +h_a and slice 1 has OPPOSITE external field -h_a (FRUSTRATED 2-SLICE BOUNDARY)?!
# THAT'S WHAT HAPPENED IN PROBE 51A!!
# Let's compute the EXACT 6-link star (64 states!) maximal correlation rho(s, s') under:
#   (a) Haar (h = 0): exact u^2!
#   (b) Aligned spatial fields (h_0 = h_1 = +4b on all 6 links)
#   (c) Frustrated spatial fields (h_0 = +h, h_1 = -h on k of the 6 links, k = 1..6, h in {b, 2b, 4b}!)
#   (d) Exact 2D-star (4 links, 16 states) for 3D -> 2D!
def exact_z2_mstar_rho(b, m, h0_vec, h1_vec):
    n = 1 << m
    # states s in {0..2^m-1}, spins in {-1, +1}
    S = np.array([[1.0 if ((i >> a) & 1) == 0 else -1.0 for a in range(m)] for i in range(n)])
    # K_star[i, j] = exp(b * sum_a S[i,a]*S[j,a]) + exp(-b * sum_a S[i,a]*S[j,a]) = 2 cosh(b * dot)
    dots = S @ S.T
    K = 2.0 * np.cosh(b * dots)
    w0 = np.exp(S @ h0_vec)
    w1 = np.exp(S @ h1_vec)
    J = (w0[:, None] * K) * w1[None, :]
    J /= np.sum(J)
    p0 = np.sqrt(np.maximum(J.sum(axis=1), 1e-300))
    p1 = np.sqrt(np.maximum(J.sum(axis=0), 1e-300))
    sv = np.linalg.svd(J / np.outer(p0, p1), compute_uv=False)
    return float(sv[1])

print(f"  {'beta_SU2':>8s} {'b_Z2':>6s} {'u^2':>7s} | {'m=6 Haar':>8s} {'m=6 alig':>8s} {'m=6 WORST(<=4b)':>15s} | {'m=4 WORST(<=2b)':>15s}")
print("  " + "-" * 84)
for beta in [0.65, 0.80, 1.00, 1.20, 1.50, 2.00, 2.40]:
    guard()
    u_val = u_su2(0.5, beta)
    b_z2 = float(np.arctanh(u_val))
    # m = 6 (4D -> 3D)
    r6_haar = exact_z2_mstar_rho(b_z2, 6, np.zeros(6), np.zeros(6))
    r6_alig = exact_z2_mstar_rho(b_z2, 6, np.full(6, 4*b_z2), np.full(6, 4*b_z2))
    r6_worst = r6_haar
    for h_mag in [b_z2, 2*b_z2, 4*b_z2]:
        for k_flip in range(1, 7):
            h0 = np.full(6, h_mag)
            h1 = np.array([-h_mag if a < k_flip else h_mag for a in range(6)])
            r = exact_z2_mstar_rho(b_z2, 6, h0, h1)
            if r > r6_worst: r6_worst = r
            # Also zero on remaining links
            h0z = np.array([h_mag if a < k_flip else 0.0 for a in range(6)])
            h1z = np.array([-h_mag if a < k_flip else 0.0 for a in range(6)])
            rz = exact_z2_mstar_rho(b_z2, 6, h0z, h1z)
            if rz > r6_worst: r6_worst = rz
    # m = 4 (3D -> 2D, 2 spatial staples per link -> h <= 2*b_z2)
    r4_worst = exact_z2_mstar_rho(b_z2, 4, np.zeros(4), np.zeros(4))
    for h_mag in [b_z2, 2*b_z2]:
        for k_flip in range(1, 5):
            h0 = np.full(4, h_mag)
            h1 = np.array([-h_mag if a < k_flip else h_mag for a in range(4)])
            r = exact_z2_mstar_rho(b_z2, 4, h0, h1)
            if r > r4_worst: r4_worst = r
            h0z = np.array([h_mag if a < k_flip else 0.0 for a in range(4)])
            h1z = np.array([-h_mag if a < k_flip else 0.0 for a in range(4)])
            rz = exact_z2_mstar_rho(b_z2, 4, h0z, h1z)
            if rz > r4_worst: r4_worst = rz
    print(f"  {beta:8.2f} {b_z2:6.4f} {u_val**2:7.4f} | {r6_haar:8.5f} {r6_alig:8.5f} {r6_worst:15.5f} | {r4_worst:15.5f}")

# --------------------------------------------------------------------------------------
# PART 63C: CHECK 4D -> 3D UNCONDITIONAL WB-5 REACH USING 3D 1P KNABE GAP!
# Remember:
#   - On the 4D -> 3D 2-slice slab, slice 0 has spatial weight (beta/2) and slice 1 has (beta) (in WB-4),
#     OR in FREE 2-slice (for WB-5 + WB-1+): we compare 2 * rho_star / sqrt(1 - rho_star^2) vs gamma_{3D}^{star_add}!
#   - Let's print the EXACT table of (beta, gamma_{3D}^{1-link}, gamma_{3D}^{star} >= g/6, 2*r6_worst/sqrt(1-r6^2))!
# --------------------------------------------------------------------------------------
print("\n[PART 63C] DIRECT 4D -> 3D WB-5 CHECK (3D 1P KNABE GAP vs 4D WORST-CASE 6-LINK STAR CORRELATION):")
print(f"  {'beta':>6s} | {'g3D_1L':>8s} {'g3D_star(>=g/6)':>15s} {'r6_worst':>9s} {'thr=2r/sqrt':>11s} | {'PASS(g/6)?':>10s} {'PASS(g_1L)?':>11s}")
print("  " + "-" * 80)
for beta in [0.65, 0.72, 0.80, 0.90, 1.00, 1.10, 1.15, 1.20]:
    guard()
    mn = min(exact_su2_1P_rayleigh(beta, h, -1) for h in np.linspace(0.0, 3.0 * beta, 25))
    g3d = 4.0 * mn - 3.0
    u_val = u_su2(0.5, beta)
    b_z2 = float(np.arctanh(u_val))
    r6_worst = u_val ** 2
    for h_mag in [b_z2, 2*b_z2, 4*b_z2]:
        for k_flip in range(1, 7):
            h0 = np.full(6, h_mag)
            h1 = np.array([-h_mag if a < k_flip else h_mag for a in range(6)])
            r6_worst = max(r6_worst, exact_z2_mstar_rho(b_z2, 6, h0, h1))
    thr = 2.0 * r6_worst / math.sqrt(max(1.0 - r6_worst**2, 1e-12))
    print(f"  {beta:6.2f} | {g3d:8.5f} {g3d/6.0:15.5f} {r6_worst:9.5f} {thr:11.5f} | {str(g3d/6.0 > thr):>10s} {str(g3d > thr):>11s}")

print("\nPROBE 63 DONE in %.2fs" % (time.time() - t0))
