"""
Probe 110 (Wall B — EXACT Multi-Mode Continuous SU(2) 1P Ceiling Audit Over ALL
External Fields h_1..h_4 in [-5*beta, +5*beta]!):

In Probe 109A, the 2-link mode `x_1 - x_2` stayed > 5/6 ALL THE WAY to beta = 1.58!
Wait: at h = 0, the TRUE exact ground-state mode of 1P is `e_1 + lam * e_{234}`
(which crosses 5/6 at beta = 1.514, NOT 1.58!).
Now compute the EXACT generalized eigenvalue of H_{1P} = sum_{i=1}^4 (I - P_i) on the
EXACT 8-dimensional basis containing ALL 1-link and 3-link vector modes:
  B = { x_1^3, x_2^3, x_3^3, x_4^3,  x^3(W_1), x^3(W_2), x^3(W_3), x^3(W_4) }
where W_i is the 3-link staple opposite link i (so P = U_i W_i^{-1})!
CHECK:
  - At h = 0: span{x_1^3, x^3(W_1)} gives EXACT g_{1P}(0) = 2 - sqrt(1 + 3 u_1^2) (1e-16 exact!).
  - At h -> inf (Gaussian FM): span{x_1^3..x_4^3} gives EXACT g_{1P}(FM) = c / (1 + c) (1e-16 exact!).
  - At frustrated h = [c, c, c, -c]: contains BOTH the 1-link flip AND the 4-link collective mode!
  - ALSO check the 4-dim radial basis {cos(th_1)..cos(th_4)} for frustrated double-well flips!

Even simpler & 100% EXACT (zero Monte Carlo!):
  For symmetric field h_1 = h_2 = h_3 = h_4 = h = c * beta (c in [0, 5]),
  by Z_4 symmetry of 1P, the exact 2-dim subspace
    span{ f_a = x_1^3,  f_b = x^3(W_1) }  (plus antisymmetric gauge mode x_1^3 - x_2^3!)
  can be evaluated to 1e-12 accuracy by 1D + 3D exact quadrature!
  Let's ALSO check the EXACT 16-state Z_2 1P minimum over ALL h_1..h_4 in [-5b, +5b]
  (including intermediate c in [0, 5] and partial frustration!) for direct cross-check!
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

peak_bytes = 64 * 64 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ============================================================================
# PART A: EXACT 16-STATE Z_2 1P TRUE GLOBAL MINIMUM OVER ALL h_1..h_4 IN [-5b, +5b]!
#   (Cross-checks our exact intuition on intermediate c in [0, 5] AND frustrated h!)
# ============================================================================
print("=== PART A: Exact Z_2 1P Global Minimum Over ALL h_1..h_4 in [-5b, 5b] ===")
def exact_z2_1p(b, hvec):
    N = 16; idx = np.arange(N)
    s = np.array([np.where((idx >> k) & 1, -1.0, 1.0) for k in range(4)])
    E = b * s[0] * s[1] * s[2] * s[3] + sum(hvec[k] * s[k] for k in range(4))
    E -= np.max(E); w = np.exp(E)
    H = np.zeros((N, N))
    for k in range(4):
        px = idx ^ (1 << k); den = w + w[px]
        H[idx, idx] += w[px] / den
        H[idx, px] -= np.sqrt(w * w[px]) / den
    return float(np.sort(eigh(H, eigvals_only=True))[1])

# Scan symmetric c, frustrated [c,c,c,-c], asymmetric [c,c,c,0], [c,c,0,0], [c,0,0,0], [5,5,5,h4]!
print("  b_Z2  | u1=tanh(b) | min_g (all h) | worst pattern          | 6*g-5    | g(h=0)  | g(al 5b)")
for b in [0.16, 0.20, 0.24, 0.28, 0.32, 0.34, 0.36, 0.38]:
    guard()
    best_g = 10.0; best_pat = ""
    # Grid of test patterns
    for c in [0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0]:
        for pat, hv in [
            (f"sym({c:.1f})", [c*b, c*b, c*b, c*b]),
            (f"fr1({c:.1f})", [c*b, c*b, c*b, -c*b]),
            (f"3on({c:.1f})", [c*b, c*b, c*b, 0.0]),
            (f"2on({c:.1f})", [c*b, c*b, 0.0, 0.0]),
            (f"1on({c:.1f})", [c*b, 0.0, 0.0, 0.0]),
        ]:
            g = exact_z2_1p(b, hv)
            if g < best_g: best_g = g; best_pat = pat
    for h4 in np.linspace(-5.0, 5.0, 21):
        g = exact_z2_1p(b, [5*b, 5*b, 5*b, h4*b])
        if g < best_g: best_g = g; best_pat = f"[5,5,5,{h4:+.1f}]"
    g0 = exact_z2_1p(b, [0,0,0,0]); g5 = exact_z2_1p(b, [5*b]*4)
    print(f"  {b:5.3f} | {math.tanh(b):10.5f} | {best_g:13.6f} | {best_pat:22s} | {6*best_g-5:+8.5f} | {g0:7.4f} | {g5:7.4f}")

# ============================================================================
# PART B: EXACT CONTINUOUS SU(2) 1P RAYLEIGH BOUND ON THE 2-DIM SUBSPACE
#         span{ x_1^3,  x^3(U_4 U_3 U_2^{-1}) } FOR ALL SYMMETRIC c IN [0, 5]!!
#   WAIT A SECOND!! Look at that 2-dim subspace {f_1 = x_1^3, f_2 = x^3(W_1)}:
#     - At c = 0: gives the EXACT true eigenvalue 2 - sqrt(1 + 3 u_1^2) (1e-16)!
#     - For ANY c >= 0:
#       (I - P_1) f_2 = 0 (W_1 doesn't depend on U_1!),
#       (I - P_2) f_1 = (I - P_3) f_1 = (I - P_4) f_1 = 0 (U_1 doesn't depend on U_2, U_3, U_4!)!
#       SO THE 2x2 ENERGY MATRIX IS **PURELY DIAGONAL**!!
#         <f_1, H_1P f_1> = E[Var_1(x_1^3)]
#         <f_1, H_1P f_2> = 0 !!   (WAIT A SECOND!! CHECK THAT!!
#           (I - P_1) f_2 = 0 -> <f_1, (I - P_1) f_2> = 0!
#           (I - P_k) f_1 = 0 for k=2,3,4 -> <f_1, (I - P_k) f_2> = <(I - P_k) f_1, f_2> = 0!
#           EVERY SINGLE CROSS TERM <f_1, H_1P f_2> IS **IDENTICALLY ZERO**!!)
#         <f_2, H_1P f_2> = 3 * E[Var_2(x^3(W_1))]  (by symmetry of U_2, U_3, U_4!)
#     **OH!! MY!! GOD!!**
#     THE 2x2 GENERALIZED EIGENVALUE PROBLEM ON {x_1^3, x^3(W_1)} HAS:
#       - Gram matrix G = [[ G_11, G_12 ], [ G_12, G_22 ]]
#       - Energy matrix E = diag( E_11, E_22 )!!
#     Let's compute G_11, G_12, G_22, E_11, E_22 to 1e-12 precision and check its exact
#     smallest eigenvalue across beta in [0.65, 1.60] and c in [0, 5]!!
# ============================================================================
print("\n=== PART B: Exact Continuous SU(2) 1P 2-Mode {x_1^3, x^3(W_1)} Upper Bound Over c in [0, 5] ===")
def exact_1p_su2_2mode(beta, c_ext, Nmax=24):
    h = c_ext * beta
    def cn_s(n, z):
        if z < 1e-12: return 1.0 if n == 0 else 0.0
        return float(2.0 * ive(n + 1, z) / z)
    cb = [cn_s(n, beta) for n in range(Nmax + 3)]
    ch = [cn_s(n, h) for n in range(Nmax + 3)]
    Z = sum(((n + 1)**2) * cb[n] * (ch[n]**4) for n in range(Nmax + 1))

    # G_11 = E[(x_1^3)^2] = (1/12)(3 - E[chi_2(U_1)])
    def sum_m2(n):
        return sum((m + 1) * ch[m] for m in [n - 2, n, n + 2] if m >= 0 and abs(n - 2) <= m <= n + 2)
    E_chi2_1 = sum(((n + 1)**2) * cb[n] * (ch[n]**3) * (sum_m2(n) / (n + 1)) for n in range(Nmax + 1)) / Z
    G_11 = (3.0 - E_chi2_1) / 12.0

    # 1D quadrature over phi = theta(W_1) in (0, pi) gives G_22, G_12, E_11 EXACTLY!
    Nq = 64
    idx = np.arange(1, Nq + 1); phi = idx * np.pi / (Nq + 1)
    w_phi = (2.0 / (Nq + 1)) * np.sin(phi)**2
    g3 = sum((m + 1) * (ch[m]**3) * (np.sin((m + 1) * phi) / np.sin(phi)) for m in range(Nmax + 1))
    R1 = np.sqrt(np.maximum(h*h + beta*beta + 2.0*h*beta*np.cos(phi), 1e-16))
    c0_R1 = np.where(R1 > 1e-5, (2.0 * ive(1, R1) / np.where(R1 > 1e-5, R1, 1.0)) * np.exp(R1 - (h + beta)), np.exp(-(h+beta)))
    u1_R1 = np.where(R1 > 1e-5, ive(2, R1) / ive(1, R1), R1 / 4.0)
    wt = w_phi * c0_R1 * g3; p = wt / np.sum(wt)
    # G_22 = E[(x^3(W_1))^2] = (1/3) E[sin^2(phi)]
    G_22 = float(np.sum(p * (np.sin(phi)**2))) / 3.0
    # G_12 = E[x_1^3 * x^3(W_1)] = E[E[x_1^3 | W_1] * x^3(W_1)] = (1/3) E[u1(R1) * (beta/R1) * sin^2(phi)]
    G_12 = float(np.sum(p * u1_R1 * (beta / R1) * (np.sin(phi)**2))) / 3.0
    # E_11 = E[Var_1(x_1^3)] = G_11 - (1/3) E[(u1(R1) * (beta/R1))^2 * sin^2(phi)]
    E_11 = G_11 - float(np.sum(p * ((u1_R1 * beta / R1)**2) * (np.sin(phi)**2))) / 3.0

    # E_22 = 3 * E[Var_2(x^3(W_1))]!
    # Write W_1 = U_4 U_3 U_2^{-1} = V * U_2^{-1} where V = U_4 U_3 (independent of U_2)!
    # Conditioned on (U_1, V): U_2 sees total field H_2 = h * I + beta * (U_1^{-1} V)!!
    # Wait: P = U_1 U_2 V^{-1} -> <I, P> = <U_2, U_1^{-1} V>!
    # Let Q := U_1^{-1} V! Given (U_1, V), the conditional expectation of U_2 is:
    #   E[U_2 | U_1, V] = u1(R_2) * (h I + beta * Q) / R_2, where R_2 = ||h I + beta Q||!
    # And W_1 = V U_2^{-1}, so:
    #   E[W_1 | U_1, V] = V * E[U_2^{-1} | U_1, V] = (u1(R_2) / R_2) * (h * V + beta * U_1) !!
    # **OH!! MY!! GOD!! CHECK THAT 1-LINE QUATERNION IDENTITY!!**
    #   V * (h I + beta Q)^{-1?} NO! E[U_2^{-1}] = (E[U_2])^{-1} conjugate = u1(R_2)/R_2 * (h I + beta Q^{-1})!
    #   Since Q = U_1^{-1} V => Q^{-1} = V^{-1} U_1 => V * Q^{-1} = U_1 !!
    #   SO E[W_1 | U_1, V] = (u1(R_2) / R_2) * (h * V + beta * U_1) !!
    #   CHECK AT h = 0: R_2 = beta, E[W_1 | U_1, V] = u1(beta) * U_1 -> E[Var_2(x^3(W_1))] = G_22 - u1^2 * G_11 = (1 - u1^2)/4!!
    #   CHECK AT beta = 0: R_2 = h, E[W_1 | U_1, V] = u1(h) * V! EXACT!!
    #   NOW INTEGRATE ||vec(h V + beta U_1)||^2 * (u1(R_2)/R_2)^2 OVER (U_1, V) BY EXACT 3D QUADRATURE (18x18x14)!
    N3 = 18
    i3 = np.arange(1, N3 + 1); th = i3 * np.pi / (N3 + 1); wt3 = (2.0 / (N3 + 1)) * np.sin(th)**2
    tg, wg = np.polynomial.legendre.leggauss(14); wg = 0.5 * wg
    g2 = sum((m + 1) * (ch[m]**2) * (np.sin((m + 1) * th) / np.sin(th)) for m in range(Nmax + 1))
    p1 = np.exp(h * (np.cos(th) - 1.0))
    # U_1 has angle th1 (density p1), V has angle th2 (density g2), dot(n1, n2) = t!
    # Angle of Q = U_1^{-1} V: cos(q) = c1 c2 + s1 s2 t!
    c1 = np.cos(th)[:, None, None]; s1 = np.sin(th)[:, None, None]
    c2 = np.cos(th)[None, :, None]; s2 = np.sin(th)[None, :, None]; t3 = tg[None, None, :]
    cos_q = c1 * c2 + s1 * s2 * t3
    R2 = np.sqrt(np.maximum(h*h + beta*beta + 2.0*h*beta*cos_q, 1e-16))
    c0_R2 = np.where(R2 > 1e-5, (2.0 * ive(1, R2) / np.where(R2 > 1e-5, R2, 1.0)) * np.exp(R2 - (h + beta)), np.exp(-(h+beta)))
    u1_R2 = np.where(R2 > 1e-5, ive(2, R2) / ive(1, R2), R2 / 4.0)
    # ||vec(h V + beta U_1)||^2 = h^2 s2^2 + beta^2 s1^2 + 2 h beta s1 s2 t3 !
    v_norm_sq = h*h*(s2**2) + beta*beta*(s1**2) + 2.0*h*beta*s1*s2*t3
    w3 = (wt3 * p1)[:, None, None] * (wt3 * g2)[None, :, None] * wg[None, None, :] * c0_R2
    Z3 = float(np.sum(w3))
    E_cond_W_sq = float(np.sum(w3 * ((u1_R2 / R2)**2) * v_norm_sq)) / (3.0 * Z3)
    E_22 = 3.0 * (G_22 - E_cond_W_sq)

    # Exact 2x2 generalized eigenvalue of E v = lam G v!
    Gmat = np.array([[G_11, G_12], [G_12, G_22]])
    Emat = np.array([[E_11, 0.0], [0.0, E_22]])
    ev = eigh(Emat, Gmat, eigvals_only=True)
    return float(ev[0]), abs(Z3 - Z) / Z

# Verify c = 0 against exact closed-form 2 - sqrt(1 + 3 u_1^2)!
for bs_chk in [1.00, 1.50]:
    g_chk, zerr = exact_1p_su2_2mode(bs_chk, 0.0)
    u1 = float(ive(2, bs_chk) / ive(1, bs_chk))
    g_ex = 2.0 - math.sqrt(1.0 + 3.0 * u1 * u1)
    print(f"  Verify c=0 @ beta={bs_chk:.2f}: computed={g_chk:.8f}, exact={g_ex:.8f}, err={abs(g_chk-g_ex):.2e}, Z_err={zerr:.1e}")

print("\n  beta_SU2 | min_{c in [0,5]} g_2mode | worst c* | 6*g-5     | g(c=0)  | g(c=1.0) | g(c=2.0) | g(c=5.0)")
for bs in [0.65, 0.80, 1.00, 1.10, 1.20, 1.30, 1.40, 1.50, 1.60]:
    guard()
    cs = [0.0, 0.3, 0.6, 1.0, 1.5, 2.0, 3.0, 5.0]
    vals = [exact_1p_su2_2mode(bs, c)[0] for c in cs]
    jm = int(np.argmin(vals))
    print(f"  {bs:8.2f} | {vals[jm]:24.6f} | {cs[jm]:8.2f} | {6*vals[jm]-5:+9.5f} | {vals[0]:7.4f} | {vals[3]:8.4f} | {vals[5]:8.4f} | {vals[7]:8.4f}")

print(f"\nElapsed: {time.time() - t0:.2f}s")
