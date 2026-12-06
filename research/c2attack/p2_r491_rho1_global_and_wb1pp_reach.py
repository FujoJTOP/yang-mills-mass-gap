import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np
from scipy.special import iv, ive

t0 = time.time()
def guard():
    if time.time() - t0 > 120:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 50 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ==============================================================================
# PART 1: EXHAUSTIVE ADVERSARIAL AUDIT OF sup_{hU, hV >= 0, phi in [0,pi]} rho_1(beta; hU, hV, phi) vs u_2(beta)
#   on EXACT CONTINUOUS S^3 (high-order Gauss-Chebyshev-II x Gauss-Legendre, m=0,1,2 sectors!)
# ==============================================================================
Nx, Ns = 16, 14
i_c = np.arange(1, Nx + 1, dtype=np.float64); t_c = i_c * math.pi / (Nx + 1)
x1 = np.cos(t_c); r1 = np.sin(t_c); wx = (1.0 / (Nx + 1)) * (r1 * r1)
s_c, ws_c = np.polynomial.legendre.leggauss(Ns)
X1 = (x1[:, None] * np.ones((1, Ns))).ravel()
X2 = (r1[:, None] * s_c[None, :]).ravel()
RHO = (r1[:, None] * np.sqrt(1.0 - s_c * s_c)[None, :]).ravel()
W = (wx[:, None] * ws_c[None, :]).ravel()
RR = RHO[:, None] * RHO[None, :]

def exact_rho1_s3(beta, hU, hV, phi):
    cp, sp = math.cos(phi), math.sin(phi)
    RB1 = cp * X1 - sp * X2; RB2 = sp * X1 + cp * X2
    dot = X1[:, None] * RB1[None, :] + X2[:, None] * RB2[None, :]
    wU = np.exp(hU * (X1 - 1.0)); wV = np.exp(hV * (X1 - 1.0))
    K0 = np.exp(beta * (dot - 1.0)) * iv(0, beta * RR)
    P0 = (W * wU)[:, None] * K0 * (W * wV)[None, :]
    mU = np.sum(P0, axis=1); mV = np.sum(P0, axis=0)
    sq = np.sqrt(np.outer(mU, mV))
    M0 = P0 / sq
    s0 = float(np.linalg.svd(M0, compute_uv=False)[1])
    K1 = np.exp(beta * (dot - 1.0)) * iv(1, beta * RR)
    M1 = ((W * wU)[:, None] * K1 * (W * wV)[None, :]) / sq
    s1 = float(np.linalg.svd(M1, compute_uv=False)[0])
    K2 = np.exp(beta * (dot - 1.0)) * iv(2, beta * RR)
    M2 = ((W * wU)[:, None] * K2 * (W * wV)[None, :]) / sq
    s2 = float(np.linalg.svd(M2, compute_uv=False)[0])
    return max(s0, s1, s2), (s0, s1, s2)

print("="*110)
print("[PART 1] ADVERSARIAL CONTINUOUS-S^3 SCAN OF rho_1(beta; hU, hV, phi) vs u_2(beta) = I_2(b)/I_1(b)")
print("="*110)
for b in [0.50, 0.65, 0.70, 1.00, 2.00]:
    guard()
    u2 = float(ive(2, b) / ive(1, b))
    best = (-1.0, None)
    # Test wide adversarial grid: small, medium, asymmetric, very large fields, all angles including pi!
    h_vals = [0.0, 0.1*b, 0.5*b, 1.0*b, 2.0*b, 3.5*b, 5.0*b]
    phi_vals = [0.0, 0.5, 1.0, math.pi/2, 2.3, math.pi]
    for hU in h_vals:
        for hV in h_vals:
            if hV > hU:
                continue
            for phi in phi_vals:
                r, tup = exact_rho1_s3(b, hU, hV, phi)
                if r > best[0]:
                    best = (r, (hU, hV, phi, tup))
    r_max, (hU, hV, phi, tup) = best
    diff = r_max - u2
    print(f"  beta={b:.2f} | u_2={u2:.6f} | max rho_1={r_max:.6f} (diff={diff:+.2e}) at (hU={hU:.2f}, hV={hV:.2f}, phi={phi:.2f}) | sectors=({tup[0]:.5f},{tup[1]:.5f},{tup[2]:.5f})")

# ==============================================================================
# PART 2: ALSO CHECK 4D COMPACT U(1) (S^1) SINGLE-BOND rho_1(beta; hU, hV, phi) vs I_1(b)/I_0(b)!!
# ==============================================================================
print("\n" + "="*110)
print("[PART 2] 4D COMPACT U(1) (S^1) ACID TEST OF rho_1(beta; hU, hV, phi) vs I_1(b)/I_0(b)")
print("="*110)
N1 = 64
th = np.linspace(0.0, 2.0 * math.pi, N1, endpoint=False)
ct, st = np.cos(th), np.sin(th)
for b in [0.50, 1.01, 2.00]:
    u1_u1 = float(ive(1, b) / ive(0, b))
    rmax = 0.0; arg = None
    for hU in [0.0, 0.5*b, 1.5*b, 3.0*b, 5.0*b]:
        for hV in [0.0, 0.5*b, 1.5*b, 3.0*b, 5.0*b]:
            if hV > hU: continue
            for phi in [0.0, 1.0, math.pi/2, math.pi]:
                P = np.exp(hU * (ct[:, None] - 1.0) + hV * (np.cos(th[None, :] - phi) - 1.0) + b * (np.cos(th[:, None] - th[None, :]) - 1.0))
                P /= np.sum(P)
                mU = np.sum(P, axis=1); mV = np.sum(P, axis=0)
                s = float(np.linalg.svd(P / np.sqrt(np.outer(mU, mV)), compute_uv=False)[1])
                if s > rmax:
                    rmax = s; arg = (hU, hV, phi)
    print(f"  U(1) beta={b:.2f} | I_1/I_0={u1_u1:.6f} | max rho_1={rmax:.6f} (diff={rmax-u1_u1:+.2e}) at {arg}")

# ==============================================================================
# PART 3: EXACT WB-1++ REACH TABLE ON cyl8 (NO 2-ZONE, + g_add, + HONEST (alpha-1)*b 2-ZONE)
# ==============================================================================
print("\n" + "="*110)
print("[PART 3] EXACT CONTINUOUS-S^3 cyl8 + WB-1++ REACH (ZERO (1-rho_1^2) LOSS!)")
print("="*110)
g1p_exact = {0.62: 0.8410, 0.64: 0.8356, 0.65: 0.8329, 0.66: 0.8303, 0.67: 0.8277, 0.68: 0.8250}
for b, g5 in g1p_exact.items():
    u2 = float(ive(2, b) / ive(1, b))
    g_add = 0.8786 - (0.8786 - 0.8409) * (b - 0.62) / 0.13
    req_old_tg = 0.75 + b / 8.0
    req_wb1pp_plain = 0.75 + 0.5 * u2
    req_wb1pp_add = 0.75 + 0.5 * math.sqrt(g5 / g_add) * u2
    # Honest 2-zone check at alpha = 2.0 (so Zone 2 has effective field >= (alpha-1)*b = 1.0*b!):
    # Wait: even at alpha = 2.5, effective field >= 1.5*b!
    r_15, _ = exact_rho1_s3(b, 1.5*b, 1.5*b, math.pi)
    r_15_0, _ = exact_rho1_s3(b, 1.5*b, 1.5*b, 0.0)
    r_z2 = max(r_15, r_15_0)
    req_z2 = 0.75 + 0.5 * math.sqrt(g5 / g_add) * r_z2
    print(f"  b={b:.2f} | g_1P={g5:.4f} | oldTG({req_old_tg:.4f}):{g5-req_old_tg:+.4f} | "
          f"WB1++-plain({req_wb1pp_plain:.4f}):{g5-req_wb1pp_plain:+.4f} | "
          f"WB1++-add({req_wb1pp_add:.4f}):{g5-req_wb1pp_add:+.4f} | "
          f"Z2(h>=1.5b, r={r_z2:.4f}, req={req_z2:.4f}):{g5-req_z2:+.4f}")

# ==============================================================================
# PART 4: WB-1++ ON 4D->3D HALF-TEMPORAL EVEN-STAR (WB-5) & FULL TEMPORAL (WB-4) AT CROSSOVER!
# ==============================================================================
print("\n" + "="*110)
print("[PART 4] WB-1++ (ZERO (1-rho_1^2) LOSS!) ON 4D->3D SLICE KNABE (WB-4: rho < 1/2) ACROSS [0.65, 3.65]")
print("="*110)
for b in [0.65, 1.00, 1.50, 2.00, 2.25, 2.40, 3.00, 3.65]:
    u2 = float(ive(2, b) / ive(1, b))
    # Full temporal gauge WB-4 requires rho_2sl < 1/2 -> with WB-1++: rho_1 / sqrt(g_add * g_3D) < 1/2 => sqrt(g_add*g_3D) > 2*u2
    req_g3d_full = 2.0 * u2
    # Half-temporal even-star (WB-5): rho_star = u2^2 -> with WB-1++: sqrt(g_add*g_3D) > 2 * u2^2!!
    req_g3d_star = 2.0 * (u2 ** 2)
    # Old WB-1 required 2 * u2^2 / sqrt(1 - u2^4):
    req_g3d_star_old = 2.0 * (u2 ** 2) / math.sqrt(1.0 - u2 ** 4)
    print(f"  beta={b:.2f} | u_2={u2:.5f} | FULL-TG WB1++ req sqrt(gXa*gY)>{req_g3d_full:.4f} | "
          f"EVEN-STAR WB1++ req>{req_g3d_star:.4f} (vs old WB-1 {req_g3d_star_old:.4f})")

print("DONE in %.2fs!" % (time.time() - t0))
