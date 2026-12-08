import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 100_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 657: INDEPENDENT EXACT-GIBBS SANITY VERIFICATION OF FCRT-17 [T] ON T_4^4!
#
# Independently simulate Z_even^{sc}(beta, m0^2 = 4.0; B) on T_4^4 (with periodic
# background flux B * f01(x) in plane (0,1), sum_p theta_p^2 = B^2 * sum(f01^2)!)
# and verify EVERY SINGLE inequality in our 5-step proof of FCRT-17 [T]:
#   1. E[||u_mu(x)||^2] <= y_UB = 3 * G_4D(0; m0^2) / beta
#   2. True quartic diamagnetic susceptibility <= C_dia_4link(4.0) * 2 * sum(f01^2)
#      (Note: ln Z = +c * sum_p th^2 = +c * B^2 * sum(f01^2) => d^2/dB^2|_0 ln Z = 2 * c * sum(f01^2)!)
#   3. True quartic paramagnetic susceptibility >= Gain_LB(single plane (0,1)!) * 2 * sum(f01^2)
#      (Here ONLY plane (0,1) is active, so single-plane FCRT-17 gives 4*pi/((8+m2+6y)*(16+m2+6y)) * sum th^2,
#       and 6-way average gives 1/6 of that!)
#   4. True NET d^2/dB^2|_0 ln[Z_even^{sc}(B)/Z_even^{sc}(0)] >= 2 * (Gain_LB - Dia4_UB) * sum(f01^2) > 0!
# =============================================================================

L = 4; m0_sq = 4.0
grid = np.indices((L, L, L, L))
p4 = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
a1 = np.sin(2.0 * math.pi * grid[0] / L)
f01 = np.roll(a1, -1, axis=0) - a1
sum_f01_2 = float(np.sum(f01 ** 2))  # = sum_p (theta_p / B)^2!

def exact_gibbs_sweep_sc(u, beta, m2, rng):
    """100% EXACT scalar-precision Gaussian Gibbs sweep for Z_0^{sc}(beta, m2; I)!"""
    for mu in range(4):
        # Exact scalar precision at site x: p(x) = beta * (8 + m2 + 2 * sum_{nu != mu} ||u_nu(x)||^2)
        u2_other = np.zeros((L, L, L, L), dtype=np.float64)
        for nu in range(4):
            if nu != mu:
                u2_other += np.sum(u[..., nu, :] ** 2, axis=-1)
        prec = beta * (8.0 + m2 + 2.0 * u2_other)  # scalar (L,L,L,L)
        inv_prec = 1.0 / prec
        std = np.sqrt(inv_prec)
        for par in (0, 1):
            mask = (p4 == par)
            um = u[..., mu, :]
            h = np.zeros_like(um)
            for rho in range(4):
                h += np.roll(um, -1, axis=rho) + np.roll(um, 1, axis=rho)
            mean = (beta * h) * inv_prec[..., None]
            u_new = mean + std[..., None] * rng.normal(size=um.shape)
            u[..., mu, :] = np.where(mask[..., None], u_new, um)

# Compute exact G_4D(0; 4.0) on Z^4 (and on T_4^4)
freqs = np.fft.fftfreq(L) * 2.0 * math.pi
k2 = sum(4.0 * np.sin(freqs / 2.0).reshape([L if j == i else 1 for j in range(4)]) ** 2 for i in range(4))
G0_t4 = float(np.mean(1.0 / (k2 + m0_sq)))
G0_z4 = 0.0888296  # from R656b 50-digit cert
C_dia4_z4 = 0.005746  # from R656b 50-digit cert

print("========================================================================================================================", flush=True)
print("ROUND 657: INDEPENDENT EXACT-GIBBS SANITY VERIFICATION OF EVERY SINGLE INEQUALITY IN FCRT-17 [T] (m0^2 = 4.0, T_4^4)!", flush=True)
print("========================================================================================================================", flush=True)
print("  sum(f01^2) = %.1f | G_4D(0; 4.0) on T_4^4 = %.6f (Z^4 = %.6f) | FCRT-17 Dia4_UB = %.6f" %
      (sum_f01_2, G0_t4, G0_z4, C_dia4_z4), flush=True)

rng = np.random.default_rng(202612194)
for beta in [0.5, 0.742, 1.0, 2.0, 5.0]:
    u = np.zeros((L, L, L, L, 4, 3), dtype=np.float64)
    for _ in range(30): guard(); exact_gibbs_sweep_sc(u, beta, m0_sq, rng)
    op_l, ol1_l, ol2_l, u2_l = [], [], [], []
    n_m = 500
    for _ in range(n_m):
        guard(); exact_gibbs_sweep_sc(u, beta, m0_sq, rng)
        u0 = u[..., 0, :]; u1 = u[..., 1, :]
        op = 4.0 * float(np.sum(f01 * (u0[..., 1]*u1[..., 0] - u0[..., 0]*u1[..., 1])))
        up = np.roll(u, -1, axis=1)
        ol1 = 2.0 * float(np.sum(a1[..., None] * (u[..., 0]*up[..., 1] - u[..., 1]*up[..., 0])))
        ol2 = 4.0 * float(np.sum((a1[..., None]**2) * (u[..., 0]*up[..., 0] + u[..., 1]*up[..., 1])))
        op_l.append(op); ol1_l.append(ol1); ol2_l.append(ol2)
        u2_l.append(float(np.mean(np.sum(u * u, axis=-1))))
    op_a, ol1_a, ol2_a = map(np.array, (op_l, ol1_l, ol2_l))
    # Convert d^2/dB^2|_0 ln Z to per-(sum th^2) coefficient: divide by (2 * sum_f01_2)!
    c_para_mc = (beta**2) * float(np.mean(op_a**2)) / (2.0 * sum_f01_2)
    c_dia4_mc = float(np.mean(beta * ol2_a - (beta**2) * (ol1_a**2))) / (2.0 * sum_f01_2)
    u2_mc = float(np.mean(u2_l))
    y_ub = 3.0 * G0_z4 / beta
    # Single-plane FCRT-17 Gain_LB (and 6-way FCRT-17 Gain_LB):
    c_para_lb_1pl = (4.0 * math.pi) / ((8.0 + m0_sq + 6.0 * y_ub) * (16.0 + m0_sq + 6.0 * y_ub))
    c_para_lb_6wy = c_para_lb_1pl / 6.0
    ok1 = (u2_mc <= y_ub + 1e-6)
    ok2 = (c_dia4_mc <= C_dia4_z4 + 1e-4)
    ok3 = (c_para_mc >= c_para_lb_1pl - 1e-4)
    ok4 = (c_para_mc - c_dia4_mc >= c_para_lb_6wy - C_dia4_z4)
    print("  beta=%5.3f | <u^2>=%.4f<=%.4f(%s) | Dia4_MC=%.5f<=%.5f(%s) | Para_MC=%.5f>=LB1=%.5f(%s) | NET_MC=%+.5f >= LB6-Dia4=%+.5f (%s)" %
          (beta, u2_mc, y_ub, "OK" if ok1 else "FAIL",
           c_dia4_mc, C_dia4_z4, "OK" if ok2 else "FAIL",
           c_para_mc, c_para_lb_1pl, "OK" if ok3 else "FAIL",
           c_para_mc - c_dia4_mc, c_para_lb_6wy - C_dia4_z4, "ALL OK!!" if (ok1 and ok2 and ok3 and ok4) else "FAIL!!"), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
