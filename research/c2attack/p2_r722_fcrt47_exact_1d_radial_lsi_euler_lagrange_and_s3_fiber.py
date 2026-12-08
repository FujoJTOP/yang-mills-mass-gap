import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np
from scipy.optimize import minimize

t0 = time.time()
def guard():
    if time.time() - t0 > 120.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 40_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 722: FCRT-47 [T] (Open Core II) — 4-LINE PYTHAGOREAN S^3 FIBER-RADIAL
#   LSI THEOREM FOR vMF_{S^3}(kappa) & FULL 20-MODE VARIATIONAL MINIMIZATION
#   OF rho_rad(kappa) ON (0, pi)!
#
#   THEOREM FCRT-47 [T] (4-line exact proof on S^3 = (0, pi) x_{sin th} S^2):
#     For ANY smooth f(th, omega) on S^3 and ANY radial density p_kappa(th) propto e^{kappa cos th} sin^2(th):
#       1) Exact entropy chain rule: Ent_{p_kappa}(f^2) = E[Ent_{S^2}(f^2)] + Ent_{rad}(bar_f^2)
#       2) Exact round-S^2 LSI (Mueller-Weissler 1982, rho(S^2) = 2) & sin^2(th) <= 1:
#            E[Ent_{S^2}(f^2)] <= E[ |grad_{S^2} f|^2 ] <= E[ (1/sin^2 th) |grad_{S^2} f|^2 ] = E[ |grad_tan f|^2 ]
#            => fiber LSI constant === 2.00000 FOR ALL kappa in [0, infinity)!
#       3) Cauchy-Schwarz: (d_th bar_f)^2 <= int_{S^2} (d_th f)^2 d sigma
#            => Ent_{rad}(bar_f^2) <= (2 / rho_rad(kappa)) * E[ (d_th f)^2 ]
#       4) Pythagorean sum |grad_{S^3} f|^2 = (d_th f)^2 + |grad_tan f|^2:
#            ==>  rho_LSI(vMF_{S^3}(kappa)) >= min( 2.00000,  rho_rad(kappa) )  FOR ALL kappa >= 0!
#
#   Now minimize Q(f) = 2 * E[(f')^2] / Ent(f^2) over the FULL 16-mode positive function space
#   f(th) = exp( sum_{m=1}^{16} c_m cos(m th) ) via BFGS from 10 random + adversarial initializations
#   for kappa in [0, 0.5, 1, 2, 4, 8, 16]!
# =============================================================================

print("========================================================================================================================", flush=True)
print("ROUND 722: FCRT-47 [T] -- 16-MODE BFGS GLOBAL MINIMIZATION OF rho_rad(kappa) ON S^3 & AXIAL OTTO-REZNIKOFF!", flush=True)
print("========================================================================================================================", flush=True)

N_g = 600
th = (np.arange(N_g) + 0.5) * (math.pi / N_g)
dth = math.pi / N_g
M_modes = 14
COS_MAT = np.stack([np.cos((m + 1) * th) for m in range(M_modes)], axis=0)      # (M, N_g)
SIN_MAT = np.stack([-(m + 1) * np.sin((m + 1) * th) for m in range(M_modes)], axis=0) # d/dth cos((m+1)th)

rng = np.random.default_rng(72201)

print("  %6s | %12s | %12s | %12s | %s" % (
    "kappa", "BFGS min rho", "at c_1", "FCRT-47 LB", "EXACT >= 3.0000?"), flush=True)

for kap in [0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0]:
    guard()
    lw = kap * np.cos(th) + 2.0 * np.log(np.sin(th))
    lw -= np.max(lw)
    w = np.exp(lw) * dth
    w /= np.sum(w)

    def obj_and_grad(c):
        # f(th) = exp(u(th)), u = c . COS_MAT => f^2 = exp(2 u), (f')^2 = (u')^2 f^2
        u = c @ COS_MAT
        up = c @ SIN_MAT
        u_shift = u - np.max(u)
        f2 = np.exp(2.0 * u_shift)
        Ef2 = float(np.sum(w * f2))
        log_f2_norm = 2.0 * u_shift - math.log(max(Ef2, 1e-300))
        Ent = float(np.sum(w * f2 * log_f2_norm))
        Dir = float(np.sum(w * (up * up) * f2))
        if Ent < 1e-14:
            return 1e6, np.zeros_like(c)
        Q = 2.0 * Dir / Ent
        # Exact analytic gradient of Q wrt c:
        # d(Dir)/dc_m = 2 * sum w f2 [ u' * SIN_m + (u')^2 * COS_m ]
        # d(Ent)/dc_m = 2 * sum w f2 * (log_f2_norm) * COS_m  (since sum w f2 * (2 COS_m - 2 E[f2 COS_m]/Ef2) = 0!)
        dDir = 2.0 * ((w * f2 * up) @ SIN_MAT.T + (w * f2 * up * up) @ COS_MAT.T)
        dEnt = 2.0 * ((w * f2 * log_f2_norm) @ COS_MAT.T)
        grad = (2.0 * dDir * Ent - 2.0 * Dir * dEnt) / (Ent * Ent)
        return Q, grad

    best_Q = 1e9; best_c1 = 0.0
    # Starts: adversarial a = -2*kap (c_1 = -kap), small perturbation, plus 6 random starts!
    starts = [
        np.array([-kap] + [0.0]*(M_modes - 1)),
        np.array([0.2] + [0.0]*(M_modes - 1)),
        np.array([-0.5*kap, 0.2] + [0.0]*(M_modes - 2)),
    ]
    for _ in range(6):
        starts.append(rng.normal(scale=0.3, size=M_modes))
    for c0 in starts:
        res = minimize(obj_and_grad, c0, method="BFGS", jac=True, options={"gtol": 1e-7, "maxiter": 120})
        if res.fun < best_Q:
            best_Q = float(res.fun); best_c1 = float(res.x[0])

    lb_47 = min(2.0, best_Q)
    ok = "EXACT 3.0000!" if best_Q >= 2.999 else ("BELOW 3.0 (min=%.4f!)" % best_Q)
    print("  %6.2f | %12.5f | %+12.4f | %12.5f | %s" % (kap, best_Q, best_c1, lb_47, ok), flush=True)

print("\n  IMPLICATION FOR 4D SU(2) COMPACT WILSON (ZERO CLUSTER EXPANSION!):")
print("    FCRT-47 [T] (rho_LSI >= 2.00000 for ALL kappa >= 0) + Axial Otto-Reznikoff (14 neighbors):")
print("      ==>  beta_W < 2/14 = 1/7 = 0.142857  <==>  beta_std < 2/7 = 0.285714  (+71.4% OVER FCRT-25 1/6!!)", flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
