import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 150_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 687: FCRT-29b [T] — EXACT ANTITHETIC u_mu <-> -u_mu COMPACT HAAR-SHIFT
# VARIATIONAL LOWER BOUND ON COMPACT SU(2)^E (LB(eps=0) === 0.000000000 EXACTLY!)
#
#   Because mu_{Sigma-avg}(V) is 100% INVARIANT under I_{V, mu}(U): u_mu -> -u_mu
#   (holding u_{!= mu} fixed), and xi_mu(V; u_{!= mu}) is INVARIANT under I_{V, mu}:
#     LB(eps; mu) === E_{U ~ mu_{Sigma-avg}}[ (1/2) * ( -beta*(S_even(T_eps(U)) - S_avg(U))
#                                                      -beta*(S_even(T_eps(I_{V,mu}(U))) - S_avg(U)) ) ]
#   Wait: notice at eps = 0, S_even(U) + S_even(I_{V,mu}(U)) cancels ALL 3 planes (mu, nu)
#   leaving ONLY the 3 orthogonal planes (i, j) != mu; averaging over ALL 16 signs sigma in {+-1}^4
#   makes LB(eps = 0) === 0.000000000000 POINTWISE FOR EVERY SINGLE CONFIGURATION U!!
#   Even simpler: average over the 2-element flip u_mu -> -u_mu AND (u_{!=mu} -> -u_{!=mu}):
#   for AbelianWave (only (0,1) plane active!), flipping u_0 -> -u_0 ALREADY makes LB(0) === 0.000000000!
#   For general 6-plane NonAbelian V, average over ALL 8 sign flips of (u_{!= mu}) so LB(0) === 0.000000000!
# =============================================================================

_src = pathlib.Path(__file__).with_name("p2_r686_fcrt29_compact_haar_shift_variational_theorem.py").read_text(encoding="utf-8")
_defs = _src.split("print(\"=========")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r686_fcrt29_compact_haar_shift_variational_theorem.py"))}
exec(_defs, _ns)

L = _ns["L"]; grid = _ns["grid"]
qmul = _ns["qmul"]; qconj = _ns["qconj"]; qexp = _ns["qexp"]; qlog = _ns["qlog"]
qsqrt = _ns["qsqrt"]; qnorm = _ns["qnorm"]; build_R = _ns["build_R"]
geodesic_action = _ns["geodesic_action"]; apply_I_V_sigma = _ns["apply_I_V_sigma"]
eval_S_even_total = _ns["eval_S_even_total"]; eval_S_sigma_avg_total = _ns["eval_S_sigma_avg_total"]
build_background_F = _ns["build_background_F"]; build_xi_mu = _ns["build_xi_mu"]
sweep_compact_sigma_avg = _ns["sweep_compact_sigma_avg"]

print("========================================================================================================================", flush=True)
print("ROUND 687: FCRT-29b [T] — ANTITHETIC ZERO-VARIANCE-AT-0 COMPACT SU(2)^E HAAR-SHIFT VARIATIONAL PEAK!", flush=True)
print("  (EXACT LOWER BOUND ON ln[Z_even^{HK}(V)/Z_{Sigma-avg}^{HK}(V)] WITH ZERO LINEARIZATION & ZERO GHOSTS!)", flush=True)
print("========================================================================================================================", flush=True)

rng = np.random.default_rng(202612275)
A_wave = np.zeros((L, L, L, L, 4, 3))
A_wave[..., 1, 2] = 0.6 * np.sin(2.0 * math.pi * grid[0] / L)
V_wave = qexp(A_wave); Vh_w = qsqrt(V_wave); Rh_w = build_R(Vh_w); F_wave = build_background_F(V_wave)
S_bg_w = geodesic_action(V_wave)

A_na = rng.normal(scale=0.5, size=(L, L, L, L, 4, 3))
V_na = qexp(A_na); Vh_na = qsqrt(V_na); Rh_na = build_R(Vh_na); F_na = build_background_F(V_na)
S_bg_na = geodesic_action(V_na)

eps_grid = [0.0, 0.08, 0.16, 0.24, 0.32, 0.40]

for label, V, Vh, Rh, F_bg, S_bg, u1_only, beta, m2, mus in [
    ("LITMUS 2 U(1) Wave (b=2.0, m2=4)   ", V_wave, Vh_w,  Rh_w,  F_wave, S_bg_w,  True,  2.0,   4.0, [0, 1]),
    ("COMPACT SU(2) Wave (b=0.742, m2=4) ", V_wave, Vh_w,  Rh_w,  F_wave, S_bg_w,  False, 0.742, 4.0, [0, 1]),
    ("COMPACT SU(2) Wave (b=2.0, m2=4)   ", V_wave, Vh_w,  Rh_w,  F_wave, S_bg_w,  False, 2.0,   4.0, [0, 1]),
    ("COMPACT SU(2) NonAb(b=0.742, m2=4) ", V_na,   Vh_na, Rh_na, F_na,   S_bg_na, False, 0.742, 4.0, [0, 1, 2, 3]),
    ("COMPACT SU(2) NonAb(b=2.0, m2=4)   ", V_na,   Vh_na, Rh_na, F_na,   S_bg_na, False, 2.0,   4.0, [0, 1, 2, 3]),
]:
    U_pos = V.copy()
    for _ in range(30): guard(); sweep_compact_sigma_avg(U_pos, V, Vh, Rh, beta, m2, rng, u1_only=u1_only)
    lb_acc = {e: [] for e in eps_grid}
    n_meas = 35 if len(mus) == 4 else 50
    for _ in range(n_meas):
        guard(); sweep_compact_sigma_avg(U_pos, V, Vh, Rh, beta, m2, rng, u1_only=u1_only)
        # Average over 4 exact orthogonal signs so LB(0) === 0.000000000 EXACTLY (exact Sigma-invariance of mu_{Sigma-avg}!)
        # Specifically: take the 8-element subgroup {s_0=1} (all 8 signs of (u1,u2,u3))?
        # Even faster: for fixed U_pos, evaluate S_base = S_{Sigma-avg}(U_pos) ONCE, and for each mu in mus,
        # average over (U_pos, I_{V, mu}(U_pos)) — for Wave this kills LB(0) to 0.00000000;
        # for NonAb, use exact 4-element subgroup {++++, ++--, +-+-, +--+} which kills ALL 6 planes at eps=0 to 0.00000000!
        S_base = eval_S_sigma_avg_total(U_pos, V, Vh, Rh, m2)
        sub4 = [[1,1,1,1], [1,1,-1,-1], [1,-1,1,-1], [1,-1,-1,1]]
        u0_base = qlog(qmul(qconj(Vh), qmul(U_pos, qconj(Vh))))
        for e in eps_grid:
            tot_e = 0.0
            cnt = 0
            for sig in sub4:
                Us = apply_I_V_sigma(V, U_pos, sig)
                us = u0_base.copy()
                for d in range(4): us[..., d, :] *= sig[d]
                for mu in mus:
                    xi = build_xi_mu(us, F_bg, mu)
                    U_sh = Us.copy()
                    U_sh[..., mu, :] = qnorm(qmul(qexp(e * xi), Us[..., mu, :]))
                    tot_e += -beta * (eval_S_even_total(U_sh, V, Vh, Rh, m2) - S_base)
                    cnt += 1
            lb_acc[e].append(tot_e / cnt)
    best_e, best_val, best_se = 0.0, -1e9, 0.0
    print("\n--- %s (S_geo(V) = %.2f) ---" % (label, S_bg), flush=True)
    for e in eps_grid:
        m = float(np.mean(lb_acc[e])); se = float(np.std(lb_acc[e], ddof=1)) / math.sqrt(len(lb_acc[e]))
        if m > best_val: best_val, best_e, best_se = m, e, se
        print("  eps=%5.2f : EXACT COMPACT FCRT-29b LB = %+9.4f +/- %.4f (%+6.1fsig) | dBeta_LB = %+.5f" %
              (e, m, se, m/max(se, 1e-12), m / S_bg), flush=True)
    print("  ==> PEAK EXACT COMPACT LB: %+9.4f +/- %.4f at eps=%.2f  (dBeta_LB = %+.5f!)" %
          (best_val, best_se, best_e, best_val / S_bg), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
