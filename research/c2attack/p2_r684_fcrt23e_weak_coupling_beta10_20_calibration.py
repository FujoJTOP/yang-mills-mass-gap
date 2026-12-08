import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 150_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 684: FCRT-23e — ADVERSARIAL WEAK-COUPLING (beta = 2.0, 5.4, 10.0, 20.0)
# & SMALL-AMPLITUDE (B = 0.15 vs B = 0.60) CALIBRATION OF COMPACT Delta F_para!
#
# CRITICAL SANITY AUDIT (AGENTS.md §2):
#   In R682, dBeta_para(b=2.0, m2=4) = +0.1432 and dBeta_para(b=0.742, m2=4) = +0.2618!
#   Wait: why is +0.1432 ~ 2.5x larger than our 1-loop Gain_LB ~ 0.055 at m2=4?!
#   CHECK BOTH POSSIBILITIES RIGHT NOW:
#     (A) Is dBeta_para(beta -> infty) approaching the EXACT 1-loop value (which is
#         O(beta^0) constant as beta -> infty!), OR is there a hidden O(u^2) gauge-fixing
#         cross-term in S_para^{HK} that stays nonzero even at small B?
#     (B) Check beta -> 5.4, 10.0, 20.0 AND small B = 0.15 vs B = 0.60!
# =============================================================================

_src = pathlib.Path(__file__).with_name("p2_r682_fcrt23d_compact_paramag_vs_tadpole_separation.py").read_text(encoding="utf-8")
_defs = _src.split("print(\"=========")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r682_fcrt23d_compact_paramag_vs_tadpole_separation.py"))}
exec(_defs, _ns)

L = _ns["L"]; grid = _ns["grid"]
qexp = _ns["qexp"]; qlog = _ns["qlog"]; qsqrt = _ns["qsqrt"]; qmul = _ns["qmul"]; qconj = _ns["qconj"]
build_R = _ns["build_R"]; geodesic_action = _ns["geodesic_action"]
sweep_compact_even = _ns["sweep_compact_even"]; eval_S_para_compact_HK = _ns["eval_S_para_compact_HK"]

print("========================================================================================================================", flush=True)
print("ROUND 684: FCRT-23e — WEAK-COUPLING & SMALL-B CALIBRATION OF COMPACT SU(2)^E Delta F_para (m0^2 = 4.0)!", flush=True)
print("========================================================================================================================", flush=True)

rng = np.random.default_rng(202612265)
for B_amp in [0.15, 0.60]:
    A_wave = np.zeros((L, L, L, L, 4, 3))
    A_wave[..., 1, 2] = B_amp * np.sin(2.0 * math.pi * grid[0] / L)
    V_wave = qexp(A_wave); Vh_w = qsqrt(V_wave); Rh_w = build_R(Vh_w)
    S_bg = geodesic_action(V_wave)
    print("\n--- AbelianWave B = %.2f (S_geo(V) = %.4f, m0^2 = 4.0) ---" % (B_amp, S_bg), flush=True)
    for beta in [2.0, 5.4, 10.0, 20.0]:
        U_pos = V_wave.copy()
        for _ in range(35): guard(); sweep_compact_even(U_pos, V_wave, Vh_w, Rh_w, beta, 4.0, rng, u1_only=False)
        bsp = []
        for _ in range(90):
            guard(); sweep_compact_even(U_pos, V_wave, Vh_w, Rh_w, beta, 4.0, rng, u1_only=False)
            u = qlog(qmul(qconj(Vh_w), qmul(U_pos, qconj(Vh_w))))
            sp, _ = eval_S_para_compact_HK(V_wave, Vh_w, Rh_w, u)
            bsp.append(beta * sp)
        arr = np.array(bsp)
        mean_bsp = float(np.mean(arr)); se_bsp = float(np.std(arr, ddof=1)) / math.sqrt(len(arr))
        dF_lin = 0.5 * mean_bsp
        print("  beta=%5.1f | E[beta*S_para]=%+.4f+/-%.4f | dF_lin=%+.4f | dBeta_para_lin = %+.5f" %
              (beta, mean_bsp, se_bsp, dF_lin, dF_lin / S_bg), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
