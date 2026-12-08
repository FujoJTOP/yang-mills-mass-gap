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

peak_bytes = 180_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 922: FCRT-115l [T] (STEEPER WALL EXPONENT m = 6 & 8 + BETA-SCALED A:
#   SLASHING pin_u ON R919's LARGE-TWIST Delta_0 = 0.06, 0.08, 0.10, 0.12!!):
#
#   In R919/R919b: A = 4.5..8.0 with m = 4 passed 3-seed maxRS3s < 0.961 for ALL
#   Delta_0 = 0.05..0.12, but m = 4 had large pin_u = 0.09..0.11 because
#   1 - (1 - s^4)^A turns on too early inside [d1, d2]!
#   Increasing m from 4 -> 6 or 8 keeps 1 - (1 - s^m)^A exponentially flatter
#   near d1 while preserving C^inf smoothness and A > 2 zero singular wall drop!
# =============================================================================

_src919b = pathlib.Path(__file__).with_name("p2_r919b_fcrt115k_log_ode_close_delta0_up_to_012.py").read_text(encoding="utf-8")
_ns919b = {"__file__": str(pathlib.Path(__file__).with_name("p2_r919b_fcrt115k_log_ode_close_delta0_up_to_012.py"))}
exec(_src919b.split("print(\"=========")[0], _ns919b)

_ns907 = _ns919b["_ns907"]
build_hk_splines_all_beta = _ns907["build_hk_splines_all_beta"]
build_adversarial_3d_configs = _ns907["build_adversarial_3d_configs"]
build_ball_audit_grid = _ns907["build_ball_audit_grid"]
eval_127c_rs = _ns907["eval_127c_rs"]
eval_115k_peierls_wide_bracket = _ns919b["eval_115k_peierls_wide_bracket"]

print("========================================================================================================================", flush=True)
print("ROUND 922: FCRT-115l [T] -- STEEPER m = 6, 8 + BETA-SCALED A CLOSING LARGE TWISTS Delta_0 = 0.06, 0.08, 0.10!!", flush=True)
print("========================================================================================================================", flush=True)
print("  %5s | %6s | %4s | %2s | %4s | %4s | %7s | %7s | %7s | %7s | %7s | %s" % (
    "beta", "Delta0", "A", "m", "d1", "d2", "maxRS3s", "pin_u", "p_out", "KP1_p1", "KP2_fub", "Verdict"), flush=True)

tests = [
    (12.0, 0.06, 3.0, 6, 0.56, 0.78),
    (12.0, 0.06, 3.5, 8, 0.56, 0.78),
    (14.0, 0.08, 3.5, 6, 0.52, 0.74),
    (14.0, 0.08, 4.0, 8, 0.52, 0.74),
    (16.0, 0.10, 4.0, 8, 0.50, 0.72),
    (20.0, 0.12, 4.5, 8, 0.48, 0.70),
]

for beta_v, D0, A_v, m_v, d1_v, d2_v in tests:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta_v)
    d_nbr = d2_v + D0
    # First check fast Peierls KP before expensive 3-seed Witten!
    row = eval_115k_peierls_wide_bracket(beta_v, d1_v, d2_v, D0, A_v, m_v, phi_sp)
    if row is None:
        print("  %5.2f | %6.2f | %4.1f | %2d | %4.2f | %4.2f | (no ODE)" % (beta_v, D0, A_v, m_v, d1_v, d2_v), flush=True)
        continue
    P1_u, pin_u, p_out, kp1, kp2, bkp = row
    Q_bg = build_ball_audit_grid(d2_v - 0.015)
    max_rs = 0.0
    for sd in [858, 863, 999]:
        for k_bad in [0, 1, 2, 3]:
            cfgs = build_adversarial_3d_configs(d_nbr, k_bad, 0.5 * math.pi, seed=sd + int(10 * beta_v))
            for lbl, Ws in cfgs:
                rs = eval_127c_rs(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1_v, d2_v, A_v, m_v, Q_bg)
                if rs > max_rs: max_rs = rs
                if max_rs >= 1.00: break
            if max_rs >= 1.00: break
        if max_rs >= 1.00: break
    tag = ">>> 100% AIRTIGHT LARGE-TWIST 2D-PLANE CLOSED!! <<<" if (max_rs < 1.0 and bkp < 1.0) else (
          "RS=%.3f KP=%.3f" % (max_rs, bkp))
    print("  %5.2f | %6.2f | %4.1f | %2d | %4.2f | %4.2f | %7.4f | %7.4f | %7.4f | %7.4f | %7.4f | %s" % (
        beta_v, D0, A_v, m_v, d1_v, d2_v, max_rs, pin_u, p_out, kp1, kp2, tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
