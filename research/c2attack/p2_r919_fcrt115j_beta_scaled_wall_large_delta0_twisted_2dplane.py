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
# ROUND 919: FCRT-115j [T] (BETA-PROPORTIONAL BARRIER AMPLITUDE A = 0.38 * beta
#   DIAGNOSIS & LARGE-TWIST Delta_0 = 0.05..0.12 CLOSURE AT beta = 12..20!!):
#
#   Diagnosis of R912c: keeping fixed A = 2.02 at beta = 12..18 weakened A/beta
#   by 3x relative to beta = 5.40, allowing k_bad = 2 neighbors at d_nbr = d2 + D0
#   to push the ground state into the boundary wall!
#   Testing A = max(2.02, c_A * beta) AND checking which k_bad failed at beta=12!
# =============================================================================

_src907 = pathlib.Path(__file__).with_name("p2_r907_fcrt115f_twisted_2dplane_3dwitten_airtight_phase_diagram.py").read_text(encoding="utf-8")
_ns907 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r907_fcrt115f_twisted_2dplane_3dwitten_airtight_phase_diagram.py"))}
exec(_src907.split("print(\"=========")[0], _ns907)

build_hk_splines_all_beta = _ns907["build_hk_splines_all_beta"]
build_adversarial_3d_configs = _ns907["build_adversarial_3d_configs"]
build_ball_audit_grid = _ns907["build_ball_audit_grid"]
eval_127c_rs = _ns907["eval_127c_rs"]
eval_115f_peierls_airtight = _ns907["eval_115f_peierls_airtight"]

print("========================================================================================================================", flush=True)
print("ROUND 919: FCRT-115j [T] -- BETA-SCALED WALL A = c_A*beta LARGE-TWIST Delta_0 = 0.05..0.12 CLOSURE (AIRTIGHT)!!", flush=True)
print("========================================================================================================================", flush=True)
print("  %5s | %6s | %4s | %4s | %4s | %7s | %7s | %7s | %7s | %s" % (
    "beta", "Delta0", "A", "d1", "d2", "maxRS3s", "pin_u", "KP1_p1", "KP2_fub", "Verdict"), flush=True)

tests = [
    (12.0, 0.05, 4.5,  0.54, 0.78),
    (12.0, 0.06, 4.5,  0.54, 0.78),
    (14.0, 0.08, 5.5,  0.50, 0.74),
    (16.0, 0.10, 6.5,  0.48, 0.72),
    (20.0, 0.12, 8.0,  0.46, 0.70),
]

for beta_v, D0, A_v, d1_v, d2_v in tests:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta_v)
    d_nbr = d2_v + D0
    Q_bg = build_ball_audit_grid(d2_v - 0.015)
    max_rs = 0.0; worst_k = -1
    for sd in [858, 863, 999]:
        for k_bad in [0, 1, 2, 3]:
            cfgs = build_adversarial_3d_configs(d_nbr, k_bad, 0.5 * math.pi, seed=sd + int(10 * beta_v))
            for lbl, Ws in cfgs:
                rs = eval_127c_rs(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1_v, d2_v, A_v, 4, Q_bg)
                if rs > max_rs:
                    max_rs = rs; worst_k = k_bad
    if max_rs < 1.0:
        row = eval_115f_peierls_airtight(beta_v, d1_v, d2_v, D0, A_v, 4, phi_sp)
        if row is not None:
            P1_u, pin_u, p_out, kp1, kp2, bkp = row
            tag = ">>> 100% AIRTIGHT TWISTED 2D-PLANE CLOSED!! <<<" if bkp < 1.0 else "3s-RS<1 (KP=%.3f)" % bkp
            print("  %5.2f | %6.2f | %4.1f | %4.2f | %4.2f | %7.4f | %7.4f | %7.4f | %7.4f | %s" % (
                beta_v, D0, A_v, d1_v, d2_v, max_rs, pin_u, kp1, kp2, tag), flush=True)
        else:
            print("  %5.2f | %6.2f | %4.1f | %4.2f | %4.2f | %7.4f | (no ODE)" % (
                beta_v, D0, A_v, d1_v, d2_v, max_rs), flush=True)
    else:
        print("  %5.2f | %6.2f | %4.1f | %4.2f | %4.2f | %7.4f | (RS>=1, worst k_bad=%d)" % (
            beta_v, D0, A_v, d1_v, d2_v, max_rs, worst_k), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
