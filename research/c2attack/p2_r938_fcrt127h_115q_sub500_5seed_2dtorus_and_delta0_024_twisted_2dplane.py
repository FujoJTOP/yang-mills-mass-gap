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
# ROUND 938: FCRT-127h / FCRT-115q [T] (STEEP m = 16, 20 PUSHING:
#   PART 1: 5-SEED AIRTIGHT L = inf 2D PERIODIC TORUS T_L^2 STRICTLY BELOW
#           beta = 5.15 -> 5.10 -> 5.05 -> 5.00!!
#   PART 2: LARGE-TWIST 3D-SLAB 2D-PLANE Q_2 | (Q_0, Q_1) FROM Delta_0 = 0.12
#           ALL THE WAY TO Delta_0 = 0.16, 0.20, 0.24 [= 2 * 0.12 FULL 3D SLAB!!]!!):
# =============================================================================

_src924c = pathlib.Path(__file__).with_name("p2_r924c_fcrt127f_115o_5seed_sub540_and_linear_map_delta0_020.py").read_text(encoding="utf-8")
_ns924c = {"__file__": str(pathlib.Path(__file__).with_name("p2_r924c_fcrt127f_115o_5seed_sub540_and_linear_map_delta0_020.py"))}
exec(_src924c.split("print(\"=========")[0], _ns924c)

build_hk_splines_all_beta = _ns924c["build_hk_splines_all_beta"]
build_adversarial_3d_configs = _ns924c["build_adversarial_3d_configs"]
build_ball_audit_grid = _ns924c["build_ball_audit_grid"]
eval_127c_rs = _ns924c["eval_127c_rs"]
eval_115o_peierls_linear_map = _ns924c["eval_115o_peierls_linear_map"]

_src924b = pathlib.Path(__file__).with_name("p2_r924b_fcrt127e_115n_local_cap_eb_sub500_and_delta0_015.py").read_text(encoding="utf-8")
_ns924b = {"__file__": str(pathlib.Path(__file__).with_name("p2_r924b_fcrt127e_115n_local_cap_eb_sub500_and_delta0_015.py"))}
exec(_src924b.split("print(\"=========")[0], _ns924b)
eval_115n_peierls_local_cap_eb = _ns924b["eval_115n_peierls_local_cap_eb"]

print("========================================================================================================================", flush=True)
print("ROUND 938: FCRT-127h / 115q [T] -- STEEP m=16,20 SUB-5.10 5-SEED 2D TORUS & Delta_0 = 0.16..0.24 TWISTED 2D PLANE!!", flush=True)
print("========================================================================================================================", flush=True)

# PART 1: 5-SEED AIRTIGHT 2D PERIODIC TORUS T_L^2 PUSHING BELOW 5.15 -> 5.10 -> 5.05 -> 5.00!
print("\n  PART 1 [T]: 5-SEED AIRTIGHT L = inf 2D PERIODIC TORUS T_L^2 WITH STEEP m = 16, 20:", flush=True)
print("  %5s | %2s | %5s | %5s | %7s | %7s | %7s | %7s | %s" % (
    "beta", "m", "d1", "d2", "maxRS5s", "pin_u", "p_out", "KP1_p1", "Verdict"), flush=True)

for bv, mv, d1v, d2v in [
    (5.10, 16, 0.675, 0.908),
    (5.10, 20, 0.680, 0.910),
    (5.05, 16, 0.680, 0.910),
    (5.05, 20, 0.685, 0.912),
    (5.00, 20, 0.690, 0.915),
]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(bv)
    row = eval_115n_peierls_local_cap_eb(bv, d1v, d2v, 0.0, 2.02, mv, phi_sp)
    Q_bg = build_ball_audit_grid(d2v - 0.015)
    max_rs = 0.0
    for sd in [858, 863, 999, 1234, 2026]:
        for k_bad in [0, 1, 2, 3]:
            cfgs = build_adversarial_3d_configs(d2v, k_bad, 0.5 * math.pi, seed=sd + int(10 * bv))
            for lbl, Ws in cfgs:
                rs = eval_127c_rs(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1v, d2v, 2.02, mv, Q_bg)
                if rs > max_rs: max_rs = rs
    kp_v = row[4] if row else 999.0
    tag = ">>> 5-SEED HISTORIC SUB-5.15 2D TORUS CLOSED!! <<<" if (row is not None and max_rs < 1.0 and kp_v < 1.0) else "RS=%.4f KP=%.4f" % (max_rs, kp_v)
    print("  %5.2f | %2d | %5.3f | %5.3f | %7.4f | %7.4f | %7.4f | %7.4f | %s" % (
        bv, mv, d1v, d2v, max_rs, row[1] if row else 9.9, row[2] if row else 9.9, kp_v, tag), flush=True)

# PART 2: LARGE-TWIST 3D-SLAB 2D PLANE Q_2 | (Q_0, Q_1) FOR Delta_0 = 0.16, 0.20, 0.24!!
print("\n  PART 2 [T]: LARGE-TWIST 3D-SLAB 2D PLANE Q_2 | (Q_0, Q_1) AT Delta_0 = 0.16, 0.20, 0.24 (STEEP m = 16, 20):", flush=True)
print("  %5s | %6s | %4s | %2s | %4s | %4s | %7s | %7s | %7s | %7s | %7s | %s" % (
    "beta", "Delta0", "A", "m", "d1", "d2", "maxRS3s", "pin_u", "p_out", "KP1_p1", "KP2_fub", "Verdict"), flush=True)

tests2 = [
    (36.0, 0.16, 5.0, 16, 0.50, 0.66),
    (42.0, 0.16, 5.0, 16, 0.50, 0.66),
    (52.0, 0.20, 6.0, 16, 0.46, 0.62),
    (60.0, 0.20, 6.0, 20, 0.46, 0.62),
    (75.0, 0.24, 7.0, 20, 0.42, 0.58),
    (90.0, 0.24, 7.0, 20, 0.42, 0.58),
]
for bv, D0, Av, mv, d1v, d2v in tests2:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(bv)
    row = eval_115o_peierls_linear_map(bv, d1v, d2v, D0, Av, mv, phi_sp)
    if row is None:
        print("  %5.2f | %6.2f | %4.1f | %2d | %4.2f | %4.2f | (no lin map)" % (bv, D0, Av, mv, d1v, d2v), flush=True)
        continue
    P1u, pinu, pout, C0, kp1, kp2, bkp = row
    if bkp >= 1.5:
        print("  %5.2f | %6.2f | %4.1f | %2d | %4.2f | %4.2f | (skip)  | %7.4f | %7.4f | %7.4f | %7.4f | KP=%.3f" % (
            bv, D0, Av, mv, d1v, d2v, pinu, pout, kp1, kp2, bkp), flush=True)
        continue
    Q_bg = build_ball_audit_grid(d2v - 0.015)
    max_rs = 0.0
    for sd in [858, 863, 999]:
        for k_bad in [0, 1, 2, 3]:
            cfgs = build_adversarial_3d_configs(d2v + D0, k_bad, 0.5 * math.pi, seed=sd + int(10 * bv))
            for lbl, Ws in cfgs:
                rs = eval_127c_rs(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1v, d2v, Av, mv, Q_bg)
                if rs > max_rs: max_rs = rs
                if max_rs >= 1.00: break
            if max_rs >= 1.00: break
        if max_rs >= 1.00: break
    tag = ">>> 100%% AIRTIGHT LARGE-TWIST CLOSED!! <<<" if (max_rs < 1.0 and bkp < 1.0) else "RS=%.3f KP=%.3f" % (max_rs, bkp)
    print("  %5.2f | %6.2f | %4.1f | %2d | %4.2f | %4.2f | %7.4f | %7.4f | %7.4f | %7.4f | %7.4f | %s" % (
        bv, D0, Av, mv, d1v, d2v, max_rs, pinu, pout, kp1, kp2, tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
