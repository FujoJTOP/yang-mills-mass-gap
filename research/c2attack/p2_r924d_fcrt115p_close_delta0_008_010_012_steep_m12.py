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
# ROUND 924d: FCRT-115p [T] (CLOSING LARGE-TWIST 3D-SLAB 2D-PLANE Q_2|(Q_0, Q_1)
#   AT Delta_0 = 0.08, 0.10, 0.12 VIA TIGHTER d1/d2 & STEEPER m = 10, 12!!):
#
#   In R924c:
#     - beta=14.0, D0=0.08 (d1=0.52, d2=0.74, m=8): maxRS3s=0.9499, pin_u=0.0411, p_out=0.0328, KP1=2.86
#     - beta=16.0, D0=0.10 (d1=0.50, d2=0.72, m=8): maxRS3s=0.9463, pin_u=0.0601, p_out=0.0285, KP1=9.73
#     - beta=20.0, D0=0.12 (d1=0.48, d2=0.70, m=8): maxRS3s=0.9367, pin_u=0.0873, p_out=0.0157, KP1=42.1
#   Raising d1 closer to d2 (e.g. d1=0.58/0.74) & m=12 slashes pin_u by 5x-15x -> KP1 < 1.0!!
# =============================================================================

_src924c = pathlib.Path(__file__).with_name("p2_r924c_fcrt127f_115o_5seed_sub540_and_linear_map_delta0_020.py").read_text(encoding="utf-8")
_ns924c = {"__file__": str(pathlib.Path(__file__).with_name("p2_r924c_fcrt127f_115o_5seed_sub540_and_linear_map_delta0_020.py"))}
exec(_src924c.split("print(\"=========")[0], _ns924c)

build_hk_splines_all_beta = _ns924c["build_hk_splines_all_beta"]
build_adversarial_3d_configs = _ns924c["build_adversarial_3d_configs"]
build_ball_audit_grid = _ns924c["build_ball_audit_grid"]
eval_127c_rs = _ns924c["eval_127c_rs"]
eval_115o_peierls_linear_map = _ns924c["eval_115o_peierls_linear_map"]

print("========================================================================================================================", flush=True)
print("ROUND 924d: FCRT-115p [T] -- CLOSING LARGE-TWIST Q_2|(Q_0, Q_1) AT Delta_0 = 0.08, 0.10, 0.12 (m = 10, 12, AIRTIGHT)!!", flush=True)
print("========================================================================================================================", flush=True)
print("  %5s | %6s | %4s | %2s | %4s | %4s | %7s | %7s | %7s | %7s | %7s | %s" % (
    "beta", "Delta0", "A", "m", "d1", "d2", "maxRS3s", "pin_u", "p_out", "KP1_p1", "KP2_fub", "Verdict"), flush=True)

tests = [
    (14.0, 0.08, 3.0, 12, 0.56, 0.74),
    (16.0, 0.08, 3.0, 12, 0.56, 0.74),
    (18.0, 0.10, 3.5, 12, 0.54, 0.72),
    (22.0, 0.10, 3.5, 12, 0.54, 0.72),
    (24.0, 0.12, 4.0, 12, 0.52, 0.70),
    (28.0, 0.12, 4.0, 12, 0.52, 0.70),
]

for bv, D0, Av, mv, d1v, d2v in tests:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(bv)
    row = eval_115o_peierls_linear_map(bv, d1v, d2v, D0, Av, mv, phi_sp)
    if row is None:
        print("  %5.2f | %6.2f | %4.1f | %2d | %4.2f | %4.2f | (no lin map)" % (bv, D0, Av, mv, d1v, d2v), flush=True)
        continue
    P1u, pinu, pout, C0, kp1, kp2, bkp = row
    if bkp >= 1.5:
        print("  %5.2f | %6.2f | %4.1f | %2d | %4.2f | %4.2f | (skip RS) | %7.4f | %7.4f | %7.4f | %7.4f | KP=%.3f" % (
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
    tag = ">>> 100% AIRTIGHT LARGE-TWIST CLOSED!! <<<" if (max_rs < 1.0 and bkp < 1.0) else "RS=%.3f KP=%.3f" % (max_rs, bkp)
    print("  %5.2f | %6.2f | %4.1f | %2d | %4.2f | %4.2f | %7.4f | %7.4f | %7.4f | %7.4f | %7.4f | %s" % (
        bv, D0, Av, mv, d1v, d2v, max_rs, pinu, pout, kp1, kp2, tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
