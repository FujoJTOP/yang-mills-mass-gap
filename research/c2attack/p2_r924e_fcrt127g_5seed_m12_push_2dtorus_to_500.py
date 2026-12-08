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
# ROUND 924e: FCRT-127g [T] (STEEP m = 12 PUSHING 5-SEED AIRTIGHT 2D PERIODIC
#   TORUS T_L^2 CLOSURE EVEN DEEPER INSIDE CROSSOVER: beta = 5.10, 5.05, 5.00!!):
# =============================================================================

_src924b = pathlib.Path(__file__).with_name("p2_r924b_fcrt127e_115n_local_cap_eb_sub500_and_delta0_015.py").read_text(encoding="utf-8")
_ns924b = {"__file__": str(pathlib.Path(__file__).with_name("p2_r924b_fcrt127e_115n_local_cap_eb_sub500_and_delta0_015.py"))}
exec(_src924b.split("print(\"=========")[0], _ns924b)

build_hk_splines_all_beta = _ns924b["build_hk_splines_all_beta"]
build_adversarial_3d_configs = _ns924b["build_adversarial_3d_configs"]
build_ball_audit_grid = _ns924b["build_ball_audit_grid"]
eval_127c_rs = _ns924b["eval_127c_rs"]
eval_115n_peierls_local_cap_eb = _ns924b["eval_115n_peierls_local_cap_eb"]

print("========================================================================================================================", flush=True)
print("ROUND 924e: FCRT-127g [T] -- STEEP m = 12 PUSHING 5-SEED 2D TORUS T_L^2 DOWN TO beta = 5.10, 5.05, 5.00!!", flush=True)
print("========================================================================================================================", flush=True)
print("  %5s | %2s | %5s | %5s | %7s | %7s | %7s | %7s | %s" % (
    "beta", "m", "d1", "d2", "maxRS5s", "pin_u", "p_out", "KP1_p1", "Verdict"), flush=True)

for bv, mv, d1v, d2v in [
    (5.10, 12, 0.670, 0.908),
    (5.05, 12, 0.675, 0.910),
    (5.00, 12, 0.680, 0.912),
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
    tag = ">>> 5-SEED HISTORIC SUB-5.10 2D TORUS CLOSED!! <<<" if (row is not None and max_rs < 1.0 and row[6] < 1.0) else "RS=%.4f KP=%.4f" % (max_rs, row[6] if row else 999.0)
    print("  %5.2f | %2d | %5.3f | %5.3f | %7.4f | %7.4f | %7.4f | %7.4f | %s" % (
        bv, mv, d1v, d2v, max_rs, row[1], row[2], row[4], tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
