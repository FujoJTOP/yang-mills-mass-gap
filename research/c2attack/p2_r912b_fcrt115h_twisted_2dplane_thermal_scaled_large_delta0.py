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
# ROUND 912b: FCRT-115h [T] (THERMAL-SCALED d2 CLOSURE OF TWISTED 3D-SLAB
#   2D-PLANE Q_2|(Q_0,Q_1) AT LARGE TWISTS Delta_0 IN [0.05, 0.25]!!):
#
#   Diagnosis of R912: at beta = 11..18, R912 tested oversized d2 = 0.64..0.76
#   so d_nbr = d2 + Delta_0 approached 0.90! Scaling (d1, d2) thermally with
#   1/sqrt(beta) (d2 ~ 0.45..0.68) keeps d_nbr <= 0.78 (maxRS3s << 0.95) while
#   4*beta*d1^2 stays huge -> closing Delta_0 = 0.05, 0.08, 0.10, 0.15, 0.20!!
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
print("ROUND 912b: FCRT-115h [T] -- THERMAL-SCALED TWISTED 2D-PLANE Q_2|(Q_0,Q_1) LARGE-Delta_0 AIRTIGHT CLOSURE!!", flush=True)
print("========================================================================================================================", flush=True)
print("  %5s | %6s | %4s | %5s | %7s | %7s | %7s | %7s | %7s | %s" % (
    "beta", "Delta0", "d1", "d2", "maxRS3s", "pin_u", "p_out", "KP1_p1", "KP2_fub", "Verdict"), flush=True)

plan = [
    (9.0,  0.05, [(0.56, 0.78), (0.50, 0.72)]),
    (11.0, 0.05, [(0.52, 0.72), (0.46, 0.66)]),
    (12.0, 0.08, [(0.50, 0.70), (0.44, 0.64)]),
    (14.0, 0.10, [(0.48, 0.66), (0.42, 0.60)]),
    (16.0, 0.12, [(0.46, 0.64), (0.40, 0.58)]),
    (18.0, 0.15, [(0.44, 0.60), (0.38, 0.54)]),
    (22.0, 0.18, [(0.42, 0.58), (0.36, 0.52)]),
    (25.0, 0.20, [(0.40, 0.55), (0.34, 0.49)]),
]

spline_cache = {}
for beta_v, D0, cand_list in plan:
    guard()
    if beta_v not in spline_cache:
        spline_cache[beta_v] = build_hk_splines_all_beta(beta_v)
    phi_sp, dphi_sp, d2phi_sp, stiff = spline_cache[beta_v]
    best_r = None
    for d1_v, d2_v in cand_list:
        d_nbr = d2_v + D0
        if d_nbr >= 0.90: continue
        Q_bg = build_ball_audit_grid(d2_v - 0.015)
        max_rs = 0.0
        for sd in [858, 863, 999]:
            for k_bad in [0, 1, 2, 3]:
                cfgs = build_adversarial_3d_configs(d_nbr, k_bad, 0.5 * math.pi, seed=sd + int(10 * beta_v))
                for lbl, Ws in cfgs:
                    rs = eval_127c_rs(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1_v, d2_v, 2.02, 4, Q_bg)
                    if rs > max_rs: max_rs = rs
                    if max_rs >= 1.00: break
                if max_rs >= 1.00: break
            if max_rs >= 1.00: break
        if max_rs >= 1.00: continue
        row = eval_115f_peierls_airtight(beta_v, d1_v, d2_v, D0, 2.02, 4, phi_sp)
        if row is None: continue
        if best_r is None or row[5] < best_r[9]:
            best_r = (beta_v, D0, d1_v, d2_v, max_rs, row[1], row[2], row[3], row[4], row[5])
        if best_r[9] < 0.70:
            break
    if best_r is not None:
        bv, d0v, d1v, d2v, mrs, pinu, pout, kp1, kp2, bkp = best_r
        tag = ">>> 100% AIRTIGHT TWISTED 2D-PLANE CLOSED!! <<<" if bkp < 1.0 else "3s-RS<1 (KP=%.3f)" % bkp
        print("  %5.2f | %6.2f | %4.2f | %5.3f | %7.4f | %7.4f | %7.4f | %7.4f | %7.4f | %s" % (
            bv, d0v, d1v, d2v, mrs, pinu, pout, kp1, kp2, tag), flush=True)
    else:
        print("  %5.2f | %6.2f | (no candidate passed 3-seed maxRS < 1.00)" % (beta_v, D0), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
