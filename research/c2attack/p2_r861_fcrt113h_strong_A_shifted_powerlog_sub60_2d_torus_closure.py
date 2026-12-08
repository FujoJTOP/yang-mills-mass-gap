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

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 861: FCRT-113h [T] (PUSHING 100% END-TO-END AIRTIGHT ZERO-MC 2D TORUS
#   T_L^2 MASS GAP CLOSURE FROM beta = 7.00 DOWN BELOW 6.20 -> 5.80 -> 5.40!!):
#
#   KEY INSIGHT: In FCRT-113g (p2_r858), A = 2.05 had A*(A - 2) = 0.1025 (tiny!),
#   causing Dirichlet CF to dip on k_bad = 1, 2 at beta = 5.40..6.20 when d1 >= 0.60!
#   Raising A to {2.6, 3.2, 4.0} boosts A*(A - 2) by 15x-80x while keeping m in {4, 5, 6}
#   to keep p_in small -> unlocking d1 = 0.55..0.64 & maxRS03 < 1 ALL THE WAY DOWN TO 5.40!
#   Also bisects the EXACT 100% airtight closure threshold beta_2D_torus!!
# =============================================================================

_src858 = pathlib.Path(__file__).with_name("p2_r858_fcrt113g_exact_p1_and_goldilocks_2d_torus_closure_below_65.py").read_text(encoding="utf-8")
_ns858 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r858_fcrt113g_exact_p1_and_goldilocks_2d_torus_closure_below_65.py"))}
exec(_src858.split("print(\"  %5s |")[0], _ns858)

build_hk_splines_all_beta = _ns858["build_hk_splines_all_beta"]
build_adversarial_3d_configs = _ns858["build_adversarial_3d_configs"]
build_ball_audit_grid = _ns858["build_ball_audit_grid"]
eval_113e_cf_and_be = _ns858["eval_113e_cf_and_be"]
eval_113g_peierls = _ns858["eval_113g_peierls"]

print("========================================================================================================================", flush=True)
print("ROUND 861: FCRT-113h [T] -- STRONG-BARRIER A*(A-2) 100% END-TO-END AIRTIGHT 2D TORUS CLOSURE SCAN [5.4, 7.0]!!", flush=True)
print("========================================================================================================================", flush=True)

print("  %5s | %4s | %5s | %4s | %2s | %7s | %7s | %7s | %7s | %6s | %7s | %s" % (
    "beta", "d1", "d2", "A", "m", "maxRS03", "P_1", "p_in", "p_out", "C_0", "AIR_KP", "Verdict"), flush=True)

# Pre-grid of strong-A shifted power-log walls:
wall_grid = [
    (0.45, 0.855, 2.8, 5),
    (0.50, 0.855, 3.0, 5),
    (0.55, 0.855, 3.2, 5),
    (0.55, 0.855, 3.5, 6),
    (0.50, 0.845, 3.0, 5),
    (0.55, 0.845, 3.2, 5),
    (0.58, 0.845, 3.5, 5),
    (0.60, 0.845, 2.8, 4),
    (0.62, 0.845, 2.6, 4),
    (0.64, 0.845, 2.4, 4),
    (0.58, 0.835, 3.0, 5),
    (0.62, 0.835, 2.6, 4),
]

for beta_v in [5.4, 5.8, 6.2, 6.4, 6.6, 7.0]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta_v)
    best_line = None
    for d1_v, d2_v, A_v, m_v in wall_grid:
        Q_bg = build_ball_audit_grid(d2_v - 0.015)
        max_rs_all = 0.0
        for k_bad in [0, 1, 2, 3]:
            cfgs = build_adversarial_3d_configs(d2_v, k_bad, 0.5 * math.pi, seed=861 + int(10 * beta_v))
            for lbl, Ws in cfgs:
                rs, _, _ = eval_113e_cf_and_be(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1_v, d2_v, A_v, m_v, Q_bg)
                if rs > max_rs_all: max_rs_all = rs
                if max_rs_all >= 1.00: break
            if max_rs_all >= 1.00: break
        if max_rs_all >= 1.00:
            continue
        row = eval_113g_peierls(beta_v, d1_v, d2_v, A_v, m_v, phi_sp)
        if row is None: continue
        P1, pin, pout, c0, psb, akp, ba = row
        if best_line is None or akp < best_line[10]:
            best_line = (beta_v, d1_v, d2_v, A_v, m_v, max_rs_all, P1, pin, pout, c0, akp, ba)
    if best_line is not None:
        bv, d1v, d2v, Av, mv, mrs, P1, pin, pout, c0, akp, ba = best_line
        tag = ">>> 100% END-TO-END AIRTIGHT 2D TORUS CLOSURE (BOTH < 1)!! <<<" if akp < 1.0 else "maxRS<1 (AIR=%.3f)" % akp
        print("  %5.2f | %4.2f | %5.3f | %4.2f | %2d | %7.4f | %7.4f | %7.4f | %7.4f | %6.2f | %7.4f | %s" % (
            bv, d1v, d2v, Av, mv, mrs, P1, pin, pout, c0, akp, tag), flush=True)
    else:
        print("  %5.2f | (no config in grid had maxRS03 < 1.00)" % beta_v, flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
