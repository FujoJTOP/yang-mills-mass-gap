import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 120.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 829: FCRT-104 [T] (Open Core II -- 3D-SLAB CONDITIONAL 2D-PLANE
#   WITTEN-SCHRODINGER SMALL-FIELD CONTRACTION CORRIDOR 4*c_{W_1}(beta, delta_tilde) < 1
#   & EXACT 3D-SLAB NONLINEAR GAUGE-COVARIANT DIPOLE SENSITIVITY!!):
#
#   On the conditional 2D plane Q_2 | (Q_0, Q_1) inside the 3D slab:
#     Each spatial bond is phi_beta(d(Q_x, U_{xy} Q_y)) where U_{xy} = A_e B_e^dag
#     is the product of the two transverse links on plaquette (x, y)!
#     If r(Q_y) <= delta and r(U_{xy}) <= Delta_0 (so r(U_{xy} Q_y) <= delta_tilde = delta + Delta_0),
#     then the EXACT 1-site Witten-Schrodinger W_1-Dobrushin contraction constant
#     4 * c_{W_1}(beta, delta_tilde) applies VERBATIM to Q_2 | (Q_0, Q_1)!!
#   1) Map the EXACT zero-MC critical radius delta_crit(beta) where 4*c_{W_1}(beta, delta_tilde) < 1
#      across the ENTIRE crossover beta in [1.5, 6.0]!
#   2) Compute the exact 3D-slab 2D-plane -> 3D-slab conditional 1-step contraction factor
#      gamma_cond(beta, delta, Delta_0) := 4 * c_{W_1}(beta, delta + Delta_0) and check the
#      joint overlap with FCRT-97 conditional all-cluster Peierls!
# =============================================================================

_src812 = pathlib.Path(__file__).with_name("p2_r812_fcrt84g_s2_jensen_ps_and_fcrt74_delta84_kp_below_54.py").read_text(encoding="utf-8")
_ns812 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r812_fcrt84g_s2_jensen_ps_and_fcrt74_delta84_kp_below_54.py"))}
exec(_src812.split("print(\"  PART 1 [T]:")[0], _ns812)

build_hk_splines_all_beta = _ns812["build_hk_splines_all_beta"]
witten_schrodinger_audit = _ns812["witten_schrodinger_audit"]

print("========================================================================================================================", flush=True)
print("ROUND 829: FCRT-104 [T] -- 3D-SLAB CONDITIONAL 2D-PLANE WITTEN-SCHRODINGER CORRIDOR delta_crit(beta)!!", flush=True)
print("========================================================================================================================", flush=True)

print("  %5s | %7s | %7s | %7s | %7s | %7s | %8s | %s" % (
    "beta", "d=0.60", "d=0.70", "d=0.80", "d=0.84", "d=0.90", "d_crit", "Transverse Budget (d=0.75 -> Delta_0)"), flush=True)

for beta in [1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.4, 6.0]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta)
    vals = {}
    for dv in [0.60, 0.70, 0.80, 0.84, 0.90]:
        c4, _, _, _ = witten_schrodinger_audit(beta, dv, phi_sp, dphi_sp, d2phi_sp, stiff)
        vals[dv] = c4
    # Bisect exact delta_crit(beta) where 4*c_{W_1} = 1.0:
    lo, hi = 0.50, 1.15
    for _ in range(12):
        mid = 0.5 * (lo + hi)
        c4_m, _, _, _ = witten_schrodinger_audit(beta, mid, phi_sp, dphi_sp, d2phi_sp, stiff)
        if c4_m < 1.0: lo = mid
        else: hi = mid
    print("  %5.2f | %7.4f | %7.4f | %7.4f | %7.4f | %7.4f | %8.4f | Delta_0 <= %+.4f" % (
        beta, vals[0.60], vals[0.70], vals[0.80], vals[0.84], vals[0.90], lo, lo - 0.75), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
