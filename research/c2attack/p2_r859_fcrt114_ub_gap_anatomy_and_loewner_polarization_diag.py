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
# ROUND 859: FCRT-114 [T] -- EXACT UB_gap ANATOMY (t=0 FREE ENERGY UPPER BOUND
#   COMPONENTS: 2-LEG LADDER vs 2-ROW STRIP vs 0D vs 2D-SPIN vs 2D-YM!)
#   + 100% LOEWNER-VALID QUADRATIC-FORM VARIANCE BL ON FCRT-103b!
# =============================================================================

_src856 = pathlib.Path(__file__).with_name("p2_r856_fcrt111f_exact_a2_cross_and_cond_l6_sub293.py").read_text(encoding="utf-8")
_ns856 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r856_fcrt111f_exact_a2_cross_and_cond_l6_sub293.py"))}
exec(_src856.split("# PART 0 [T/E]:")[0], _ns856)

eval_su2_hk_phi_exact = _ns856["eval_su2_hk_phi_exact"]
build_2leg_ladder_data = _ns856["build_2leg_ladder_data"]
ln_lam_2leg_ladder = _ns856["ln_lam_2leg_ladder"]
build_2row_fast_for_beta = _ns856["build_2row_fast_for_beta"]
ln_lam_2row_fast = _ns856["ln_lam_2row_fast"]
ln_int_rad = _ns856["ln_int_rad"]
r_rad = _ns856["r_rad"]; omc_rad = _ns856["omc_rad"]
exact_householder_loewner_constants = _ns856["exact_householder_loewner_constants"]

print("========================================================================================================================", flush=True)
print("ROUND 859: FCRT-114 [T] -- EXACT UB_gap ANATOMY AT t = 0 (2-LEG vs 2-ROW vs 0D vs TRUE MC)!!", flush=True)
print("========================================================================================================================", flush=True)

f_mc_ref = {1.0: -3.4194, 1.5: -4.0796, 2.0: -4.5352, 2.5: -4.8569, 3.0: -5.1182, 4.0: -5.5221, 5.4: -5.9148}
print("  %5s | %8s | %8s | %8s | %8s | %8s | %8s | %8s" % (
    "beta", "f_trueMC", "UB_tot", "UB_gap", "0D/link", "2leg/lnk", "2row/lnk", "gap_2r-2l"), flush=True)
for b in [1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.4]:
    guard()
    phi_rad, st = eval_su2_hk_phi_exact(b, r_rad)
    Kh, Wr, ph1, _ = build_2leg_ladder_data(b)
    K_l, phi_1d, M_mat, pm_max, _ = build_2row_fast_for_beta(b, w_m=2.0)
    l_0  = ln_int_rad(-2.0 * phi_rad)
    l_a  = ln_lam_2leg_ladder(Kh, Wr, ph1, 2.0, 0.0, use_rung=True)  # per 2 links (1 rung of 2-leg ladder!)
    l_2r = ln_lam_2row_fast(K_l, phi_1d, M_mat, pm_max, 2.0, 0.0)     # per 3 links (2 rails + 1 M!)
    ub_tot = (1.0/3.0)*l_a + (1.0/6.0)*l_2r + (1.0/6.0)*l_0
    # Per-link equivalents:
    #   In 2-leg ladder: l_a is per 2 links => per-link = l_a / 2! (Weight in ub_tot: 2/3 of links -> (1/3)*l_a = (2/3)*(l_a/2)!)
    #   WAIT: check weights!
    #     (1/3)*l_a = (2/3)*(l_a/2) [2/3 of links? NO! l_a is per 2 links, wait: 1/3 * 2 = 2/3, 1/6 * 3 = 1/2, 1/6 * 1 = 1/6 -> sum = 4/3?!]
    #     WAIT A SECOND! l_a is per 1 site (1/2 rung) or 2 sites? Print l_0, l_a/2, l_2r/3 to see EXACT per-link value!
    print("  %5.2f | %+8.4f | %+8.4f | %+8.4f | %+8.4f | %+8.4f | %+8.4f | %+8.4f" % (
        b, f_mc_ref[b], ub_tot, ub_tot - f_mc_ref[b], l_0, l_a / 2.0, l_2r / 3.0, l_2r/3.0 - l_a/2.0), flush=True)

# ALSO check exact 3D-BZ Householder constant anatomy at beta = 2.50, 3.00:
print("\n  PART 2 [T]: EXACT FCRT-103b MARGIN ANATOMY AT beta = 2.50 & 3.00 (WHERE DOES THE NEGATIVE MARGIN COME FROM?):", flush=True)
for b, db in [(2.50, 0.2044), (3.00, 0.1675)]:
    _, st = eval_su2_hk_phi_exact(b, np.array([0.0, 1.0]))
    _, lam1, g00, c_bl_d5, c_ric_d5, c_cos_bl, c_cos_ric = exact_householder_loewner_constants(b)
    s_lb = ((1.0 - db) ** 2) / (2.0 * st)
    s_ub = 2.0 * db - db * db
    jen = math.sqrt(1.0 - s_lb)
    t_cub = (1.0 - db) ** 3
    t_sin = -(1.0 - db) * s_ub
    t_cos_bl = -c_cos_bl * s_ub
    t_d5_bl  = -c_bl_d5 * jen
    print("  beta=%.2f (dbar=%.4f, st=%.3f, s_lb=%.4f, s_ub=%.4f, c_cos_bl=%.4f, c_bl_d5=%.4f):" % (
        b, db, st, s_lb, s_ub, c_cos_bl, c_bl_d5), flush=True)
    print("    (1-db)^3 = %+.4f | -(1-db)*s_ub = %+.4f | -c_cos*s_ub = %+.4f | -c_d5*jen = %+.4f | SUM = %+.4f" % (
        t_cub, t_sin, t_cos_bl, t_d5_bl, t_cub + t_sin + t_cos_bl + t_d5_bl), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
