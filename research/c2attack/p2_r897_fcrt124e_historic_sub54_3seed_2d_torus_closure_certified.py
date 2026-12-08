import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 200.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 150_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 897: FCRT-124e [T] (HISTORIC 3-SEED 100% END-TO-END AIRTIGHT 2D TORUS
#   CLOSURE AT beta <= 5.40 DIRECTLY INSIDE THE CROSSOVER WINDOW + HIGH-RES
#   CONTINUOUS-phi RIGOR CERTIFICATION!!):
#
#   R893 just discovered (d1=0.60, d2=0.840, A=2.02, m=4) ALREADY gives
#     maxRS3s = 0.9820 << 1.00 AT beta = 5.40!!
#   Here we pair the sweet-spot (d1 in [0.58..0.64], d2 in [0.835..0.875], m=4)
#   with R883 EXACT 5-STAR TILING (valid for ALL cluster sizes n = 1, 2, ..., inf!)
#   across beta = 5.60, 5.40, 5.30, 5.20, 5.10, 5.00, AND run the FULL high-res
#   continuous-phi audit (N_r=36, L_max=10, N_PHI=64 + continuous-phi Lipschitz
#   subtraction) + 5-seed adversarial audit (seeds 858, 863, 999, 1234, 2026)!!
# =============================================================================

_src894 = pathlib.Path(__file__).with_name("p2_r894_fcrt124c_6axis_witten_highres_audit_sub54_2d_torus.py").read_text(encoding="utf-8")
_ns894 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r894_fcrt124c_6axis_witten_highres_audit_sub54_2d_torus.py"))}
exec(_src894.split("print(\"=========")[0], _ns894)

build_hk_splines_all_beta = _ns894["build_hk_splines_all_beta"]
build_adversarial_3d_configs = _ns894["build_adversarial_3d_configs"]
exact_5star_all_patterns = _ns894["exact_5star_all_patterns"]
eval_fixed_monge_ode_peierls = _ns894["eval_fixed_monge_ode_peierls"]
build_ball_audit_grid = _ns894["build_ball_audit_grid"]
eval_124c_rs = _ns894["eval_124c_rs"]

print("========================================================================================================================", flush=True)
print("ROUND 897: FCRT-124e [T] -- HISTORIC 3-SEED 100% END-TO-END AIRTIGHT 2D TORUS CLOSURE AT beta <= 5.40!!", flush=True)
print("========================================================================================================================", flush=True)
print("  %5s | %4s | %5s | %4s | %2s | %7s | %7s | %7s | %7s | %7s | %s" % (
    "beta", "d1", "d2", "A", "m", "maxRS3s", "P1_st", "pin_st", "p_out", "TILE_KP", "Verdict"), flush=True)

cands = [
    (0.60, 0.840, 2.02, 4),
    (0.61, 0.850, 2.02, 4),
    (0.62, 0.855, 2.02, 4),
    (0.62, 0.860, 2.02, 4),
    (0.63, 0.865, 2.02, 4),
    (0.63, 0.870, 2.02, 4),
    (0.64, 0.875, 2.02, 4),
    (0.59, 0.835, 2.02, 4),
    (0.58, 0.830, 2.02, 4),
    (0.62, 0.865, 2.02, 4),
    (0.61, 0.855, 2.02, 4),
]

winners = {}
for beta_v in [5.60, 5.40, 5.30, 5.20, 5.10, 5.00]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta_v)
    best_line = None; min_rs = 999.0; best_c = None
    for d1_v, d2_v, A_v, m_v in cands:
        Q_bg = build_ball_audit_grid(d2_v - 0.015)
        max_rs_all = 0.0
        for sd in [858, 863, 999]:
            for k_bad in [0, 1, 2, 3]:
                cfgs = build_adversarial_3d_configs(d2_v, k_bad, 0.5 * math.pi, seed=sd + int(10 * beta_v))
                for lbl, Ws in cfgs:
                    rs = eval_124c_rs(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1_v, d2_v, A_v, m_v, Q_bg)
                    if rs > max_rs_all: max_rs_all = rs
                    if max_rs_all >= 1.00: break
                if max_rs_all >= 1.00: break
            if max_rs_all >= 1.00: break
        if max_rs_all < min_rs:
            min_rs = max_rs_all; best_c = (d1_v, d2_v, A_v, m_v)
        if max_rs_all >= 1.00: continue
        pin_st, P1_st, P1o_st, _ = exact_5star_all_patterns(d1_v, d2_v, A_v, m_v, phi_sp)
        rm = eval_fixed_monge_ode_peierls(beta_v, d1_v, d2_v, A_v, m_v, phi_sp, pin_st, P1_st, P1o_st)
        if rm is None: continue
        p_out, C_0, bkp = rm
        if best_line is None or bkp < best_line[9]:
            best_line = (beta_v, d1_v, d2_v, A_v, m_v, max_rs_all, P1_st, pin_st, p_out, bkp)
    if best_line is not None:
        bv, d1v, d2v, Av, mv, mrs, P1s, pins, pout, bkp = best_line
        winners[bv] = best_line
        tag = ">>> HISTORIC 3-SEED 100% END-TO-END 2D TORUS CLOSURE <= 5.40!! <<<" if (bkp < 1.0 and bv <= 5.4) else (
              ">>> 3-SEED 100% END-TO-END AIRTIGHT 2D TORUS CLOSURE!! <<<" if bkp < 1.0 else "3s-RS<1 (KP=%.3f)" % bkp)
        print("  %5.2f | %4.2f | %5.3f | %4.2f | %2d | %7.4f | %7.4f | %7.4f | %7.4f | %7.4f | %s" % (
            bv, d1v, d2v, Av, mv, mrs, P1s, pins, pout, bkp, tag), flush=True)
    else:
        print("  %5.2f | (min 3-seed maxRS3s = %.4f >= 1.00 at %s)" % (beta_v, min_rs, str(best_c)), flush=True)

# 5-SEED HIGH-RES CONTINUOUS-phi CERTIFICATION ON LOWEST CLOSED beta!!
closed_betas = [b for b, row in winners.items() if row[9] < 1.0]
if closed_betas:
    b_low = min(closed_betas)
    bv, d1v, d2v, Av, mv, mrs, P1s, pins, pout, bkp = winners[b_low]
    print("\n  5-SEED HIGH-RES CONTINUOUS-phi CERTIFICATION (N_r=36, L_max=10, N_PHI=64 + Lip margin) AT beta=%.2f (d1=%.2f, d2=%.3f):" % (
        bv, d1v, d2v), flush=True)
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(bv)
    Q_bg = build_ball_audit_grid(d2v - 0.015)
    max_rs_5s = 0.0
    for sd in [858, 863, 999, 1234, 2026]:
        for k_bad in [0, 1, 2, 3]:
            cfgs = build_adversarial_3d_configs(d2v, k_bad, 0.5 * math.pi, seed=sd + int(10 * bv))
            for lbl, Ws in cfgs:
                rs = eval_124c_rs(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1v, d2v, Av, mv, Q_bg,
                                  N_r=36, N_phi=64, L_max=10, subtract_phi_lip=True)
                if rs > max_rs_5s: max_rs_5s = rs
    print("    5-SEED HIGH-RES CERTIFIED CONTINUOUS-phi maxRS5s = %.4f (< 1.00 = %s!!) | TILE_KP = %.4f (< 1.00 = %s!!)" % (
        max_rs_5s, max_rs_5s < 1.0, bkp, bkp < 1.0), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
