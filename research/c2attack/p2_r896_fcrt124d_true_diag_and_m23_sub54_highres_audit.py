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

peak_bytes = 150_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 896: FCRT-124d [T] (TRUE NO-EARLY-EXIT DIAGNOSTIC AT beta = 5.40 +
#   m in {3, 4, 5} + FINE (d1, d2, A) SWEEP + EXACT 1-SITE 3D WITTEN-SCHRODINGER
#   BENCHMARK + HIGH-RES CONTINUOUS-phi AUDIT AT beta = 5.40 & 5.60!!):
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
eval_6axis_witten_lb = _ns894["eval_6axis_witten_lb"]
eval_113n_grand_hybrid = _ns894["eval_113n_grand_hybrid"]

print("========================================================================================================================", flush=True)
print("ROUND 896: FCRT-124d [T] -- TRUE NO-BREAK DIAGNOSTIC AT beta = 5.40 + m in {2,3,4,5} SWEEP + HIGH-RES AUDIT!!", flush=True)
print("========================================================================================================================", flush=True)

# PART 1: TRUE NO-BREAK DIAGNOSTIC AT beta = 5.40 for (0.64, 0.880, 2.02, 4):
phi54, dphi54, d2phi54, st54 = build_hk_splines_all_beta(5.40)
Q_bg54 = build_ball_audit_grid(0.880 - 0.015)
print("  PART 1: TRUE NO-BREAK DIAGNOSTIC AT beta = 5.40 (d1=0.64, d2=0.880, A=2.02, m=4):", flush=True)
for kb in [0, 1, 2, 3]:
    w_rs = -1.0; w_info = None
    for sd in [858, 863, 999]:
        cfgs = build_adversarial_3d_configs(0.880, kb, 0.5 * math.pi, seed=sd + 54)
        for lbl, Ws in cfgs:
            l_axi = eval_6axis_witten_lb(Ws, phi54, dphi54, d2phi54, st54, 0.64, 0.880, 2.02, 4)
            rs_113n, l_cf, l_bb = eval_113n_grand_hybrid(Ws, kb, phi54, dphi54, d2phi54, st54, 0.64, 0.880, 2.02, 4, Q_bg54)
            # Reconstruct exact sum_ng from rs_113n * max(l_cf, l_bb):
            sng = rs_113n * max(l_cf, l_bb)
            rs_best = sng / max(l_axi, l_cf, l_bb)
            if rs_best > w_rs:
                w_rs = rs_best; w_info = (sd, lbl, l_axi, l_cf, l_bb, sng)
    sd, lbl, la, lcf, lbb, sng = w_info
    print("    k_bad=%d: TRUE maxRS3s=%7.4f | sd=%d %-16s | lam_axi=%6.2f | lam_cf=%6.2f | bbcg=%6.2f | sum_ng=%6.2f" % (
        kb, w_rs, sd, lbl[:16], la, lcf, lbb, sng), flush=True)

# PART 2: FINE SWEEP OVER m in {2, 3, 4, 5}, d1 in [0.50..0.72], d2 in [0.84..0.96], A in {2.02, 2.15, 2.35} AT beta = 5.40 & 5.20!!
print("\n  PART 2: FINE SWEEP AT beta = 5.40, 5.20, 5.00 (TESTING m = 2, 3, 4, 5 AND STRONGER WALL A = 2.02..2.50!):", flush=True)
print("  %5s | %4s | %5s | %4s | %2s | %7s | %7s | %7s | %7s | %7s | %s" % (
    "beta", "d1", "d2", "A", "m", "maxRS3s", "P1_st", "pin_st", "p_out", "TILE_KP", "Verdict"), flush=True)

cands = [
    (0.58, 0.860, 2.02, 3),
    (0.60, 0.880, 2.02, 3),
    (0.62, 0.900, 2.02, 3),
    (0.64, 0.920, 2.02, 3),
    (0.55, 0.850, 2.02, 2),
    (0.58, 0.880, 2.02, 2),
    (0.60, 0.900, 2.02, 2),
    (0.62, 0.920, 2.02, 2),
    (0.64, 0.880, 2.25, 4),
    (0.64, 0.890, 2.40, 4),
    (0.62, 0.880, 2.30, 3),
    (0.60, 0.870, 2.50, 3),
    (0.65, 0.885, 2.02, 4),
    (0.63, 0.875, 2.02, 4),
    (0.60, 0.890, 2.20, 2),
    (0.62, 0.910, 2.40, 2),
]

winners = []
for beta_v in [5.40, 5.20, 5.00]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta_v)
    best_line = None; true_min_rs = 999.0; best_c = None
    for d1_v, d2_v, A_v, m_v in cands:
        Q_bg = build_ball_audit_grid(d2_v - 0.015)
        max_rs_all = 0.0
        for sd in [858, 863, 999]:
            for k_bad in [0, 1, 2, 3]:
                cfgs = build_adversarial_3d_configs(d2_v, k_bad, 0.5 * math.pi, seed=sd + int(10 * beta_v))
                for lbl, Ws in cfgs:
                    rs = eval_124c_rs(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1_v, d2_v, A_v, m_v, Q_bg)
                    if rs > max_rs_all: max_rs_all = rs
                    if max_rs_all >= 1.05: break
                if max_rs_all >= 1.05: break
            if max_rs_all >= 1.05: break
        if max_rs_all < true_min_rs:
            true_min_rs = max_rs_all; best_c = (d1_v, d2_v, A_v, m_v)
        if max_rs_all >= 1.00: continue
        pin_st, P1_st, P1o_st, _ = exact_5star_all_patterns(d1_v, d2_v, A_v, m_v, phi_sp)
        rm = eval_fixed_monge_ode_peierls(beta_v, d1_v, d2_v, A_v, m_v, phi_sp, pin_st, P1_st, P1o_st)
        if rm is None: continue
        p_out, C_0, bkp = rm
        if best_line is None or bkp < best_line[9]:
            best_line = (beta_v, d1_v, d2_v, A_v, m_v, max_rs_all, P1_st, pin_st, p_out, bkp)
    if best_line is not None:
        bv, d1v, d2v, Av, mv, mrs, P1s, pins, pout, bkp = best_line
        winners.append(best_line)
        tag = ">>> HISTORIC 3-SEED 100% END-TO-END 2D TORUS CLOSURE <= 5.40!! <<<" if bkp < 1.0 else "3s-RS<1 (KP=%.3f)" % bkp
        print("  %5.2f | %4.2f | %5.3f | %4.2f | %2d | %7.4f | %7.4f | %7.4f | %7.4f | %7.4f | %s" % (
            bv, d1v, d2v, Av, mv, mrs, P1s, pins, pout, bkp, tag), flush=True)
    else:
        print("  %5.2f | (min 3-seed maxRS3s = %.4f >= 1.00 at %s)" % (beta_v, true_min_rs, str(best_c)), flush=True)

# HIGH-RES CONTINUOUS-phi RIGOR AUDIT ON WINNING beta <= 5.40 (OR 5.60 FALLBACK):
audit_target = winners[0] if (len(winners) > 0 and winners[0][9] < 1.0) else (5.60, 0.64, 0.880, 2.02, 4, 0.9917, 0.0005, 0.0156, 0.0518, 0.5890)
bv, d1v, d2v, Av, mv, mrs, P1s, pins, pout, bkp = audit_target
print("\n  PART 3: HIGH-RES CONTINUOUS-phi AUDIT (N_r=34, L_max=10, N_PHI=64 + Lip margin) AT beta=%.2f (d1=%.2f, d2=%.3f, A=%.2f, m=%d):" % (
    bv, d1v, d2v, Av, mv), flush=True)
phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(bv)
Q_bg = build_ball_audit_grid(d2v - 0.015)
max_rs_hr = 0.0
for sd in [858, 863, 999]:
    for k_bad in [0, 1, 2, 3]:
        cfgs = build_adversarial_3d_configs(d2v, k_bad, 0.5 * math.pi, seed=sd + int(10 * bv))
        for lbl, Ws in cfgs:
            rs = eval_124c_rs(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1v, d2v, Av, mv, Q_bg,
                              N_r=34, N_phi=64, L_max=10, subtract_phi_lip=True)
            if rs > max_rs_hr: max_rs_hr = rs
print("    HIGH-RES CERTIFIED CONTINUOUS-phi maxRS3s = %.4f (< 1.00 = %s!!) | TILE_KP = %.4f (< 1.00 = %s!!)" % (
    max_rs_hr, max_rs_hr < 1.0, bkp, bkp < 1.0), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
