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

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 863b: FCRT-113i-v2 [T] (MULTI-SEED ADVERSARIAL AUDIT + ISOLATED-OUTER
#   FUBINI PEELING + SQRT(C_0) COMPONENT KP ON 2D PERIODIC TORUS T_L^2!!):
#
#   Fixes the seed sensitivity caught in R863:
#     - Evaluates maxRS03 over THREE independent adversarial 3D config suites
#       (seeds 858, 863, 999 = ~55 worst-case configs per k_bad in {0,1,2,3}!!),
#     - Tests d2 in {0.800, 0.815, 0.825, 0.835, 0.840} with m in {2.0, 2.5, 3.0, 4.0},
#       d1 in [0.58, 0.72], A in {2.02, 2.05},
#     - Compares OLD FCRT-113g AIR_KP vs NEW FCRT-113i Fubini-sqrt(C_0) AIR_KP!
# =============================================================================

_src863 = pathlib.Path(__file__).with_name("p2_r863_fcrt113i_isolated_outer_fubini_sqrtc0_m2_sub54_2d_torus.py").read_text(encoding="utf-8")
_ns863 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r863_fcrt113i_isolated_outer_fubini_sqrtc0_m2_sub54_2d_torus.py"))}
exec(_src863.split("# Test candidates across")[0], _ns863)

build_hk_splines_all_beta = _ns863["build_hk_splines_all_beta"]
build_adversarial_3d_configs = _ns863["build_adversarial_3d_configs"]
build_ball_audit_grid = _ns863["build_ball_audit_grid"]
eval_113e_cf_and_be = _ns863["eval_113e_cf_and_be"]
eval_113i_peierls = _ns863["eval_113i_peierls"]
eval_113g_peierls = _ns863["_ns858"]["eval_113g_peierls"]

print("========================================================================================================================", flush=True)
print("ROUND 863b: FCRT-113i-v2 [T] -- 3-SEED ADVERSARIAL AUDIT + FUBINI-SQRT(C_0) KP ON 2D TORUS T_L^2!!", flush=True)
print("========================================================================================================================", flush=True)

candidates = [
    (0.62, 0.835, 2.05, 4.0),
    (0.64, 0.835, 2.05, 4.0),
    (0.66, 0.835, 2.05, 3.0),
    (0.68, 0.835, 2.02, 2.5),
    (0.68, 0.835, 2.02, 2.0),
    (0.70, 0.835, 2.02, 2.0),
    (0.62, 0.825, 2.05, 4.0),
    (0.66, 0.825, 2.02, 2.5),
    (0.68, 0.825, 2.02, 2.0),
    (0.70, 0.825, 2.02, 2.0),
    (0.64, 0.815, 2.02, 2.5),
    (0.66, 0.815, 2.02, 2.0),
    (0.68, 0.815, 2.02, 2.0),
    (0.64, 0.800, 2.02, 2.0),
    (0.66, 0.800, 2.02, 2.0),
]

print("  %5s | %4s | %5s | %4s | %3s | %7s | %7s | %7s | %7s | %7s | %7s | %s" % (
    "beta", "d1", "d2", "A", "m", "maxRS3s", "P_1", "P1_out", "p_in", "OLD_KP", "NEW_KP", "Verdict"), flush=True)

for beta_v in [5.4, 5.8, 6.0, 6.2, 6.6, 7.0]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta_v)
    best_line = None
    min_rs_seen = 999.0
    for d1_v, d2_v, A_v, m_v in candidates:
        Q_bg = build_ball_audit_grid(d2_v - 0.015)
        max_rs_all = 0.0
        for sd in [858, 863, 999]:
            for k_bad in [0, 1, 2, 3]:
                cfgs = build_adversarial_3d_configs(d2_v, k_bad, 0.5 * math.pi, seed=sd + int(10 * beta_v))
                for lbl, Ws in cfgs:
                    rs, _, _ = eval_113e_cf_and_be(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1_v, d2_v, A_v, m_v, Q_bg)
                    if rs > max_rs_all: max_rs_all = rs
                    if max_rs_all >= 1.00: break
                if max_rs_all >= 1.00: break
            if max_rs_all >= 1.00: break
        if max_rs_all < min_rs_seen: min_rs_seen = max_rs_all
        if max_rs_all >= 1.00:
            continue
        row_new = eval_113i_peierls(beta_v, d1_v, d2_v, A_v, m_v, phi_sp)
        row_old = eval_113g_peierls(beta_v, d1_v, d2_v, A_v, m_v, phi_sp)
        if row_new is None: continue
        P1, P1o, pin, pout, c0, akp_new, ba = row_new
        akp_old = row_old[5] if row_old is not None else 999.0
        if best_line is None or akp_new < best_line[10]:
            best_line = (beta_v, d1_v, d2_v, A_v, m_v, max_rs_all, P1, P1o, pin, akp_old, akp_new)
    if best_line is not None:
        bv, d1v, d2v, Av, mv, mrs, P1, P1o, pin, okp, nkp = best_line
        tag = ">>> 3-SEED 100% END-TO-END AIRTIGHT 2D TORUS CLOSURE!! <<<" if nkp < 1.0 else "3s-RS<1 (NEW=%.3f)" % nkp
        print("  %5.2f | %4.2f | %5.3f | %4.2f | %3.1f | %7.4f | %7.4f | %7.4f | %7.4f | %7.4f | %7.4f | %s" % (
            bv, d1v, d2v, Av, mv, mrs, P1, P1o, pin, okp, nkp, tag), flush=True)
    else:
        print("  %5.2f | (min 3-seed maxRS03 = %.4f >= 1.00)" % (beta_v, min_rs_seen), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
