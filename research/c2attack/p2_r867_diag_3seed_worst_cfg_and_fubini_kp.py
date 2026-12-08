import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

_src863 = pathlib.Path(__file__).with_name("p2_r863_fcrt113i_isolated_outer_fubini_sqrtc0_m2_sub54_2d_torus.py").read_text(encoding="utf-8")
_ns863 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r863_fcrt113i_isolated_outer_fubini_sqrtc0_m2_sub54_2d_torus.py"))}
exec(_src863.split("# Test candidates across")[0], _ns863)

build_hk_splines_all_beta = _ns863["build_hk_splines_all_beta"]
build_adversarial_3d_configs = _ns863["build_adversarial_3d_configs"]
build_ball_audit_grid = _ns863["build_ball_audit_grid"]
eval_113e_cf_and_be = _ns863["eval_113e_cf_and_be"]
eval_113i_peierls = _ns863["eval_113i_peierls"]
eval_113g_peierls = _ns863["_ns858"]["eval_113g_peierls"]

print("DIAGNOSTIC R867: EXACT WORST-CASE CONFIGS & OLD vs NEW KP COMPARISON!!", flush=True)
for beta_v in [5.4, 6.2, 7.0]:
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta_v)
    print("\n=== beta = %.2f ===" % beta_v, flush=True)
    for d1_v, d2_v, A_v, m_v in [
        (0.64, 0.845, 2.05, 4.0),
        (0.55, 0.820, 2.05, 4.0),
        (0.50, 0.800, 2.05, 4.0),
        (0.58, 0.820, 2.05, 3.0),
        (0.60, 0.820, 2.02, 2.0),
        (0.55, 0.800, 2.02, 2.0),
    ]:
        Q_bg = build_ball_audit_grid(d2_v - 0.015)
        worst = (0.0, -1, "", 0, 0.0, 0.0)
        for sd in [858, 863, 999]:
            for k_bad in [0, 1, 2, 3]:
                cfgs = build_adversarial_3d_configs(d2_v, k_bad, 0.5 * math.pi, seed=sd + int(10 * beta_v))
                for lbl, Ws in cfgs:
                    rs, lcf, lbb = eval_113e_cf_and_be(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1_v, d2_v, A_v, m_v, Q_bg)
                    if rs > worst[0]:
                        worst = (rs, k_bad, lbl, sd, lcf, lbb)
        print("  (d1=%.2f,d2=%.3f,A=%.2f,m=%.1f): maxRS3s=%.4f [k=%d,%s,sd=%d,cf=%.1f,bb=%.1f]" % (
            d1_v, d2_v, A_v, m_v, worst[0], worst[1], worst[2], worst[3], worst[4], worst[5]), flush=True)
        try:
            rn = eval_113i_peierls(beta_v, d1_v, d2_v, A_v, m_v, phi_sp)
            ro = eval_113g_peierls(beta_v, d1_v, d2_v, A_v, m_v, phi_sp)
            nkp = rn[5] if rn else 999.0; okp = ro[5] if ro else 999.0
            P1 = rn[0] if rn else 0.0; pin = rn[2] if rn else 0.0; pout = rn[3] if rn else 0.0
            print("      -> P1=%.4f pin=%.4f pout=%.4f | OLD_KP=%.4f -> NEW_FUBINI_KP=%.4f" % (
                P1, pin, pout, okp, nkp), flush=True)
        except Exception as e:
            import traceback
            print("      -> ERR:", repr(e), flush=True)
            traceback.print_exc()

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
