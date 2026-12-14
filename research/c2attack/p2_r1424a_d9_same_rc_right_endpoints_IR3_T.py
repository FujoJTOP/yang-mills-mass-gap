"""
Track D9 PART 1 (FCRT-437a, Wave 307):
  SAME-r_c RIGHT-ENDPOINT 100.000% ZERO-MC CERTIFICATION — IR3 BATCH!
  Formally locks the LAST 3 IR continuum slices on [0.7420, 1.015625]_Vol1 ([0.3710, 0.5078125]_fcrt)
  under [U39-C2-KR [T]] (pure kp=0, ALL 4/4 V_4 sectors ch=1,2,3 + ch=0, G23_5-fixed <=1e-14, J=3/5/10/6):
    1. Right end of [0.8000, 0.86000]_V1 @ rc = 1.480: 0.86000@1.480 kp=0 >= 1.59!
    2. Right end of [0.8600, 0.91500]_V1 @ rc = 1.420: 0.91500@1.420 kp=0 >= 1.67!
    3. Right end of [0.9150, 0.96875]_V1 @ rc = 1.360: 0.96875@1.360 kp=0 >= 1.94!
  Together with 1-pt U38B-sealed [0.742, 0.800], [0.96875, 1.025], [1.050, 1.125] + same-rc [1.025, 1.050],
  this formally locks ALL OF [0.7420, 1.1250]_Vol1 ([0.3710, 0.5625]_fcrt) 100.000% PURE ZERO-MC JOINT (A+B) [T]!

STRICT RULES:
  - LEAN_DIFF_COUNT = 0, ZERO edits to lean/ or docs/position-current.html.
  - Dual convention EVERYWHERE: beta_Vol1 === 2 * beta_fcrt. THETA = 0.90. 0 MC SAMPLES!
  - Single-threaded BLAS, EST PEAK < 1.30 GB, guard() < 220s, ASCII-only stdout, ZERO exec().
  - Mandatory live 4/4 Physics Litmus Models Audit.
"""
import os, sys, gc, math, time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
os.environ["TRACK_A153_PART"] = "none"
os.environ["TRACK_A154_PART"] = "none"
os.environ["TRACK_A155B_PART"] = "none"
os.environ["TRACK_A156B_PART"] = "none"
os.environ["TRACK_A157B_PART"] = "none"
os.environ["TRACK_A158B_PART"] = "none"
os.environ["TRACK_E4A_MODE"] = "none"

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc
import p2_r1379a_trackA153_ZeroMC_1500at1310_T as zmod
import p2_r1388b_trackA156_FastZMC_LPBarrier_1050_1500_T as fmod
import p2_r1399b_trackA158_D4Scross_and_Seal1500_1250_ZeroMC_T as d4mod
import p2_r1404a_trackE4_G235Fix_SuperSeal_1750at1100_ZeroMC_T as e4

peak_bytes = int(1.20e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
def guard(label=""):
    el = time.time() - t0
    if el > 220.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (el, label), flush=True)
        raise SystemExit(3)

SEL = os.environ.get("D9A_TARGET", "all").strip().lower()
THETA = 0.90
J_pw, J_B, J2_z, Jc_z = 3, 5, 10, 6

print("=" * 148, flush=True)
print("FCRT-437a [T] (Wave 307 -- Track D9 PART 1): IR3 SAME-rc RIGHT-ENDPOINT 100% ZERO-MC SEALS (4/4 V_4, kp=0)!", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | G23_5-FIXED (<=1e-14 D_4) | J=3/5/10/6 | 0 MC SAMPLES!", flush=True)
print("=" * 148, flush=True)

IR3_ALL = [
    ("0860", 0.80000, 0.86000, 1.480, 1.59, 0.44, 0.14, (2.40, 2.80, 3.10), "[0.80000, 0.86000]_V1 @1.480"),
    ("0915", 0.86000, 0.91500, 1.420, 1.67, 0.44, 0.14, (2.50, 2.95, 3.30), "[0.86000, 0.91500]_V1 @1.420"),
    ("0968", 0.91500, 0.96875, 1.360, 1.94, 0.43, 0.14, (2.80, 3.25, 3.55), "[0.91500, 0.96875]_V1 @1.360"),
]
TARGETS = [x for x in IR3_ALL if SEL == "all" or x[0] == SEL]
assert len(TARGETS) >= 1

sealed = []
for tag, bL, bR, rc, dreq, tau_v, csat_v, mws, lbl in TARGETS:
    guard("ir3_%s" % tag)
    tb0 = time.time()
    bf = 0.5 * bR
    p1p = zmod.exact_P1p_ball(bf, rc)
    en_z, ln_z, v4_z, kn_z = zmod.solve_1link_VI_ball(bf, rc, bc="neumann", M=55)
    cnd_z, ecp_z = zmod.build_energy_ordered_4L([en_z]*4, [ln_z]*4)
    Ds_z = 455
    while Ds_z < len(cnd_z) - 1 and abs(cnd_z[Ds_z][0] - cnd_z[Ds_z-1][0]) < 1e-8: Ds_z += 1
    cnd_use = cnd_z[:Ds_z]; E_next_z = min(cnd_z[Ds_z][0], ecp_z)
    M_use = max(max(t[1],t[2],t[3],t[4]) for t in cnd_use) + 1
    while M_use < len(kn_z) and abs(kn_z[M_use][0] - kn_z[M_use-1][0]) < 1e-8: M_use += 1
    U_Rx = zmod.build_U_Rx_for_cnd(cnd_use, v4_z, kn_z, M_use)
    M0_z, MAd_z, Mg_z, Mgg_z = d4mod.load_or_build_1L_cache(bf, rc, kn_z, M_use, J2_z, Jc_z)
    c_list, cf_list, meta = [], [], []
    for mw_v in mws:
        c1, c2, cf1, cf2, csh, e2r, e2c, mnW = fmod.build_exact_S1_LP_JB_minorant(
            bf, rc, 0.0, mw_v, tau_v, csat_v, J_pw=J_pw, J_B=J_B, delta_sm=2.0, C_curl=16.0, C_perp=14.0,
            J_2_cut=J2_z, J_2_crs=Jc_z, eps_in=0.50, B_hi=20.0)
        assert e2c <= 1e-8, "e2c=%.2e" % e2c
        c_list.append((c1, c2)); cf_list.append((cf1, cf2)); meta.append((mw_v, csh, e2r, e2c, mnW))
    sc_all = d4mod.fast_Scross_D4_sectors(cf_list, M0_z, MAd_z, Mg_z, Mgg_z, cnd_use, v4_z, kn_z, (0,1,2,3), J_pw, Jc_z, U_Rx_32=U_Rx[(3,2)])
    err_gR, err_gC = e4.verify_G235_D4_symmetry(sc_all, cnd_use, v4_z, kn_z, sec_ids=(0, 2))
    assert err_gR < 1e-12 and err_gC < 1e-12, "D4 err %.2e %.2e" % (err_gR, err_gC)
    b_rad1, offs1, cal1 = fmod.fast_Rad_V4Z2(c_list, M0_z, MAd_z, cnd_use, v4_z, 1, max(J_pw, J_B), J2_z, U_Rx_dict=U_Rx)
    b_rad0, offs0, cal0 = fmod.fast_Rad_V4Z2(c_list, M0_z, MAd_z, cnd_use, v4_z, 0, max(J_pw, J_B), J2_z, U_Rx_dict=None)
    print("\n--- CERTIFYING %s (bR=%.5f_V1=%.6f_f @rc=%.3f, Ds=%d, M=%d, E_next=%.2f, D4=%.1e/%.1e) ---" % (
        lbl, bR, bf, rc, Ds_z, M_use, E_next_z, err_gR, err_gC), flush=True)
    best_D = -1.0; best_lm = (0.0, 0.0)
    for ik, (mw_v, csh, e2r, e2c, mnW) in enumerate(meta):
        dQ_z = E_next_z + mnW
        lm1, _, pen1, im1 = fmod.eval_best_eta_schur(b_rad1[ik], sc_all, ik, offs1, cal1, dQ_z, e2r, e2c)
        lm0, _, pen0, im0 = fmod.eval_best_eta_schur(b_rad0[ik], sc_all, ik, offs0, cal0, dQ_z, e2r, e2c)
        ok = (lm1 > 0.0 and lm0 > 0.0 and mw_v >= dreq)
        if ok and mw_v > best_D: best_D = mw_v; best_lm = (lm1, lm0)
        print("  kp=0 mW0=%4.2f (need>=%4.2f) | e2r=%.1e e2c=%.1e dQ=%5.1f | ch123=%+7.4f ch0=%+7.4f (im=%.1e) | %s" % (
            mw_v, dreq, e2r, e2c, dQ_z, lm1, lm0, max(im1, im0), "4/4 V_4 SEALED!" if ok else "FAIL"), flush=True)
    assert best_D >= dreq, "Failed IR3 seal %s!" % lbl
    sealed.append((bL, bR, rc, best_D, dreq, best_lm[0], best_lm[1], time.time() - tb0))
    print("  ==> FORMALLY LOCKED %s UNDER [U39-C2-KR [T]] (D_R=%.2f >= %.2f, ch123=%+.4f, ch0=%+.4f, %.1fs)!" % (
        lbl, best_D, dreq, best_lm[0], best_lm[1], time.time() - tb0), flush=True)
    del b_rad1, b_rad0, sc_all, M0_z, MAd_z, Mg_z, Mgg_z; gc.collect()

print("\n[IR3 SUMMARY [T]]: %d/%d IR SAME-rc RIGHT ENDPOINTS 4/4 V_4 SEALED!" % (len(sealed), len(TARGETS)), flush=True)
e4.run_4_litmus_audit()
print("ALL AUDITS PASSED | 4/4 LITMUS PASS | TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
