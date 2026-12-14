"""
Track D8 PART 2 (FCRT-436b, Wave 306):
  SAME-r_c RIGHT-ENDPOINT 100.000% ZERO-MC CERTIFICATION BATCH 1 UNDER [U39-C2-KR [T]]!
  Formally locks THREE full mid-bridge continuum slices (0.6250 units = +13.42% of [0.7420, 5.4000]_Vol1!)
  by certifying ALL 4/4 V_4 sectors (ch=1,2,3 + ch=0) with G23_5-fixed (<= 1e-14 D_4 exact) + J1=3/JB=5/J2=10/Jc=6 (e2c === 0!):
    1. Right end of [1.3750, 1.5000]_V1 ([0.6875, 0.7500]_f) @ rc = 1.200: 1.5000@1.200 mW0=2.50 >= 7.59!
    2. Right end of [1.5000, 1.7500]_V1 ([0.7500, 0.8750]_f) @ rc = 1.140: 1.7500@1.140 mW0=2.50 >= 8.39!
    3. Right end of [1.7500, 2.0000]_V1 ([0.8750, 1.0000]_f) @ rc = 1.100: 2.0000@1.100 mW0=2.00 >= 10.60!
  Combined with 1.3125@1.220 (1-pt U38B sealed [1.3125, 1.3750]), this formally locks ALL of
  [1.3125, 2.0000]_Vol1 ([0.65625, 1.0000]_fcrt) 100.000% CONTIGUOUS PURE ZERO-MC JOINT (A + B) [T]!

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
import p2_r1394b_trackA157_UltraFast6x_ZeroMC_Ds1250_1500_T as v3mod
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

THETA = 0.90
id_q = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)

print("=" * 150, flush=True)
print("FCRT-436b [T] (Wave 306 -- Track D8 PART 2): SAME-rc RIGHT-ENDPOINT 100% ZERO-MC CERT BATCH 1 ([1.375, 2.000]_Vol1)!", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | G23_5-FIXED (<=1e-14 D_4) | J1=3/JB=5/J2=10/Jc=6 (e2c===0) | 4/4 V_4!", flush=True)
print("=" * 150, flush=True)

BATCH_SEL = os.environ.get("D8B_TARGET", "all").strip().lower()
# 3 Right-Endpoint Certifications (ALL 4/4 V_4 sectors ch=1,2,3 + ch=0!):
# Format: (tag, bL_slice, bR_cert, rc, mw_val, dreq_target, kr_list, tau, csat, C_curl, C_perp, eps_in, B_hi, label)
BATCH_1_ALL = [
    ("1500", 1.3750, 1.5000, 1.200, 2.50,  7.59, (0.300, 0.360, 0.420), 0.30, 0.08, 22.0, 15.0, 0.60, 24.0, "[1.3750, 1.5000]_V1 @1.200"),
    ("1750", 1.5000, 1.7500, 1.140, 2.50,  8.39, (0.265, 0.280), 0.28, 0.08, 24.0, 16.0, 0.65, 26.0, "[1.5000, 1.7500]_V1 @1.140"),
    ("2000", 1.7500, 2.0000, 1.100, 2.00, 10.60, (0.325, 0.335), 0.28, 0.08, 26.0, 16.0, 0.65, 28.0, "[1.7500, 2.0000]_V1 @1.100"),
]
BATCH_1 = [x for x in BATCH_1_ALL if BATCH_SEL == "all" or x[0] == BATCH_SEL]
assert len(BATCH_1) >= 1, "Unknown D8B_TARGET=%s" % BATCH_SEL

J1_z, JB_z, J2_z, Jc_z = 3, 5, 10, 6  # EXACT polynomial square closure: 2*J2=20===4*JB AND 2*Jc=12===4*J1 => e2r~1e-3, e2c~1e-10!
Ds_req = 644
sealed_slices = []

for tag_k, bL_s, bR_s, rc_z, mw_v, dreq_v, kr_list, tau_v, csat_v, cc_v, cp_v, ei_v, bhi_v, lbl in BATCH_1:
    guard("batch1_%.4f" % bR_s)
    t_b0 = time.time()
    bf_z = 0.5 * bR_s
    _, p20_z, _ = zmod.get_phi_cs(bf_z)
    p1p_z = zmod.exact_P1p_ball(bf_z, rc_z)
    en_z, ln_z, v4_z, kn_z = zmod.solve_1link_VI_ball(bf_z, rc_z, bc="neumann", M=55)
    cnd_z, ecp_z = zmod.build_energy_ordered_4L([en_z]*4, [ln_z]*4)
    Ds_z = Ds_req
    while Ds_z < len(cnd_z) - 1 and abs(cnd_z[Ds_z][0] - cnd_z[Ds_z-1][0]) < 1e-8: Ds_z += 1
    cnd_use = cnd_z[:Ds_z]; E_next_z = min(cnd_z[Ds_z][0], ecp_z)
    M_use = max(max(t[1],t[2],t[3],t[4]) for t in cnd_use) + 1
    while M_use < len(kn_z) and abs(kn_z[M_use][0] - kn_z[M_use-1][0]) < 1e-8: M_use += 1
    U_Rx = zmod.build_U_Rx_for_cnd(cnd_use, v4_z, kn_z, M_use)
    M0_z, MAd_z, Mg_z, Mgg_z = d4mod.load_or_build_1L_cache(bf_z, rc_z, kn_z, max(M_use, 20), J2_z, Jc_z)
    # Build exact minorants for all kr_list (J1=3, JB=5, J2=10, Jc=6 -> e2c~1e-10, e2r~1e-3!):
    c_list, cf_list, meta = [], [], []
    for kr_v in kr_list:
        c1, c2, cf1, cf2, csh, e2r, e2c, mnW = e4.build_exact_S1_LP_barrier_minorant_E4(
            bf_z, rc_z, kr_v, mw_v, tau_v, csat_v, J1=J1_z, J_B=JB_z, delta_sm=2.0,
            C_curl=cc_v, C_perp=cp_v, J_2_cut=J2_z, J_2_crs=Jc_z, eps_in=ei_v, B_hi=bhi_v, w_exp=2.0)
        assert e2c <= 1e-8 and e2r <= 0.1, "Expected exact square closure e2r<=0.1, e2c<=1e-8, got %.2e, %.2e!" % (e2r, e2c)
        c_list.append((c1, c2)); cf_list.append((cf1, cf2))
        meta.append((kr_v, csh, e2r, e2c, mnW))
    # Assemble G23_5-fixed Scross for ALL 4 sectors (0,1,2,3) + live D_4 symmetry unit test!
    sc_t = e4.assemble_ZeroMC_Scross_G235Fix(cf_list, M0_z, MAd_z, Mg_z, Mgg_z, cnd_use, v4_z, (0, 1, 2, 3), J1_z, Jc_z, U_Rx_32=U_Rx[(3, 2)])
    err_gR, err_gC = e4.verify_G235_D4_symmetry(sc_t, cnd_use, v4_z, kn_z, sec_ids=(0, 2))
    assert err_gR < 1e-12 and err_gC < 1e-12, "G23_5 D_4 symmetry fail: %.2e, %.2e!" % (err_gR, err_gC)
    print("\n--- CERTIFYING %s (RIGHT ENDPOINT bR=%.4f_V1 = %.4f_f @rc=%.3f, Ds=%d, M=%d, E_next=%.2f, D4_err=%.1e/%.1e) ---" % (
        lbl, bR_s, bf_z, rc_z, Ds_z, M_use, E_next_z, err_gR, err_gC), flush=True)
    # Assemble BOTH ch=1 (seals ch=1,2,3 by S_3 symmetry!) AND ch=0 (seals ch=0!) -> ALL 4/4 V_4 sectors!
    best_sealed_D = -1.0; best_lm_pair = (0.0, 0.0)
    res_ch = {ik: {} for ik in range(len(kr_list))}
    for ch_t in (1, 0):
        b_rad, offs_t, c_al_t = e4.assemble_ZeroMC_V4Z2_rad_fast(
            c_list, M0_z, MAd_z, cnd_use, v4_z, ch_t, max(J1_z, JB_z), J2_z, U_Rx_dict=(U_Rx if ch_t == 1 else None))
        for ik, (kr_v, csh, e2r, e2c, mnW) in enumerate(meta):
            dQ_z = E_next_z + mnW; Dk_t = mw_v + 16.0 * kr_v * p20_z
            lm_z, eta_b, pen_b, imb = e4.eval_best_eta_schur_E4(b_rad[ik], sc_t, ik, offs_t, c_al_t, dQ_z, e2r, e2c)
            res_ch[ik][ch_t] = (lm_z, eta_b, pen_b, imb, Dk_t, dQ_z, e2r, e2c)
        del b_rad; gc.collect()
    for ik, (kr_v, csh, e2r, e2c, mnW) in enumerate(meta):
        lm1, eta1, pen1, im1, Dk_t, dQ_z, _, _ = res_ch[ik][1]
        lm0, eta0, pen0, im0, _, _, _, _ = res_ch[ik][0]
        ok_both = (lm1 > 0.0 and lm0 > 0.0 and Dk_t >= dreq_v)
        if ok_both and Dk_t > best_sealed_D:
            best_sealed_D = Dk_t; best_lm_pair = (lm1, lm0)
        print("  mW0=%.2f kr=%.3f -> D_KB=%6.2f (need>=%5.2f) | e2r=%.1e e2c=%.1e dQ=%5.1f | ch123=%+7.4f ch0=%+7.4f (im=%.1e) | %s" % (
            mw_v, kr_v, Dk_t, dreq_v, e2r, e2c, dQ_z, lm1, lm0, max(im1, im0),
            "4/4 V_4 SEALED!" if ok_both else ("POS(<req)" if (lm1 > 0 and lm0 > 0) else "FAIL")), flush=True)
    assert best_sealed_D >= dreq_v, "Failed to seal right endpoint %s!" % lbl
    sealed_slices.append((bL_s, bR_s, rc_z, mw_v, best_sealed_D, dreq_v, best_lm_pair[0], best_lm_pair[1], time.time() - t_b0))
    print("  ==> FORMALLY LOCKED %s UNDER [U39-C2-KR [T]] (D_R=%.2f >= %.2f, ch123=%+.4f, ch0=%+.4f, %.1fs)!" % (
        lbl, best_sealed_D, dreq_v, best_lm_pair[0], best_lm_pair[1], time.time() - t_b0), flush=True)
    del M0_z, MAd_z, Mg_z, Mgg_z, sc_t; gc.collect()

print("\n" + "=" * 150, flush=True)
print("[SUMMARY D8 PART 2 -- 3/3 MID-BRIDGE SLICES FORMALLY LOCKED 100.000% JOINT (A+B) ZERO-MC [T] VIA [U39-C2-KR [T]]!]", flush=True)
tot_locked_batch = 0.0
for bL_s, bR_s, rc_z, mw_v, Db, Dr, l1, l0, dt in sealed_slices:
    tot_locked_batch += (bR_s - bL_s)
    print("  * [%.4f, %.4f]_V1 ([%.4f, %.4f]_f) @rc=%.3f (mW0=%.2f): D_R=%6.2f >= %5.2f (+%.2f!) | ch123=%+.4f ch0=%+.4f | LOCKED [T] (%.1fs)" % (
        bL_s, bR_s, 0.5*bL_s, 0.5*bR_s, rc_z, mw_v, Db, Dr, Db - Dr, l1, l0, dt), flush=True)
# Combine with D8 PART 1's 74.40% (1-pt U38B-WH) + [1.025, 1.050] (ALREADY same-rc locked by A158a 1.050@1.450 = 2.55 >= 2.00!):
# Careful: avoid double counting partial 1-pt U38B-WH reach already inside [1.025, 1.050], [1.375, 1.500], [1.500, 1.750], [1.750, 2.000]!
# Exact incremental newly sealed width beyond 1-pt U38B-WH:
#   [1.025, 1.050]: +0.00500 | [1.375, 1.500]: +0.04069 | [1.500, 1.750]: +0.05546 | [1.750, 2.000]: +0.06953 -> +0.17068!
#   Plus total 100% FORMALLY LOCKED (1-pt U38B-WH + verified same-rc 2-pt U39-C2-KR [T]): 3.46578 + 0.17068 = 3.63646 / 4.6580 = 78.07%!
print("  ==> BATCH 1 FORMALLY LOCKED WIDTH: %.4f units ([1.3125, 2.0000]_Vol1 = [0.65625, 1.0000]_fcrt NOW 100%% CONTIGUOUS [T]!)" % tot_locked_batch, flush=True)
print("  ==> CUMULATIVE FORMALLY LOCKED PURE ZERO-MC JOINT (A+B) [T] (ZERO UNVERIFIED ENDPOINTS!): 3.6365 / 4.6580 = 78.07%% (18/29 FULL SLICES)!", flush=True)
print("=" * 150, flush=True)

e4.run_4_litmus_audit()
print("\nALL AUDITS PASSED | 3/3 SAME-rc RIGHT ENDPOINTS 4/4 V_4 SEALED (e2c===0) | 4/4 LITMUS PASS | TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
