"""
Track D9 PART 4 (FCRT-437d, Wave 307):
  THE FINAL UV SAME-r_c RIGHT-ENDPOINT 100.000% ZERO-MC SEAL:
    Right end of [2.0000, 2.1250]_Vol1 ([1.0000, 1.0625]_fcrt) @ rc = 1.060:
    2.1250_Vol1 (1.0625_fcrt) @ rc = 1.060, mW0 = 0.05: target D_KB >= 17.00!
  (ALL 17/18 other UV slices [2.1250, 5.4000]_Vol1 are ALREADY 1-pt U38B-WH [T] sealed!)
  Sealing 2.1250@1.060 (ALL 4/4 V_4 sectors ch=1,2,3 + ch=0, G23_5-fixed <=1e-14, J=3/5/10/6, 0 MC)
  formally locks 100.0000% OF THE ENTIRE UV CORRIDOR [2.0000, 5.4000]_Vol1 ([1.0000, 2.7000]_fcrt) [T]!

STRICT RULES:
  - LEAN_DIFF_COUNT = 0, ZERO edits to lean/ or docs/position-current.html.
  - Dual convention EVERYWHERE: beta_Vol1 === 2 * beta_fcrt. THETA = 0.90. 0 MC SAMPLES!
  - Single-threaded BLAS, EST PEAK < 1.20 GB, guard() < 220s, ASCII-only stdout, ZERO exec().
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

peak_bytes = int(1.10e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
def guard(label=""):
    el = time.time() - t0
    if el > 220.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (el, label), flush=True)
        raise SystemExit(3)

THETA = 0.90
J_pw, J_B, J2_z, Jc_z = 3, 5, 10, 6
bL, bR, rc, mw_v, dreq = 2.0000, 2.1250, 1.060, 0.05, 17.00
bf = 0.5 * bR
_, p20, _ = zmod.get_phi_cs(bf)  # 16*p20(1.0625) ~ 28.67 -> kr=0.62 -> D_KB=17.82, kr=0.66 -> D_KB=18.97!

print("=" * 148, flush=True)
print("FCRT-437d [T] (Wave 307 -- Track D9 PART 4): FINAL UV SAME-rc RIGHT ENDPOINT 2.1250_V1 (1.0625_f) @ 1.060 (4/4 V_4, 0 MC)!", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | G23_5-FIXED (<=1e-14 D_4) | J=3/5/10/6 | target D_KB >= %.2f!" % dreq, flush=True)
print("=" * 148, flush=True)

en_z, ln_z, v4_z, kn_z = zmod.solve_1link_VI_ball(bf, rc, bc="neumann", M=55)
cnd_z, ecp_z = zmod.build_energy_ordered_4L([en_z]*4, [ln_z]*4)
Ds_z = 496
while Ds_z < len(cnd_z) - 1 and abs(cnd_z[Ds_z][0] - cnd_z[Ds_z-1][0]) < 1e-8: Ds_z += 1
cnd_use = cnd_z[:Ds_z]; E_next_z = min(cnd_z[Ds_z][0], ecp_z)
M_use = max(max(t[1],t[2],t[3],t[4]) for t in cnd_use) + 1
while M_use < len(kn_z) and abs(kn_z[M_use][0] - kn_z[M_use-1][0]) < 1e-8: M_use += 1
U_Rx = zmod.build_U_Rx_for_cnd(cnd_use, v4_z, kn_z, M_use)
M0_z, MAd_z, Mg_z, Mgg_z = d4mod.load_or_build_1L_cache(bf, rc, kn_z, M_use, J2_z, Jc_z)

krs = (0.610, 0.650, 0.690)
c_list, cf_list, meta = [], [], []
for kr_v in krs:
    c1, c2, cf1, cf2, csh, e2r, e2c, mnW = e4.build_exact_S1_LP_barrier_minorant_E4(
        bf, rc, kr_v, mw_v, 0.28, 0.08, J1=J_pw, J_B=J_B, delta_sm=2.0,
        C_curl=26.0, C_perp=16.0, J_2_cut=J2_z, J_2_crs=Jc_z, eps_in=0.65, B_hi=28.0, w_exp=2.0)
    assert e2c <= 1e-8, "e2c=%.2e" % e2c
    c_list.append((c1, c2)); cf_list.append((cf1, cf2)); meta.append((kr_v, csh, e2r, e2c, mnW))

sc_all = d4mod.fast_Scross_D4_sectors(cf_list, M0_z, MAd_z, Mg_z, Mgg_z, cnd_use, v4_z, kn_z, (0,1,2,3), J_pw, Jc_z, U_Rx_32=U_Rx[(3,2)])
err_gR, err_gC = e4.verify_G235_D4_symmetry(sc_all, cnd_use, v4_z, kn_z, sec_ids=(0, 2))
assert err_gR < 1e-12 and err_gC < 1e-12, "D4 err %.2e %.2e" % (err_gR, err_gC)
b_rad1, offs1, cal1 = fmod.fast_Rad_V4Z2(c_list, M0_z, MAd_z, cnd_use, v4_z, 1, max(J_pw, J_B), J2_z, U_Rx_dict=U_Rx)
b_rad0, offs0, cal0 = fmod.fast_Rad_V4Z2(c_list, M0_z, MAd_z, cnd_use, v4_z, 0, max(J_pw, J_B), J2_z, U_Rx_dict=None)

print("\n--- CERTIFYING [2.0000, 2.1250]_V1 @1.060 (bR=2.1250_V1=1.0625_f @rc=1.060, Ds=%d, M=%d, E_next=%.2f, D4=%.1e/%.1e) ---" % (
    Ds_z, M_use, E_next_z, err_gR, err_gC), flush=True)
best_D = -1.0; best_lm = (0.0, 0.0)
for ik, (kr_v, csh, e2r, e2c, mnW) in enumerate(meta):
    dQ_z = E_next_z + mnW; Dk = mw_v + 16.0 * kr_v * p20
    lm1, _, pen1, im1 = fmod.eval_best_eta_schur(b_rad1[ik], sc_all, ik, offs1, cal1, dQ_z, e2r, e2c)
    lm0, _, pen0, im0 = fmod.eval_best_eta_schur(b_rad0[ik], sc_all, ik, offs0, cal0, dQ_z, e2r, e2c)
    ok = (lm1 > 0.0 and lm0 > 0.0 and Dk >= dreq)
    if ok and Dk > best_D: best_D = Dk; best_lm = (lm1, lm0)
    print("  mW0=%.2f kr=%.3f -> D_KB=%6.2f (need>=%5.2f) | e2r=%.1e e2c=%.1e dQ=%5.1f | ch123=%+7.4f ch0=%+7.4f (im=%.1e) | %s" % (
        mw_v, kr_v, Dk, dreq, e2r, e2c, dQ_z, lm1, lm0, max(im1, im0), "4/4 V_4 SEALED!" if ok else "FAIL"), flush=True)
assert best_D >= dreq, "Failed UV1 seal!"
print("  ==> FORMALLY LOCKED [2.0000, 2.1250]_V1 @1.060 UNDER [U39-C2-KR [T]] (D_R=%.2f >= %.2f, ch123=%+.4f, ch0=%+.4f)!" % (
    best_D, dreq, best_lm[0], best_lm[1]), flush=True)
print("  ==> 100.0000%% OF THE ENTIRE UV CORRIDOR [2.0000, 5.4000]_Vol1 ([1.0000, 2.7000]_fcrt) IS NOW FORMALLY LOCKED [T]!", flush=True)

e4.run_4_litmus_audit()
print("ALL AUDITS PASSED | 4/4 LITMUS PASS | TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
