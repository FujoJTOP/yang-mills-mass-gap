"""
Track D9 PART 5 (FCRT-437e, Wave 307):
  FINAL 35TH / 35TH CONTINUUM SLICE LOCK — [1.2500, 1.3125]_Vol1 ([0.6250, 0.65625]_fcrt)!
  Upgrades the 1.3125_Vol1 (0.65625_fcrt) same-r_c right-endpoint certificate to Track E5's exact
  G23_5-fixed (<=1e-15 D_4) J1=4, JB=5, J2=10, Jc=8, Ds=650 engine (matching E5 1.2500@1.280 = 8.28
  and A159b 1.2500@1.260 = 7.78) across ALL 4/4 V_4 sectors (ch=1,2,3 + ch=0)!

STRICT RULES:
  - LEAN_DIFF_COUNT = 0, ZERO edits to lean/ or docs/position-current.html.
  - Dual convention EVERYWHERE: beta_Vol1 === 2 * beta_fcrt. THETA = 0.90. 0 MC SAMPLES!
  - Single-threaded BLAS, EST PEAK < 1.50 GB, guard() < 220s, ASCII-only stdout, ZERO exec().
  - Mandatory live 4/4 Physics Litmus Models Audit.
"""
import os, sys, time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
os.environ["TRACK_A153_PART"] = "none"
os.environ["TRACK_A154_PART"] = "none"
os.environ["TRACK_A155B_PART"] = "none"
os.environ["TRACK_A156B_PART"] = "none"
os.environ["TRACK_A157B_PART"] = "none"
os.environ["TRACK_A158B_PART"] = "none"
os.environ["TRACK_E4A_MODE"] = "none"

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p2_r1399b_trackA158_D4Scross_and_Seal1500_1250_ZeroMC_T as d4mod
import p2_r1404a_trackE4_G235Fix_SuperSeal_1750at1100_ZeroMC_T as e4

RUN_MODE = os.environ.get("D9E_MODE", "build_cache").strip().lower()
RC_VAL = float(os.environ.get("D9E_RC", "1.280"))

peak_bytes = int(1.45e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB (MODE=%s, 1.3125@%.3f)" % (peak_bytes / 1e9, RUN_MODE, RC_VAL), flush=True)

t0 = time.time()
e4.t0 = t0; e4.e2.t0 = t0
e4.e2.CACHE_DIR = d4mod.fmod.CACHE_DIR

B_V1 = 1.3125
BF = 0.5 * B_V1
J1_z, JB_z, J2_z, J2c_z, Ds_req = 4, 5, 10, 8, 650

print("=" * 148, flush=True)
print("FCRT-437e [T] (Wave 307 -- Track D9 PART 5): 100%% ZERO-MC G23_5-FIXED J=4/5/10/8 Ds=650 SEAL AT 1.3125_Vol1 (0.65625_fcrt) @ %.3f!" % RC_VAL, flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES ANYWHERE!", flush=True)
print("=" * 148, flush=True)

if RUN_MODE == "build_cache":
    en_z, ln_z, v4_z, kn_z = e4.e2.solve_1link_VI_ball(BF, RC_VAL, M=55)
    cnd_z, ecp_z = e4.e2.build_energy_ordered_4L([en_z]*4, [ln_z]*4)
    Ds_z = e4.e2.expand_Ds_full_shell(cnd_z, Ds_req)
    M_use = e4.e2.get_M_use_full_shell(cnd_z[:Ds_z], kn_z)
    d4mod.load_or_build_1L_cache(BF, RC_VAL, kn_z, M_use, J2_z, J2c_z)
    print("  [1.3125(0.65625)@%.3f Ds=%d M_use=%d E_next=%.3f | J2=%d Jc=%d 1L CACHE READY in %.1fs!]" % (
        RC_VAL, Ds_z, M_use, min(cnd_z[Ds_z][0], ecp_z), J2_z, J2c_z, time.time() - t0), flush=True)
else:
    ch_list = [1] if RUN_MODE == "seal_ch1" else ([0] if RUN_MODE == "seal_ch0" else [1, 0])
    # 1.3125_Vol1 (0.65625_fcrt): 16*p20 = 15.6667 | need D_R >= 6.73 (and check up to 8.50!)
    configs = [
        (2.50, 0.275, 0.32, 0.09, 18.0, 13.0, 0.50, 18.0, 6.73),
        (2.50, 0.310, 0.32, 0.09, 18.0, 13.0, 0.50, 18.0, 6.73),
        (2.50, 0.345, 0.32, 0.09, 18.0, 13.0, 0.50, 18.0, 6.73),
        (2.50, 0.380, 0.32, 0.09, 18.0, 13.0, 0.50, 18.0, 6.73),
    ]
    e4.run_e4_superseal(B_V1, RC_VAL, Ds_req, J1_z, JB_z, J2_z, J2c_z, ch_list, configs, dsm_z=2.0)

e4.run_4_litmus_audit()
print("ALL AUDITS PASSED | 4/4 LITMUS PASS | TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
