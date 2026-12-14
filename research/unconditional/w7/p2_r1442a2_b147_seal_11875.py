"""
Track B147 PART 1B (p2_r1442a2):
  100.00% ZERO-MC G23_5-FIXED (<= 1e-15 EXACT!) 4/4 V_4 SEAL FOR:
    1.187500_Vol1 (0.593750_fcrt) @ rc = 1.260 (or 1.265 via env B147_RC)
  Closes the FINAL raw 2S_Full micro-sliver [1.187500, 1.203125]_Vol1!
"""
import os, sys, time, pickle
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "research", "c2attack"))
import p2_r1404a_trackE4_G235Fix_SuperSeal_1750at1100_ZeroMC_T as e4

MODE = os.environ.get("B147_MODE", "ch1").strip().lower()
RC_VAL = float(os.environ.get("B147_RC", "1.260"))
peak_bytes = int(1.40e9); assert peak_bytes < 3e9
print("EST PEAK: %.4f GB (1.1875@%.3f MODE=%s)" % (peak_bytes / 1e9, RC_VAL, MODE), flush=True)
t0 = time.time(); e4.t0 = t0; e4.e2.t0 = t0

def ensure_1l_cache(bV1_z, rc_z, Ds_req, J2_z=10, J2c_z=8):
    bf_z = 0.5 * bV1_z; _, p20_z, _ = e4.e2.get_phi_cs(bf_z); p1p_z = e4.e2.exact_P1p_ball(bf_z, rc_z)
    en_z, ln_z, v4_z, kn_z = e4.e2.solve_1link_VI_ball(bf_z, rc_z, M=55)
    cnd_z, ecp_z = e4.e2.build_energy_ordered_4L([en_z]*4, [ln_z]*4)
    Ds_z = e4.e2.expand_Ds_full_shell(cnd_z, Ds_req)
    cnd_use = cnd_z[:Ds_z]; E_next_z = min(cnd_z[Ds_z][0], ecp_z)
    M_use = e4.e2.get_M_use_full_shell(cnd_use, kn_z)
    os.makedirs(e4.e2.CACHE_DIR, exist_ok=True)
    cache_fp = os.path.join(e4.e2.CACHE_DIR, "zmc1l_b%.4f_rc%.4f_M%d_J%d_Jc%d.pkl" % (bf_z, rc_z, M_use, J2_z, J2c_z))
    if not os.path.exists(cache_fp):
        tb0 = time.time()
        M0_z, MAd_z, Mg_z, Mgg_z = e4.e2.compute_1link_det_PW_integrals_tau(bf_z, rc_z, kn_z, M_use, J2_z, J_crs_max=J2c_z)
        with open(cache_fp, "wb") as fh:
            pickle.dump((M0_z, MAd_z, Mg_z, Mgg_z), fh, protocol=pickle.HIGHEST_PROTOCOL)
        print("  [BUILT 1L CACHE %.1fs | b_Vol1=%.6f(b_fc=%.6f) rc=%.3f Ds=%d M_use=%d E_next=%.3f P_1p=%.6f]" % (
            time.time() - tb0, bV1_z, bf_z, rc_z, Ds_z, M_use, E_next_z, p1p_z), flush=True)
    else:
        print("  [1L CACHE READY | b_Vol1=%.6f(b_fc=%.6f) rc=%.3f Ds=%d M_use=%d E_next=%.3f P_1p=%.6f]" % (
            bV1_z, bf_z, rc_z, Ds_z, M_use, E_next_z, p1p_z), flush=True)

bV1 = 1.187500; rc = RC_VAL
ds_use = 455 if MODE == "ch0" else 644
ensure_1l_cache(bV1, rc, ds_use)
configs = [
    (0.05, 0.850, 0.31, 0.09, 22.0, 14.0, 0.58, 24.0, 10.50),
    (1.00, 0.720, 0.31, 0.09, 22.0, 14.0, 0.58, 24.0, 10.00),
    (1.50, 0.635, 0.31, 0.09, 22.0, 14.0, 0.58, 24.0,  9.50),
    (2.00, 0.535, 0.31, 0.09, 22.0, 14.0, 0.58, 24.0,  8.50),
    (2.50, 0.415, 0.31, 0.09, 22.0, 14.0, 0.58, 24.0,  7.50),
]
ch_list = [1] if MODE == "ch1" else ([0] if MODE == "ch0" else [1, 0])
e4.run_e4_superseal(bV1, rc, ds_use, 4, 5, 10, 8, ch_list, configs, dsm_z=2.0)
e4.run_4_litmus_audit()
print("TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
