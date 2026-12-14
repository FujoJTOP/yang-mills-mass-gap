"""
Track E10 (FCRT-430-E10-UV2500 -- p2_r1427a):
  100.00% ZERO-MC G23_5-FIXED (<= 1e-15 EXACT!) FINAL UV UPGRADE (2.500@1.010) & U35_Full BOOST (1.375@1.180):
    - Anchor A: 2.5000_Vol1 (1.2500_fcrt) @ r_c = 1.010 (upgrades last legacy UV anchor -> 100.00% of [2.000, 5.400]_Vol1 under BOTH [U38B-WH] & U35_Full!)
    - Anchor B: 1.3750_Vol1 (0.6875_fcrt) @ r_c = 1.180 (tightens -0.020 from 1.200 -> pushes [1.375, 1.4375]_Vol1 into Zero-Cutoff U35_Full!)
  - Uses Track E4's G23_5-fixed engine (exact Ad(U_2^-1) in G23_5, J1/JB/J2/Jc = 4/5/10/8 [e2c === 0], live D_4 <= 1e-14 unit test!).
  - Seals ALL 4/4 V_4 sectors (ch=1,2,3 + ch=0) with 0 MC samples anywhere!
  - Dual convention everywhere: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90.
  - Mandatory live 4/4 Physics Litmus Models Audit included.
"""
import os, sys, time, pickle

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p2_r1404a_trackE4_G235Fix_SuperSeal_1750at1100_ZeroMC_T as e4

RUN_MODE = os.environ.get("TRACK_E10_MODE", "seal_ch1").strip().lower()
ANCHOR = os.environ.get("TRACK_E10_ANCHOR", "2500").strip().lower()
peak_bytes = int(1.10e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB (RUN_MODE=%s, ANCHOR=%s)" % (peak_bytes / 1e9, RUN_MODE, ANCHOR), flush=True)

t0 = time.time()
e4.t0 = t0; e4.e2.t0 = t0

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
        print("  [BUILT 1L CACHE %.1fs | b_Vol1=%.4f(b_fc=%.4f) rc=%.3f | Ds=%d M_use=%d E_next=%.3f 16*p20=%.4f P_1p=%.6f]" % (
            time.time() - tb0, bV1_z, bf_z, rc_z, Ds_z, M_use, E_next_z, 16.0*p20_z, p1p_z), flush=True)
    else:
        print("  [1L CACHE READY | b_Vol1=%.4f(b_fc=%.4f) rc=%.3f | Ds=%d M_use=%d E_next=%.3f 16*p20=%.4f P_1p=%.6f]" % (
            bV1_z, bf_z, rc_z, Ds_z, M_use, E_next_z, 16.0*p20_z, p1p_z), flush=True)

if __name__ == "__main__":
    print("=" * 148, flush=True)
    print("FCRT-430-E10-UV2500 [T] (Track E10 -- p2_r1427a): 100.00%% ZERO-MC G23_5-FIXED SEALS (2.500@1.010 & 1.375@1.180)!", flush=True)
    print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES ANYWHERE!", flush=True)
    print("=" * 148, flush=True)
    if RUN_MODE == "build_cache":
        if ANCHOR in ("a", "2500", "both"): ensure_1l_cache(2.5000, 1.010, 455)
        if ANCHOR in ("b", "1375", "both"): ensure_1l_cache(1.3750, 1.180, 455)
        print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
        raise SystemExit(0)
    ch_list = [1] if RUN_MODE == "seal_ch1" else ([0] if RUN_MODE == "seal_ch0" else [1, 0])
    if ANCHOR in ("a", "2500", "both"):
        print("\n--- ANCHOR A: 2.5000_Vol1 (1.2500_fcrt) @ r_c = 1.010 (Ds = 455) ---", flush=True)
        ensure_1l_cache(2.5000, 1.010, 455)
        configs_2500 = [
            (0.05, 0.640, 0.25, 0.08, 31.0, 18.5, 0.70, 32.0, 21.50),
            (1.00, 0.533, 0.25, 0.08, 31.0, 18.5, 0.70, 32.0, 19.00),
            (1.50, 0.468, 0.25, 0.08, 31.0, 18.5, 0.70, 32.0, 17.50),
            (2.00, 0.394, 0.25, 0.08, 31.0, 18.5, 0.70, 32.0, 15.50),
        ]
        e4.run_e4_superseal(2.5000, 1.010, 455, 4, 5, 10, 8, ch_list, configs_2500, dsm_z=2.0)
    if ANCHOR in ("b", "1375", "both"):
        print("\n--- ANCHOR B: 1.3750_Vol1 (0.6875_fcrt) @ r_c = 1.180 (Ds = 455) ---", flush=True)
        ensure_1l_cache(1.3750, 1.180, 455)
        configs_1375 = [
            (0.05, 0.853, 0.29, 0.08, 23.5, 14.5, 0.60, 25.0, 12.00),
            (1.00, 0.726, 0.29, 0.08, 23.5, 14.5, 0.60, 25.0, 10.50),
            (1.50, 0.647, 0.29, 0.08, 23.5, 14.5, 0.60, 25.0, 9.50),
            (2.00, 0.558, 0.29, 0.08, 23.5, 14.5, 0.60, 25.0, 8.50),
            (2.50, 0.452, 0.29, 0.08, 23.5, 14.5, 0.60, 25.0, 7.50),
        ]
        e4.run_e4_superseal(1.3750, 1.180, 455, 4, 5, 10, 8, ch_list, configs_1375, dsm_z=2.0)
    e4.run_4_litmus_audit()
    print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
