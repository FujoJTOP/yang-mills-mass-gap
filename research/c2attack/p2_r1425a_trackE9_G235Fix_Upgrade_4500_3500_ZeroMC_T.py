"""
Track E9 (FCRT-429-E9-UVUPGRADE -- p2_r1425a):
  100.00% ZERO-MC G23_5-FIXED (<= 1e-15 EXACT!) UV OVERKILL UPGRADE (4.500@0.840 & 3.500@0.920):
    - Anchor A: 4.5000_Vol1 (2.2500_fcrt) @ r_c = 0.840 (locks [4.500, 4.950]_Vol1 under BOTH [U38B-WH] & Zero-Cutoff U35_Full!)
    - Anchor B: 3.5000_Vol1 (1.7500_fcrt) @ r_c = 0.920 (locks [3.500, 3.750]_Vol1 under BOTH [U38B-WH] & Zero-Cutoff U35_Full!)
  - Uses Track E4's G23_5-fixed engine (exact Ad(U_2^-1) in G23_5, J1/JB/J2/Jc = 4/5/10/8 [e2c === 0], live D_4 <= 1e-14 unit test!).
  - Seals ALL 4/4 V_4 sectors (ch=1,2,3 + ch=0) across mW0 = (0.05, 1.00, 2.00) with 0 MC samples anywhere!
  - Dual convention everywhere: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90.
  - Mandatory live 4/4 Physics Litmus Models Audit included.
"""
import os, sys, time, pickle

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p2_r1404a_trackE4_G235Fix_SuperSeal_1750at1100_ZeroMC_T as e4

RUN_MODE = os.environ.get("TRACK_E9A_MODE", "seal_ch1").strip().lower()
ANCHOR = os.environ.get("TRACK_E9A_ANCHOR", "4500").strip().lower()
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
    print("FCRT-429-E9-UVUPGRADE [T] (Track E9 -- p2_r1425a): 100.00%% ZERO-MC G23_5-FIXED UV UPGRADES (4.500@0.840 & 3.500@0.920)!", flush=True)
    print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES ANYWHERE!", flush=True)
    print("=" * 148, flush=True)
    if RUN_MODE == "build_cache":
        if ANCHOR in ("a", "4500", "both"): ensure_1l_cache(4.5000, 0.840, 455)
        if ANCHOR in ("b", "3500", "both"): ensure_1l_cache(3.5000, 0.920, 455)
        print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
        raise SystemExit(0)
    ch_list = [1] if RUN_MODE == "seal_ch1" else ([0] if RUN_MODE == "seal_ch0" else [1, 0])
    if ANCHOR in ("a", "4500", "both"):
        print("\n--- ANCHOR A: 4.5000_Vol1 (2.2500_fcrt) @ r_c = 0.840 (Ds = 455) ---", flush=True)
        ensure_1l_cache(4.5000, 0.840, 455)
        configs_4500 = [
            (0.05, 0.605, 0.22, 0.06, 52.0, 30.0, 0.95, 54.0, 39.00),
            (1.00, 0.530, 0.22, 0.06, 54.0, 30.0, 0.95, 54.0, 35.00),
            (2.00, 0.440, 0.22, 0.06, 56.0, 31.0, 0.95, 54.0, 30.00),
        ]
        e4.run_e4_superseal(4.5000, 0.840, 455, 4, 5, 10, 8, ch_list, configs_4500, dsm_z=3.0)
    if ANCHOR in ("b", "3500", "both"):
        print("\n--- ANCHOR B: 3.5000_Vol1 (1.7500_fcrt) @ r_c = 0.920 (Ds = 455) ---", flush=True)
        ensure_1l_cache(3.5000, 0.920, 455)
        configs_3500 = [
            (0.05, 0.568, 0.22, 0.06, 38.0, 23.0, 0.78, 40.0, 28.00),
            (1.00, 0.465, 0.22, 0.06, 44.0, 24.0, 0.78, 40.0, 24.00),
            (2.00, 0.350, 0.22, 0.06, 46.0, 25.0, 0.78, 40.0, 19.00),
        ]
        e4.run_e4_superseal(3.5000, 0.920, 455, 4, 5, 10, 8, ch_list, configs_3500, dsm_z=2.5)
    e4.run_4_litmus_audit()
    print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
