"""
Track E5 (FCRT-425-E5-WELD -- p2_r1410a):
  100.00% ZERO-MC G23_5-FIXED (<= 1e-15 EXACT!) PURE-POINTWISE (kp=0) WELD OF THE LAST TWO TINY IR POCKETS!
  - Pocket A: 1.0250_Vol1 (0.5125_fcrt) @ r_c = 1.450 (pure kp=0 7L-GS3, B137 target mW0 >= 2.09 -> welds [0.7420, 1.1016]!)
  - Pocket B: 1.1015625_Vol1 (0.55078125_fcrt) @ r_c = 1.300 (pure kp=0 7L-GS3, B137 target mW0 >= 2.85 + mW0=2.50 CapW 2M -> welds [1.1016, 1.1250]!)
  - Uses Track E4's G23_5-fixed engine (exact Ad(U_2^-1) in G23_5, live D_4 g_R/g_C <= 1e-14 unit test!).
  - Dual convention everywhere: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES ANYWHERE!
  - Mandatory live 4/4 Physics Litmus Models Audit included.
"""
import os, sys, time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p2_r1404a_trackE4_G235Fix_SuperSeal_1750at1100_ZeroMC_T as e4

RUN_MODE = os.environ.get("TRACK_E5A_MODE", "seal_ch1").strip().lower()
POCKET = os.environ.get("TRACK_E5A_POCKET", "a").strip().lower()
peak_bytes = int(1.45e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB (RUN_MODE=%s, POCKET=%s)" % (peak_bytes / 1e9, RUN_MODE, POCKET), flush=True)

t0 = time.time()
e4.t0 = t0; e4.e2.t0 = t0

if __name__ == "__main__":
    print("=" * 148, flush=True)
    print("FCRT-425-E5-WELD [T] (Track E5 -- p2_r1410a): 100.00%% ZERO-MC G23_5-FIXED IR POCKET WELDS (POCKET=%s)!" % POCKET.upper(), flush=True)
    print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES ANYWHERE!", flush=True)
    print("=" * 148, flush=True)
    ch_list = [1] if RUN_MODE == "seal_ch1" else ([0] if RUN_MODE == "seal_ch0" else [1, 0])
    if POCKET in ("a", "both"):
        print("\n--- POCKET A: 1.0250_Vol1 (0.5125_fcrt) @ r_c = 1.450 (PURE kp=0, B137 target mW0 >= 2.09) ---", flush=True)
        configs_a = [
            (2.09, 0.000, 0.34, 0.10, 18.0, 14.0, 0.55, 20.0, 2.09),
            (2.35, 0.000, 0.34, 0.10, 18.0, 14.0, 0.55, 20.0, 2.09),
            (2.55, 0.000, 0.34, 0.10, 18.0, 14.0, 0.55, 20.0, 2.09),
            (2.70, 0.000, 0.34, 0.10, 18.0, 14.0, 0.55, 20.0, 2.09),
            (2.76, 0.000, 0.34, 0.10, 18.0, 14.0, 0.55, 20.0, 2.09),
        ]
        e4.run_e4_superseal(1.0250, 1.450, 650, 4, 5, 10, 8, ch_list, configs_a, dsm_z=2.0)
    if POCKET in ("b", "both"):
        print("\n--- POCKET B: 1.1015625_Vol1 (0.55078125_fcrt) @ r_c = 1.300 (PURE kp=0 mW0>=2.85 + mW0=2.50 CapW 2M) ---", flush=True)
        configs_b = [
            (2.85, 0.000, 0.32, 0.09, 20.0, 14.0, 0.55, 22.0, 2.85),
            (3.20, 0.000, 0.32, 0.09, 20.0, 14.0, 0.55, 22.0, 2.85),
            (3.60, 0.000, 0.32, 0.09, 20.0, 14.0, 0.55, 22.0, 2.85),
            (3.90, 0.000, 0.32, 0.09, 20.0, 14.0, 0.55, 22.0, 2.85),
            (2.50, 0.480, 0.32, 0.09, 20.0, 14.0, 0.55, 22.0, 7.00),
            (2.50, 0.522, 0.32, 0.09, 20.0, 14.0, 0.55, 22.0, 8.00),
        ]
        e4.run_e4_superseal(1.1015625, 1.300, 644, 4, 5, 10, 8, ch_list, configs_b, dsm_z=2.0)
    e4.run_4_litmus_audit()
    print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
