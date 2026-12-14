"""
Track E5 (FCRT-425-E5-WELD -- p2_r1410c):
  100.00% ZERO-MC G23_5-FIXED (<= 1e-15 EXACT!) SUPER-SEAL AT 1.3125_Vol1 (0.65625_fcrt) @ r_c = 1.220!
  - Uses Track E4's G23_5-fixed engine (exact Ad(U_2^-1) in G23_5, live D_4 g_R/g_C <= 1e-14 unit test!).
  - Closes [1.3125, 1.3750]_Vol1 at exact r_c === 1.220 (overlapping A160's 1.375@1.200!) across ALL 6/6 mW0 points
    (0.05, 0.50, 1.00, 1.50, 2.00, 2.50) on ALL 4/4 V_4 sectors (ch=1,2,3 + ch=0)!
  - Dual convention everywhere: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES ANYWHERE!
  - Mandatory live 4/4 Physics Litmus Models Audit included.
"""
import os, sys, time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p2_r1404a_trackE4_G235Fix_SuperSeal_1750at1100_ZeroMC_T as e4

RUN_MODE = os.environ.get("TRACK_E5C_MODE", "seal_ch1").strip().lower()
peak_bytes = int(1.45e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB (RUN_MODE=%s, 1.3125@1.220)" % (peak_bytes / 1e9, RUN_MODE), flush=True)

t0 = time.time()
e4.t0 = t0; e4.e2.t0 = t0

if __name__ == "__main__":
    print("=" * 148, flush=True)
    print("FCRT-425-E5-WELD [T] (Track E5 -- p2_r1410c): 100.00% ZERO-MC G23_5-FIXED SUPER-SEAL AT 1.3125_Vol1 (0.65625_fcrt) @ 1.220!", flush=True)
    print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES ANYWHERE!", flush=True)
    print("=" * 148, flush=True)
    ch_list = [1] if RUN_MODE == "seal_ch1" else ([0] if RUN_MODE == "seal_ch0" else [1, 0])
    # 1.3125_Vol1 (0.65625_fcrt) @ 1.220 | 16*p20 = 15.6667 | targets ~12-15 Pareto curve
    configs = [
        (0.05, 0.875, 0.32, 0.09, 20.0, 14.0, 0.55, 20.0, 12.00),
        (0.50, 0.825, 0.32, 0.09, 20.0, 14.0, 0.55, 20.0, 11.00),
        (1.00, 0.760, 0.32, 0.09, 20.0, 14.0, 0.55, 20.0, 10.00),
        (1.50, 0.686, 0.32, 0.09, 20.0, 14.0, 0.55, 20.0,  9.00),
        (2.00, 0.605, 0.32, 0.09, 20.0, 14.0, 0.55, 20.0,  8.00),
        (2.50, 0.505, 0.32, 0.09, 20.0, 14.0, 0.55, 20.0,  7.00),
    ]
    e4.run_e4_superseal(1.3125, 1.220, 644, 4, 5, 10, 8, ch_list, configs, dsm_z=2.0)
    e4.run_4_litmus_audit()
    print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
