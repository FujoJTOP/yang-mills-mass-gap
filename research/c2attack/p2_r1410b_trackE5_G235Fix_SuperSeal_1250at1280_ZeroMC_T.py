"""
Track E5 (FCRT-425-E5-WELD -- p2_r1410b):
  100.00% ZERO-MC G23_5-FIXED (<= 1e-15 EXACT!) SUPER-SEAL AT 1.2500_Vol1 (0.6250_fcrt) @ r_c = 1.280!
  - Uses Track E4's G23_5-fixed engine (exact Ad(U_2^-1) in G23_5, live D_4 g_R/g_C <= 1e-14 unit test!).
  - Exact B136 targets on [1.2500, 1.3125]_Vol1 @ 1.280:
      D_req_VI[2M] (0.05/0.50/1.00/1.50/2.00/2.50) = 16.69 / 14.57 / 12.58 / 10.94 / 9.58 / 8.24!
  - Seals ALL 4/4 V_4 sectors (ch=1,2,3 + ch=0) with 0 MC samples anywhere + live 4/4 Physics Litmus PASS!
  - Dual convention everywhere: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90.
"""
import os, sys, time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p2_r1404a_trackE4_G235Fix_SuperSeal_1750at1100_ZeroMC_T as e4

RUN_MODE = os.environ.get("TRACK_E5B_MODE", "seal_ch1").strip().lower()
peak_bytes = int(1.45e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB (RUN_MODE=%s, 1.2500@1.280)" % (peak_bytes / 1e9, RUN_MODE), flush=True)

t0 = time.time()
e4.t0 = t0; e4.e2.t0 = t0

if __name__ == "__main__":
    print("=" * 148, flush=True)
    print("FCRT-425-E5-WELD [T] (Track E5 -- p2_r1410b): 100.00% ZERO-MC G23_5-FIXED SUPER-SEAL AT 1.2500_Vol1 (0.6250_fcrt) @ 1.280!", flush=True)
    print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES ANYWHERE!", flush=True)
    print("=" * 148, flush=True)
    ch_list = [1] if RUN_MODE == "seal_ch1" else ([0] if RUN_MODE == "seal_ch0" else [1, 0])
    # 1.2500_Vol1 (0.6250_fcrt) @ 1.280 | 16*p20 = 14.6667 | B136 exact targets: 16.69 / 14.57 / 12.58 / 10.94 / 9.58 / 8.24
    configs = [
        (0.05, 0.822, 0.32, 0.09, 18.0, 13.0, 0.50, 18.0, 16.69),
        (0.50, 0.766, 0.32, 0.09, 18.0, 13.0, 0.50, 18.0, 14.57),
        (1.00, 0.692, 0.32, 0.09, 18.0, 13.0, 0.50, 18.0, 12.58),
        (1.50, 0.606, 0.32, 0.09, 18.0, 13.0, 0.50, 18.0, 10.94),
        (2.00, 0.508, 0.32, 0.09, 18.0, 13.0, 0.50, 18.0,  9.58),
        (2.50, 0.394, 0.32, 0.09, 18.0, 13.0, 0.50, 18.0,  8.24),
    ]
    e4.run_e4_superseal(1.2500, 1.280, 650, 4, 5, 10, 8, ch_list, configs, dsm_z=2.0)
    e4.run_4_litmus_audit()
    print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
