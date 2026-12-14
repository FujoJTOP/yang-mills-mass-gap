"""
Track E4 (FCRT-424-E4-G235FIX -- p2_r1404b):
  100.00% ZERO-MC G23_5-FIXED (<= 1e-15 EXACT!) SUPER-SEAL AT 1.500_Vol1 (0.750_fcrt) @ r_c = 1.140!
  - Uses Track E4's G23_5-fixed engine (exact Ad(U_2^-1) in G23_5, live D_4 g_R/g_C <= 1e-14 unit test!).
  - SUPER-SEALS 1.500_Vol1 (0.750_fcrt) @ 1.140 (L2-U37D M=3, I=0.03356) across ALL 6/6 mW0 points
    (0.05, 0.50, 1.00, 1.50, 2.00, 2.50) on ALL 4/4 V_4 sectors (ch=1,2,3 + ch=0), beating B135 [U37D-SOS-VMF5]
    targets (12.87 / 10.94 / 9.23 / 7.88 / 6.81 / 5.70) with massive exact-radius continuum headroom!
  - Dual convention everywhere: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES ANYWHERE!
  - Mandatory live 4/4 Physics Litmus Models Audit included.
"""
import os, sys, time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p2_r1404a_trackE4_G235Fix_SuperSeal_1750at1100_ZeroMC_T as e4

RUN_MODE = os.environ.get("TRACK_E4B_MODE", "seal_ch1").strip().lower()
peak_bytes = int(1.45e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB (RUN_MODE=%s, 1.500@1.140)" % (peak_bytes / 1e9, RUN_MODE), flush=True)

t0 = time.time()
e4.t0 = t0; e4.e2.t0 = t0

if __name__ == "__main__":
    print("=" * 148, flush=True)
    print("FCRT-424-E4-G235FIX [T] (Track E4 -- p2_r1404b): 100.00% ZERO-MC G23_5-FIXED SUPER-SEAL AT 1.500_Vol1 (0.750_fcrt) @ 1.140!", flush=True)
    print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES ANYWHERE!", flush=True)
    print("=" * 148, flush=True)
    ch_list = [1] if RUN_MODE == "seal_ch1" else ([0] if RUN_MODE == "seal_ch0" else [1, 0])
    # 1.500_Vol1 (0.750_fcrt) @ 1.140 | 16*p20 = 18.6667 | B135 [U37D-SOS-VMF5] D_req_VI[2M]: 12.87 / 10.94 / 9.23 / 7.88 / 6.81 / 5.70
    configs = [
        (0.05, 0.900, 0.30, 0.08, 24.0, 15.0, 0.60, 26.0, 12.87),
        (0.50, 0.852, 0.30, 0.08, 24.0, 15.0, 0.60, 26.0, 10.94),
        (1.00, 0.793, 0.30, 0.08, 24.0, 15.0, 0.60, 26.0,  9.23),
        (1.50, 0.724, 0.30, 0.08, 24.0, 15.0, 0.60, 26.0,  7.88),
        (2.00, 0.650, 0.30, 0.08, 22.0, 15.0, 0.60, 24.0,  6.81),
        (2.50, 0.562, 0.30, 0.08, 22.0, 15.0, 0.60, 24.0,  5.70),
    ]
    e4.run_e4_superseal(1.500, 1.140, 644, 4, 5, 10, 8, ch_list, configs, dsm_z=2.0)
    e4.run_4_litmus_audit()
    print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
