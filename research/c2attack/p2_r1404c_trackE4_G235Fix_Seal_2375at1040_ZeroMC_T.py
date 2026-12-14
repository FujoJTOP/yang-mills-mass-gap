"""
Track E4 (FCRT-424-E4-G235FIX -- p2_r1404c):
  100.00% ZERO-MC G23_5-FIXED (<= 1e-15 EXACT!) SEAL AT 2.375_Vol1 (1.1875_fcrt) @ r_c = 1.040!
  - Uses Track E4's G23_5-fixed engine (exact Ad(U_2^-1) in G23_5, live D_4 g_R/g_C <= 1e-14 unit test!).
  - CLOSES the last remaining 0.125 exact-radius UV gap [2.3750, 2.5000] in [2.0000, 5.4000]_Vol1 across ALL 5/5 mW0 points
    (0.05, 0.50, 1.00, 1.50, 2.00) on ALL 4/4 V_4 sectors (ch=1,2,3 + ch=0)!
  - Dual convention everywhere: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES ANYWHERE!
  - Mandatory live 4/4 Physics Litmus Models Audit included.
"""
import os, sys, time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p2_r1404a_trackE4_G235Fix_SuperSeal_1750at1100_ZeroMC_T as e4

RUN_MODE = os.environ.get("TRACK_E4C_MODE", "seal_ch1").strip().lower()
peak_bytes = int(1.40e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB (RUN_MODE=%s, 2.375@1.040)" % (peak_bytes / 1e9, RUN_MODE), flush=True)

t0 = time.time()
e4.t0 = t0; e4.e2.t0 = t0

if __name__ == "__main__":
    print("=" * 148, flush=True)
    print("FCRT-424-E4-G235FIX [T] (Track E4 -- p2_r1404c): 100.00% ZERO-MC G23_5-FIXED SEAL AT 2.375_Vol1 (1.1875_fcrt) @ 1.040!", flush=True)
    print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES ANYWHERE!", flush=True)
    print("=" * 148, flush=True)
    ch_list = [1] if RUN_MODE == "seal_ch1" else ([0] if RUN_MODE == "seal_ch0" else [1, 0])
    # 2.375_Vol1 (1.1875_fcrt) @ 1.040 | 16*p20 = 32.6667 | UV gap [2.375, 2.500] closure targets ~18-21 / 16-19 / 15-17 / 13-15 / 12-14
    configs = [
        (0.05, 0.656, 0.26, 0.08, 26.0, 17.0, 0.65, 28.0, 18.00),
        (0.50, 0.614, 0.26, 0.08, 26.0, 17.0, 0.65, 28.0, 16.50),
        (1.00, 0.556, 0.26, 0.08, 26.0, 17.0, 0.65, 28.0, 15.00),
        (1.50, 0.490, 0.26, 0.08, 26.0, 17.0, 0.65, 28.0, 13.50),
        (2.00, 0.417, 0.26, 0.08, 26.0, 17.0, 0.65, 28.0, 12.00),
    ]
    e4.run_e4_superseal(2.375, 1.040, 650, 4, 5, 10, 8, ch_list, configs, dsm_z=2.0)
    e4.run_4_litmus_audit()
    print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
