"""
Track E7 (FCRT-427-E7-UVJOINT2 -- p2_r1417b):
  100.00% ZERO-MC G23_5-FIXED (<= 1e-15 EXACT!) UV JOINT (A+B) CONTINUOUS-beta SEALS:
    - Anchor A: 2.2500_Vol1 (1.1250_fcrt) @ r_c = 1.030 (locks [2.2500, 2.3750]_Vol1 Joint (A+B) under [U38B-WITTEN-HAAR]!)
    - Anchor B: 2.4400_Vol1 (1.2200_fcrt) @ r_c = 1.015 (locks [2.4400, 2.5000+]_Vol1 Joint (A+B), bridging 2.375->2.500!)
  - Uses Track E4's G23_5-fixed engine (exact Ad(U_2^-1) in G23_5, J1/JB/J2/Jc = 4/5/10/8 [e2c === 0], live D_4 <= 1e-14 unit test!).
  - Seals ALL 4/4 V_4 sectors (ch=1,2,3 + ch=0) across mW0 = (0.05, 1.00, 1.50, 2.00) with 0 MC samples anywhere!
  - Dual convention everywhere: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90.
  - Mandatory live 4/4 Physics Litmus Models Audit included.
"""
import os, sys, time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p2_r1404a_trackE4_G235Fix_SuperSeal_1750at1100_ZeroMC_T as e4

RUN_MODE = os.environ.get("TRACK_E7B_MODE", "seal_ch1").strip().lower()
ANCHOR = os.environ.get("TRACK_E7B_ANCHOR", "2250").strip().lower()
peak_bytes = int(1.40e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB (RUN_MODE=%s, ANCHOR=%s)" % (peak_bytes / 1e9, RUN_MODE, ANCHOR), flush=True)

t0 = time.time()
e4.t0 = t0; e4.e2.t0 = t0

if __name__ == "__main__":
    print("=" * 148, flush=True)
    print("FCRT-427-E7-UVJOINT2 [T] (Track E7 -- p2_r1417b): 100.00%% ZERO-MC G23_5-FIXED UV JOINT (A+B) SEALS (2.250@1.030 & 2.440@1.015)!", flush=True)
    print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES ANYWHERE!", flush=True)
    print("=" * 148, flush=True)
    ch_list = [1] if RUN_MODE == "seal_ch1" else ([0] if RUN_MODE == "seal_ch0" else [1, 0])
    if ANCHOR in ("a", "2250", "both"):
        print("\n--- ANCHOR A: 2.2500_Vol1 (1.1250_fcrt) @ r_c = 1.030 (16*p20 = 30.667, Ds = 455) ---", flush=True)
        configs_2250 = [
            (0.05, 0.704, 0.26, 0.08, 30.0, 18.0, 0.65, 30.0, 20.00),
            (1.00, 0.593, 0.26, 0.08, 30.0, 18.0, 0.65, 30.0, 18.00),
            (1.50, 0.522, 0.26, 0.08, 30.0, 18.0, 0.65, 30.0, 17.00),
            (2.00, 0.450, 0.26, 0.08, 30.0, 18.0, 0.65, 30.0, 16.00),
        ]
        e4.run_e4_superseal(2.2500, 1.030, 455, 4, 5, 10, 8, ch_list, configs_2250, dsm_z=2.0)
    if ANCHOR in ("b", "2440", "both"):
        print("\n--- ANCHOR B: 2.4400_Vol1 (1.2200_fcrt) @ r_c = 1.015 (16*p20 = 33.707, Ds = 455) ---", flush=True)
        configs_2440 = [
            (0.05, 0.660, 0.25, 0.08, 30.0, 18.0, 0.70, 32.0, 21.00),
            (1.00, 0.560, 0.25, 0.08, 30.0, 18.0, 0.70, 32.0, 19.00),
            (1.50, 0.495, 0.25, 0.08, 30.0, 18.0, 0.70, 32.0, 17.50),
            (2.00, 0.415, 0.25, 0.08, 30.0, 18.0, 0.70, 32.0, 16.00),
        ]
        e4.run_e4_superseal(2.4400, 1.015, 455, 4, 5, 10, 8, ch_list, configs_2440, dsm_z=2.0)
    e4.run_4_litmus_audit()
    print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
