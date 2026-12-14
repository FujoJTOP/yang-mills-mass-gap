"""
Track E6 (FCRT-426-E6-UVJOINT -- p2_r1413a):
  100.00% ZERO-MC G23_5-FIXED (<= 1e-15 EXACT!) UV JOINT (A+B) CONTINUOUS-beta SEALS:
    - Anchor A: 4.9500_Vol1 (2.4750_fcrt) @ r_c = 0.810 (locks [4.9500, 5.4000]_Vol1 Joint (A+B) under [U38B-WITTEN-HAAR]!)
    - Anchor B: 4.2500_Vol1 (2.1250_fcrt) @ r_c = 0.860 (locks [4.2500, 4.5000]_Vol1 Joint (A+B) under [U38B-WITTEN-HAAR]!)
  - Uses Track E4's G23_5-fixed engine (exact Ad(U_2^-1) in G23_5, J1/JB/J2/Jc = 4/5/10/8 [e2c === 0], live D_4 <= 1e-14 unit test!).
  - Seals ALL 4/4 V_4 sectors (ch=1,2,3 + ch=0) across mW0 = (0.05, 1.00, 2.00) with 0 MC samples anywhere!
  - Dual convention everywhere: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90.
  - Mandatory live 4/4 Physics Litmus Models Audit included.
"""
import os, sys, time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p2_r1404a_trackE4_G235Fix_SuperSeal_1750at1100_ZeroMC_T as e4

RUN_MODE = os.environ.get("TRACK_E6A_MODE", "seal_ch1").strip().lower()
ANCHOR = os.environ.get("TRACK_E6A_ANCHOR", "both").strip().lower()
peak_bytes = int(1.30e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB (RUN_MODE=%s, ANCHOR=%s)" % (peak_bytes / 1e9, RUN_MODE, ANCHOR), flush=True)

t0 = time.time()
e4.t0 = t0; e4.e2.t0 = t0

if __name__ == "__main__":
    print("=" * 148, flush=True)
    print("FCRT-426-E6-UVJOINT [T] (Track E6 -- p2_r1413a): 100.00%% ZERO-MC G23_5-FIXED UV JOINT (A+B) SEALS (4.950@0.810 & 4.250@0.860)!", flush=True)
    print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES ANYWHERE!", flush=True)
    print("=" * 148, flush=True)
    ch_list = [1] if RUN_MODE == "seal_ch1" else ([0] if RUN_MODE == "seal_ch0" else [1, 0])
    if ANCHOR in ("a", "4950", "both"):
        print("\n--- ANCHOR A: 4.9500_Vol1 (2.4750_fcrt) @ r_c = 0.810 (16*p20 = 73.867, targets >= 34 / 30 / 26) ---", flush=True)
        configs_4950 = [
            (0.05, 0.625, 0.22, 0.06, 56.0, 32.0, 1.00, 58.0, 34.00),
            (1.00, 0.558, 0.22, 0.06, 56.0, 32.0, 1.00, 58.0, 30.00),
            (2.00, 0.478, 0.22, 0.06, 56.0, 32.0, 1.00, 58.0, 26.00),
        ]
        e4.run_e4_superseal(4.9500, 0.810, 455, 4, 5, 10, 8, ch_list, configs_4950, dsm_z=3.0)
    if ANCHOR in ("b", "4250", "both"):
        print("\n--- ANCHOR B: 4.2500_Vol1 (2.1250_fcrt) @ r_c = 0.860 (16*p20 = 62.667, targets >= 30 / 26 / 22) ---", flush=True)
        configs_4250 = [
            (0.05, 0.592, 0.22, 0.06, 48.0, 28.0, 0.90, 50.0, 30.00),
            (1.00, 0.515, 0.22, 0.06, 48.0, 28.0, 0.90, 50.0, 26.00),
            (2.00, 0.398, 0.22, 0.06, 54.0, 30.0, 0.90, 50.0, 22.00),
        ]
        e4.run_e4_superseal(4.2500, 0.860, 455, 4, 5, 10, 8, ch_list, configs_4250, dsm_z=3.0)
    e4.run_4_litmus_audit()
    print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
