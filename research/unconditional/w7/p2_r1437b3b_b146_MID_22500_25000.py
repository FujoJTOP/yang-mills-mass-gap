import os, sys, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, r"d:\Dev\math\research\unconditional\w7")
import trackB_u35_2sided_engine as E
E.run_2sided_unit_tests()

print("\n=== B146-B3B [T]: MID [2.2500, 2.5000]_Vol1 ZERO-CUTOFF [U35-FULL-2SIDED] + [U38B-WH] ===", flush=True)
E7_2250 = [(0.05, 21.64), (1.00, 19.19), (1.50, 17.51), (2.00, 15.80)]
E4_2375 = [(0.05, 21.48), (0.50, 20.56), (1.00, 19.16), (1.50, 17.51), (2.00, 15.62)]
E7_2440 = [(0.05, 22.30), (1.00, 19.88), (1.50, 18.18), (2.00, 15.99)]
for bL, bR, b0, rcA, pts, lbl in [
    (2.25000, 2.37500, 2.25000, 1.030, E7_2250, "E7(2.250@1.030)"),
    (2.37500, 2.44000, 2.37500, 1.040, E4_2375, "E4(2.375@1.040)"),
    (2.44000, 2.50000, 2.44000, 1.015, E7_2440, "E7(2.440@1.015)"),
]:
    E.audit_capw_2s_full(bL, bR, b0, rcA, pts, lbl, do_mc=True)
E.run_litmus_4()
