import os, sys, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, r"d:\Dev\math\research\unconditional\w7")
import trackB_u35_2sided_engine as E
E.run_2sided_unit_tests()

print("\n=== B146-B1 [T]: MID [1.3125, 1.4375]_Vol1 ZERO-CUTOFF [U35-FULL-2SIDED] + [U38B-WH] ===", flush=True)
E5_13125 = [(0.05, 13.76), (2.50, 10.41)]
E10_1375 = [(0.05, 14.27), (1.00, 13.10), (1.50, 12.28), (2.00, 11.30), (2.50, 10.03)]
for bL, bR, b0, rcA, pts, lbl in [
    (1.31250, 1.34375, 1.31250, 1.220, E5_13125, "E5(1.3125@1.220)"),
    (1.34375, 1.37500, 1.31250, 1.220, E5_13125, "E5(1.3125@1.220)"),
    (1.37500, 1.40625, 1.37500, 1.180, E10_1375, "E10(1.375@1.180)"),
    (1.40625, 1.43750, 1.37500, 1.180, E10_1375, "E10(1.375@1.180)"),
]:
    E.audit_capw_2s_full(bL, bR, b0, rcA, pts, lbl, do_mc=True)
E.run_litmus_4()
