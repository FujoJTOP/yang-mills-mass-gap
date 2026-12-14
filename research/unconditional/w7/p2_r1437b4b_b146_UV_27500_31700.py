import os, sys, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, r"d:\Dev\math\research\unconditional\w7")
import trackB_u35_2sided_engine as E
E.run_2sided_unit_tests()

print("\n=== B146-B4B [T]: UV [2.7500, 3.1700]_Vol1 ZERO-CUTOFF [U35-FULL-2SIDED] + [U38B-WH] ===", flush=True)
E9_2750 = [(0.05, 24.22), (1.00, 21.30), (2.00, 16.96)]
A162_2870 = [(0.05, 24.81), (1.00, 21.70), (2.00, 16.61)]
E9_3000 = [(0.05, 25.86), (1.00, 22.33), (2.00, 17.36)]
for bL, bR, b0, rcA, pts, lbl in [
    (2.75000, 2.87000, 2.75000, 0.980, E9_2750,   "E9(2.750@0.980)"),
    (2.87000, 3.00000, 2.87000, 0.970, A162_2870, "A162(2.870@0.970)"),
    (3.00000, 3.17000, 3.00000, 0.960, E9_3000,   "E9(3.000@0.960)"),
]:
    E.audit_capw_2s_full(bL, bR, b0, rcA, pts, lbl, do_mc=True)
E.run_litmus_4()
