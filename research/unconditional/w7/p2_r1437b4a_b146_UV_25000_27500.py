import os, sys, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, r"d:\Dev\math\research\unconditional\w7")
import trackB_u35_2sided_engine as E
E.run_2sided_unit_tests()

print("\n=== B146-B4A [T]: UV [2.5000, 2.7500]_Vol1 ZERO-CUTOFF [U35-FULL-2SIDED] + [U38B-WH] ===", flush=True)
E10_2500 = [(0.05, 22.24), (1.00, 19.48), (1.50, 17.72), (2.00, 15.66)]
A162_2555 = [(0.05, 22.09), (1.00, 18.42), (2.00, 13.73)]
A162_2640 = [(0.05, 22.56), (1.00, 19.82), (2.00, 14.55)]
for bL, bR, b0, rcA, pts, lbl in [
    (2.50000, 2.55500, 2.50000, 1.010, E10_2500,  "E10(2.500@1.010)"),
    (2.55500, 2.64000, 2.55500, 1.010, A162_2555, "A162(2.555@1.010)"),
    (2.64000, 2.75000, 2.64000, 0.995, A162_2640, "A162(2.640@0.995)"),
]:
    E.audit_capw_2s_full(bL, bR, b0, rcA, pts, lbl, do_mc=True)
E.run_litmus_4()
