import os, sys, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, r"d:\Dev\math\research\unconditional\w7")
import trackB_u35_2sided_engine as E
E.run_2sided_unit_tests()

print("\n=== B146-B3A [T]: MID [1.9000, 2.2500]_Vol1 ZERO-CUTOFF [U35-FULL-2SIDED] + [U38B-WH] ===", flush=True)
E8_1900 = [(0.05, 18.65), (1.00, 16.79), (1.50, 15.56), (2.00, 14.11), (2.50, 12.25)]
E7_2000 = [(0.05, 20.85), (1.00, 19.13), (1.50, 17.90), (2.00, 16.27)]
E7_2125 = [(0.05, 21.12), (1.00, 19.46), (1.50, 18.30), (2.00, 16.76)]
for bL, bR, b0, rcA, pts, lbl in [
    (1.90000, 2.00000, 1.90000, 1.080, E8_1900, "E8(1.900@1.080)"),
    (2.00000, 2.12500, 2.00000, 1.060, E7_2000, "E7(2.000@1.060)"),
    (2.12500, 2.25000, 2.12500, 1.045, E7_2125, "E7(2.125@1.045)"),
]:
    E.audit_capw_2s_full(bL, bR, b0, rcA, pts, lbl, do_mc=True)
E.run_litmus_4()
