import os, sys, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, r"d:\Dev\math\research\unconditional\w7")
import trackB_u35_2sided_engine as E
E.run_2sided_unit_tests()

print("\n=== B146-B2A [T]: MID [1.4375, 1.6250]_Vol1 ZERO-CUTOFF [U35-FULL-2SIDED] + [U38B-WH] ===", flush=True)
E8_14375 = [(0.05, 14.59), (1.00, 13.31), (1.50, 12.44), (2.00, 11.36), (2.50, 10.01)]
E4_1500 = [(0.05, 16.85), (0.50, 16.40), (1.00, 15.80), (1.50, 15.01), (2.00, 14.13), (2.50, 12.99)]
for bL, bR, b0, rcA, pts, lbl in [
    (1.43750, 1.46875, 1.43750, 1.170, E8_14375, "E8(1.4375@1.170)"),
    (1.46875, 1.50000, 1.43750, 1.170, E8_14375, "E8(1.4375@1.170)"),
    (1.50000, 1.56250, 1.50000, 1.140, E4_1500,  "E4(1.500@1.140)"),
    (1.56250, 1.62500, 1.50000, 1.140, E4_1500,  "E4(1.500@1.140)"),
]:
    E.audit_capw_2s_full(bL, bR, b0, rcA, pts, lbl, do_mc=True)
E.run_litmus_4()
