import os, sys, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, r"d:\Dev\math\research\unconditional\w7")
import trackB_u35_2sided_engine as E
E.run_2sided_unit_tests()

print("\n=== B146-B2B [T]: MID [1.6250, 1.9000]_Vol1 ZERO-CUTOFF [U35-FULL-2SIDED] + [U38B-WH] ===", flush=True)
E4_1500 = [(0.05, 16.85), (0.50, 16.40), (1.00, 15.80), (1.50, 15.01), (2.00, 14.13), (2.50, 12.99)]
E8_1660 = [(0.05, 16.61), (1.00, 15.09), (1.50, 14.07), (2.00, 12.83), (2.50, 11.25)]
E4_1750 = [(0.05, 18.73), (0.50, 18.13), (1.00, 17.32), (1.50, 16.37), (2.00, 14.97)]
for bL, bR, b0, rcA, pts, lbl in [
    (1.62500, 1.66000, 1.50000, 1.140, E4_1500, "E4(1.500@1.140)"),
    (1.66000, 1.75000, 1.66000, 1.120, E8_1660, "E8(1.660@1.120)"),
    (1.75000, 1.87500, 1.75000, 1.100, E4_1750, "E4(1.750@1.100)"),
    (1.87500, 1.90000, 1.75000, 1.100, E4_1750, "E4(1.750@1.100)"),
]:
    E.audit_capw_2s_full(bL, bR, b0, rcA, pts, lbl, do_mc=True)
E.run_litmus_4()
