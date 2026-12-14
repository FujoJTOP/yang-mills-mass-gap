import os, sys, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, r"d:\Dev\math\research\unconditional\w7")
import trackB_u35_2sided_engine as E
E.run_2sided_unit_tests()

print("\n=== B146-A3A [T]: MID [1.1875, 1.234375]_Vol1 STRICT rc===rcA + ZERO-CUTOFF [U35-FULL-2SIDED] + [U38B-WH] ===", flush=True)
A160_11875 = [(2.00, 8.29), (2.50, 7.28)]
E11_12031  = [(0.05, 11.95), (1.00, 11.09), (1.50, 10.38), (2.00, 9.52), (2.50, 8.37)]
E8_12187   = [(0.05, 11.87), (1.00, 10.92), (1.50, 10.07), (2.00, 9.11), (2.50, 7.77)]
for bL, bR, b0, rcA, pts, lbl in [
    (1.1875000, 1.2031250, 1.1875000, 1.270, A160_11875, "A160(1.1875@1.270)"),
    (1.2031250, 1.2187500, 1.2031250, 1.260, E11_12031,  "E11(1.203125@1.260)"),
    (1.2187500, 1.2265625, 1.2187500, 1.250, E8_12187,   "E8(1.21875@1.250)"),
    (1.2265625, 1.2343750, 1.2187500, 1.250, E8_12187,   "E8(1.21875@1.250)"),
]:
    E.audit_capw_2s_full(bL, bR, b0, rcA, pts, lbl, do_mc=True)
E.run_litmus_4()
