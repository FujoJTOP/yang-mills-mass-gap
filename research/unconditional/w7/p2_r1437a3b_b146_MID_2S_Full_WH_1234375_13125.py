import os, sys, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, r"d:\Dev\math\research\unconditional\w7")
import trackB_u35_2sided_engine as E
E.run_2sided_unit_tests()

print("\n=== B146-A3B [T]: MID [1.234375, 1.3125]_Vol1 STRICT rc===rcA + ZERO-CUTOFF [U35-FULL-2SIDED] + [U38B-WH] ===", flush=True)
E8_12187  = [(0.05, 11.87), (1.00, 10.92), (1.50, 10.07), (2.00, 9.11), (2.50, 7.77)]
E5_1250   = [(2.50, 8.28)]
E11_1265  = [(0.05, 12.80), (1.00, 11.88), (1.50, 11.16), (2.00, 10.27), (2.50, 9.13)]
A163_1280 = [(0.05, 10.96), (1.50, 9.38), (2.00, 8.66), (2.50, 9.01)]
for bL, bR, b0, rcA, pts, lbl in [
    (1.2343750, 1.2421875, 1.2187500, 1.250, E8_12187,  "E8(1.21875@1.250)"),
    (1.2421875, 1.2500000, 1.2187500, 1.250, E8_12187,  "E8(1.21875@1.250)"),
    (1.2500000, 1.2650000, 1.2500000, 1.280, E5_1250,   "E5(1.250@1.280)"),
    (1.2650000, 1.2800000, 1.2650000, 1.245, E11_1265,  "E11(1.265@1.245)"),
    (1.2800000, 1.3125000, 1.2800000, 1.235, A163_1280, "A163(1.280@1.235)"),
]:
    E.audit_capw_2s_full(bL, bR, b0, rcA, pts, lbl, do_mc=True)
E.run_litmus_4()
