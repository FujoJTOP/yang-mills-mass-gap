import os, sys, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, r"d:\Dev\math\research\unconditional\w7")
import trackB_u35_2sided_engine as E
E.run_2sided_unit_tests()
for _k, _v in [(3.500, 1.23396), (3.750, 1.24157), (4.000, 1.24815), (4.250, 1.25392), (4.500, 1.25900), (4.950, 1.26679), (5.400, 1.27323)]:
    E.FUB_BEST[_k] = (_v, "Warp-p12(live-c0-zero-alias)")

print("\n=== B146-C1B [T]: UV [4.000, 5.400]_Vol1 ZERO-CUTOFF [U35-FULL-2SIDED] + [U38B-WH] (Warp-p12!) ===", flush=True)
E6_4000 = [(0.05, 33.72), (1.00, 29.04), (2.00, 22.83)]
E6_4250 = [(0.05, 37.15), (1.00, 33.27), (2.00, 26.94)]
E9_4500 = [(0.05, 40.38), (1.00, 36.33), (2.00, 31.33)]
E6_4950 = [(0.05, 46.22), (1.00, 42.22), (2.00, 37.31)]
for bL, bR, b0, rcA, pts, lbl in [
    (4.000, 4.250, 4.000, 0.880, E6_4000, "E6(4.000@0.880)"),
    (4.250, 4.500, 4.250, 0.860, E6_4250, "E6(4.250@0.860)"),
    (4.500, 4.950, 4.500, 0.840, E9_4500, "E9(4.500@0.840)"),
    (4.950, 5.400, 4.950, 0.810, E6_4950, "E6(4.950@0.810)"),
]:
    E.audit_capw_2s_full(bL, bR, b0, rcA, pts, lbl, do_mc=True)
E.run_litmus_4()
