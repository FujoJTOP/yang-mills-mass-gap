import os, sys, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, r"d:\Dev\math\research\unconditional\w7")
import trackB_u35_2sided_engine as E
E.run_2sided_unit_tests()
for _k, _v in [(3.500, 1.23396), (3.750, 1.24157), (4.000, 1.24815), (4.250, 1.25392), (4.500, 1.25900), (4.950, 1.26679), (5.400, 1.27323)]:
    E.FUB_BEST[_k] = (_v, "Warp-p12(live-c0-zero-alias)")

print("\n=== B146-C1A [T]: UV [3.170, 4.000]_Vol1 ZERO-CUTOFF [U35-FULL-2SIDED] + [U38B-WH] (Warp-p12!) ===", flush=True)
A162_3170 = [(0.05, 25.47), (1.00, 20.97)]
A162_3330 = [(0.05, 26.90), (1.00, 22.10)]
E9_3500   = [(0.05, 28.83), (1.00, 24.56), (2.00, 19.73)]
E6_3750   = [(0.05, 31.10), (1.00, 26.15), (2.00, 20.59)]
for bL, bR, b0, rcA, pts, lbl in [
    (3.170, 3.330, 3.170, 0.950, A162_3170, "A162(3.170@0.950)"),
    (3.330, 3.500, 3.330, 0.935, A162_3330, "A162(3.330@0.935)"),
    (3.500, 3.750, 3.500, 0.920, E9_3500,   "E9(3.500@0.920)"),
    (3.750, 4.000, 3.750, 0.900, E6_3750,   "E6(3.750@0.900)"),
]:
    E.audit_capw_2s_full(bL, bR, b0, rcA, pts, lbl, do_mc=True)
E.run_litmus_4()
