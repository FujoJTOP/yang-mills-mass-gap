"""
Track B147 PART 2 VERIFY 2A (p2_r1442b_ver2a):
  Live Track-B Zero-Cutoff [U35-FULL-2SIDED] + Same-rc [U39-C2-KR-LIP] verification for UV [2.640, 3.170]:
    - [2.640, 2.750]@0.995 (A162 2.640 + B147 2.750)
    - [2.750, 2.870]@0.980 (E9 2.750 + B147 2.870)
    - [2.870, 3.000]@0.970 (A162 2.870 + B147 3.000)
    - [3.000, 3.170]@0.960 (E9 3.000 + B147 3.170)
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, r"d:\Dev\math\research\unconditional\w7")
import trackB_u35_2sided_engine as E
import trackB_u39_kr_lip_helper as H

E.run_2sided_unit_tests()
A162_2640 = [(0.05, 22.56), (1.00, 19.82), (2.00, 14.55)]
B147_2750 = [(0.05, 22.28), (1.00, 19.37)]
E9_2750   = [(0.05, 24.22), (1.00, 21.30), (2.00, 16.96)]
B147_2870 = [(0.05, 22.98), (1.00, 19.87), (2.00, 15.39)]
A162_2870 = [(0.05, 24.81), (1.00, 21.70), (2.00, 16.61)]
B147_3000 = [(0.05, 23.73), (1.00, 19.77), (2.00, 15.01)]
E9_3000   = [(0.05, 25.86), (1.00, 22.33), (2.00, 17.36)]
B147_3170 = [(0.05, 24.33), (1.00, 20.29)]

print("\n=== B147 PART 2 VER2A [T]: UV [2.640, 3.170] SAME-rc [U39-C2-KR-LIP] + ZERO-CUTOFF 2S_Full ===", flush=True)
r1 = H.audit_capw_2s_full_kr(2.640, 2.750, 2.640, 2.750, 0.995, A162_2640, B147_2750, "A162+B147(2.640/2.750@0.995)", do_mc=True)
r2 = H.audit_capw_2s_full_kr(2.750, 2.870, 2.750, 2.870, 0.980, E9_2750,   B147_2870, "E9+B147(2.750/2.870@0.980)",   do_mc=True)
r3 = H.audit_capw_2s_full_kr(2.870, 3.000, 2.870, 3.000, 0.970, A162_2870, B147_3000, "A162+B147(2.870/3.000@0.970)", do_mc=True)
r4 = H.audit_capw_2s_full_kr(3.000, 3.170, 3.000, 3.170, 0.960, E9_3000,   B147_3170, "E9+B147(3.000/3.170@0.960)",   do_mc=True)
assert all(r["kr"] < 1.0 for r in (r1, r2, r3, r4)), "VER2A FAIL!"
E.run_litmus_4()
