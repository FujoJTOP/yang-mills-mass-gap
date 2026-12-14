"""
Track B147 PART 2 VERIFY 1B (p2_r1442b_ver1b):
  Live Track-B Zero-Cutoff [U35-FULL-2SIDED] + Same-rc [U39-C2-KR-LIP] verification for:
    - [2.187500, 2.250000]@1.045 (E7 2.125 + B147 2.250)
    - [2.250000, 2.375000]@1.030 (E7 2.250 + B147 2.375)
    - [2.407500, 2.440000]@1.040 (E4 2.375 + B147 2.440)
    - [2.555000, 2.640000]@1.010 (A162 2.555 + B147 2.640)
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, r"d:\Dev\math\research\unconditional\w7")
import trackB_u35_2sided_engine as E
import trackB_u39_kr_lip_helper as H

E.run_2sided_unit_tests()
E7_2125   = [(0.05, 21.12), (1.00, 19.46), (1.50, 18.30), (2.00, 16.76)]
B147_2250 = [(0.05, 19.37), (1.00, 17.41), (1.50, 16.07), (2.00, 14.27)]
E7_2250   = [(0.05, 21.64), (1.00, 19.19), (1.50, 17.51), (2.00, 15.80)]
B147_2375 = [(0.05, 20.30), (1.00, 18.15), (1.50, 16.69), (2.00, 14.74)]
E4_2375   = [(0.05, 21.48), (0.50, 20.56), (1.00, 19.16), (1.50, 17.51), (2.00, 15.62)]
B147_2440 = [(0.05, 19.43), (0.50, 18.36), (1.00, 16.84)]
A162_2555 = [(0.05, 22.09), (1.00, 18.42), (2.00, 13.73)]
B147_2640 = [(0.05, 21.64)]

print("\n=== B147 PART 2 VER1B [T]: MID-UV SAME-rc [U39-C2-KR-LIP] + ZERO-CUTOFF 2S_Full ===", flush=True)
r1 = H.audit_capw_2s_full_kr(2.187500, 2.250000, 2.125000, 2.250000, 1.045, E7_2125,   B147_2250, "E7+B147(2.125/2.250@1.045)",   do_mc=True)
r2 = H.audit_capw_2s_full_kr(2.250000, 2.375000, 2.250000, 2.375000, 1.030, E7_2250,   B147_2375, "E7+B147(2.250/2.375@1.030)",   do_mc=True)
r3 = H.audit_capw_2s_full_kr(2.407500, 2.440000, 2.375000, 2.440000, 1.040, E4_2375,   B147_2440, "E4+B147(2.375/2.440@1.040)",   do_mc=True)
r4 = H.audit_capw_2s_full_kr(2.555000, 2.640000, 2.555000, 2.640000, 1.010, A162_2555, B147_2640, "A162+B147(2.555/2.640@1.010)", do_mc=True)
assert all(r["kr"] < 1.0 for r in (r1, r2, r3, r4)), "VER1B FAIL!"
E.run_litmus_4()
