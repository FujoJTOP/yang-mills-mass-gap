"""
Track B147 PART 2 VERIFY 1C (p2_r1442b_ver1c_final2):
  Live Track-B Zero-Cutoff [U35-FULL-2SIDED] + Same-rc [U39-C2-KR-LIP] verification for the FINAL TWO slices:
    - [2.4075, 2.440]@1.040 (E4 2.375 + B147 2.440 Ds=644/455 5/5!)
    - [2.5550, 2.640]@1.010 (A162 2.555 + B147 2.640 2/2!)
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, r"d:\Dev\math\research\unconditional\w7")
import trackB_u35_2sided_engine as E
import trackB_u39_kr_lip_helper as H

E.run_2sided_unit_tests()
E4_2375   = [(0.05, 21.48), (0.50, 20.56), (1.00, 19.16), (1.50, 17.51), (2.00, 15.62)]
B147_2440 = [(0.05, 20.11), (0.50, 18.87), (1.00, 17.18), (1.50, 15.32), (2.00, 13.12)]
A162_2555 = [(0.05, 22.09), (1.00, 18.42), (2.00, 13.73)]
B147_2640 = [(0.05, 21.64), (1.00, 18.16)]

print("\n=== B147 PART 2 VER1C [T]: FINAL 2 SLICES SAME-rc [U39-C2-KR-LIP] + ZERO-CUTOFF 2S_Full ===", flush=True)
r1 = H.audit_capw_2s_full_kr(2.407500, 2.440000, 2.375000, 2.440000, 1.040, E4_2375,   B147_2440, "E4+B147(2.375/2.440@1.040)",   do_mc=True)
r2 = H.audit_capw_2s_full_kr(2.555000, 2.640000, 2.555000, 2.640000, 1.010, A162_2555, B147_2640, "A162+B147(2.555/2.640@1.010)", do_mc=True)
assert r1["kr"] < 1.0 and r2["kr"] < 1.0, "FINAL 2 FAIL!"
E.run_litmus_4()
