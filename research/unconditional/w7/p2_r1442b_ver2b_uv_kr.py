"""
Track B147 PART 2 VERIFY 2B (p2_r1442b_ver2b):
  Live Track-B Zero-Cutoff [U35-FULL-2SIDED] + Same-rc [U39-C2-KR-LIP] + Warp-p12 UV verification for FINAL 3 UV slices:
    - [3.170, 3.330]@0.950 (A162 3.170 + B147 3.330)
    - [3.330, 3.500]@0.935 (A162 3.330 + B147 3.500)
    - [3.500, 3.750]@0.920 (E9 3.500 + B147 3.750)
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, r"d:\Dev\math\research\unconditional\w7")
import trackB_u35_2sided_engine as E
import trackB_u39_kr_lip_helper as H

E.run_2sided_unit_tests()
A162_3170 = [(0.05, 25.47), (1.00, 20.97)]
B147_3330 = [(0.05, 25.22), (1.00, 20.90)]
A162_3330 = [(0.05, 26.90), (1.00, 22.10)]
B147_3500 = [(0.05, 26.14), (1.00, 21.52)]
E9_3500   = [(0.05, 28.83), (1.00, 24.56), (2.00, 19.73)]
B147_3750 = [(0.05, 27.66), (1.00, 22.87)]

print("\n=== B147 PART 2 VER2B [T]: FINAL UV [3.170, 3.750] SAME-rc [U39-C2-KR-LIP] + ZERO-CUTOFF 2S_Full + Warp-p12 ===", flush=True)
r1 = H.audit_capw_2s_full_kr(3.170, 3.330, 3.170, 3.330, 0.950, A162_3170, B147_3330, "A162+B147(3.170/3.330@0.950)", do_mc=True)
r2 = H.audit_capw_2s_full_kr(3.330, 3.500, 3.330, 3.500, 0.935, A162_3330, B147_3500, "A162+B147(3.330/3.500@0.935)", do_mc=True)
r3 = H.audit_capw_2s_full_kr(3.500, 3.750, 3.500, 3.750, 0.920, E9_3500,   B147_3750, "E9+B147(3.500/3.750@0.920)",   do_mc=True)
assert all(r["kr"] < 1.0 for r in (r1, r2, r3)), "VER2B FAIL!"
E.run_litmus_4()
