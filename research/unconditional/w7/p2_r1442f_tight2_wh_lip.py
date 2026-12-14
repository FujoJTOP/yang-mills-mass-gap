"""
Track B147 PART 3C (p2_r1442f):
  Live verification of the 2 tightest legacy B146 1-pt WH slices ([1.660, 1.750] & [2.440, 2.500])
  directly under ZERO-CUTOFF 2S_Full + continuous-(t, r) Lipschitz-guarded [U38B-WH-LIP]!
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, r"d:\Dev\math\research\unconditional\w7")
import trackB_u35_2sided_engine as E
import trackB_u39_kr_lip_helper as H

E.run_2sided_unit_tests()
E8_1660 = [(0.05, 16.61), (1.00, 15.09), (1.50, 14.07), (2.00, 12.83), (2.50, 11.25)]
E7_2440 = [(0.05, 22.30), (1.00, 19.88), (1.50, 18.18), (2.00, 15.99)]

print("\n=== B147 TIGHT-2 LEGACY 1-PT SLICES LIVE [U38B-WH-LIP] + ZERO-CUTOFF 2S_Full AUDIT ===", flush=True)
r1 = H.audit_capw_2s_full_kr(1.660, 1.750, 1.660, 1.750, 1.120, E8_1660, None, "E8(1.660@1.120) WH_lip", do_mc=True)
r2 = H.audit_capw_2s_full_kr(2.440, 2.500, 2.440, 2.500, 1.015, E7_2440, None, "E7(2.440@1.015) WH_lip", do_mc=True)
assert r1["wh"] < 1.0 and r2["wh"] < 1.0, "TIGHT-2 WH_LIP FAIL!"
E.run_litmus_4()
