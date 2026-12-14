"""
Track B147 PART 3B (p2_r1442e):
  Live verification of ALL 4 wide UV slices [4.000, 5.400]_Vol1 under ZERO-CUTOFF 2S_Full
  + Warp-p12 (ZERO aliasing) + explicit continuous-(t, r) Lipschitz-guarded [U38B-WH-LIP]!
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, r"d:\Dev\math\research\unconditional\w7")
import trackB_u35_2sided_engine as E
import trackB_u39_kr_lip_helper as H

E.run_2sided_unit_tests()
E6_4000 = [(0.05, 33.72), (1.00, 29.04), (2.00, 22.83)]
E6_4250 = [(0.05, 37.15), (1.00, 33.27), (2.00, 26.94)]
E9_4500 = [(0.05, 40.38), (1.00, 36.33), (2.00, 31.33)]
E6_4950 = [(0.05, 46.22), (1.00, 42.22), (2.00, 37.31)]

print("\n=== B147 UV [4.000, 5.400] LIVE [U38B-WH-LIP] + ZERO-CUTOFF 2S_Full + Warp-p12 AUDIT ===", flush=True)
r1 = H.audit_capw_2s_full_kr(4.000, 4.250, 4.000, 4.250, 0.880, E6_4000, None, "E6(4.000@0.880) Warp12", do_mc=True)
r2 = H.audit_capw_2s_full_kr(4.250, 4.500, 4.250, 4.500, 0.860, E6_4250, None, "E6(4.250@0.860) Warp12", do_mc=True)
r3 = H.audit_capw_2s_full_kr(4.500, 4.950, 4.500, 4.950, 0.840, E9_4500, None, "E9(4.500@0.840) Warp12", do_mc=True)
r4 = H.audit_capw_2s_full_kr(4.950, 5.400, 4.950, 5.400, 0.810, E6_4950, None, "E6(4.950@0.810) Warp12", do_mc=True)
assert all(r["wh"] < 1.0 for r in (r1, r2, r3, r4)), "UV WH_LIP FAIL!"
E.run_litmus_4()
