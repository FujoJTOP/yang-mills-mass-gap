"""
Track B147 PART 0B (p2_r1442a0b):
  Test ZERO-NEW-SEAL 1-pt [U38B-WH-LIP [T]] sub-splits under ZERO-CUTOFF 2S_Full + Warp-p12 UV:
    - [1.900, 1.950] & [1.950, 2.000] (E8 1.900@1.080)
    - [2.375, 2.4075] & [2.4075, 2.440] (E4 2.375@1.040)
    - [3.750, 3.875] & [3.875, 4.000] (E6 3.750@0.900)
"""
import os, sys, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, r"d:\Dev\math\research\unconditional\w7")
import trackB_u35_2sided_engine as E
import trackB_u39_kr_lip_helper as H

E.run_2sided_unit_tests()
print("\n=== PART 0D [T]: ZERO-NEW-SEAL 1-PT WH_LIP SUB-SPLITS (1.900..2.000, 2.375..2.440, 3.750..4.000) ===", flush=True)
E8_1900 = [(0.05, 18.65), (1.00, 16.79), (1.50, 15.56), (2.00, 14.11), (2.50, 12.25)]
E4_2375 = [(0.05, 21.48), (0.50, 20.56), (1.00, 19.16), (1.50, 17.51), (2.00, 15.62)]
E6_3750 = [(0.05, 31.10), (1.00, 26.15), (2.00, 20.59)]

H.audit_capw_2s_full_kr(1.9000, 1.9500, 1.9000, 1.9500, 1.080, E8_1900, None, "E8(1.900@1.080) h1", do_mc=True)
H.audit_capw_2s_full_kr(1.9500, 2.0000, 1.9000, 2.0000, 1.080, E8_1900, None, "E8(1.900@1.080) h2", do_mc=True)
H.audit_capw_2s_full_kr(2.3750, 2.4075, 2.3750, 2.4075, 1.040, E4_2375, None, "E4(2.375@1.040) h1", do_mc=True)
H.audit_capw_2s_full_kr(2.4075, 2.4400, 2.3750, 2.4400, 1.040, E4_2375, None, "E4(2.375@1.040) h2", do_mc=True)
H.audit_capw_2s_full_kr(3.7500, 3.8750, 3.7500, 3.8750, 0.900, E6_3750, None, "E6(3.750@0.900) h1", do_mc=True)
H.audit_capw_2s_full_kr(3.8750, 4.0000, 3.7500, 4.0000, 0.900, E6_3750, None, "E6(3.750@0.900) h2", do_mc=True)
E.run_litmus_4()
