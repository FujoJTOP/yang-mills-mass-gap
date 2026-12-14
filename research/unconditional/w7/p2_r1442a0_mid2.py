"""
Track B147 PART 0A-2 (p2_r1442a0_mid2):
  Free 1-pt WH_lip sub-splits on [1.203125, 1.218750] (E11 1.203125@1.260)
  and [1.406250, 1.437500] (E10 1.375@1.180) under ZERO-CUTOFF 2S_Full + Lipschitz guard!
"""
import os, sys, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, r"d:\Dev\math\research\unconditional\w7")
import trackB_u35_2sided_engine as E
import trackB_u39_kr_lip_helper as H

E.run_2sided_unit_tests()
print("\n=== PART 0C-2 [T]: FREE 1-PT WH_LIP SUB-SPLITS (1.203125..1.21875 & 1.40625..1.4375) ===", flush=True)
E11_1203 = [(0.05, 11.95), (1.00, 11.09), (1.50, 10.38), (2.00, 9.52), (2.50, 8.37)]
E10_1375 = [(0.05, 14.12), (1.00, 12.94), (1.50, 12.18), (2.00, 11.21), (2.50, 9.95)]

H.audit_capw_2s_full_kr(1.203125, 1.2109375, 1.203125, 1.2109375, 1.260, E11_1203, None, "E11(1.203@1.260) h1", do_mc=True)
H.audit_capw_2s_full_kr(1.2109375, 1.218750, 1.203125, 1.218750,  1.260, E11_1203, None, "E11(1.203@1.260) h2", do_mc=True)
H.audit_capw_2s_full_kr(1.406250, 1.421875, 1.375000, 1.421875, 1.180, E10_1375, None, "E10(1.375@1.180) h1", do_mc=True)
H.audit_capw_2s_full_kr(1.421875, 1.437500, 1.375000, 1.437500, 1.180, E10_1375, None, "E10(1.375@1.180) h2", do_mc=True)
E.run_litmus_4()
