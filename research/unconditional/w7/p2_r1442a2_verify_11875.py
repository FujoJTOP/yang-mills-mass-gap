"""
Track B147 PART 1B VERIFY (p2_r1442a2_verify):
  Formally lock [1.187500, 1.203125]_Vol1 @ rc = 1.260 under ZERO-CUTOFF 2S_Full
  + BOTH 1-pt [U38B-WH-LIP] AND exact same-rc=1.260 2-pt [U39-C2-KR-LIP] (B147 1.1875 + E11 1.203125)!
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, r"d:\Dev\math\research\unconditional\w7")
import trackB_u35_2sided_engine as E
import trackB_u39_kr_lip_helper as H

E.run_2sided_unit_tests()
B147_11875 = [(0.05, 11.67), (1.00, 10.84), (1.50, 10.18), (2.00, 9.31), (2.50, 8.17)]
E11_120312 = [(0.05, 11.95), (1.00, 11.09), (1.50, 10.38), (2.00, 9.52), (2.50, 8.37)]

print("\n=== B147 PART 1B LOCK [T]: [1.1875, 1.203125]_Vol1 ZERO-CUTOFF 2S_Full + [U38B-WH-LIP] / [U39-C2-KR-LIP] ===", flush=True)
r = H.audit_capw_2s_full_kr(1.187500, 1.203125, 1.187500, 1.203125, 1.260, B147_11875, E11_120312, "B147+E11(1.1875/1.203@1.260)", do_mc=True)
assert r["kr"] < 1.0, "Expected 2-pt KR closure!"
E.run_litmus_4()
