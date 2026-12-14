"""
Track B147 PART 1A VERIFY (p2_r1442a1_verify):
  Formally lock ALL FOUR legal slices covering [1.218750, 1.265000]_Vol1 @ rc = 1.250:
    - [1.218750, 1.2265625], [1.2265625, 1.234375], [1.234375, 1.250000] @ 1.250: 2-pt same-rc [U39-C2-KR-LIP] (E8 + B147 1.2500)!
    - [1.250000, 1.265000] @ 1.250: 1-pt [U38B-WH-LIP] (B147 1.2500@1.250)!
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, r"d:\Dev\math\research\unconditional\w7")
import trackB_u35_2sided_engine as E
import trackB_u39_kr_lip_helper as H

E.run_2sided_unit_tests()
E8_121875 = [(0.05, 11.87), (1.00, 10.92), (1.50, 10.07), (2.00, 9.11), (2.50, 7.77)]
B147_1250 = [(0.05, 12.59), (1.00, 11.68), (1.50, 10.95), (2.00, 10.07), (2.50, 8.95)]

print("\n=== B147 PART 1A LOCK [T]: [1.21875, 1.2650]_Vol1 ZERO-CUTOFF 2S_Full + [U38B-WH-LIP] / [U39-C2-KR-LIP] ===", flush=True)
r1a = H.audit_capw_2s_full_kr(1.218750,  1.2265625, 1.218750, 1.250000, 1.250, E8_121875, B147_1250, "E8+B147(1.2188/1.25@1.25) s1", do_mc=True)
r1b = H.audit_capw_2s_full_kr(1.2265625, 1.234375,  1.218750, 1.250000, 1.250, E8_121875, B147_1250, "E8+B147(1.2188/1.25@1.25) s2", do_mc=True)
r1c = H.audit_capw_2s_full_kr(1.234375,  1.250000,  1.218750, 1.250000, 1.250, E8_121875, B147_1250, "E8+B147(1.2188/1.25@1.25) s3", do_mc=True)
r2  = H.audit_capw_2s_full_kr(1.250000,  1.265000,  1.250000, 1.265000, 1.250, B147_1250, None,      "B147(1.2500@1.250) 1-pt",     do_mc=True)
assert r1a["kr"] < 1.0 and r1b["kr"] < 1.0 and r1c["kr"] < 1.0 and r2["wh"] < 1.0, "Expected closure!"
E.run_litmus_4()
