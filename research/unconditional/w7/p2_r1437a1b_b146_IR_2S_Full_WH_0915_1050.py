import os, sys, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, r"d:\Dev\math\research\unconditional\w7")
import trackB_u35_2sided_engine as E
E.run_2sided_unit_tests()

print("\n=== B146-A1B [T]: IR [0.7420, 1.0500]_Vol1 STRICT rc===rcA + ZERO-CUTOFF [IR-7L-2S-FULL] + [U38B-WH] ===", flush=True)
SLICES = [
    (0.915000, 0.925000, 0.915000, 1.360, 3.65, "A161(0.915@1.360)"),
    (0.925000, 0.950000, 0.915000, 1.360, 3.65, "A161(0.915@1.360)"),
    (0.950000, 0.968750, 0.915000, 1.360, 3.65, "A161(0.915@1.360)"),
    (0.968750, 1.000000, 0.968750, 1.320, 3.75, "A161(0.96875@1.320)"),
    (1.000000, 1.015625, 0.968750, 1.320, 3.75, "A161(0.96875@1.320)"),
    (1.015625, 1.031250, 1.015625, 1.300, 3.80, "A160(1.015625@1.300)"),
    (1.031250, 1.050000, 1.015625, 1.300, 3.80, "A160(1.015625@1.300)"),
]
w_raw = w_ws = w_wh = 0.0
for idx, (bL, bR, b0, rcA, m0, lbl) in enumerate(SLICES):
    r = E.audit_ir_2s_full(bL, bR, b0, rcA, m0, lbl, do_mc=(idx % 2 == 0 or idx == len(SLICES)-1))
    if r["raw"] < 1.0: w_raw += (bR - bL)
    if r["ws"]  < 1.0: w_ws  += (bR - bL)
    if r["wh"]  < 1.0: w_wh  += (bR - bL)
print("  ==> A1 [0.7420, 1.0500] (0.13500 u): raw=%.6f | WS=%.6f | WH=%.6f" % (w_raw, w_ws, w_wh), flush=True)
E.run_litmus_4()
