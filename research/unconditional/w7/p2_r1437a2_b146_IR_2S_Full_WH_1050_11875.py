import os, sys, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, r"d:\Dev\math\research\unconditional\w7")
import trackB_u35_2sided_engine as E
E.run_2sided_unit_tests()

print("\n=== B146-A2 [T]: IR [1.0500, 1.1875]_Vol1 STRICT rc===rcA + ZERO-CUTOFF [IR-7L-2S-FULL] + [U38B-WH] ===", flush=True)
SLICES = [
    (1.0500000, 1.0625000, 1.0500000, 1.280, 3.75, "A161(1.050@1.280)"),
    (1.0625000, 1.0780000, 1.0500000, 1.280, 3.75, "A161(1.050@1.280)"),
    (1.0780000, 1.0900000, 1.0780000, 1.280, 3.60, "A163(1.078@1.280)"),
    (1.0900000, 1.1015625, 1.0900000, 1.280, 3.35, "A161(1.090@1.280)"),
    (1.1015625, 1.1250000, 1.1015625, 1.300, 3.90, "A161(1.10156@1.300)"),
    (1.1250000, 1.1406250, 1.1250000, 1.280, 3.65, "A161(1.125@1.280)"),
    (1.1406250, 1.1562500, 1.1400000, 1.270, 3.70, "A163(1.140@1.270)"),
    (1.1562500, 1.1630000, 1.1562500, 1.270, 3.75, "A164(1.15625@1.270)"),
    (1.1630000, 1.1718750, 1.1630000, 1.270, 3.70, "A163(1.163@1.270)"),
    (1.1718750, 1.1796875, 1.1718750, 1.270, 3.75, "A164(1.17188@1.270)"),
    (1.1796875, 1.1875000, 1.1796875, 1.270, 3.75, "A164(1.17969@1.270)"),
]
w_raw = w_ws = w_wh = 0.0
for idx, (bL, bR, b0, rcA, m0, lbl) in enumerate(SLICES):
    r = E.audit_ir_2s_full(bL, bR, b0, rcA, m0, lbl, do_mc=(idx % 2 == 0 or idx >= len(SLICES)-2))
    if r["raw"] < 1.0: w_raw += (bR - bL)
    if r["ws"]  < 1.0: w_ws  += (bR - bL)
    if r["wh"]  < 1.0: w_wh  += (bR - bL)
print("  ==> A2 [1.0500, 1.1875] (0.13750 u): raw=%.6f | WS=%.6f | WH=%.6f" % (w_raw, w_ws, w_wh), flush=True)
E.run_litmus_4()
