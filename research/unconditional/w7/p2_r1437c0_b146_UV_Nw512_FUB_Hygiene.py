import os, sys, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, r"d:\Dev\math\research\unconditional\w7")
import trackB_u35_2sided_engine as E
E.run_2sided_unit_tests()
print("\n=== B146-C0 [T]: UV Nw=512/Nv=255 + EXACT Warp-p12 F_UB HYGIENE AUDIT (3.50..5.40_Vol1) ===", flush=True)
vals = []
for bv in (3.500, 3.750, 4.000, 4.250, 4.500, 4.950, 5.400):
    E.guard("uv512_%.2f" % bv)
    fw = E.compute_FUB_warp(bv)
    fb, src_b = E.live_fub_bcc_uv_512(bv, fw)
    print("  [UV-HYGIENE] b=%.4f_V1 (%.4f_f): Warp-p12=%.5f | min(BCC512,Warp)=%.5f [%s]" % (bv, 0.5*bv, fw, fb, src_b), flush=True)
    vals.append(fb)
assert all(vals[i] < vals[i+1] for i in range(len(vals)-1)), "Non-monotonic UV F_UB: %s" % vals
print("  [UV-512+WARP MONOTONICITY PASS [T]] ALL 7/7 UV KNOTS STRICTLY INCREASING & ZERO ALIASING!", flush=True)
E.run_litmus_4()
