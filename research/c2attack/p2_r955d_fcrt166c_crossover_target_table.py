import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import fcrt_core as fc

t0 = time.time()
peak_bytes = 60_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

print("========================================================================================================================", flush=True)
print("FCRT-166c [T] CROSSOVER TARGET TABLE (d_2 = 0.45..0.75 FOR FINITE-CUBE V_0=[0,3]^3 DOBRUSHIN-SHLOSMAN!!)", flush=True)
print("========================================================================================================================", flush=True)
for d2_v in [0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75]:
    res = []
    for tgt in [0.0448, 0.0123]:
        lo, hi = 1.5, 30.0
        for _ in range(11):
            mid = 0.5 * (lo + hi)
            if fc.p1o_fcrt166c(mid, d2_v) < tgt: hi = mid
            else: lo = mid
        res.append(hi)
    p54 = fc.p1o_fcrt166c(5.40, d2_v)
    tag = ">>> SUB-5.40 CROSSOVER D=4 & D=12!! <<<" if res[1] < 5.40 else (">>> SUB-5.40 CROSSOVER D=4!! <<<" if res[0] < 5.40 else "")
    print("  d2=%.2f | b*(D=4)=%6.2f | b*(D=12)=%6.2f | p_166c(5.40)=%.5f  %s" % (d2_v, res[0], res[1], p54, tag), flush=True)
print("DONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
