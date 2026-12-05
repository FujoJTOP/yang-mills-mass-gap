import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, time, math
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
from c2attack61_core import make_pw_j1_tiers, ExactPW4DJ1LinKap

peak_bytes = 100 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)

tp5, tp6, tp7, tp8 = make_pw_j1_tiers()
for k1, k2 in [(0.5, 1.5), (0.5, 2.5), (0.5, 3.1), (2.0, 3.1), (3.1, 3.1), (3.275, 3.275)]:
    out = []
    for nm, tp in [("J5", tp5), ("J6", tp6), ("J7", tp7), ("J8", tp8)]:
        e, q, ee = tp.eps_pw_be(0.655, k1, k2, 0.835*0.58, 0.005, 0.05, 0.05, 0.05)
        out.append(f"{nm}:e={e:.2e},q={q:.2e}")
    print(f"k=({k1:.2f},{k2:.2f}): " + " | ".join(out), flush=True)
