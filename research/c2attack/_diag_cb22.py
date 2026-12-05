import os, sys, math, time
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from c2attack61_verify import SLABS, _load_slab_polys
from c2attack61_core import CB4DJ1Tier, cd_val_d1_d2, poly_bound_cache

peak_bytes = 50_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2f GB" % (peak_bytes / 1e9))

t0 = time.time()
b0, b1, g_tgt, g_fit, zones, _ = SLABS["cyl8_1"]
polys, _ = _load_slab_polys("cyl8_1", b1, g_fit, zones)
kL, kR, c0, sh = zones[2]
tr = CB4DJ1Tier(g_tgt, c0, c0, 2, 2, J=5, No=8, Nin=14)
print(f"CB(2,2) b=[{b0},{b1}] g_tgt={g_tgt} g_fit={g_fit}")
for bv in (0.6505, 0.6530, 0.6550):
    cb_c = [cd_val_d1_d2(d, bv)[0] for d in range(tr.J + 1)]
    for ph in (2.85, 3.00, math.pi):
        min_m = 999.0
        worst = None
        for u1 in (0.65, 0.72, 0.80, 0.90, 1.00):
            for u2 in (0.65, 0.72, 0.80, 0.90, 1.00):
                if u2 < u1:
                    continue
                k1, k2 = u1 * 5.0 * bv, u2 * 5.0 * bv
                # evaluate center-point margin via tr.eval_point or check via CB4DCertifier
                s0, s1 = tr.eval_point_smax(bv, k1, k2, ph, polys[2], polys[2], kL, kR, kL, kR, cb_c)
                m = 1.0 - max(s0, s1)
                if m < min_m:
                    min_m = m
                    worst = (u1, u2, s0, s1)
        print(f"  b={bv:.4f} phi={ph:.4f} | min_margin={min_m:+.6f} @ u=({worst[0]:.2f},{worst[1]:.2f}) s0={worst[2]:.5f} s1={worst[3]:.5f}")
print(f"elapsed={time.time()-t0:.2f}s")
