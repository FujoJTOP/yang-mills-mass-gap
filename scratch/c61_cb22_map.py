import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, math, time
import numpy as np
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
from c2attack60_core import kap_of_k
from c2attack61_core import (
    build_lin_M_zone, compute_M4_lin_rel_bounds_certified, make_cb_j1_tiers,
    certify_cb4dj1_zone_side, ExactCB4DJ1LinKap,
)
from c2attack61_verify import SLABS

peak_bytes = 200 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)

bL, bR, g_tgt, g_fit, zspecs, _ = SLABS["o4_1"]
km = 5.0 * bR; kmax = kap_of_k(km, km)
fL, fR, c0v, sh = zspecs[2]
psL, psR, dps = build_lin_M_zone(bR, km, fL, fR, g_fit, 5, 0.58, 0.001, sh)
kL, kR = fL*kmax, fR*kmax
bnds = compute_M4_lin_rel_bounds_certified(psL, dps, kR - kL)
z2 = (kL, kR, c0v, psL, dps, bnds)
c2 = certify_cb4dj1_zone_side(bR, km, kL, kR, psL, dps, c0v, bnds[0])
ts = make_cb_j1_tiers([(c0v, c0v)])
eng = ExactCB4DJ1LinKap(km, z2, z2, bR, ts, c2, c2)

# Test grid of (u, v) across z2 at phi=[2.90, 2.94] and [3.10, pi]:
ks = np.linspace(kL + 0.035, kR - 0.035, 5)
for pL, pR in [(2.90, 2.94), (3.10, math.pi)]:
    print(f"=== CB (2,2) phi=[{pL:.2f},{pR:.2f}] b=[0.60,0.62] du=0.035 (grid 5x5) ===", flush=True)
    for i, u in enumerate(ks):
        row = []
        for j, v in enumerate(ks):
            if j < i: row.append("  .  "); continue
            ok = eng.check_box_tier(eng.t3, eng.eq_3, 0.60, 0.62, u-0.035, u+0.035, v-0.035, v+0.035, pL, pR, lambda: None)
            if not ok:
                ok_s = eng.check_box_tier(eng.t3, eng.eq_3, 0.60, 0.62, u-0.0175, u+0.0175, v-0.0175, v+0.0175, 0.5*(pL+pR)-0.01, 0.5*(pL+pR)+0.01, lambda: None)
                row.append("s:OK " if ok_s else "s:NO!")
            else:
                row.append(" OK  ")
        print(f"  u={u:.3f}: " + " ".join(row), flush=True)
