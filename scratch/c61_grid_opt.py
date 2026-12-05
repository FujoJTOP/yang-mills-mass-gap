import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, time, math
import numpy as np
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
from c2attack60_core import kap_of_k
from c2attack61_core import (
    build_lin_M_zone, compute_M4_lin_rel_bounds_certified,
    certify_cb4dj1_zone_side, eval_cb4dj1_quad_from_certs,
)
from c2attack61_verify import SLABS

peak_bytes = 200 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)

for slab_nm in ("o4_1", "o4_3", "cyl8_1"):
    bL, bR, gt, gf, zspecs, _ = SLABS[slab_nm]
    km = 5.0 * bR; kmax = kap_of_k(km, km)
    zs = []
    for fL, fR, c0v, sh in zspecs:
        psL, psR, dps = build_lin_M_zone(bR, km, fL, fR, gf, 5, 0.58, 0.001, sh)
        bnds = compute_M4_lin_rel_bounds_certified(psL, dps, (fR-fL)*kmax)
        zs.append((fL*kmax, fR*kmax, c0v, psL, dps, bnds))
    certs = [certify_cb4dj1_zone_side(bR, km, z[0], z[1], z[3], z[4], z[2], z[5][0]) for z in zs]
    tspecs = [
        (3, 14, 12, 18, 16),
        (3, 14, 12, 20, 18),
        (3, 14, 12, 22, 20),
        (3, 16, 14, 22, 20),
        (3, 16, 14, 24, 22),
        (4, 18, 16, 26, 24),
    ]
    print(f"=== {slab_nm} (bR={bR}) ===", flush=True)
    for i, j in [(0,0), (1,1), (2,2), (0,2)]:
        eqs, sm, rc = eval_cb4dj1_quad_from_certs(tspecs, certs[i], certs[j], zs[j][0], zs[j][1], zs[i][0], zs[i][1])
        print(f"  ({i},{j}): 18x16={eqs[0]:.2e}  20x18={eqs[1]:.2e}  22x20(3f)={eqs[2]:.2e}  22x20(3)={eqs[3]:.2e}  24x22(3)={eqs[4]:.2e}  26x24(4)={eqs[5]:.2e}", flush=True)
