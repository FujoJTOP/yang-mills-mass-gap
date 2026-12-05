import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, time, cProfile, pstats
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

bL, bR, gt, gf, zs, _ = SLABS["o4_1"]
km = 5.0 * bR; kmax = kap_of_k(km, km)
psL, psR, dps = build_lin_M_zone(bR, km, 0.0, 0.3, gf, 5, 0.58, 0.001, 0.0)
bnds = compute_M4_lin_rel_bounds_certified(psL, dps, 0.3 * kmax)
z0 = (0.0, 0.3 * kmax, 0.0, psL, dps, bnds)
c0 = certify_cb4dj1_zone_side(bR, km, 0.0, 0.3 * kmax, psL, dps, 0.0, bnds[0])
ts = make_cb_j1_tiers([(0.0, 0.0)])
eng = ExactCB4DJ1LinKap(km, z0, z0, bR, ts, c0, c0)

# Warmup + test pass/fail at several box sizes:
for dk in (0.16, 0.08, 0.04, 0.02):
    t1 = time.time()
    ok = eng.check_box_tier(eng.t3f, eng.eq_3f, 0.61, 0.62, 0.0, dk, 0.0, dk, 0.0, 0.25, lambda: None)
    print(f"dk={dk:.2f} dphi=0.25: ok={ok} dt={1e3*(time.time()-t1):.2f}ms", flush=True)

pr = cProfile.Profile(); pr.enable()
for _ in range(15):
    eng.check_box_tier(eng.t3f, eng.eq_3f, 0.61, 0.62, 0.0, 0.08, 0.0, 0.08, 0.0, 0.25, lambda: None)
pr.disable()
pstats.Stats(pr).sort_stats("tottime").print_stats(18)
