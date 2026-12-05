import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, math, time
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
psL, psR, dps = build_lin_M_zone(bR, km, fL, fR, g_fit, deg=5, tau_hi=0.58, reg_M=0.001, extra_shift=sh)
kL, kR = fL*kmax, fR*kmax
bnds = compute_M4_lin_rel_bounds_certified(psL, dps, kR - kL)
z2 = (kL, kR, c0v, psL, dps, bnds)
c2 = certify_cb4dj1_zone_side(bR, km, kL, kR, psL, dps, c0v, bnds[0])
ts = make_cb_j1_tiers([(c0v, c0v)])
eng = ExactCB4DJ1LinKap(km, z2, z2, bR, ts, c2, c2)

wu_fac = 1.2 + eng.bndB[4]; wv_fac = 1.2 + eng.bndC[4]
wp_fac = bR + max(eng.bndB[2], eng.bndC[2]) + 0.5*math.sqrt(max(eng.bndB[3], eng.bndC[3]))
t1 = time.time(); leaves = [0]; max_d = [0]; deep = []
def rec(b0, b1, u0, u1, v0, v1, p0_, p1_, depth=0):
    if time.time() - t1 > 55.0: raise TimeoutError()
    if u0 > v1: return True
    if eng.check_box_tier(eng.t3, eng.eq_3, b0, b1, u0, u1, v0, v1, p0_, p1_, lambda: None):
        leaves[0] += 1; max_d[0] = max(max_d[0], depth); return True
    if p1_ >= 2.85 and (p1_-p0_) < 0.03 and (u1-u0) < 0.05 and (v1-v0) < 0.05:
        if eng.check_box_tier(eng.t4, eng.eq_4, b0, b1, u0, u1, v0, v1, p0_, p1_, lambda: None):
            leaves[0] += 1; max_d[0] = max(max_d[0], depth); return True
    if depth >= 10 and len(deep) < 15:
        deep.append((depth, round(b0,4), round(b1,4), round(u0,4), round(u1,4), round(v0,4), round(v1,4), round(p0_,4), round(p1_,4)))
    if depth >= 22: return False
    wb = 5.0*(b1-b0); wu = wu_fac*(u1-u0); wv = wv_fac*(v1-v0); wp = wp_fac*(p1_-p0_); mx = max(wb, wu, wv, wp)
    if mx == wb: m=0.5*(b0+b1); return rec(b0,m,u0,u1,v0,v1,p0_,p1_,depth+1) and rec(m,b1,u0,u1,v0,v1,p0_,p1_,depth+1)
    elif mx == wu: m=0.5*(u0+u1); return rec(b0,b1,u0,m,v0,v1,p0_,p1_,depth+1) and rec(b0,b1,m,u1,v0,v1,p0_,p1_,depth+1)
    elif mx == wv: m=0.5*(v0+v1); return rec(b0,b1,u0,u1,v0,m,p0_,p1_,depth+1) and rec(b0,b1,u0,u1,m,v1,p0_,p1_,depth+1)
    else: m=0.5*(p0_+p1_); return rec(b0,b1,u0,u1,v0,v1,p0_,m,depth+1) and rec(b0,b1,u0,u1,v0,v1,m,p1_,depth+1)
try:
    ok = rec(0.60, 0.62, kL, kR, kL, kR, 2.85, 3.00, 0)
    print(f"CB (2,2) [2.85, 3.00] PASS={ok} in {time.time()-t1:.2f}s | leaves={leaves[0]} max_d={max_d[0]} evals=({eng.t3.evals},{eng.t4.evals})", flush=True)
except TimeoutError:
    print(f"CB (2,2) [2.85, 3.00] TIMEOUT@20s | leaves={leaves[0]} max_d={max_d[0]} evals=({eng.t3.evals},{eng.t4.evals})", flush=True)
    for d in deep: print("  deep:", d, flush=True)
