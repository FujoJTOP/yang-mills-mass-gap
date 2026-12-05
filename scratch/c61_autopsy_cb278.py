import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, time, math, pickle
import numpy as np

sys.path.insert(0, os.path.abspath("research/c2attack"))
from c2attack60_core import kap_of_k
from c2attack61_core import build_lin_M_zone, poly_fingerprint, ExactCB4DJ1LinKap, make_cb_j1_tiers

t0 = time.time()
peak_bytes = 220 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)

ZSPECS = [(0.00, 0.30, 0.00, 0.000), (0.30, 0.65, 0.30, 0.000), (0.65, 1.00, 0.50, 0.000)]
bL, bR, g_tgt, g_fit = 0.6000, 0.6200, 5.0/6.0 + 0.0004, 0.8355
km = 5.0 * bR; kap_max = kap_of_k(km, km); tau_hi = 0.58

raw_polys = []; all_ps = []
for zi, (fL, fR, c0v, ex_sh) in enumerate(ZSPECS):
    psL, psR, d_ps = build_lin_M_zone(bR, km, fL, fR, g_fit, deg=5, tau_hi=tau_hi, reg_M=0.001, extra_shift=ex_sh)
    raw_polys.append((fL*kap_max, fR*kap_max, c0v, psL, psR, d_ps)); all_ps.extend([psL, psR])
fp = poly_fingerprint(all_ps)
zones = []; zcerts = {}
for zi, (kL, kR, c0v, psL, psR, d_ps) in enumerate(raw_polys):
    with open(f"research/c2attack/.cache_c61_{fp}_z{zi}.pkl", "rb") as f:
        obj = pickle.load(f)
    zones.append((kL, kR, c0v, psL, d_ps, obj["bnds"])); zcerts[zi] = obj["z_cert"]
cb_tiers = make_cb_j1_tiers([(0.0, 0.3), (0.3, 0.3), (0.3, 0.5)])

def run_trace(i, j, pa, pb, b0_, b1_):
    eng = ExactCB4DJ1LinKap(km, zones[i], zones[j], bR, cb_tiers, cert_C=zcerts[i], cert_B=zcerts[j])
    eng.t3f.evals = eng.t3.evals = eng.t4.evals = 0; leaves = 0; max_d = 0; d_hist = {}; deep_f = []
    same_z = (i == j)
    wu_fac = 1.2 + eng.bndB[4]; wv_fac = 1.2 + eng.bndC[4]
    wp_fac = bR + max(eng.bndB[2], eng.bndC[2]) + 0.5*math.sqrt(max(eng.bndB[3], eng.bndC[3]))
    ts = time.time()
    def rec(b0, b1, u0, u1, v0, v1, p0_, p1_, depth=0):
        nonlocal leaves, max_d
        if time.time() - ts > 8.0: raise TimeoutError
        if depth > max_d: max_d = depth
        if same_z and u0 > v1: return True
        use_3f = (p1_ < 2.70 and eng.eq_3f <= 0.008)
        if use_3f:
            if eng.check_box_tier(eng.t3f, eng.eq_3f, b0, b1, u0, u1, v0, v1, p0_, p1_, lambda: None):
                leaves += 1; d_hist[depth] = d_hist.get(depth, 0) + 1; return True
        else:
            if eng.check_box_tier(eng.t3, eng.eq_3, b0, b1, u0, u1, v0, v1, p0_, p1_, lambda: None):
                leaves += 1; d_hist[depth] = d_hist.get(depth, 0) + 1; return True
        if depth >= 9 and len(deep_f) < 3:
            deep_f.append((depth, round(b0,4), round(b1,4), round(u0,3), round(u1,3), round(v0,3), round(v1,3), round(p0_,3), round(p1_,3)))
        if depth >= 22: return False
        wb = 5.0*(b1-b0); wu = wu_fac*(u1-u0); wv = wv_fac*(v1-v0); wp = wp_fac*(p1_-p0_)
        mx = max(wb, wu, wv, wp)
        if mx == wb: m=0.5*(b0+b1); return rec(b0,m,u0,u1,v0,v1,p0_,p1_,depth+1) and rec(m,b1,u0,u1,v0,v1,p0_,p1_,depth+1)
        elif mx == wu: m=0.5*(u0+u1); return rec(b0,b1,u0,m,v0,v1,p0_,p1_,depth+1) and rec(b0,b1,m,u1,v0,v1,p0_,p1_,depth+1)
        elif mx == wv: m=0.5*(v0+v1); return rec(b0,b1,u0,u1,v0,m,p0_,p1_,depth+1) and rec(b0,b1,u0,u1,m,v1,p0_,p1_,depth+1)
        else: m=0.5*(p0_+p1_); return rec(b0,b1,u0,u1,v0,v1,p0_,m,depth+1) and rec(b0,b1,u0,u1,v0,v1,m,p1_,depth+1)
    st = "PASS"
    try:
        if not rec(b0_, b1_, zones[i][0], zones[i][1], zones[j][0], zones[j][1], pa, pb, 0): st = "FAIL"
    except TimeoutError: st = "TIME@8s"
    dt = time.time() - ts; evs = eng.t3f.evals + eng.t3.evals + eng.t4.evals
    print(f"CB ({i},{j}) [{pa:.2f},{pb:.2f}] b=[{b0_:.2f},{b1_:.2f}]: {st} ({dt:.2f}s) | leaves={leaves} max_d={max_d} ({1000*dt/max(1,evs):.1f}ms/ev) | (3f:{eng.t3f.evals}, 3:{eng.t3.evals}) | hist={sorted(d_hist.items())}", flush=True)
    for f in deep_f:
        print(f"  deep_f: {f}", flush=True)

for (i, j), pa, pb, b0_, b1_ in [
    ((0, 1), 2.78, 2.90, 0.60, 0.61),
    ((0, 1), 2.78, 2.84, 0.60, 0.62),
    ((1, 2), 1.70, 2.00, 0.60, 0.61),
    ((1, 1), 2.25, 2.45, 0.60, 0.61),
]:
    run_trace(i, j, pa, pb, b0_, b1_)
