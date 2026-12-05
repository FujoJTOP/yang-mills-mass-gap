import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, time, math
import numpy as np
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
from c2attack60_core import kap_of_k, g1_s
from c2attack61_core import (
    make_pw_j1_tiers, make_cb_j1_tiers, ExactCB4DJ1LinKap,
    build_lin_M_zone, compute_M4_lin_rel_bounds_certified, PrecomputedArcBounds,
    certify_cb4dj1_zone_side,
)
from c2attack61_verify import SLABS

t0 = time.time()
peak_bytes = 200 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)
def guard():
    if time.time() - t0 > 120.0: raise SystemExit(3)

bL, bR, g_tgt, g_fit, zspecs, label = SLABS["o4_1"]
km = 5.0 * bR; kmax = kap_of_k(km, km); tau_hi = 0.58
zones = []
for fL, fR, c0v, ex_sh in zspecs:
    psL, psR, d_ps = build_lin_M_zone(bR, km, fL, fR, g_fit, 5, tau_hi, 0.001, ex_sh)
    kL, kR = fL * kmax, fR * kmax
    bnds = compute_M4_lin_rel_bounds_certified(psL, d_ps, kR - kL)
    zones.append((kL, kR, c0v, psL, psR, d_ps, bnds))
print(f"Zones built in {time.time()-t0:.2f}s", flush=True)

# 1. Check PW4D on the depth-14 box (0.581, 0.775, 0.969, 1.066, 0.0, 0.098):
tp5 = make_pw_j1_tiers()[0]
kL, kR, _, psL, psR, d_ps, bnds0 = zones[0]
atbl = PrecomputedArcBounds(psL, psR, d_ps)
for sc in (1.0, 0.5, 0.25, 0.01):
    a1, c1 = 0.678 - 0.097*sc, 0.678 + 0.097*sc
    a2, c2 = 1.0175 - 0.0485*sc, 1.0175 + 0.0485*sc
    t_lo, t_hi = 0.049 - 0.049*sc, 0.049 + 0.049*sc
    e5, q5, ee5 = tp5.eps_pw_be(0.62, c1, c2, g_tgt*tau_hi, 0.005*sc, 0.5*(c1-a1), 0.5*(c2-a2), 0.5*(t_hi-t_lo))
    ok = tp5.check_4d_j1(0.615-0.005*sc, 0.615+0.005*sc, a1, c1, a2, c2, t_lo, t_hi, g_tgt, tau_hi, psL, d_ps, kL, kR, e5, q5, ee5, arc_tbl=atbl, bnds_M=bnds0)
    print(f"PW z0 box sc={sc:.2f} (kap={kap_of_k(0.678,1.0175):.3f} vs kR={kR:.3f}): ok={ok} e5={e5:.2e} q5={q5:.2e}", flush=True)

# 2. Pure rec_cb timing (AFTER startup!) with float64 + pointwise G_eta!
c0_pairs = sorted({(zspecs[i][2], zspecs[j][2]) for i in range(len(zspecs)) for j in range(i, len(zspecs))})
cb_tiers = make_cb_j1_tiers(c0_pairs)
z_certs = [certify_cb4dj1_zone_side(bR, km, z[0], z[1], z[3], z[5], z[2], z[6][0]) for z in zones]
print(f"Certs built at {time.time()-t0:.2f}s", flush=True)

for nm, iC, iB, p_lo, p_hi in [
    ("CB (0,0) phi=[0,1.0]", 0, 0, 0.0, 1.0),
    ("CB (0,0) phi=[2.5,pi]", 0, 0, 2.5, math.pi),
    ("CB (2,2) phi=[0,1.0]", 2, 2, 0.0, 1.0),
    ("CB (2,2) phi=[2.5,pi]", 2, 2, 2.5, math.pi),
]:
    zC = (zones[iC][0], zones[iC][1], zones[iC][2], zones[iC][3], zones[iC][5], zones[iC][6])
    zB = (zones[iB][0], zones[iB][1], zones[iB][2], zones[iB][3], zones[iB][5], zones[iB][6])
    eng = ExactCB4DJ1LinKap(km, zC, zB, bR, cb_tiers, cert_C=z_certs[iC], cert_B=z_certs[iB])
    eng.t3f.evals = eng.t3.evals = eng.t4.evals = 0; leaves = [0]; t1 = time.time(); same_z = (iC == iB)
    def rec(b0, b1, u0, u1, v0, v1, p0_, p1_, depth=0):
        if time.time() - t1 > 18.0: raise TimeoutError()
        if same_z and u0 > v1: return True
        use_3f = (p1_ < 2.25 and eng.eq_3f <= 0.012)
        if use_3f:
            if eng.check_box_tier(eng.t3f, eng.eq_3f, b0, b1, u0, u1, v0, v1, p0_, p1_, guard): leaves[0] += 1; return True
            if depth >= 14 and eng.check_box_tier(eng.t3, eng.eq_3, b0, b1, u0, u1, v0, v1, p0_, p1_, guard): leaves[0] += 1; return True
        else:
            if eng.check_box_tier(eng.t3, eng.eq_3, b0, b1, u0, u1, v0, v1, p0_, p1_, guard): leaves[0] += 1; return True
            if p1_ >= 2.50 and (p1_-p0_) < 0.08 and (u1-u0) < 0.12 and (v1-v0) < 0.12:
                if eng.check_box_tier(eng.t4, eng.eq_4, b0, b1, u0, u1, v0, v1, p0_, p1_, guard): leaves[0] += 1; return True
        if depth >= 22: return False
        wb = 6.0*(b1-b0); wu = 2.5*(u1-u0); wv = 2.5*(v1-v0); wp = 1.6*(p1_-p0_)
        mx = max(wb, wu, wv, wp)
        if mx == wb: m=0.5*(b0+b1); return rec(b0,m,u0,u1,v0,v1,p0_,p1_,depth+1) and rec(m,b1,u0,u1,v0,v1,p0_,p1_,depth+1)
        elif mx == wu: m=0.5*(u0+u1); return rec(b0,b1,u0,m,v0,v1,p0_,p1_,depth+1) and rec(b0,b1,m,u1,v0,v1,p0_,p1_,depth+1)
        elif mx == wv: m=0.5*(v0+v1); return rec(b0,b1,u0,u1,v0,m,p0_,p1_,depth+1) and rec(b0,b1,u0,u1,m,v1,p0_,p1_,depth+1)
        else: m=0.5*(p0_+p1_); return rec(b0,b1,u0,u1,v0,v1,p0_,m,depth+1) and rec(b0,b1,u0,u1,v0,v1,m,p1_,depth+1)
    try:
        ok = rec(0.61, 0.62, zC[0], zC[1], zB[0], zB[1], p_lo, p_hi, 0)
        dt = time.time() - t1; ev = eng.t3f.evals + eng.t3.evals + eng.t4.evals
        print(f"  {nm}: PASS={ok} dt={dt:.2f}s leaves={leaves[0]} evals=({eng.t3f.evals},{eng.t3.evals},{eng.t4.evals}) ms/ev={1e3*dt/max(1,ev):.2f}", flush=True)
    except TimeoutError:
        dt = time.time() - t1; ev = eng.t3f.evals + eng.t3.evals + eng.t4.evals
        print(f"  {nm}: TIMEOUT@18s leaves={leaves[0]} evals=({eng.t3f.evals},{eng.t3.evals},{eng.t4.evals}) ms/ev={1e3*dt/max(1,ev):.2f}", flush=True)
