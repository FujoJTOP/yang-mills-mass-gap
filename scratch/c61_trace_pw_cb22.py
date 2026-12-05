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

bL, bR, g_tgt, g_fit, zspecs, label = SLABS["o4_1"]
km = 5.0 * bR; kmax = kap_of_k(km, km); tau_hi = 0.58

# --- 1. TRACE PW z0 [0, 1.6] for 10s: where are the leaves/evals going? ---
tp_list = list(make_pw_j1_tiers())
fL, fR, c0v, sh = zspecs[0]
psL, psR, d_ps = build_lin_M_zone(bR, km, fL, fR, g_fit, 5, tau_hi, 0.001, sh)
kL, kR = fL*kmax, fR*kmax; bnds_z = compute_M4_lin_rel_bounds_certified(psL, d_ps, kR - kL)
atbl = PrecomputedArcBounds(psL, psR, d_ps, n_slabs=32)
t1 = time.time(); leaves = [0]; bnd_leaves = [0]; deep_pts = []
wt_fac = 1.0 + 0.8 * bnds_z[2]; e_hi_cap = max(0.00035, 0.35*(g_fit - g_tgt))
def rec_pw(b0, b1, a1, c1, a2, c2, t0_, t1_, depth=0):
    if time.time() - t1 > 10.0: raise TimeoutError()
    if a1 > c2: return True
    if kap_of_k(c1, c2) < kL - 1e-12 or kap_of_k(a1, a2) > kR + 1e-12: return True
    db_ = 0.5*(b1-b0); d1_ = 0.5*(c1-a1); d2_ = 0.5*(c2-a2); dth_ = 0.5*(t1_-t0_)
    g1_U1 = g1_s(c2+b1); g1_U2 = g1_s(c1+b1); g1_C = g1_s(c1+c2)
    vpp_B = 2*db_*dth_ + b1*dth_*dth_
    gp2 = d2_+g1_U2*(d1_+db_+b1*dth_); gp1 = d1_+g1_U1*(d2_+db_+b1*dth_); gpC = db_+b1*dth_+g1_C*(d1_+d2_)
    eta_mx = max(0.5*math.exp(gp2)*(g1_U2*vpp_B+gp2*gp2), 0.5*math.exp(gp1)*(g1_U1*vpp_B+gp1*gp1), 0.5*math.exp(gpC)*(vpp_B+gpC*gpC))
    if eta_mx <= 0.14:
        e_cap = 0.012 if t1_ <= 1.80 else (0.004 if t1_ <= 2.50 else e_hi_cap)
        for idx_t, tp in enumerate(tp_list):
            e_t, q_t, ee_t = tp.eps_pw_be(b1, c1, c2, g_tgt*tau_hi, db_, d1_, d2_, dth_)
            if (e_t <= e_cap or idx_t == len(tp_list)-1) and q_t <= 0.015:
                if tp.check_4d_j1(b0, b1, a1, c1, a2, c2, t0_, t1_, g_tgt, tau_hi, psL, d_ps, kL, kR, e_t, q_t, ee_t, arc_tbl=atbl, bnds_M=bnds_z):
                    leaves[0] += 1
                    if kap_of_k(0.5*(a1+c1), 0.5*(a2+c2)) > kR: bnd_leaves[0] += 1
                    return True
                break
    if depth >= 16 and len(deep_pts) < 8:
        kc = kap_of_k(0.5*(a1+c1), 0.5*(a2+c2))
        deep_pts.append((depth, round(a1,3), round(c1,3), round(a2,3), round(c2,3), round(t0_,3), round(t1_,3), round(kc/kR,3)))
    if depth >= 26: return False
    wb = 6.0*(b1-b0); w1 = c1-a1; w2 = c2-a2; wt = wt_fac*(t1_-t0_); mx = max(wb, w1, w2, wt)
    if mx == wb: m=0.5*(b0+b1); return rec_pw(b0,m,a1,c1,a2,c2,t0_,t1_,depth+1) and rec_pw(m,b1,a1,c1,a2,c2,t0_,t1_,depth+1)
    elif mx == w1: m=0.5*(a1+c1); return rec_pw(b0,b1,a1,m,a2,c2,t0_,t1_,depth+1) and rec_pw(b0,b1,m,c1,a2,c2,t0_,t1_,depth+1)
    elif mx == w2: m=0.5*(a2+c2); return rec_pw(b0,b1,a1,c1,a2,m,t0_,t1_,depth+1) and rec_pw(b0,b1,a1,c1,m,c2,t0_,t1_,depth+1)
    else: m=0.5*(t0_+t1_); return rec_pw(b0,b1,a1,c1,a2,c2,t0_,m,depth+1) and rec_pw(b0,b1,a1,c1,a2,c2,m,t1_,depth+1)
try:
    rec_pw(0.60, 0.62, 0.0, km, 0.0, km, 0.0, 1.6, 0)
    print(f"PW z0 [0,1.6] PASS in {time.time()-t1:.2f}s! leaves={leaves[0]}", flush=True)
except TimeoutError:
    evs = [(tp.J, tp.evals) for tp in tp_list]
    print(f"PW z0 [0,1.6] @10s: leaves={leaves[0]} (bnd_straddle={bnd_leaves[0]}) evals={evs}", flush=True)
    for d in deep_pts: print("  deep:", d, flush=True)

# --- 2. TRACE CB (2,2) [2.75, pi] for 15s ---
fL, fR, c0v, sh = zspecs[2]
psL2, psR2, d_ps2 = build_lin_M_zone(bR, km, fL, fR, g_fit, 5, tau_hi, 0.001, sh)
kL2, kR2 = fL*kmax, fR*kmax; bnds2 = compute_M4_lin_rel_bounds_certified(psL2, d_ps2, kR2 - kL2)
z2 = (kL2, kR2, c0v, psL2, d_ps2, bnds2)
c2 = certify_cb4dj1_zone_side(bR, km, kL2, kR2, psL2, d_ps2, c0v, bnds2[0])
cb_tiers = make_cb_j1_tiers([(c0v, c0v)])
eng = ExactCB4DJ1LinKap(km, z2, z2, bR, cb_tiers, c2, c2)
t2 = time.time(); leaves2 = [0]; deep2 = []
wu_fac = 1.2 + eng.bndB[4]; wv_fac = 1.2 + eng.bndC[4]
wp_fac = bR + max(eng.bndB[2], eng.bndC[2]) + 0.5*math.sqrt(max(eng.bndB[3], eng.bndC[3]))
def rec_cb(b0, b1, u0, u1, v0, v1, p0_, p1_, depth=0):
    if time.time() - t2 > 15.0: raise TimeoutError()
    if u0 > v1: return True
    if eng.check_box_tier(eng.t3, eng.eq_3, b0, b1, u0, u1, v0, v1, p0_, p1_, lambda: None):
        leaves2[0] += 1; return True
    if p1_ >= 2.50 and (p1_-p0_) < 0.08 and (u1-u0) < 0.12 and (v1-v0) < 0.12:
        if eng.check_box_tier(eng.t4, eng.eq_4, b0, b1, u0, u1, v0, v1, p0_, p1_, lambda: None):
            leaves2[0] += 1; return True
    if depth >= 14 and len(deep2) < 8:
        deep2.append((depth, round(b0,4), round(b1,4), round(u0,3), round(u1,3), round(v0,3), round(v1,3), round(p0_,3), round(p1_,3)))
    if depth >= 22: return False
    wb = 5.0*(b1-b0); wu = wu_fac*(u1-u0); wv = wv_fac*(v1-v0); wp = wp_fac*(p1_-p0_); mx = max(wb, wu, wv, wp)
    if mx == wb: m=0.5*(b0+b1); return rec_cb(b0,m,u0,u1,v0,v1,p0_,p1_,depth+1) and rec_cb(m,b1,u0,u1,v0,v1,p0_,p1_,depth+1)
    elif mx == wu: m=0.5*(u0+u1); return rec_cb(b0,b1,u0,m,v0,v1,p0_,p1_,depth+1) and rec_cb(b0,b1,m,u1,v0,v1,p0_,p1_,depth+1)
    elif mx == wv: m=0.5*(v0+v1); return rec_cb(b0,b1,u0,u1,v0,m,p0_,p1_,depth+1) and rec_cb(b0,b1,u0,u1,m,v1,p0_,p1_,depth+1)
    else: m=0.5*(p0_+p1_); return rec_cb(b0,b1,u0,u1,v0,v1,p0_,m,depth+1) and rec_cb(b0,b1,u0,u1,v0,v1,m,p1_,depth+1)
try:
    rec_cb(0.60, 0.62, kL2, kR2, kL2, kR2, 2.75, math.pi, 0)
    print(f"CB (2,2) [2.75,pi] PASS in {time.time()-t2:.2f}s! leaves={leaves2[0]} evals=({eng.t3.evals},{eng.t4.evals})", flush=True)
except TimeoutError:
    print(f"CB (2,2) [2.75,pi] @15s: leaves={leaves2[0]} evals=({eng.t3.evals},{eng.t4.evals})", flush=True)
    for d in deep2: print("  deep2:", d, flush=True)
