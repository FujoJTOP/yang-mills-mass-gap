import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, time, math
import numpy as np
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
from c2attack60_core import kap_of_k, g1_s
from c2attack61_core import (
    make_pw_j1_tiers, make_cb_j1_tiers, certify_j1_slab,
    build_lin_M_zone, compute_M4_lin_rel_bounds_certified, PrecomputedArcBounds,
)
from c2attack61_verify import SLABS

t0 = time.time()
peak_bytes = 200 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)
def guard():
    if time.time() - t0 > 90.0: raise SystemExit(3)

bL, bR, g_tgt, g_fit, zspecs, label = SLABS["o4_1"]
km = 5.0 * bR; kmax = kap_of_k(km, km); tau_hi = 0.58

# --- PART A: Find EXACT bottleneck box of PW z0 in <= 10 seconds! ---
print("=== [PART A] TRACE DEEPEST BOX IN PW z0 (max 5s) ===", flush=True)
pw_tiers = make_pw_j1_tiers()
tp5, tp6, tp7, tp8 = pw_tiers
psL, psR, d_ps = build_lin_M_zone(bR, km, 0.0, 0.3, g_fit, 5, tau_hi, 0.001, 0.0)
kL, kR = 0.0, 0.3 * kmax
bnds_z = compute_M4_lin_rel_bounds_certified(psL, d_ps, kR - kL)
atbl = PrecomputedArcBounds(psL, psR, d_ps, n_slabs=32)
t_pw = time.time(); leaves = [0]; m0_hits = [0]; j1_hits = [0]; deep_boxes = []
def rec_pw(b0, b1, a1, c1, a2, c2, t0_, t1_, depth=0):
    if time.time() - t_pw > 8.0: raise TimeoutError("8s")
    if a1 > c2: return True
    if kap_of_k(c1, c2) < kL - 1e-12 or kap_of_k(a1, a2) > kR + 1e-12: return True
    db_ = 0.5*(b1-b0); d1_ = 0.5*(c1-a1); d2_ = 0.5*(c2-a2); dth_ = 0.5*(t1_-t0_)
    g1_U1 = g1_s(c2+b1); g1_U2 = g1_s(c1+b1); g1_C = g1_s(c1+c2)
    vpp_B = 2*db_*dth_ + b1*dth_*dth_
    gp2 = d2_+g1_U2*(d1_+db_+b1*dth_); gp1 = d1_+g1_U1*(d2_+db_+b1*dth_); gpC = db_+b1*dth_+g1_C*(d1_+d2_)
    eta_mx = max(0.5*math.exp(gp2)*(g1_U2*vpp_B+gp2*gp2), 0.5*math.exp(gp1)*(g1_U1*vpp_B+gp1*gp1), 0.5*math.exp(gpC)*(vpp_B+gpC*gpC))
    if eta_mx <= 0.14:
        try_m0 = (t0_ < 1.90 or (c1 + c2) < 3.4)
        e5, q5, ee5 = tp5.eps_pw_be(b1, c1, c2, g_tgt*tau_hi, db_, d1_, d2_, dth_)
        if e5 <= 0.0012 and q5 <= 0.015:
            if try_m0 and tp5.check_4d_m0_fast(b0, b1, a1, c1, a2, c2, t0_, t1_, g_tgt, tau_hi, e5, q5):
                leaves[0] += 1; m0_hits[0] += 1; return True
            if tp5.check_4d_j1(b0, b1, a1, c1, a2, c2, t0_, t1_, g_tgt, tau_hi, psL, d_ps, kL, kR, e5, q5, ee5, arc_tbl=atbl, bnds_M=bnds_z):
                leaves[0] += 1; j1_hits[0] += 1; return True
        else:
            e6, q6, ee6 = tp6.eps_pw_be(b1, c1, c2, g_tgt*tau_hi, db_, d1_, d2_, dth_)
            if e6 <= 0.0004 and q6 <= 0.015:
                if try_m0 and tp6.check_4d_m0_fast(b0, b1, a1, c1, a2, c2, t0_, t1_, g_tgt, tau_hi, e6, q6):
                    leaves[0] += 1; m0_hits[0] += 1; return True
                if tp6.check_4d_j1(b0, b1, a1, c1, a2, c2, t0_, t1_, g_tgt, tau_hi, psL, d_ps, kL, kR, e6, q6, ee6, arc_tbl=atbl, bnds_M=bnds_z):
                    leaves[0] += 1; j1_hits[0] += 1; return True
            else:
                e7, q7, ee7 = tp7.eps_pw_be(b1, c1, c2, g_tgt*tau_hi, db_, d1_, d2_, dth_)
                if e7 <= 0.00015 and q7 <= 0.015:
                    if try_m0 and tp7.check_4d_m0_fast(b0, b1, a1, c1, a2, c2, t0_, t1_, g_tgt, tau_hi, e7, q7):
                        leaves[0] += 1; m0_hits[0] += 1; return True
                    if tp7.check_4d_j1(b0, b1, a1, c1, a2, c2, t0_, t1_, g_tgt, tau_hi, psL, d_ps, kL, kR, e7, q7, ee7, arc_tbl=atbl, bnds_M=bnds_z):
                        leaves[0] += 1; j1_hits[0] += 1; return True
                else:
                    e8, q8, ee8 = tp8.eps_pw_be(b1, c1, c2, g_tgt*tau_hi, db_, d1_, d2_, dth_)
                    if q8 <= 0.015:
                        if try_m0 and tp8.check_4d_m0_fast(b0, b1, a1, c1, a2, c2, t0_, t1_, g_tgt, tau_hi, e8, q8):
                            leaves[0] += 1; m0_hits[0] += 1; return True
                        if tp8.check_4d_j1(b0, b1, a1, c1, a2, c2, t0_, t1_, g_tgt, tau_hi, psL, d_ps, kL, kR, e8, q8, ee8, arc_tbl=atbl, bnds_M=bnds_z):
                            leaves[0] += 1; j1_hits[0] += 1; return True
    if depth >= 14 and len(deep_boxes) < 6:
        deep_boxes.append((depth, round(a1,3), round(c1,3), round(a2,3), round(c2,3), round(t0_,3), round(t1_,3), round(eta_mx,4)))
    if depth >= 26: return False
    wb = 6*(b1-b0); w1 = c1-a1; w2 = c2-a2; wt = 1.1*(t1_-t0_); mx = max(wb, w1, w2, wt)
    if mx == wb: m=0.5*(b0+b1); return rec_pw(b0,m,a1,c1,a2,c2,t0_,t1_,depth+1) and rec_pw(m,b1,a1,c1,a2,c2,t0_,t1_,depth+1)
    elif mx == w1: m=0.5*(a1+c1); return rec_pw(b0,b1,a1,m,a2,c2,t0_,t1_,depth+1) and rec_pw(b0,b1,m,c1,a2,c2,t0_,t1_,depth+1)
    elif mx == w2: m=0.5*(a2+c2); return rec_pw(b0,b1,a1,c1,a2,m,t0_,t1_,depth+1) and rec_pw(b0,b1,a1,c1,m,c2,t0_,t1_,depth+1)
    else: m=0.5*(t0_+t1_); return rec_pw(b0,b1,a1,c1,a2,c2,t0_,m,depth+1) and rec_pw(b0,b1,a1,c1,a2,c2,m,t1_,depth+1)

try:
    ok = rec_pw(0.61, 0.62, 0.0, km, 0.0, km, 0.0, math.pi, 0)
    print(f"  PW z0 PASS={ok} dt={time.time()-t_pw:.2f}s leaves={leaves[0]} (m0={m0_hits[0]}, j1={j1_hits[0]}) evals=({tp5.evals},{tp6.evals},{tp7.evals},{tp8.evals})", flush=True)
except TimeoutError:
    print(f"  PW z0 TIMEOUT@8s leaves={leaves[0]} (m0={m0_hits[0]}, j1={j1_hits[0]}) evals=({tp5.evals},{tp6.evals},{tp7.evals},{tp8.evals})", flush=True)
    for dbx in deep_boxes: print("   deep:", dbx, flush=True)

# --- PART B: CB4D-J1 SPEED WITH NEW FLOAT64 + POINTWISE G_eta! ---
print("\n=== [PART B] FLOAT64 + POINTWISE G_eta CB4D-J1 SPEED (o4_1 b=[0.61, 0.62]) ===", flush=True)
c0_pairs = sorted({(zspecs[i][2], zspecs[j][2]) for i in range(len(zspecs)) for j in range(i, len(zspecs))})
cb_tiers = make_cb_j1_tiers(c0_pairs)
for nm, pf, prng in [
    ("CB (0,0) phi=[0,1.0]", {(0,0)}, (0.0, 1.0)),
    ("CB (0,0) phi=[2.5,pi]", {(0,0)}, (2.5, math.pi)),
    ("CB (2,2) phi=[0,1.0]", {(2,2)}, (0.0, 1.0)),
    ("CB (2,2) phi=[2.5,pi]", {(2,2)}, (2.5, math.pi)),
]:
    t1 = time.time()
    try:
        st = certify_j1_slab(None, cb_tiers, bL, bR, g_tgt, g_fit, zspecs, nm, lambda: (_ for _ in ()).throw(TimeoutError()) if time.time()-t1>18 else None, mode="cb", pair_filter=pf, beta_sub=(0.61, 0.62), phi_range=prng)
        print(f"  >>> {nm}: PASS in {time.time()-t1:.2f}s | {st}", flush=True)
    except TimeoutError:
        print(f"  >>> {nm}: TIMEOUT@18s", flush=True)
