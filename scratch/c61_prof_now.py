import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, time, math, pickle
import numpy as np

sys.path.insert(0, os.path.abspath("research/c2attack"))
from c2attack60_core import g1_s, kap_of_k
from c2attack61_core import (
    build_lin_M_zone, poly_fingerprint, ExactCB4DJ1LinKap, make_pw_j1_tiers, make_cb_j1_tiers,
)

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

zones = []; atbls = []; zcerts = {}
for zi, (kL, kR, c0v, psL, psR, d_ps) in enumerate(raw_polys):
    with open(f"research/c2attack/.cache_c61_{fp}_z{zi}.pkl", "rb") as f:
        obj = pickle.load(f)
    zones.append((kL, kR, c0v, psL, d_ps, obj["bnds"]))
    atbls.append(obj["arc_tbl"]); zcerts[zi] = obj["z_cert"]
print(f"Loaded cache in {time.time()-t0:.2f}s (fp={fp})", flush=True)

# 1) Profile PW z0 [0.00, 0.10] and [0.00, 0.40]:
pw_tiers = make_pw_j1_tiers()
for th_a, th_b, tlim in [(0.0, 0.10, 10.0), (0.0, 0.40, 12.0)]:
    kL, kR, c0v, psL, d_ps, bnds_z = zones[0]; atbl = atbls[0]
    for tp in pw_tiers: tp.evals = 0
    ts = time.time(); leaves = 0; max_d = 0; last_box = None
    wt_fac = 1.0 + 0.8*bnds_z[2]; e_hi_cap = max(0.00035, 0.35*(g_fit - g_tgt))
    def rec_pw(b0, b1, a1, c1, a2, c2, t0_, t1_, depth=0):
        nonlocal leaves, max_d, last_box
        if time.time() - ts > tlim: raise TimeoutError
        if depth > max_d: max_d = depth
        if a1 > c2: return True
        if kap_of_k(c1, c2) < kL - 1e-12 or kap_of_k(a1, a2) > kR + 1e-12: return True
        db_ = 0.5*(b1-b0); d1_ = 0.5*(c1-a1); d2_ = 0.5*(c2-a2); dth_ = 0.5*(t1_-t0_)
        g1_U1 = g1_s(c2+b1); g1_U2 = g1_s(c1+b1); g1_C = g1_s(c1+c2); vpp_B = 2*db_*dth_+b1*dth_*dth_
        gp2 = d2_+g1_U2*(d1_+db_+b1*dth_); gp1 = d1_+g1_U1*(d2_+db_+b1*dth_); gpC = db_+b1*dth_+g1_C*(d1_+d2_)
        eta_mx = max(0.5*math.exp(gp2)*(g1_U2*vpp_B+gp2**2), 0.5*math.exp(gp1)*(g1_U1*vpp_B+gp1**2), 0.5*math.exp(gpC)*(vpp_B+gpC**2))
        if eta_mx <= 0.14:
            e_cap = 0.0080 if t1_ <= 1.80 else (0.0020 if t1_ <= 2.50 else e_hi_cap)
            chosen = None
            for idx_t, tp in enumerate(pw_tiers):
                e_t, q_t, ee_t = tp.eps_pw_be(b1, c1, c2, g_tgt*tau_hi, db_, d1_, d2_, dth_)
                if (e_t <= e_cap or idx_t == len(pw_tiers)-1) and q_t <= 0.015:
                    chosen = (idx_t, tp, e_t, q_t, ee_t); break
            if chosen is not None:
                idx_t, tp, e_t, q_t, ee_t = chosen
                last_box = (depth, tp.J, e_t, b0, b1, a1, c1, a2, c2, t0_, t1_)
                if (c1+c2) < 0.70 and tp.check_4d_m0_fast(b0, b1, a1, c1, a2, c2, t0_, t1_, g_tgt, tau_hi, e_t, q_t):
                    leaves += 1; return True
                if tp.check_4d_j1(b0, b1, a1, c1, a2, c2, t0_, t1_, g_tgt, tau_hi, psL, d_ps, kL, kR, e_t, q_t, ee_t, arc_tbl=atbl, bnds_M=bnds_z):
                    leaves += 1; return True
                if depth >= 14 and idx_t + 1 < len(pw_tiers) and e_t > 0.0015:
                    tp2 = pw_tiers[idx_t + 1]
                    e2, q2, ee2 = tp2.eps_pw_be(b1, c1, c2, g_tgt*tau_hi, db_, d1_, d2_, dth_)
                    if q2 <= 0.015 and tp2.check_4d_j1(b0, b1, a1, c1, a2, c2, t0_, t1_, g_tgt, tau_hi, psL, d_ps, kL, kR, e2, q2, ee2, arc_tbl=atbl, bnds_M=bnds_z):
                        leaves += 1; return True
        if depth >= 26: return False
        wb = 6.0*(b1-b0); w1 = (c1-a1); w2 = (c2-a2); wt = wt_fac*(t1_-t0_)
        mx = max(wb, w1, w2, wt)
        if mx == wb: m=0.5*(b0+b1); return rec_pw(b0,m,a1,c1,a2,c2,t0_,t1_,depth+1) and rec_pw(m,b1,a1,c1,a2,c2,t0_,t1_,depth+1)
        elif mx == w1: m=0.5*(a1+c1); return rec_pw(b0,b1,a1,m,a2,c2,t0_,t1_,depth+1) and rec_pw(b0,b1,m,c1,a2,c2,t0_,t1_,depth+1)
        elif mx == w2: m=0.5*(a2+c2); return rec_pw(b0,b1,a1,c1,a2,m,t0_,t1_,depth+1) and rec_pw(b0,b1,a1,c1,m,c2,t0_,t1_,depth+1)
        else: m=0.5*(t0_+t1_); return rec_pw(b0,b1,a1,c1,a2,c2,t0_,m,depth+1) and rec_pw(b0,b1,a1,c1,a2,c2,m,t1_,depth+1)
    st = "PASS"
    try:
        if not rec_pw(bL, bR, 0.0, km, 0.0, km, th_a, th_b, 0): st = "FAIL"
    except TimeoutError: st = f"TIME@{tlim:.0f}s"
    dt = time.time() - ts; evs = sum(tp.evals for tp in pw_tiers)
    ev_str = ", ".join(f"J{tp.J}:{tp.evals}" for tp in pw_tiers)
    print(f"PW z0 [{th_a:.2f},{th_b:.2f}]: {st} ({dt:.2f}s) | leaves={leaves} max_d={max_d} ({1000*dt/max(1,evs):.2f}ms/ev) | ({ev_str}) | last={last_box}", flush=True)

# 2) Profile CB (1,1) [0.00, 0.70] and CB (0,1) [2.05, 2.50] for 10s each:
cb_tiers = make_cb_j1_tiers([(0.0, 0.3), (0.3, 0.3)])
for (i, j), pa, pb in [((1, 1), 0.00, 0.70), ((0, 1), 2.05, 2.50)]:
    eng = ExactCB4DJ1LinKap(km, zones[i], zones[j], bR, cb_tiers, cert_C=zcerts[i], cert_B=zcerts[j])
    eng.t3f.evals = eng.t3.evals = eng.t4.evals = 0; leaves = 0; max_d = 0; last_b = None
    same_z = (i == j)
    wu_fac = 1.2 + eng.bndB[4]; wv_fac = 1.2 + eng.bndC[4]
    wp_fac = bR + max(eng.bndB[2], eng.bndC[2]) + 0.5*math.sqrt(max(eng.bndB[3], eng.bndC[3]))
    ts = time.time()
    def rec_cb(b0, b1, u0, u1, v0, v1, p0_, p1_, depth=0):
        nonlocal leaves, max_d, last_b
        if time.time() - ts > 10.0: raise TimeoutError
        if depth > max_d: max_d = depth
        if same_z and u0 > v1: return True
        last_b = (depth, b0, b1, round(u0,3), round(u1,3), round(v0,3), round(v1,3), round(p0_,3), round(p1_,3))
        use_3f = (p1_ < 2.70 and eng.eq_3f <= 0.005)
        if use_3f:
            if eng.check_box_tier(eng.t3f, eng.eq_3f, b0, b1, u0, u1, v0, v1, p0_, p1_, lambda: None):
                leaves += 1; return True
            if depth >= 14 and eng.check_box_tier(eng.t3, eng.eq_3, b0, b1, u0, u1, v0, v1, p0_, p1_, lambda: None):
                leaves += 1; return True
        else:
            if eng.check_box_tier(eng.t3, eng.eq_3, b0, b1, u0, u1, v0, v1, p0_, p1_, lambda: None):
                leaves += 1; return True
        if depth >= 22: return False
        wb = 5.0*(b1-b0); wu = wu_fac*(u1-u0); wv = wv_fac*(v1-v0); wp = wp_fac*(p1_-p0_)
        mx = max(wb, wu, wv, wp)
        if mx == wb: m=0.5*(b0+b1); return rec_cb(b0,m,u0,u1,v0,v1,p0_,p1_,depth+1) and rec_cb(m,b1,u0,u1,v0,v1,p0_,p1_,depth+1)
        elif mx == wu: m=0.5*(u0+u1); return rec_cb(b0,b1,u0,m,v0,v1,p0_,p1_,depth+1) and rec_cb(b0,b1,m,u1,v0,v1,p0_,p1_,depth+1)
        elif mx == wv: m=0.5*(v0+v1); return rec_cb(b0,b1,u0,u1,v0,m,p0_,p1_,depth+1) and rec_cb(b0,b1,u0,u1,m,v1,p0_,p1_,depth+1)
        else: m=0.5*(p0_+p1_); return rec_cb(b0,b1,u0,u1,v0,v1,p0_,m,depth+1) and rec_cb(b0,b1,u0,u1,v0,v1,m,p1_,depth+1)
    st = "PASS"
    try:
        if not rec_cb(bL, bR, zones[i][0], zones[i][1], zones[j][0], zones[j][1], pa, pb, 0): st = "FAIL"
    except TimeoutError: st = "TIME@10s"
    dt = time.time() - ts; evs = eng.t3f.evals + eng.t3.evals + eng.t4.evals
    print(f"CB ({i},{j}) [{pa:.2f},{pb:.2f}]: {st} ({dt:.2f}s) | leaves={leaves} max_d={max_d} ({1000*dt/max(1,evs):.1f}ms/ev) | (3f:{eng.t3f.evals}, 3:{eng.t3.evals}) | last={last_b}", flush=True)
