import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, time, math
import numpy as np

sys.path.insert(0, os.path.abspath("research/c2attack"))
from c2attack60_core import g1_s, kap_of_k
from c2attack61_core import (
    build_lin_M_zone, compute_M4_lin_rel_bounds_certified, PrecomputedArcBounds,
    make_pw_j1_tiers,
)

t0 = time.time()
peak_bytes = 120 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)

bL, bR, g_tgt, g_fit = 0.6000, 0.6200, 5.0/6.0 + 0.0004, 0.8355
km = 5.0 * bR; kap_max = kap_of_k(km, km); tau_hi = 0.58
psL, psR, d_ps = build_lin_M_zone(bR, km, 0.00, 0.30, g_fit, deg=5, tau_hi=tau_hi, reg_M=0.001, extra_shift=0.0)
kL, kR = 0.0, 0.30 * kap_max
bnds_z = compute_M4_lin_rel_bounds_certified(psL, d_ps, kR - kL)
atbl = PrecomputedArcBounds(psL, psR, d_ps, n_slabs=32)
pw_tiers = make_pw_j1_tiers()
print(f"Init in {time.time()-t0:.1f}s", flush=True)

def run_slice(th_lo, th_hi, t_lim=8.0):
    for tp in pw_tiers: tp.evals = 0
    ts = time.time(); leaves = 0; max_d = 0; d_hist = {}; deep_fails = []
    wt_fac = 1.0 + 0.8 * bnds_z[2]; e_hi_cap = max(0.00035, 0.35*(g_fit - g_tgt))
    def rec(b0, b1, a1, c1, a2, c2, t0_, t1_, depth=0):
        nonlocal leaves, max_d
        if time.time() - ts > t_lim: raise TimeoutError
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
                if (c1+c2) < 0.70 and tp.check_4d_m0_fast(b0, b1, a1, c1, a2, c2, t0_, t1_, g_tgt, tau_hi, e_t, q_t):
                    leaves += 1; d_hist[depth] = d_hist.get(depth, 0) + 1; return True
                if tp.check_4d_j1(b0, b1, a1, c1, a2, c2, t0_, t1_, g_tgt, tau_hi, psL, d_ps, kL, kR, e_t, q_t, ee_t, arc_tbl=atbl, bnds_M=bnds_z):
                    leaves += 1; d_hist[depth] = d_hist.get(depth, 0) + 1; return True
                if depth >= 16 and len(deep_fails) < 4:
                    deep_fails.append((depth, tp.J, e_t, b0, b1, a1, c1, a2, c2, t0_, t1_))
                if depth >= 14 and idx_t + 1 < len(pw_tiers) and e_t > 0.0015:
                    tp2 = pw_tiers[idx_t + 1]
                    e2, q2, ee2 = tp2.eps_pw_be(b1, c1, c2, g_tgt*tau_hi, db_, d1_, d2_, dth_)
                    if q2 <= 0.015 and tp2.check_4d_j1(b0, b1, a1, c1, a2, c2, t0_, t1_, g_tgt, tau_hi, psL, d_ps, kL, kR, e2, q2, ee2, arc_tbl=atbl, bnds_M=bnds_z):
                        leaves += 1; d_hist[depth] = d_hist.get(depth, 0) + 1; return True
        if depth >= 26: return False
        wb = 6.0*(b1-b0); w1 = (c1-a1); w2 = (c2-a2); wt = wt_fac*(t1_-t0_)
        mx = max(wb, w1, w2, wt)
        if mx == wb: m=0.5*(b0+b1); return rec(b0,m,a1,c1,a2,c2,t0_,t1_,depth+1) and rec(m,b1,a1,c1,a2,c2,t0_,t1_,depth+1)
        elif mx == w1: m=0.5*(a1+c1); return rec(b0,b1,a1,m,a2,c2,t0_,t1_,depth+1) and rec(b0,b1,m,c1,a2,c2,t0_,t1_,depth+1)
        elif mx == w2: m=0.5*(a2+c2); return rec(b0,b1,a1,c1,a2,m,t0_,t1_,depth+1) and rec(b0,b1,a1,c1,m,c2,t0_,t1_,depth+1)
        else: m=0.5*(t0_+t1_); return rec(b0,b1,a1,c1,a2,c2,t0_,m,depth+1) and rec(b0,b1,a1,c1,a2,c2,m,t1_,depth+1)
    st = "PASS"
    try:
        if not rec(bL, bR, 0.0, km, 0.0, km, th_lo, th_hi, 0): st = "FAIL"
    except TimeoutError: st = f"TIME@{t_lim:.0f}s"
    ev_str = ", ".join(f"J{tp.J}:{tp.evals}" for tp in pw_tiers)
    print(f"  z0 [{th_lo:.2f},{th_hi:.2f}]: {st} ({time.time()-ts:.2f}s) | leaves={leaves}, max_d={max_d}, evals=({ev_str}) | hist={sorted(d_hist.items())}", flush=True)
    for df in deep_fails:
        print(f"    deep: d={df[0]} J={df[1]} et={df[2]:.4f} b=[{df[3]:.3f},{df[4]:.3f}] k1=[{df[5]:.3f},{df[6]:.3f}] k2=[{df[7]:.3f},{df[8]:.3f}] th=[{df[9]:.3f},{df[10]:.3f}]", flush=True)

for a, b in [(0.0, 0.1), (0.2, 0.3), (0.5, 0.6), (0.7, 0.8), (1.0, 1.1)]:
    run_slice(a, b, t_lim=8.0)
