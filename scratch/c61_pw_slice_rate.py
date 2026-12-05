import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, time, math
import numpy as np
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
from c2attack60_core import kap_of_k, g1_s
from c2attack61_core import (
    make_pw_j1_tiers, build_lin_M_zone, compute_M4_lin_rel_bounds_certified, PrecomputedArcBounds,
)
from c2attack61_verify import SLABS

peak_bytes = 150 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)

bL, bR, g_tgt, g_fit, zspecs, _ = SLABS["o4_1"]
km = 5.0 * bR; kmax = kap_of_k(km, km); tau_hi = 0.58
fL, fR, c0v, sh = zspecs[0]
psL, psR, d_ps = build_lin_M_zone(bR, km, fL, fR, g_fit, 5, tau_hi, 0.001, sh)
kL, kR = fL*kmax, fR*kmax; bnds = compute_M4_lin_rel_bounds_certified(psL, d_ps, kR - kL)
atbl = PrecomputedArcBounds(psL, psR, d_ps, n_slabs=32)
tp4 = make_pw_j1_tiers()[0]

# Count leaves in PW z0 on a tiny slice th=[0.0, 0.1] and [0.4, 0.5] and [2.8, 2.9], b=[0.60, 0.62]:
for t_lo, t_hi in [(0.0, 0.1), (0.4, 0.5), (1.4, 1.5), (2.9, 3.0)]:
    t1 = time.time(); leaves = [0]; max_d = [0]; tp4.evals = 0; tp_all = list(make_pw_j1_tiers())
    wt_fac = 1.0 + 0.8*bnds[2]; e_hi_cap = max(0.00035, 0.35*(g_fit - g_tgt))
    def rec(b0, b1, a1, c1, a2, c2, th0, th1, depth=0):
        if time.time() - t1 > 8.0: raise TimeoutError()
        if a1 > c2: return True
        if kap_of_k(c1, c2) < kL - 1e-12 or kap_of_k(a1, a2) > kR + 1e-12: return True
        db_ = 0.5*(b1-b0); d1_ = 0.5*(c1-a1); d2_ = 0.5*(c2-a2); dth_ = 0.5*(th1-th0)
        g1_U1 = g1_s(c2+b1); g1_U2 = g1_s(c1+b1); g1_C = g1_s(c1+c2)
        vpp = 2*db_*dth_ + b1*dth_*dth_
        gp2 = d2_+g1_U2*(d1_+db_+b1*dth_); gp1 = d1_+g1_U1*(d2_+db_+b1*dth_); gpC = db_+b1*dth_+g1_C*(d1_+d2_)
        eta_mx = max(0.5*math.exp(gp2)*(g1_U2*vpp+gp2*gp2), 0.5*math.exp(gp1)*(g1_U1*vpp+gp1*gp1), 0.5*math.exp(gpC)*(vpp+gpC*gpC))
        if eta_mx <= 0.14:
            e_cap = 0.012 if th1 <= 1.8 else (0.004 if th1 <= 2.5 else e_hi_cap)
            for idx_t, tp in enumerate(tp_all):
                e_t, q_t, ee_t = tp.eps_pw_be(b1, c1, c2, g_tgt*tau_hi, db_, d1_, d2_, dth_)
                if (e_t <= e_cap or idx_t == len(tp_all)-1) and q_t <= 0.015:
                    if tp.check_4d_j1(b0, b1, a1, c1, a2, c2, th0, th1, g_tgt, tau_hi, psL, d_ps, kL, kR, e_t, q_t, ee_t, arc_tbl=atbl, bnds_M=bnds):
                        leaves[0] += 1; max_d[0] = max(max_d[0], depth); return True
                    break
        if depth >= 26: return False
        wb = 6*(b1-b0); w1 = c1-a1; w2 = c2-a2; wt = wt_fac*(th1-th0); mx = max(wb, w1, w2, wt)
        if mx == wb: m=0.5*(b0+b1); return rec(b0,m,a1,c1,a2,c2,th0,th1,depth+1) and rec(m,b1,a1,c1,a2,c2,th0,th1,depth+1)
        elif mx == w1: m=0.5*(a1+c1); return rec(b0,b1,a1,m,a2,c2,th0,th1,depth+1) and rec(b0,b1,m,c1,a2,c2,th0,th1,depth+1)
        elif mx == w2: m=0.5*(a2+c2); return rec(b0,b1,a1,c1,a2,m,th0,th1,depth+1) and rec(b0,b1,a1,c1,m,c2,th0,th1,depth+1)
        else: m=0.5*(th0+th1); return rec(b0,b1,a1,c1,a2,c2,th0,m,depth+1) and rec(b0,b1,a1,c1,a2,c2,m,th1,depth+1)
    try:
        rec(0.60, 0.62, 0.0, km, 0.0, km, t_lo, t_hi, 0)
        evs = [(tp.J, tp.evals) for tp in tp_all]
        print(f"z0 th=[{t_lo:.1f},{t_hi:.1f}]: PASS in {time.time()-t1:.2f}s | leaves={leaves[0]} max_d={max_d[0]} evals={evs}", flush=True)
    except TimeoutError:
        evs = [(tp.J, tp.evals) for tp in tp_all]
        print(f"z0 th=[{t_lo:.1f},{t_hi:.1f}]: TIMEOUT@8s | leaves={leaves[0]} max_d={max_d[0]} evals={evs}", flush=True)
