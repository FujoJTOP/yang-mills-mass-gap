import math, os, sys, time, pickle
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

peak_bytes = 250_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
def guard():
    if time.time() - t0 > 90:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import c2attack61_core as C
import c2attack61_verify as V

def run_diag():
    bL, bR, g_tgt, g_fit, zspecs, label = V.SLABS["o4_2"]
    km = 5.0 * bR
    kap_max = C.kap_of_k(km, km)
    raw_polys = []; all_ps = []
    for fL, fR, c0v, ex_sh in zspecs:
        psL, psR, d_ps = C.build_lin_M_zone(bR, km, fL, fR, g_fit, deg=5, tau_hi=0.58, reg_M=0.001, extra_shift=ex_sh)
        raw_polys.append((fL * kap_max, fR * kap_max, c0v, psL, psR, d_ps))
        all_ps.extend([psL, psR])
    fp = C.poly_fingerprint(all_ps)
    zones = []; z_certs = {}
    for zi, (kL, kR, c0v, psL, psR, d_ps) in enumerate(raw_polys):
        cpath = os.path.join(os.path.dirname(os.path.abspath(__file__)), f".cache_c61_{fp}_z{zi}.pkl")
        with open(cpath, "rb") as f:
            obj = pickle.load(f)
        zones.append((kL, kR, c0v, psL, d_ps, obj["bnds"]))
        z_certs[zi] = obj["z_cert"]

    for (i, j, p0, p1) in [(0, 1, 0.50, 0.80), (0, 2, 2.38, 2.65), (2, 2, 2.45, 2.70)]:
        cb_tiers = C.make_cb_j1_tiers([(zspecs[i][2], zspecs[j][2])])
        eng = C.ExactCB4DJ1LinKap(km, zones[i], zones[j], bR, cb_tiers, cert_C=z_certs[i], cert_B=z_certs[j])
        eng.t3f.evals = eng.t3.evals = eng.t4.evals = 0
        wu_fac = 1.2 + eng.bndB[4]; wv_fac = 1.2 + eng.bndC[4]
        wp_fac = bR + max(eng.bndB[2], eng.bndC[2]) + 0.5 * math.sqrt(max(eng.bndB[3], eng.bndC[3]))
        leaves = 0; max_d = 0; calls = 0; depth_hist = {}; fail_d = {}
        t_s = time.time()
        def rec(b0, b1, u0, u1, v0, v1, p0_, p1_, depth=0):
            nonlocal leaves, max_d, calls
            if time.time() - t_s > 10.0: return "TIME"
            calls += 1; max_d = max(max_d, depth)
            if i == j and u0 > v1: return True
            use_3f = (p1_ < 2.70 and eng.eq_3f <= 0.008)
            tr = eng.t3f if use_3f else eng.t3
            eq = eng.eq_3f if use_3f else eng.eq_3
            if eng.check_box_tier(tr, eq, b0, b1, u0, u1, v0, v1, p0_, p1_, guard):
                leaves += 1; depth_hist[depth] = depth_hist.get(depth, 0) + 1; return True
            fail_d[depth] = fail_d.get(depth, 0) + 1
            if depth >= 22: return False
            wb = 5.0*(b1-b0); wu = wu_fac*(u1-u0); wv = wv_fac*(v1-v0); wp = wp_fac*(p1_-p0_)
            mx = max(wb, wu, wv, wp)
            if mx == wb: m=0.5*(b0+b1); r1=rec(b0,m,u0,u1,v0,v1,p0_,p1_,depth+1); return r1 if r1 is not True else rec(m,b1,u0,u1,v0,v1,p0_,p1_,depth+1)
            elif mx == wu: m=0.5*(u0+u1); r1=rec(b0,b1,u0,m,v0,v1,p0_,p1_,depth+1); return r1 if r1 is not True else rec(b0,b1,m,u1,v0,v1,p0_,p1_,depth+1)
            elif mx == wv: m=0.5*(v0+v1); r1=rec(b0,b1,u0,u1,v0,m,p0_,p1_,depth+1); return r1 if r1 is not True else rec(b0,b1,u0,u1,m,v1,p0_,p1_,depth+1)
            else: m=0.5*(p0_+p1_); r1=rec(b0,b1,u0,u1,v0,v1,p0_,m,depth+1); return r1 if r1 is not True else rec(b0,b1,u0,u1,v0,v1,m,p1_,depth+1)
        res = rec(bL, bR, zones[i][0], zones[i][1], zones[j][0], zones[j][1], p0, p1, 0)
        el = time.time() - t_s
        ev = eng.t3f.evals + eng.t3.evals
        ms_per = 1000.0 * el / max(1, ev)
        print(f"pair=({i},{j}) phi=[{p0},{p1}] res={res} el={el:.2f}s calls={calls} evals={ev} leaves={leaves} max_d={max_d} ms/eval={ms_per:.1f}ms", flush=True)
        print(f"  dhist={sorted(depth_hist.items())} fail_d={sorted(fail_d.items())}", flush=True)

run_diag()
