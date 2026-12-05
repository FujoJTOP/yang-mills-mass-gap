import math, os, sys, time, pickle
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

peak_bytes = 250_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import c2attack61_core as C
import c2attack61_verify as V

bL, bR, g_tgt, g_fit, zspecs, label = V.SLABS["o4_2"]
km = 5.0 * bR; kap_max = C.kap_of_k(km, km)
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

cb_tiers = C.make_cb_j1_tiers([(0.00, 0.30)])
eng = C.ExactCB4DJ1LinKap(km, zones[0], zones[1], bR, cb_tiers, cert_C=z_certs[0], cert_B=z_certs[1])
tr = eng.t3f
for m in (0, 1, 2, 3):
    ds_all, ph_all, Bb, Bo, CB, rB, Cb, Co, CC, rC = tr.sec_data[m]
    print(f"t3f m={m}: Nf={len(ds_all)} rB={rB} rC={rC} Bo={Bo} Co={Co} same012=({tr.sec_gram[m][0][4]},{tr.sec_gram[m][1][4]})", flush=True)

# Time sub-blocks on a passing depth-9 box of pair (0,1) phi=[0.5, 0.8]:
u0, u1 = zones[0][0], zones[0][0] + (zones[0][1]-zones[0][0])/8.0
v0, v1 = zones[1][0], zones[1][0] + (zones[1][1]-zones[1][0])/16.0
p0, p1 = 0.50, 0.50 + 0.30/4.0
b0, b1 = bL, bR
def guard(): pass

# Run 5 times to see exact cProfile!
import cProfile, pstats, io
pr = cProfile.Profile()
pr.enable()
n_pass = 0
for k_ in range(5):
    if eng.check_box_tier(tr, eng.eq_3f, b0, b1, u0, u1, v0, v1, p0, p1, guard):
        n_pass += 1
pr.disable()
print(f"5x check_box_tier (pass={n_pass}):", flush=True)
s = io.StringIO()
pstats.Stats(pr, stream=s).sort_stats("tottime").print_stats(25)
print(s.getvalue(), flush=True)

# Also test a FAILING depth-8 box (twice as wide in v):
pr2 = cProfile.Profile()
pr2.enable()
n_p2 = 0
for k_ in range(5):
    if eng.check_box_tier(tr, eng.eq_3f, b0, b1, u0, u1, v0, v0 + 2*(v1-v0), p0, p1, guard):
        n_p2 += 1
pr2.disable()
print(f"5x check_box_tier wider (pass={n_p2}):", flush=True)
s2 = io.StringIO()
pstats.Stats(pr2, stream=s2).sort_stats("tottime").print_stats(15)
print(s2.getvalue(), flush=True)
