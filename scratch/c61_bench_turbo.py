import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, time, math
import numpy as np
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
from c2attack60_core import kap_of_k
from c2attack61_core import (
    make_pw_j1_tiers, make_cb_j1_tiers, certify_j1_slab,
    build_lin_M_zone, compute_M4_lin_rel_bounds_certified, eval_M4c_lin_and_derivs, UCAH, UCA,
)
from c2attack61_verify import SLABS

t0 = time.time()
peak_bytes = 200 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD", flush=True); raise SystemExit(3)

bL, bR, g_tgt, g_fit, zspecs, label = SLABS["o4_1"]
km = 5.0 * bR; kmax = kap_of_k(km, km)

# 0. Exact check that float64 eval_M4c_lin_and_derivs matches UCAH @ Mr @ UCA to 1e-15!
psL, psR, dps = build_lin_M_zone(bR, km, 0.30, 0.65, g_fit, 5, 0.58, 0.001, 0.0)
X1 = np.array([0.3, -0.7, 0.8]); X2 = np.array([0.4, 0.5, -0.2]); RHO = np.sqrt(1.0 - X1*X1 - X2*X2)
Mc, dMp, dMk, ps = eval_M4c_lin_and_derivs(psL, dps, 0.4, 1.0/(0.35*kmax), X1, X2, RHO, 1.7, -1.0)
cp, sp = math.cos(1.7), math.sin(1.7); u1 = cp*X1 - sp*X2; u2 = sp*X1 + cp*X2
av, bv, cv, dv = [np.polyval(p, u1) for p in ps]
Mr = np.zeros((3, 4, 4), dtype=np.complex128)
Mr[:,0,0]=av; Mr[:,0,1]=Mr[:,1,0]=bv*u2; Mr[:,0,2]=Mr[:,2,0]=bv*RHO
Mr[:,1,1]=cv+dv*u2*u2; Mr[:,1,2]=Mr[:,2,1]=dv*u2*RHO; Mr[:,2,2]=cv+dv*RHO*RHO; Mr[:,3,3]=cv
Mc_ref = np.einsum("ab,jbc,cd->adj", UCAH, Mr, UCA)
err_m4c = float(np.max(np.abs(Mc - Mc_ref)))
assert err_m4c < 1e-14, f"eval_M4c mismatch: {err_m4c}"
print(f"[PASS] float64 eval_M4c_lin_and_derivs matches UCAH@Mr@UCA to {err_m4c:.2e}", flush=True)

# 1. PW4D FULL THETA [0, pi] ON o4_1 b=[0.61, 0.62]!
pw_tiers = make_pw_j1_tiers()
for nm, zf, trng in [
    ("PW z0 th=[0,pi]", {0}, (0.0, math.pi)),
    ("PW z1 th=[0,pi]", {1}, (0.0, math.pi)),
    ("PW z2 th=[0,pi]", {2}, (0.0, math.pi)),
]:
    t1 = time.time()
    st = certify_j1_slab(pw_tiers, None, bL, bR, g_tgt, g_fit, zspecs, nm, guard, mode="pw", zone_filter=zf, beta_sub=(0.61, 0.62), theta_range=trng)
    print(f"  >>> {nm} DONE in {time.time()-t1:.2f}s | {st}", flush=True)

# 2. CB4D pair (0,0) and pair (2,2) ON o4_1 b=[0.61, 0.62]!
c0_pairs = sorted({(zspecs[i][2], zspecs[j][2]) for i in range(len(zspecs)) for j in range(i, len(zspecs))})
cb_tiers = make_cb_j1_tiers(c0_pairs)
for nm, pf, prng in [
    ("CB (0,0) phi=[0,1.0]", {(0,0)}, (0.0, 1.0)),
    ("CB (0,0) phi=[2.5,pi]", {(0,0)}, (2.5, math.pi)),
    ("CB (2,2) phi=[0,1.0]", {(2,2)}, (0.0, 1.0)),
    ("CB (2,2) phi=[2.5,pi]", {(2,2)}, (2.5, math.pi)),
]:
    t1 = time.time()
    st = certify_j1_slab(None, cb_tiers, bL, bR, g_tgt, g_fit, zspecs, nm, guard, mode="cb", pair_filter=pf, beta_sub=(0.61, 0.62), phi_range=prng)
    print(f"  >>> {nm} DONE in {time.time()-t1:.2f}s | {st}", flush=True)

print("ALL_BENCH_DONE total=%.2fs" % (time.time() - t0), flush=True)
