import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, math, time
import numpy as np
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
from c2attack60_core import kap_of_k, inv_k_eq, inv_k_hi, R_eval, X_FINE_81, H_FINE_81
from c2attack61_core import (
    build_lin_M_zone, compute_M4_lin_rel_bounds_certified, make_cb_j1_tiers,
    certify_cb4dj1_zone_side, ExactCB4DJ1LinKap,
)
from c2attack61_verify import SLABS

peak_bytes = 200 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)

bL, bR, g_tgt, g_fit, zspecs, _ = SLABS["o4_1"]
km = 5.0 * bR; kmax = kap_of_k(km, km)
fL, fR, c0v, sh = zspecs[2]
psL, psR, dps = build_lin_M_zone(bR, km, fL, fR, g_fit, 5, 0.58, 0.001, sh)
kL, kR = fL*kmax, fR*kmax
bnds = compute_M4_lin_rel_bounds_certified(psL, dps, kR - kL)
z2 = (kL, kR, c0v, psL, dps, bnds)
c2 = certify_cb4dj1_zone_side(bR, km, kL, kR, psL, dps, c0v, bnds[0])
ts = make_cb_j1_tiers([(c0v, c0v)])
eng = ExactCB4DJ1LinKap(km, z2, z2, bR, ts, c2, c2)

# Check EXACT dR1 across z2!
for k_val in (kL, 0.5*(kL+kR), kR - 0.02):
    for dk in (0.14, 0.07, 0.035, 0.0175):
        ke = inv_k_eq(min(kR, k_val+dk), km); kh = inv_k_hi(max(kL, k_val-dk), km)
        u1e = ke*ke; tm1h = (km-kh)**2; u1h = km*kh
        dR1 = 0.5*float(np.max(R_eval(0,u1e,X_FINE_81) - R_eval(tm1h,u1h,X_FINE_81))) + (H_FINE_81**2 * u1e**2)/384.0
        print(f"  k={k_val:.3f} dk={dk:.4f}: dR1={dR1:.5f} (2*dR1={2*dR1:.5f})", flush=True)

# Check EXACT pass/fail size of CB (2,2) at phi=2.60 and phi=3.05!
for phi_c in (2.60, 3.05):
    for du, dp in [(0.14, 0.08), (0.07, 0.04), (0.035, 0.02), (0.0175, 0.01)]:
        k_c = 0.5*(kL + kR)
        t1 = time.time()
        ok3 = eng.check_box_tier(eng.t3, eng.eq_3, 0.60, 0.62, k_c-du, k_c+du, k_c-du, k_c+du, phi_c-dp, min(math.pi, phi_c+dp), lambda: None)
        print(f"  phi={phi_c:.2f} b=[.60,.62] du={du:.4f} dp={dp:.4f}: ok3={ok3} dt={1e3*(time.time()-t1):.1f}ms", flush=True)
    # Also check b=[0.61, 0.62]:
    for du, dp in [(0.07, 0.04), (0.035, 0.02)]:
        k_c = 0.5*(kL + kR)
        t1 = time.time()
        ok3 = eng.check_box_tier(eng.t3, eng.eq_3, 0.61, 0.62, k_c-du, k_c+du, k_c-du, k_c+du, phi_c-dp, min(math.pi, phi_c+dp), lambda: None)
        print(f"  phi={phi_c:.2f} b=[.61,.62] du={du:.4f} dp={dp:.4f}: ok3={ok3} dt={1e3*(time.time()-t1):.1f}ms", flush=True)
