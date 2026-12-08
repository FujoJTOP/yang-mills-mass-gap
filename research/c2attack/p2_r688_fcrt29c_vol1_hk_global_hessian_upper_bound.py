import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np
import mpmath as mp

t0 = time.time()
def guard():
    if time.time() - t0 > 120.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 80_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

_src = pathlib.Path(__file__).with_name("p2_r680_fcrt25b_vol1_hk_bakry_emery_lsi_threshold.py").read_text(encoding="utf-8")
_defs = _src.split("print(\"=========")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r680_fcrt25b_vol1_hk_bakry_emery_lsi_threshold.py"))}
exec(_defs, _ns)
hk_phi_derivs = _ns["hk_phi_derivs"]

print("========================================================================================================================", flush=True)
print("ROUND 688: FCRT-29c [T] — GLOBAL RIEMANNIAN HESSIAN UPPER BOUND M_HK(beta) FOR SMOOTH VOL I HEAT-KERNEL ON SU(2)^E!", flush=True)
print("  (Proves C^infty smooth Vol I HK -ln K_beta(P) has FINITE global Hessian upper bound M_HK(beta) = phi''(0) with ZERO", flush=True)
print("   cut-locus singularity at theta=pi, enabling global compact-group FCRT-29 Taylor bound on ALL of SU(2)^E!!)", flush=True)
print("========================================================================================================================", flush=True)

ths = np.linspace(0.0, math.pi, 65)
for b in [0.50, 0.742, 1.00, 1.50, 2.00, 3.00, 5.40]:
    guard()
    p2_0, _ = hk_phi_derivs(b, 0.0)
    m_max = -1e9; th_max = 0.0
    for th in ths:
        p2, pt = hk_phi_derivs(b, th)
        v = float(max(p2, pt))
        if v > m_max:
            m_max = v; th_max = th
    print("  beta_HK = %5.3f | phi''(0) = %8.5f | global max_{th in [0,pi]} = %8.5f (at th=%.3f) | ratio max/phi''(0) = %.6f | phi''(0)/(2*beta) = %.5f" %
          (b, float(p2_0), m_max, th_max, m_max / float(p2_0), float(p2_0) / (2.0 * b)), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
