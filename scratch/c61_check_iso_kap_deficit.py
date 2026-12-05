import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, math
import numpy as np
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
from c2attack60_core import kap_of_k
from c2attack61_core import build_lin_M_zone, _local_fixed_gam
from c2attack61_verify import SLABS

peak_bytes = 120 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)

bL, bR, g_tgt, g_fit, zspecs, _ = SLABS["o4_1"]
km = 5.0 * bR; kmax = kap_of_k(km, km); tau_hi = 0.58

for zi, (fL, fR, c0v, sh) in enumerate(zspecs):
    psL, psR, d_ps = build_lin_M_zone(bR, km, fL, fR, g_fit, deg=5, tau_hi=tau_hi, reg_M=0.001, extra_shift=sh)
    kL, kR = fL*kmax, fR*kmax; inv_dk = 1.0/(kR - kL)
    worst_def = -1e9; worst_pt = None
    # Scan FULL 2D (k1, k2) grid inside zone zi at g_tgt (the ACTUAL target!) and g_fit!
    ks = np.linspace(0.0, km, 17)
    for k1 in ks:
        for k2 in ks:
            if k2 < k1: continue
            kp = kap_of_k(float(k1), float(k2))
            if kp < kL - 1e-9 or kp > kR + 1e-9: continue
            t_ = min(1.0, max(0.0, (kp - kL)*inv_dk))
            ps_t = [psL[j] + t_*d_ps[j] for j in range(4)]
            for th in (0.02, 0.5, 1.0, 1.5, 2.0, 2.5, math.pi - 0.02):
                x, s = math.cos(th), math.sin(th); r2 = s*s
                res = _local_fixed_gam(bR, float(k1), float(k2), float(th), g_tgt, tau_hi=tau_hi)
                M0_ex = res[0]@res[0].T; c_ex = 2.0*float(res[1][0,0]**2)
                a_p, b_p, c_p, d_p = [float(np.polyval(ps_t[j], x)) for j in range(4)]
                M0_p = np.array([[a_p, b_p*s], [b_p*s, c_p + d_p*r2]])
                def_v = max(-float(np.linalg.eigvalsh(M0_p - M0_ex)[0]), c_ex - c_p)
                if def_v > worst_def:
                    worst_def = def_v; worst_pt = (round(float(k1),2), round(float(k2),2), round(th,2), round(t_,2))
    print(f"z{zi} [{fL:.2f},{fR:.2f}] @ g_tgt={g_tgt:.5f}: worst_deficit={worst_def:+.5f} at (k1,k2,th,t)={worst_pt}", flush=True)
