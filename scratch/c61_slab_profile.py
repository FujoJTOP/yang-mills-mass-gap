import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, math
import numpy as np
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
from c2attack60_core import kap_of_k
from c2attack61_core import build_lin_M_zone, _poly_abs_bound_on_interval
from c2attack61_verify import SLABS

peak_bytes = 100 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)

bL, bR, g_tgt, g_fit, zspecs, _ = SLABS["o4_1"]
km = 5.0 * bR; kmax = kap_of_k(km, km)
for zi in (1, 2):
    fL, fR, c0v, sh = zspecs[zi]
    psL, psR, d_ps = build_lin_M_zone(bR, km, fL, fR, g_fit, 5, 0.58, 0.001, sh)
    dkap = (fR - fL) * kmax; inv_dk = 1.0 / dkap
    print(f"=== z{zi} [{fL:.2f},{fR:.2f}] 8-point theta profile of TRUE (m_loc, L1p, L2p, L1k) ===", flush=True)
    ga = np.linspace(0.0, math.pi, 33); cg, sg = np.cos(ga), np.sin(ga)
    for si in range(0, 32, 4):
        th = (si + 0.5) * math.pi / 32
        x1 = np.full(33, math.cos(th)); st = math.sin(th); x2 = st*cg; rh = st*sg
        ml, l1p, l2p, l1k = 1e9, 0.0, 0.0, 0.0
        for tv in (0.0, 1.0):
            ps = [psL[j]+tv*d_ps[j] for j in range(4)]
            dp1 = [np.polyder(p,1) for p in ps]; dp2 = [np.polyder(p,2) for p in ps]
            av,bv,cv,dv = [np.polyval(p,x1) for p in ps]
            a1,b1,c1,d1 = [np.polyval(p,x1) for p in dp1]
            a2,b2,c2,d2 = [np.polyval(p,x1) for p in dp2]
            da,db,dc,dd = [np.polyval(p,x1)*inv_dk for p in d_ps]
            M = np.zeros((33,4,4)); M[:,0,0]=av; M[:,0,1]=M[:,1,0]=bv*x2; M[:,0,2]=M[:,2,0]=bv*rh
            M[:,1,1]=cv+dv*x2*x2; M[:,1,2]=M[:,2,1]=dv*x2*rh; M[:,2,2]=cv+dv*rh*rh; M[:,3,3]=cv
            du1 = -x2; du2 = x1
            dM = np.zeros((33,4,4)); dM[:,0,0]=a1*du1; dM[:,0,1]=dM[:,1,0]=b1*du1*x2+bv*du2; dM[:,0,2]=dM[:,2,0]=b1*du1*rh
            dM[:,1,1]=c1*du1+d1*du1*x2*x2+2*dv*x2*du2; dM[:,1,2]=dM[:,2,1]=(d1*du1*x2+dv*du2)*rh; dM[:,2,2]=c1*du1+d1*du1*rh*rh; dM[:,3,3]=c1*du1
            d2M = np.zeros((33,4,4))
            d2M[:,0,0]=a2*du1*du1-a1*x1; d2M[:,0,1]=d2M[:,1,0]=(b2*du1*du1-b1*x1)*x2+2*b1*du1*du2-bv*x2; d2M[:,0,2]=d2M[:,2,0]=(b2*du1*du1-b1*x1)*rh
            d2M[:,1,1]=(c2*du1*du1-c1*x1)+(d2*du1*du1-d1*x1)*x2*x2+4*d1*du1*x2*du2+2*dv*(du2*du2-x2*x2)
            d2M[:,1,2]=d2M[:,2,1]=((d2*du1*du1-d1*x1)*x2+2*d1*du1*du2-dv*x2)*rh; d2M[:,2,2]=(c2*du1*du1-c1*x1)+(d2*du1*du1-d1*x1)*rh*rh; d2M[:,3,3]=(c2*du1*du1-c1*x1)
            DM = np.zeros((33,4,4)); DM[:,0,0]=da; DM[:,0,1]=DM[:,1,0]=db*x2; DM[:,0,2]=DM[:,2,0]=db*rh
            DM[:,1,1]=dc+dd*x2*x2; DM[:,1,2]=DM[:,2,1]=dd*x2*rh; DM[:,2,2]=dc+dd*rh*rh; DM[:,3,3]=dc
            evs = np.linalg.eigvalsh(M); ml = min(ml, float(np.min(evs[:,0])))
            L = np.linalg.cholesky(M); Li = np.linalg.inv(L); Lit = np.swapaxes(Li,1,2)
            l1p = max(l1p, float(np.max(np.abs(np.linalg.eigvalsh(0.5*(Li@dM@Lit+np.swapaxes(Li@dM@Lit,1,2)))))))
            l2p = max(l2p, float(np.max(np.abs(np.linalg.eigvalsh(0.5*(Li@d2M@Lit+np.swapaxes(Li@d2M@Lit,1,2)))))))
            l1k = max(l1k, float(np.max(np.abs(np.linalg.eigvalsh(0.5*(Li@DM@Lit+np.swapaxes(Li@DM@Lit,1,2)))))))
        print(f"  th={th:.2f} (x1={math.cos(th):+.2f}): m_min={ml:.3f}  L1p={l1p:.3f}  L2p={l2p:.3f}  L1k={l1k:.3f}", flush=True)
