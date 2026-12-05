import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, math
import numpy as np
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
from c2attack60_core import kap_of_k, inv_k_eq, inv_k_hi, R_eval, cd_val_d1_d2
from c2attack61_core import (
    build_lin_M_zone, compute_M4_lin_rel_bounds_certified, make_cb_j1_tiers,
    certify_cb4dj1_zone_side, ExactCB4DJ1LinKap, eval_M4c_lin_and_derivs, _fast_iv0123,
    X_FINE_81, H_FINE_81, Z1_s,
)
from c2attack61_verify import SLABS

peak_bytes = 200 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)

bL, bR, gt, gf, zs, _ = SLABS["o4_1"]
km = 5.0 * bR; kmax = kap_of_k(km, km)
psL, psR, dps = build_lin_M_zone(bR, km, 0.0, 0.3, gf, 5, 0.58, 0.001, 0.0)
bnds = compute_M4_lin_rel_bounds_certified(psL, dps, 0.3 * kmax)
z0 = (0.0, 0.3 * kmax, 0.0, psL, dps, bnds)
c0 = certify_cb4dj1_zone_side(bR, km, 0.0, 0.3 * kmax, psL, dps, 0.0, bnds[0])
ts = make_cb_j1_tiers([(0.0, 0.0)])
eng = ExactCB4DJ1LinKap(km, z0, z0, bR, ts, c0, c0)
tr = eng.t3f

b0, b1, k1L, k1R, k2L, k2R, phiL, phiR = (0.61, 0.62, 0.0, 0.08, 0.0, 0.08, 0.0, 0.125)
bc, db = 0.5*(b0+b1), 0.5*(b1-b0); k1c, dk1 = 0.5*(k1L+k1R), 0.5*(k1R-k1L)
k2c, dk2 = 0.5*(k2L+k2R), 0.5*(k2R-k2L); phic, dphi = 0.5*(phiL+phiR), 0.5*(phiR-phiL)
gp_KB = db + b1*dphi + dk1; gpp_KB = 2*db*dphi + b1*dphi*dphi
eta_KB = 0.5*math.exp(gp_KB)*(gpp_KB + gp_KB**2); d1_KB = math.exp(gp_KB) - 1.0
_, _, L1pB, L2pB, L1kB, L2kpB = eng.bndB
dmB = L1pB*dphi + L1kB*dk1
ke1 = inv_k_eq(k1R, km); kh1 = inv_k_hi(k1L, km); u1e = ke1*ke1; tm1h = (km-kh1)**2; u1h = km*kh1
R1_hi = R_eval(0.0, u1e, X_FINE_81); R1_lo = R_eval(tm1h, u1h, X_FINE_81)
dR1 = 0.5*float(np.max(R1_hi - R1_lo)) + (H_FINE_81**2 * u1e**2)/384.0; dR_tot = 2*dR1
PhiC_in = np.exp(k1c*tr.X1_in + 0.5*(R_eval(0.0,u1e,tr.X1_in)+R_eval(tm1h,u1h,tr.X1_in)))
PhiB_o  = np.exp(k2c*tr.X1_o  + 0.5*(R_eval(0.0,u1e,tr.X1_o) +R_eval(tm1h,u1h,tr.X1_o)))
cp, sp = math.cos(phic), math.sin(phic)
RB1_o = cp*tr.X1_o - sp*tr.X2_o; RB2_o = sp*tr.X1_o + cp*tr.X2_o
dot_io = tr.X1_in[:,None]*RB1_o[None,:] + tr.X2_in[:,None]*RB2_o[None,:]
e_io = np.exp(bc*dot_io); I0, I1, I2, I3 = _fast_iv0123(bc*tr.RR_io)
K0 = tr.W_in[:,None]*PhiC_in[:,None]*e_io*I0; K1 = tr.W_in[:,None]*PhiC_in[:,None]*e_io*I1; K2 = tr.W_in[:,None]*PhiC_in[:,None]*e_io*I2
r0 = tr.P0C@K0; r1 = tr.P1C@K1; r2 = tr.p2_vr2@K2
I0v = r0[0]; E1v = np.array([r0[1], r0[2], r1[0], r1[0]], dtype=np.complex128)
E2v = np.empty((4,4,tr.M_o), dtype=np.complex128)
E2v[0,0]=r0[3]; E2v[0,1]=E2v[1,0]=r0[4]; E2v[1,1]=r0[5]; E2v[2,2]=E2v[3,3]=r0[6]
E2v[0,2]=E2v[2,0]=E2v[0,3]=E2v[3,0]=r1[1]; E2v[1,2]=E2v[2,1]=E2v[1,3]=E2v[3,1]=r1[2]; E2v[2,3]=E2v[3,2]=r2
t1_c = (k1c - eng.kCL)*eng.inv_dkC
MB, dMB_p, dMB_k, _ = eval_M4c_lin_and_derivs(eng.psLB, eng.dpsB, t1_c, eng.inv_dkC, tr.X1_o, tr.X2_o, tr.RHO_o, phic, -1.0)
tQ = np.zeros((tr.M_o, 5, 5), dtype=np.complex128)
tQ[:,0,0]=(tr.tau_hi*(1+tr.tau_hi)*tr.invW)*I0v; tQ[:,0,1:]=(tr.tau_hi*tr.invW)*np.einsum("aj,abj->jb",E1v,MB)
tQ[:,1:,0]=(tr.tau_hi*tr.invW)*E1v.conj().T; tQ[:,1:,1:]=I0v[:,None,None]*np.eye(4)[None,:,:]-tr.invW*np.einsum("abj,bcj->jac",E2v,MB)
DM = np.broadcast_to(np.eye(5, dtype=np.complex128), (tr.M_o,5,5)).copy(); DM[:,1:,1:]=np.transpose(MB,(2,0,1))
tQi = np.linalg.inv(tQ); qi = DM@tQi; qi = 0.5*(qi+np.conj(np.swapaxes(qi,1,2)))
E2_j = np.transpose(E2v,(2,0,1))/(1+tr.tau_hi)
L4 = np.linalg.cholesky(0.5*(qi[:,1:,1:]+np.conj(np.swapaxes(qi[:,1:,1:],1,2))))
H_N = np.conj(np.swapaxes(L4,1,2))@E2_j@L4; H_N = 0.5*(H_N+np.conj(np.swapaxes(H_N,1,2)))
rhoMB = 1.0 + float(np.max(np.linalg.eigvalsh(H_N)))
rhoNB = max(0.0, 1.0 - (1+tr.tau_hi)/(eng.bndB[1]*eng.v2m_C))*(rhoMB - 1.0)
r2_MB = 0.5*L2pB*dphi*dphi + L2kpB*dk1*dphi + (dmB*dmB)/(1-dmB)
r1B = d1_KB*(1+2*rhoNB) + (dmB/(1-dmB))*rhoMB
r2B = eta_KB*(1+2*rhoNB) + r2_MB*rhoMB + d1_KB*(dmB/(1-dmB))*rhoMB
f_tube = math.exp(-dR_tot)*(1-(math.exp(2*dR1)-1)*rhoNB)
print(f"rhoMB={rhoMB:.3f} rhoNB={rhoNB:.3f} r1B={r1B:.4f} r2_MB={r2_MB:.4f} r2B={r2B:.4f} f_tube={f_tube:.4f}")
# Check center sv of M0 in each m_glob!
wqB = np.transpose(qi,(1,2,0))*(tr.W_o*PhiB_o)[None,None,:]
cb_c = [cd_val_d1_d2(d, bc) for d in range(tr.J+1)]
cb_1 = [cd_val_d1_d2(d, b1) for d in range(tr.J+1)]
rD2_d = [0.5*(cb_1[d][2]*db*db + 2*d*cb_1[d][1]*db*dphi + d*d*cb_1[d][0]*dphi*dphi) for d in range(tr.J+1)]
for mg in (1, 0, 2, 3):
    ds_all, ph_all, Bb, Bo, CB, rB, Cb, Co, CC, rC = tr.sec_data[mg]
    GB = tr.assemble_gram(Bb, Bo, rB, wqB); LB = np.linalg.cholesky(GB + 1e-11*np.eye(rB))
    lam_v = tr.invW*np.array([cb_c[int(d)][0] for d in ds_all])*np.exp(-1j*ph_all*phic)
    M0 = LB.conj().T @ ((CB.T*lam_v[None,:])@CC.conj()) @ LB
    sv = float(np.linalg.svd(M0, compute_uv=False)[0])
    r2_v = tr.invW*np.array([rD2_d[int(d)] for d in ds_all]); sr2 = np.sqrt(r2_v)
    eps_D2 = float(np.linalg.norm(LB.conj().T@(CB.T*sr2[None,:]),2))**2
    print(f"  m_glob={mg}: sv(M0)={sv:.5f} eps_D2={eps_D2:.5f}")
