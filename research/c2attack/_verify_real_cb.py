import math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.special import iv

peak_bytes = 150_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import c2attack61_core as C
from c2attack60_core import kap_of_k, cd_val_d1_d2

bR = 0.6350; km = 5.0 * bR; kap_max = kap_of_k(km, km)
psL0, psR0, dps0 = C.build_lin_M_zone(bR, km, 0.00, 0.40, 0.8344, deg=5, tau_hi=0.58, reg_M=0.001, extra_shift=0.035)
psL1, psR1, dps1 = C.build_lin_M_zone(bR, km, 0.40, 1.00, 0.8344, deg=5, tau_hi=0.58, reg_M=0.001, extra_shift=0.0)
tr_fd = C.CB4DJ1Tier(J=3, Nx_in=10, Ns_in=8, Nx_out=12, Ns_out=10, c0_C=0.00, c0_B=0.50)
kL0, kR0 = 0.00, 0.40 * kap_max; dk0_z = kR0 - kL0
kL1, kR1 = 0.40 * kap_max, 1.00 * kap_max; dk1_z = kR1 - kL1
b_0, k1_cb, k2_cb, phi_0 = 0.625, 0.25*kap_max, 0.75*kap_max, 2.20

PhiC_in = np.exp(k1_cb*tr_fd.X1_in); PhiB_in = np.exp(k2_cb*tr_fd.X1_in)
PhiC_o  = np.exp(k1_cb*tr_fd.X1_o);  PhiB_o  = np.exp(k2_cb*tr_fd.X1_o)
cp, sp = math.cos(phi_0), math.sin(phi_0)
RB1_o = cp*tr_fd.X1_o - sp*tr_fd.X2_o; RB2_o = sp*tr_fd.X1_o + cp*tr_fd.X2_o
RC1_o = cp*tr_fd.X1_o + sp*tr_fd.X2_o; RC2_o = -sp*tr_fd.X1_o + cp*tr_fd.X2_o
e_io   = np.exp((b_0 * tr_fd.X12_in) @ np.vstack([RB1_o, RB2_o]))
e_oi_T = np.exp((b_0 * tr_fd.X12_in) @ np.vstack([RC1_o, RC2_o]))
I0_io, I1_io, I2_io, _ = C._fast_iv0123(b_0 * tr_fd.RR_io)
wC_in = tr_fd.W_in * PhiC_in; wB_in = tr_fd.W_in * PhiB_in
Ke0_C = e_io * I0_io; Ke1_C = e_io * I1_io; Ke2_C = e_io * I2_io
Ke0_B = e_oi_T * I0_io; Ke1_B = e_oi_T * I1_io; Ke2_B = e_oi_T * I2_io

def pack(r0, r1, r2):
    I0v = r0[0]
    E1v = np.empty((4, tr_fd.M_o)); E1v[0]=r0[1]; E1v[1]=r0[2]; E1v[2]=r1[0]; E1v[3]=r1[0]
    E2v = np.empty((4, 4, tr_fd.M_o))
    E2v[0,0]=r0[3]; E2v[0,1]=E2v[1,0]=r0[4]; E2v[1,1]=r0[5]; E2v[2,2]=E2v[3,3]=r0[6]
    E2v[0,2]=E2v[2,0]=E2v[0,3]=E2v[3,0]=r1[1]; E2v[1,2]=E2v[2,1]=E2v[1,3]=E2v[3,1]=r1[2]; E2v[2,3]=E2v[3,2]=r2
    return I0v, E1v, E2v
I0_B, E1_B, E2_B = pack((tr_fd.P0C*wC_in[None,:])@Ke0_C, (tr_fd.P1C*wC_in[None,:])@Ke1_C, (tr_fd.p2_vr2*wC_in)@Ke2_C)
I0_C, E1_C, E2_C = pack((tr_fd.P0B*wB_in[None,:])@Ke0_B, (tr_fd.P1B*wB_in[None,:])@Ke1_B, (tr_fd.p2_vr2*wB_in)@Ke2_B)
MB, _, _, _ = C.eval_M4c_lin_and_derivs(psL0, dps0, (k1_cb-kL0)/dk0_z, 1.0/dk0_z, tr_fd.X1_o, tr_fd.X2_o, tr_fd.RHO_o, phi_0, -1.0)
MC, _, _, _ = C.eval_M4c_lin_and_derivs(psL1, dps1, (k2_cb-kL1)/dk1_z, 1.0/dk1_z, tr_fd.X1_o, tr_fd.X2_o, tr_fd.RHO_o, phi_0, +1.0)
def mk_qi(M4, I0v, E1v, E2v):
    M4j = np.transpose(M4, (2,0,1)); E1j = E1v.T; E2j = np.transpose(E2v, (2,0,1))
    tQ = np.zeros((tr_fd.M_o, 5, 5))
    tQ[:,0,0] = (tr_fd.tau_hi*(1+tr_fd.tau_hi)*tr_fd.invW)*I0v
    tQ[:,0,1:] = (tr_fd.tau_hi*tr_fd.invW)*(E1j[:,None,:]@M4j)[:,0,:]
    tQ[:,1:,0] = (tr_fd.tau_hi*tr_fd.invW)*E1j
    tQ[:,1:,1:] = I0v[:,None,None]*np.eye(4)[None,:,:] - tr_fd.invW*(E2j@M4j)
    DM = np.broadcast_to(np.eye(5), (tr_fd.M_o, 5, 5)).copy(); DM[:,1:,1:] = M4j
    qi = DM @ np.linalg.inv(tQ); return 0.5*(qi + np.swapaxes(qi, 1, 2))
qiB = mk_qi(MB, I0_B, E1_B, E2_B); qiC = mk_qi(MC, I0_C, E1_C, E2_C)
wqB = np.transpose(PhiB_o[:,None,None]*qiB, (1,2,0)) * tr_fd.W_o[None,None,:]
wqC = np.transpose(PhiC_o[:,None,None]*qiC, (1,2,0)) * tr_fd.W_o[None,None,:]
cb_c = [cd_val_d1_d2(d, b_0)[0] for d in range(tr_fd.J + 1)]
M_o = tr_fd.M_o; s5_A = [0,0,0,1,-1]; s5_B = [0,0,0,-1,1]
wig = {ms: C.build_wigner_signed(tr_fd.J, ms, tr_fd.X1_o, tr_fd.X2_o) for ms in range(-tr_fd.J, tr_fd.J + 1)}

for m_g in (0, 1, 2, 3):
    ds_all, ph_all, Bb, Bo, CB, rB, Cb, Co, CC, rC = tr_fd.sec_data[m_g]
    gB, gC = tr_fd.sec_gram[m_g]
    CB_T, CC_c = tr_fd.sec_C_ct[m_g]
    GB = tr_fd.assemble_gram_fast(gB, wqB); GC = tr_fd.assemble_gram_fast(gC, wqC)
    GB_ref = tr_fd.assemble_gram(Bb, Bo, rB, wqB); GC_ref = tr_fd.assemble_gram(Cb, Co, rC, wqC)
    assert float(np.max(np.abs(GB - GB_ref))) < 1e-13 and float(np.max(np.abs(GC - GC_ref))) < 1e-13
    LB = np.linalg.cholesky(GB + 1e-12*np.eye(rB)); LC = np.linalg.cholesky(GC + 1e-12*np.eye(rC))
    lam_v = tr_fd.invW * np.array([cb_c[int(d)] for d in ds_all]) * np.exp(-1j*ph_all*phi_0)
    M0 = LB.T @ ((CB_T * lam_v[None, :]) @ CC_c) @ LC
    s_comp = float(np.linalg.svd(M0, compute_uv=False)[0])
    K_full = np.zeros((5*M_o, 5*M_o), dtype=np.complex128)
    for a in range(5):
        for b_ in range(5):
            m_ab = -(m_g - s5_A[a] + s5_B[b_])
            if abs(m_ab) > tr_fd.J: continue
            Ym, dsm, phm = wig[m_ab]
            if len(dsm) == 0: continue
            lv = tr_fd.invW * np.array([cb_c[int(d)] for d in dsm]) * np.exp(-1j*phm*phi_0)
            K_ab = (Ym.conj().T * lv[None, :]) @ Ym
            K_full[a*M_o:(a+1)*M_o, b_*M_o:(b_+1)*M_o] = tr_fd.FoB[b_][:, None] * K_ab * tr_fd.FoC[a][None, :]
    L_B_full = np.zeros((5*M_o, 5*M_o)); L_C_full = np.zeros((5*M_o, 5*M_o))
    for j_ in range(M_o):
        idx_j = np.arange(5) * M_o + j_
        L_B_full[np.ix_(idx_j, idx_j)] = np.linalg.cholesky(0.5*(wqB[:,:,j_] + wqB[:,:,j_].T))
        L_C_full[np.ix_(idx_j, idx_j)] = np.linalg.cholesky(0.5*(wqC[:,:,j_] + wqC[:,:,j_].T))
    s_dir = float(np.linalg.svd(L_B_full.T @ K_full @ L_C_full, compute_uv=False)[0])
    diff = abs(s_comp - s_dir)
    assert diff < 1e-10, f"m={m_g} diff={diff}"
    print(f"[PASS] m_glob={m_g}: real-basis compressed={s_comp:.10f} == direct_Nystrom={s_dir:.10f} (diff={diff:.2e})", flush=True)
print("EXIT_OK", flush=True)
