import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, time, math, pickle
import numpy as np

sys.path.insert(0, os.path.abspath("research/c2attack"))
from c2attack60_core import kap_of_k, cd_val_d1_d2, Z1_s
from c2attack61_core import (
    build_lin_M_zone, poly_fingerprint, ExactCB4DJ1LinKap, make_cb_j1_tiers,
    _compute_lin_tube_cb, _fast_iv0123, eval_M4c_lin_and_derivs, _analytic_rhoN_exact,
    _lookup_t_th_slab, _lookup_slab_max_vec,
)

t0 = time.time()
peak_bytes = 220 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)

ZSPECS = [(0.00, 0.30, 0.00, 0.000), (0.30, 0.65, 0.30, 0.000), (0.65, 1.00, 0.50, 0.000)]
bL, bR, g_tgt, g_fit = 0.6000, 0.6200, 5.0/6.0 + 0.0004, 0.8355
km = 5.0 * bR; kap_max = kap_of_k(km, km); tau_hi = 0.58
raw_polys = []; all_ps = []
for zi, (fL, fR, c0v, ex_sh) in enumerate(ZSPECS):
    psL, psR, d_ps = build_lin_M_zone(bR, km, fL, fR, g_fit, deg=5, tau_hi=tau_hi, reg_M=0.001, extra_shift=ex_sh)
    raw_polys.append((fL*kap_max, fR*kap_max, c0v, psL, psR, d_ps)); all_ps.extend([psL, psR])
fp = poly_fingerprint(all_ps)
zones = []; zcerts = {}
for zi, (kL, kR, c0v, psL, psR, d_ps) in enumerate(raw_polys):
    with open(f"research/c2attack/.cache_c61_{fp}_z{zi}.pkl", "rb") as f:
        obj = pickle.load(f)
    zones.append((kL, kR, c0v, psL, d_ps, obj["bnds"])); zcerts[zi] = obj["z_cert"]
cb_tiers = make_cb_j1_tiers([(0.0, 0.3)])
eng = ExactCB4DJ1LinKap(km, zones[0], zones[1], bR, cb_tiers, cert_C=zcerts[0], cert_B=zcerts[1])

# Time 10 calls of check_box_tier on a PASSING box and a FAILING box on t3f and t3:
for label, tr, eq, b0, b1, k1L, k1R, k2L, k2R, p0, p1 in [
    ("t3f PASS", eng.t3f, eng.eq_3f, 0.60, 0.62, 0.20, 0.30, 1.00, 1.08, 2.30, 2.35),
    ("t3f FAIL", eng.t3f, eng.eq_3f, 0.60, 0.62, 0.00, 0.36, 0.72, 1.14, 2.25, 2.45),
    ("t3  PASS", eng.t3,  eng.eq_3,  0.60, 0.62, 0.20, 0.28, 1.00, 1.06, 2.80, 2.83),
    ("t3  FAIL", eng.t3,  eng.eq_3,  0.60, 0.62, 0.00, 0.36, 0.72, 1.14, 2.78, 2.84),
]:
    ts = time.time()
    for _ in range(5):
        res = eng.check_box_tier(tr, eq, b0, b1, k1L, k1R, k2L, k2R, p0, p1, lambda: None)
    dt = (time.time() - ts) / 5.0 * 1000.0
    print(f"{label}: res={res} | {dt:.2f} ms/call", flush=True)

# Detailed breakdown on t3 PASS:
tr = eng.t3; eq = eng.eq_3
b0, b1, k1L, k1R, k2L, k2R, phiL, phiR = 0.60, 0.62, 0.20, 0.28, 1.00, 1.06, 2.80, 2.83
bc=0.5*(b0+b1); db=0.5*(b1-b0); k1c=0.5*(k1L+k1R); dk1=0.5*(k1R-k1L)
k2c=0.5*(k2L+k2R); dk2=0.5*(k2R-k2L); phic=0.5*(phiL+phiR); dphi=0.5*(phiR-phiL)
tims = {}
def tm(name, fn):
    s = time.perf_counter(); r = fn(); tims[name] = (time.perf_counter() - s)*1000.0; return r

dR1, dR1_old, Mxs1, R0_1in, s1_in, R0_1o, s1_o, R0_11d, s1_1d = tm("1_lin_tube1", lambda: _compute_lin_tube_cb(k1L, k1R, km, tr.X1_in, tr.X1_o, tr.X1_1d, n_sub=24))
dR2, dR2_old, Mxs2, R0_2in, s2_in, R0_2o, s2_o, R0_21d, s2_1d = tm("1_lin_tube2", lambda: _compute_lin_tube_cb(k2L, k2R, km, tr.X1_in, tr.X1_o, tr.X1_1d, n_sub=24))

def build_K():
    PhiC_in = np.exp(k1c*tr.X1_in + R0_1in); PhiB_in = np.exp(k2c*tr.X1_in + R0_2in)
    cp, sp = math.cos(phic), math.sin(phic)
    RB1_o = cp*tr.X1_o - sp*tr.X2_o; RB2_o = sp*tr.X1_o + cp*tr.X2_o
    RB1_in = cp*tr.X1_in - sp*tr.X2_in; RB2_in = sp*tr.X1_in + cp*tr.X2_in
    dot_io = tr.X1_in[:,None]*RB1_o[None,:] + tr.X2_in[:,None]*RB2_o[None,:]
    dot_oi = tr.X1_o[:,None]*RB1_in[None,:] + tr.X2_o[:,None]*RB2_in[None,:]
    e_io = np.exp(bc*dot_io); e_oi = np.exp(bc*dot_oi)
    I0_io, I1_io, I2_io, I3_io = _fast_iv0123(bc * tr.RR_io)
    K0_C = tr.W_in[:,None]*PhiC_in[:,None]*e_io*I0_io; K1_C = tr.W_in[:,None]*PhiC_in[:,None]*e_io*I1_io; K2_C = tr.W_in[:,None]*PhiC_in[:,None]*e_io*I2_io
    K0_B = tr.W_in[None,:]*PhiB_in[None,:]*e_oi*I0_io.T; K1_B = tr.W_in[None,:]*PhiB_in[None,:]*e_oi*I1_io.T; K2_B = tr.W_in[None,:]*PhiB_in[None,:]*e_oi*I2_io.T
    return K0_C, K1_C, K2_C, K0_B, K1_B, K2_B
K0_C, K1_C, K2_C, K0_B, K1_B, K2_B = tm("2_build_K", build_K)

t1_c = (k1c - eng.kCL)*eng.inv_dkC; t2_c = (k2c - eng.kBL)*eng.inv_dkB
MB, dMB_p, dMB_k, psB_cur = tm("3_eval_M", lambda: eval_M4c_lin_and_derivs(eng.psLB, eng.dpsB, t1_c, eng.inv_dkC, tr.X1_o, tr.X2_o, tr.RHO_o, phic, -1.0))
MC, dMC_p, dMC_k, psC_cur = eval_M4c_lin_and_derivs(eng.psLC, eng.dpsC, t2_c, eng.inv_dkB, tr.X1_o, tr.X2_o, tr.RHO_o, phic, +1.0)
def mom_and_solve():
    r0 = tr.P0C @ K0_C; r1 = tr.P1C @ K1_C; r2 = tr.p2_vr2 @ K2_C
    I0v = r0[0]; E1v = np.vstack([r0[1], r0[2], r1[0], r1[0]])
    E2v = np.empty((4, 4, tr.M_o))
    E2v[0,0]=r0[3]; E2v[0,1]=E2v[1,0]=r0[4]; E2v[1,1]=r0[5]; E2v[2,2]=E2v[3,3]=r0[6]
    E2v[0,2]=E2v[2,0]=E2v[0,3]=E2v[3,0]=r1[1]; E2v[1,2]=E2v[2,1]=E2v[1,3]=E2v[3,1]=r1[2]; E2v[2,3]=E2v[3,2]=r2
    M4_j = np.transpose(MB, (2,0,1)); E1_j = E1v.T; E2_j = np.transpose(E2v, (2,0,1))
    tQ = np.zeros((tr.M_o, 5, 5))
    tQ[:,0,0]=(tr.tau_hi*(1+tr.tau_hi)*tr.invW)*I0v; tQ[:,0,1:]=(tr.tau_hi*tr.invW)*(E1_j[:,None,:]@M4_j)[:,0,:]; tQ[:,1:,0]=(tr.tau_hi*tr.invW)*E1_j
    tQ[:,1:,1:]=I0v[:,None,None]*np.eye(4)[None,:,:]-tr.invW*(E2_j@M4_j)
    DM = np.broadcast_to(np.eye(5), (tr.M_o, 5, 5)).copy(); DM[:,1:,1:]=M4_j
    tQi = np.linalg.inv(tQ); qi = DM@tQi; qi=0.5*(qi+np.swapaxes(qi,1,2))
    L4 = np.linalg.cholesky(0.5*(qi[:,1:,1:]+np.swapaxes(qi[:,1:,1:],1,2)))
    H_N = (np.swapaxes(L4,1,2)@(E2_j/(1+tr.tau_hi)))@L4; H_N=0.5*(H_N+np.swapaxes(H_N,1,2))
    np.linalg.eigvalsh(H_N)
    return qi
qiB = tm("4_mom+solve(1side)", mom_and_solve)
tm("5_rhoN_exact(1side)", lambda: _analytic_rhoN_exact(tr, psB_cur, phic, K0_C, K1_C, K2_C, qiB, -1.0, True, return_vec=True))

wqB = np.transpose(qiB, (1,2,0)) * tr.W_o[None,None,:]
wq_stk = np.stack([wqB]*4, axis=0)
def time_grams():
    for m_g in (1, 0, 2, 3):
        ds_all, ph_all, Bb, Bo, CB, rB, Cb, Co, CC, rC = tr.sec_data[m_g]
        tr.assemble_gram_batch(Bb, Bo, rB, wq_stk)
tm("6_assemble_gram_4x4m(1side)", time_grams)

for k, v in tims.items():
    print(f"  {k:28s}: {v:.2f} ms", flush=True)
