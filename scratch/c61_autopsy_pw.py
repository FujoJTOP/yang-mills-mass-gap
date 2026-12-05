import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, time, math
import numpy as np

sys.path.insert(0, os.path.abspath("research/c2attack"))
from c2attack60_core import Z1_s, g1_s, kap_of_k, cd_val_d1_d2
from c2attack61_core import (
    build_lin_M_zone, compute_M4_lin_rel_bounds_certified, PrecomputedArcBounds,
    ExactPW4DJ1LinKap, Z1_arr, psi_arr, g1_signed,
)

t0 = time.time()
peak_bytes = 120 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)

ZSPECS = [(0.00, 0.30, 0.00, 0.000), (0.30, 0.65, 0.30, 0.000), (0.65, 1.00, 0.50, 0.000)]
bL, bR, g_tgt, g_fit = 0.6000, 0.6200, 5.0/6.0 + 0.0004, 0.8355
km = 5.0 * bR; kap_max = kap_of_k(km, km); tau_hi = 0.58

zones = []; atbls = []
for zi, (fL, fR, c0v, ex_sh) in enumerate(ZSPECS):
    psL, psR, d_ps = build_lin_M_zone(bR, km, fL, fR, g_fit, deg=5, tau_hi=tau_hi, reg_M=0.001, extra_shift=ex_sh)
    kL, kR = fL * kap_max, fR * kap_max
    bnds = compute_M4_lin_rel_bounds_certified(psL, d_ps, kR - kL)
    zones.append((kL, kR, c0v, psL, d_ps, bnds))
    atbls.append(PrecomputedArcBounds(psL, psR, d_ps, n_slabs=32))

tp4 = ExactPW4DJ1LinKap(J=4, Nx=16, Ns=14)
tp7 = ExactPW4DJ1LinKap(J=7, Nx=22, Ns=19)

cases = [
    ("z0_mid", 0, tp4, 0.600, 0.620, 0.000, 0.194, 0.775, 0.969, 0.200, 0.300),
    ("z1_d15", 1, tp4, 0.600, 0.610, 1.356, 1.453, 1.453, 1.550, 1.500, 1.531),
    ("z2_d16", 2, tp7, 0.600, 0.610, 1.889, 1.938, 2.906, 3.003, 2.500, 2.519),
    ("z2_hi",  2, tp7, 0.600, 0.610, 2.400, 2.500, 2.800, 2.900, 2.950, 2.975),
]

for name, zi, tp, b0, b1, a1, c1, a2, c2, t0_, t1_ in cases:
    kL, kR, c0v, psL, d_ps, bnds_z = zones[zi]; atbl = atbls[zi]
    bc, db = 0.5*(b0+b1), 0.5*(b1-b0); k1c, d1 = 0.5*(a1+c1), 0.5*(c1-a1)
    k2c, d2 = 0.5*(a2+c2), 0.5*(c2-a2); thc, dth = 0.5*(t0_+t1_), 0.5*(t1_-t0_)
    et, qt, ee = tp.eps_pw_be(b1, c1, c2, g_tgt*tau_hi, db, d1, d2, dth)
    mu = 2.0 - g_tgt - et; lam_hi = g_tgt*tau_hi; c_C = mu/lam_hi - 1.0; kap0 = mu/lam_hi; alpha = 1.0/c_C; kc = kap0/c_C
    sl_12 = 1.0/(mu - 1.0); sl_hi = 1.0/math.sqrt((mu - 1.0)*c_C)
    dkap = kR - kL; inv_dk = 1.0/dkap; kap_c = kap_of_k(k1c, k2c); tc = (kap_c - kL)*inv_dk
    kap_lo = max(kL, kap_of_k(a1, a2)); kap_hi = min(kR, kap_of_k(c1, c2))
    dt_box = max(abs(kap_hi - kap_c), abs(kap_c - kap_lo))*inv_dk
    t_rem2 = ((d1+d2)**2)*(0.125*inv_dk)
    M0c, dM0c_th, dM0_k, c1c, dc1c_th, dc1_k = atbl.eval_center_and_dth(tc, thc)
    (M0c_b0, M0c_b1, M0c_b2), (M1c_b0, M1c_b1, M1c_b2), (D0_b0, D0_b1, D0_b2), (D1_b0, D1_b1, D1_b2) = atbl.query_bounds(tc, t0_, t1_)
    M1c = np.array([[c1c]]); dM1c_th = np.array([[dc1c_th]]); dM1_k = np.array([[dc1_k]])
    M0_dev1 = (M0c_b1 + dt_box*D0_b1)*dth + dt_box*D0_b0
    M0_rem2 = 0.5*(M0c_b2 + dt_box*D0_b2)*dth*dth + dt_box*D0_b1*dth + t_rem2*D0_b0
    M1_dev1 = (M1c_b1 + dt_box*D1_b1)*dth + dt_box*D1_b0
    M1_rem2 = 0.5*(M1c_b2 + dt_box*D1_b2)*dth*dth + dt_box*D1_b1*dth + t_rem2*D1_b0
    g1_U1 = g1_s(c2+b1); g1_U2 = g1_s(c1+b1); g1_C = g1_s(c1+c2); vpp_B = 2*db*dth+b1*dth*dth
    gp_2 = d2+g1_U2*(d1+db+b1*dth); eta_2 = 0.5*math.exp(gp_2)*(g1_U2*vpp_B+gp_2**2)
    gp_1 = d1+g1_U1*(d2+db+b1*dth); eta_1 = 0.5*math.exp(gp_1)*(g1_U1*vpp_B+gp_1**2)
    gp_C = db+b1*dth+g1_C*(d1+d2); eta_C = 0.5*math.exp(gp_C)*(vpp_B+gp_C**2)
    gp_eB = db+b1*dth; eta_eB = 0.5*math.exp(gp_eB)*(vpp_B+gp_eB**2); d1_eB = math.exp(gp_eB)-1.0
    gp_p = gp_C; eta_p = 0.5*math.exp(gp_p)*(vpp_B+0.25*(d1+d2)**2+gp_p**2); d1_p = math.exp(gp_p)-1.0
    cB, sB = math.cos(thc), math.sin(thc); dotB = cB*tp.X1 + sB*tp.X2; dotBp = -sB*tp.X1 + cB*tp.X2
    r2 = np.sqrt(np.maximum(1e-24, k1c*k1c+bc*bc+2*k1c*bc*dotB)); r1 = np.sqrt(np.maximum(1e-24, k2c*k2c+bc*bc+2*k2c*bc*dotB))
    rC = np.sqrt(np.maximum(1e-24, k1c*k1c+k2c*k2c+2*k1c*k2c*tp.X1)); Z1_rC = Z1_arr(rC); eB = np.exp(bc*dotB)
    w2 = tp.W*np.exp(k2c*tp.X1)/Z1_arr(r2); w1 = tp.W*np.exp(k1c*tp.X1)/Z1_arr(r1)
    wC = tp.W*eB/Z1_rC; weB = tp.W*eB; p_raw = weB*Z1_rC; Z_C = float(np.sum(p_raw)); pC = psi_arr(rC)
    dp_raw = [dotB*p_raw, (k1c+k2c*tp.X1)*pC*p_raw, (k2c+k1c*tp.X1)*pC*p_raw, (bc*dotBp)*p_raw]
    deltas = [db, d1, d2, dth]
    cb_c = [cd_val_d1_d2(d, bc) for d in range(tp.J+1)]; cb_hi = [cd_val_d1_d2(d, b1) for d in range(tp.J+1)]
    c1_c = [cd_val_d1_d2(d, k1c) for d in range(tp.J+1)]; c1_hi = [cd_val_d1_d2(d, c1) for d in range(tp.J+1)]
    c2_c = [cd_val_d1_d2(d, k2c) for d in range(tp.J+1)]; c2_hi = [cd_val_d1_d2(d, c2) for d in range(tp.J+1)]
    rb_d = np.array([0.5*(cb_hi[d][2]*db*db + 2*d*cb_hi[d][1]*db*dth + d*d*cb_hi[d][0]*dth*dth) for d in range(tp.J+1)])
    rk1_d = np.array([0.5*(sl_hi*c1_hi[d][2]*d1*d1) for d in range(tp.J+1)])
    rk2_d = np.array([0.5*(sl_hi*c2_hi[d][2]*d2*d2) for d in range(tp.J+1)])
    print(f"\n=== {name} (z{zi}, tc={tc:.3f}, dt_box={dt_box:.4f}, et={et:.4f}, qt={qt:.5f}, eta_1={eta_1:.4f}, eta_2={eta_2:.4f}, eta_C={eta_C:.4f}) ===", flush=True)
    for m in (0, 1):
        Y, ds, q2s, fl = tp.sec[m]; R = len(ds)
        G2_0 = 0.5*((Y.conj()*w2[None,:])@Y.T + ((Y.conj()*w2[None,:])@Y.T).conj().T)
        G1_0 = 0.5*((Y.conj()*w1[None,:])@Y.T + ((Y.conj()*w1[None,:])@Y.T).conj().T)
        GC_0 = 0.5*((Y.conj()*wC[None,:])@Y.T + ((Y.conj()*wC[None,:])@Y.T).conj().T)
        L2 = np.linalg.cholesky(G2_0); L1 = np.linalg.cholesky(G1_0); LC = np.linalg.cholesky(GC_0)
        L2h, L1h = L2.conj().T, L1.conj().T
        M0_p = M0c if m == 0 else M1c; dM_1, R2_M = (M0_dev1, M0_rem2) if m == 0 else (M1_dev1, M1_rem2)
        if m == 0:
            barV = (p_raw @ tp.V_raw0)/Z_C; Vc = tp.V_raw0 - barV[None,:]
            d_barV = [(dp_raw[i]@Vc)/Z_C for i in range(4)]; u1_0 = Y.conj()@weB
        else:
            Vc = tp.V_raw1
        C0 = 0.5*((Vc.T*p_raw[None,:])@Vc + ((Vc.T*p_raw[None,:])@Vc).T); LC0 = np.linalg.cholesky(C0); nC0 = float(np.linalg.norm(C0, 2))
        UV0 = (Y.conj()*weB[None,:])@Vc; S0 = 0.5*(tau_hi*Z_C*M0_p + alpha*(M0_p@C0@M0_p) + (tau_hi*Z_C*M0_p + alpha*(M0_p@C0@M0_p)).T)
        LS = np.linalg.cholesky(S0); LSi = np.linalg.inv(LS); VM0 = UV0@M0_p; Z0 = np.linalg.solve(S0, VM0.conj().T)
        Ge0 = 0.5*((GC_0 - kc*(VM0@Z0)) + (GC_0 - kc*(VM0@Z0)).conj().T); Le = np.linalg.cholesky(Ge0); Lei = np.linalg.inv(Le)
        tZ0 = LSi@VM0.conj().T@Lei.conj().T; ntZ0 = float(np.linalg.svd(tZ0, compute_uv=False)[0])
        n_LeLC = float(np.linalg.svd(Lei@LC, compute_uv=False)[0]); nLSi = float(np.linalg.svd(LSi, compute_uv=False)[0])
        M0_w = M0_p@LSi.T; nM0_w = float(np.linalg.svd(M0_w, compute_uv=False)[0]); nC0_sq = math.sqrt(nC0)
        n_UV0_w = float(np.linalg.svd(Lei@UV0, compute_uv=False)[0])
        d1_UV0_w = d1_eB*n_LeLC*nC0_sq; R2_UV0_w = eta_eB*n_LeLC*nC0_sq
        if m == 0:
            v_l1 = float(np.sum(p_raw*np.linalg.norm(Vc, axis=1)))
            dZC_abs = sum(abs(float(np.sum(dp_raw[i])))*deltas[i] for i in range(4))/Z_C + eta_p
            relg_1 = sum(float(np.linalg.norm(d_barV[i]))*deltas[i] for i in range(4)) + eta_p*(v_l1/Z_C)
            n_dbarV = relg_1/(1.0 - dZC_abs); R2_barV = (eta_p*(v_l1/Z_C) + dZC_abs*relg_1)/(1.0 - dZC_abs)
            n_u1_w = float(np.linalg.norm(Lei@u1_0)); d1_u1_w = d1_eB*n_LeLC*math.sqrt(Z_C)
            d1_UV_w = d1_UV0_w + (n_u1_w + d1_u1_w)*n_dbarV; R2_UV_w = R2_UV0_w + n_u1_w*R2_barV + d1_u1_w*n_dbarV
            dC_mean = Z_C*(1.0 + d1_p)*(n_dbarV*n_dbarV)
        else:
            d1_UV_w = d1_UV0_w; R2_UV_w = R2_UV0_w; dC_mean = 0.0; n_u1_w = 0.0
        L1p_sl, L2p_sl, L1k_sl, L2kp_sl = bnds_z[6]
        s_lo = max(0, min(31, int(math.floor(t0_*(32.0/math.pi))))); s_hi = max(0, min(31, int(math.floor(t1_*(32.0/math.pi)))))
        L1p_m = float(np.max(L1p_sl[s_lo:s_hi+1])); L2p_m = float(np.max(L2p_sl[s_lo:s_hi+1]))
        L1k_m = float(np.max(L1k_sl[s_lo:s_hi+1])); L2kp_m = float(np.max(L2kp_sl[s_lo:s_hi+1]))
        dk_box = dt_box*dkap; eg = math.exp(L1p_m*dth + L1k_m*dk_box); dm_rel = eg - 1.0
        r2M_rel = eg*(0.5*L2p_m*dth*dth + L2kp_m*dk_box*dth + t_rem2*L1k_m*dkap)
        LM0 = np.linalg.cholesky(M0_p); u_M = float(np.linalg.svd(LSi@LM0, compute_uv=False)[0])
        u_MC = float(np.linalg.svd(LSi@M0_p@LC0, compute_uv=False)[0]); u_C = float(np.linalg.svd(LM0.T@LC0, compute_uv=False)[0])
        n_UVM_w = float(np.linalg.svd(Lei@UV0@LM0, compute_uv=False)[0]); n_LM0 = float(np.linalg.svd(LM0, compute_uv=False)[0])
        t_tau = min(tau_hi*Z_C*(nLSi**2)*(R2_M+d1_p*dM_1), tau_hi*Z_C*(u_M**2)*(r2M_rel+d1_p*dm_rel))
        t_c1  = min(2*alpha*nLSi*nM0_w*nC0*(R2_M+d1_p*dM_1), 2*alpha*u_M*u_C*u_MC*(r2M_rel+d1_p*dm_rel))
        t_cm  = min(2*alpha*nLSi*nM0_w*dC_mean*dM_1, 2*alpha*u_M*n_LM0*nM0_w*dC_mean*dm_rel)
        t_c2  = min(alpha*(nLSi**2)*nC0*(1+d1_p)*(dM_1**2), alpha*(u_M**2)*(u_C**2)*(1+d1_p)*(dm_rel**2))
        r2S_w = eta_p + t_tau + t_c1 + t_cm + t_c2
        v_t1 = min(n_UV0_w*nLSi*R2_M, n_UVM_w*u_M*r2M_rel)
        v_t2 = R2_UV_w*nM0_w
        v_t3 = min(d1_UV_w*nLSi*dM_1, d1_UV_w*n_LM0*u_M*dm_rel)
        r2VM_w = v_t1 + v_t2 + v_t3
        eta_eff = eta_C*(n_LeLC**2) + kc*(2*r2VM_w*ntZ0 + (ntZ0**2)*r2S_w)
        # Center margin (H_center = I - M0, NO remainder):
        cb0 = np.array([cb_c[d][0] for d in ds]); c10 = np.array([c1_c[d][0] for d in ds]); c20 = np.array([c2_c[d][0] for d in ds])
        ph = ((-1.0)**m)*np.exp(-1j*q2s*thc); M0 = np.zeros((3*R, 3*R), dtype=np.complex128)
        A12 = sl_12*((L2h*(cb0*ph)[None,:])@L1[fl,:]); A1C = sl_hi*((L2h*c10[None,:])@Le); A2C = sl_hi*((L1h*c20[None,:])@Le)
        M0[:R,R:2*R]=A12; M0[R:2*R,:R]=A12.conj().T; M0[:R,2*R:]=A1C; M0[2*R:,:R]=A1C.conj().T; M0[R:2*R,2*R:]=A2C; M0[2*R:,R:2*R]=A2C.conj().T
        H0 = tp.I3[m] - M0; H0 = 0.5*(H0+H0.conj().T)
        ev0 = np.linalg.eigvalsh(H0)
        lmin_0 = float(ev0[1] if m == 0 else ev0[0])
        # Compare H_base (scalar eta_eff) vs H_base_mat (matrix E_mat):
        srb = np.sqrt(rb_d[ds]); srk1 = np.sqrt(rk1_d[ds]); srk2 = np.sqrt(rk2_d[ds])
        n12 = float(np.linalg.norm(L2h*srb[None,:], 2))*float(np.linalg.norm(srb[:,None]*L1[fl,:], 2))
        n1C = float(np.linalg.norm(L2h*srk1[None,:], 2))*float(np.linalg.norm(srk1[:,None]*Le, 2))
        n2C = float(np.linalg.norm(L1h*srk2[None,:], 2))*float(np.linalg.norm(srk2[:,None]*Le, 2))
        Hb_sc = H0.copy()
        Hb_sc[:R,:R] -= (eta_2+qt+sl_12*n12+n1C)*np.eye(R)
        Hb_sc[R:2*R,R:2*R] -= (eta_1+qt+sl_12*n12+n2C)*np.eye(R)
        Hb_sc[2*R:,2*R:] -= (eta_eff+math.hypot(n1C,n2C))*np.eye(R)
        LeLC = Lei@LC; GC_w = 0.5*(LeLC@LeLC.conj().T + (LeLC@LeLC.conj().T).conj().T)
        tZZ = 0.5*(tZ0.conj().T@tZ0 + (tZ0.conj().T@tZ0).conj().T)
        al2 = max(1e-12, 0.40*ntZ0/max(1e-12, r2VM_w))
        E_mat = eta_C*GC_w + kc*(r2S_w*tZZ + al2*(r2VM_w**2)*np.eye(R) + (1.0/al2)*tZZ)
        Hb_mt = H0.copy()
        Hb_mt[:R,:R] -= (eta_2+qt+sl_12*n12+n1C)*np.eye(R)
        Hb_mt[R:2*R,R:2*R] -= (eta_1+qt+sl_12*n12+n2C)*np.eye(R)
        Hb_mt[2*R:,2*R:] -= (E_mat + math.hypot(n1C,n2C)*np.eye(R))
        if m == 0:
            u0 = np.zeros(3*R, dtype=np.complex128); u0[0]=u0[R]=u0[2*R]=1.0; u0/=np.linalg.norm(u0)
            D0s = M0 + 3.0*tp.I3[0]
            for _ in range(18): u0 = D0s@u0; u0/=np.linalg.norm(u0)
            proj = 20.0*np.outer(u0, u0.conj())
            Hb_sc += proj; Hb_mt += proj
        lmin_sc = float(np.linalg.eigvalsh(0.5*(Hb_sc+Hb_sc.conj().T))[0])
        lmin_mt = float(np.linalg.eigvalsh(0.5*(Hb_mt+Hb_mt.conj().T))[0])
        print(f"  m={m}: lmin_0={lmin_0:+.4f} | lmin_sc={lmin_sc:+.4f} | lmin_mt={lmin_mt:+.4f} | n_LeLC2={n_LeLC**2:.2f} ntZ0={ntZ0:.2f} | "
              f"eta_eff={eta_eff:.4f} [etaC*L2={eta_C*n_LeLC**2:.4f}, 2kc*r2VM*Z={2*kc*r2VM_w*ntZ0:.4f} (v1={v_t1:.4f},v2={v_t2:.4f},v3={v_t3:.4f}), kc*Z2*r2S={kc*ntZ0**2*r2S_w:.4f} (ep={eta_p:.4f},tau={t_tau:.4f},c1={t_c1:.4f},cm={t_cm:.4f},c2={t_c2:.4f})]", flush=True)
