import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, time, math
import numpy as np
from scipy.special import iv

sys.path.insert(0, os.path.abspath("research/c2attack"))
from c2attack60_core import Z1_s, g1_s, kap_of_k, inv_k_eq, inv_k_hi, R_eval, cd_val_d1_d2
from c2attack61_core import (
    make_s3_grid, build_lin_M_zone, compute_M4_lin_rel_bounds_certified, eval_M4c_lin_and_derivs,
    eval_M_2d_d0123, PrecomputedArcBounds, _compute_lin_tube_cb, _lookup_slab_max_vec,
    ExactPW4DJ1LinKap, CB4DJ1Tier, ExactCB4DJ1LinKap, make_pw_j1_tiers, Z1_arr, psi_arr, g1_signed,
)

t0 = time.time()
peak_bytes = 220 * 1024 * 1024
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)

def guard():
    if time.time() - t0 > 120.0:
        raise SystemExit(3)

ZSPECS_DEFAULT = [(0.00, 0.30, 0.00, 0.000), (0.30, 0.65, 0.30, 0.000), (0.65, 1.00, 0.50, 0.000)]
bL, bR, g_tgt, g_fit = 0.6000, 0.6200, 5.0/6.0 + 0.0004, 0.8355
km = 5.0 * bR; kap_max = kap_of_k(km, km); tau_hi = 0.58

zones = []; atbls = []
for zi, (fL, fR, c0v, ex_sh) in enumerate(ZSPECS_DEFAULT):
    psL, psR, d_ps = build_lin_M_zone(bR, km, fL, fR, g_fit, deg=5, tau_hi=tau_hi, reg_M=0.001, extra_shift=ex_sh)
    kL, kR = fL * kap_max, fR * kap_max
    bnds = compute_M4_lin_rel_bounds_certified(psL, d_ps, kR - kL)
    zones.append((kL, kR, c0v, psL, d_ps, bnds))
    atbls.append(PrecomputedArcBounds(psL, psR, d_ps, n_slabs=32))
print(f"Setup done in {time.time()-t0:.1f}s", flush=True)

# ==============================================================================
# PART 1: SOUNDNESS CHECKS FOR NEW CB4D LINEAR-TUBE + 32-SLAB GRONWALL-COSH
#         AND NEW PW4D ZERO-CLAMP + 32-SLAB M0-RELATIVE BOUND!
# ==============================================================================
print("\n=== [SOUND-1] CB4D LINEAR-TUBE + 32-SLAB GRONWALL-COSH RANDOM-POINT CHECK ===", flush=True)
rng = np.random.default_rng(12345)
X1_t = np.linspace(-1.0, 1.0, 41)
tube_viol = 0; max_tube_rat = 0.0
for zi, (kL, kR, _, _, _, _) in enumerate(zones):
    for _ in range(15):
        a = float(rng.uniform(kL, kR - 0.05))
        b = min(kR, a + float(rng.uniform(0.02, 0.35)))
        kc = 0.5*(a+b)
        dR, dR_old, Mxs, R0, s, _, _, _, _ = _compute_lin_tube_cb(a, b, km, X1_t, X1_t, X1_t, n_sub=24)
        assert Mxs >= float(np.max(np.abs(X1_t + s))) - 1e-13
        for kv in np.linspace(a, b, 9):
            ke = inv_k_eq(float(kv), km); kh = inv_k_hi(float(kv), km)
            R_eq = R_eval(0.0, ke*ke, X1_t); R_hi = R_eval((km-kh)**2, km*kh, X1_t)
            L_val = R0 + (float(kv) - kc)*s
            err_true = max(float(np.max(np.abs(R_eq - L_val))), float(np.max(np.abs(R_hi - L_val))))
            max_tube_rat = max(max_tube_rat, err_true / max(1e-15, dR))
            if err_true > dR + 1e-12:
                tube_viol += 1
print(f"  Linear-tube: viol={tube_viol}, max(true_err/dR)={max_tube_rat:.4f} (must be <= 1.0)", flush=True)
assert tube_viol == 0

# Check 32-slab Gronwall-cosh M^{-1} remainder on all 3 zones:
X1o, X2o, RHOo, _ = make_s3_grid(12, 10)
m_inv_viol = 0; max_minv_rat = 0.0
for zi, (kL, kR, c0v, psL, d_ps, bnds) in enumerate(zones):
    inv_dk = 1.0 / (kR - kL)
    for phic in (0.4, 1.8, 2.95):
        dphi = 0.04; dk = 0.04; kc = 0.5*(kL + kR)
        tc = (kc - kL)*inv_dk
        cp, sp = math.cos(phic), math.sin(phic)
        Mc, dMp, dMk, _ = eval_M4c_lin_and_derivs(psL, d_ps, tc, inv_dk, X1o, X2o, RHOo, phic, -1.0)
        th_j = np.arccos(np.clip(cp*X1o - sp*X2o, -1.0, 1.0))
        L1p_j = _lookup_slab_max_vec(bnds[6][0], th_j, dphi)
        L2p_j = _lookup_slab_max_vec(bnds[6][1], th_j, dphi)
        L1k_j = _lookup_slab_max_vec(bnds[6][2], th_j, dphi)
        L2kp_j = _lookup_slab_max_vec(bnds[6][3], th_j, dphi)
        al_j = L1p_j*dphi + L1k_j*dk; e_al = np.exp(al_j)
        r2_bnd = e_al*(0.5*L2p_j*dphi*dphi + L2kp_j*dk*dphi) + (e_al + 1.0/e_al - 2.0)
        Mc_j = np.transpose(Mc, (2, 0, 1))
        dMp_j = np.transpose(dMp, (2, 0, 1)); dMk_j = np.transpose(dMk, (2, 0, 1))
        Mci_j = np.linalg.inv(Mc_j)
        Lm_j = np.linalg.cholesky(Mc_j)  # M_c = Lm Lm^T => M_c^{1/2} sym via Lm^T (M^{-1} - ...) Lm!
        for dp_s, dk_s in [(+dphi, +dk), (+dphi, -dk), (-dphi, +dk), (-dphi, -dk), (0.3*dphi, -0.7*dk)]:
            Mp, _, _, _ = eval_M4c_lin_and_derivs(psL, d_ps, tc + dk_s*inv_dk, inv_dk, X1o, X2o, RHOo, phic + dp_s, -1.0)
            Mpi_j = np.linalg.inv(np.transpose(Mp, (2, 0, 1)))
            d1_Mi = -Mci_j @ (dp_s*dMp_j + dk_s*dMk_j) @ Mci_j
            rem = Mpi_j - Mci_j - d1_Mi
            scaled = np.swapaxes(Lm_j, 1, 2) @ rem @ Lm_j
            scaled = 0.5*(scaled + np.swapaxes(scaled, 1, 2))
            nrm = np.max(np.abs(np.linalg.eigvalsh(scaled)), axis=1)
            rat = float(np.max(nrm / np.maximum(1e-15, r2_bnd)))
            max_minv_rat = max(max_minv_rat, rat)
            if float(np.max(nrm - r2_bnd)) > 1e-11:
                m_inv_viol += 1
print(f"  32-slab Gronwall-cosh M^-1 rem: viol={m_inv_viol}, max(true/bnd)={max_minv_rat:.4f} (must be <= 1.0)", flush=True)
assert m_inv_viol == 0

# Check PW4D zero-clamp + 32-slab M0-relative Geff upper bound (including tc < 0 and tc > 1 boundary boxes!):
print("\n=== [SOUND-2] PW4D ZERO-CLAMP + 32-SLAB M0-RELATIVE Geff RANDOM-POINT CHECK ===", flush=True)
tp_chk = ExactPW4DJ1LinKap(J=4, Nx=16, Ns=14)
pw_viol = 0; pw_pts = 0; max_pw_rat = 0.0
test_boxes = [
    (0, 0.60, 0.62, 0.40, 0.55, 0.70, 0.85, 0.50, 0.62),  # interior z0
    (0, 0.60, 0.62, 0.80, 0.96, 1.30, 1.46, 2.20, 2.30),  # boundary z0 (tc > 1 possible!)
    (1, 0.60, 0.62, 0.90, 1.06, 1.40, 1.56, 2.40, 2.50),  # boundary z1 (tc < 0 possible!)
    (2, 0.60, 0.62, 2.10, 2.26, 2.50, 2.66, 2.75, 2.83),  # z2 high-theta
]
for zi, b0, b1, a1, c1, a2, c2, t0_, t1_ in test_boxes:
    kL, kR, c0v, psL, d_ps, bnds_z = zones[zi]
    atbl = atbls[zi]
    bc, db = 0.5*(b0+b1), 0.5*(b1-b0); k1c, d1 = 0.5*(a1+c1), 0.5*(c1-a1)
    k2c, d2 = 0.5*(a2+c2), 0.5*(c2-a2); thc, dth = 0.5*(t0_+t1_), 0.5*(t1_-t0_)
    mu = 2.0 - g_tgt; lam_hi = g_tgt*tau_hi; c_C = mu/lam_hi - 1.0; kap0 = mu/lam_hi; alpha = 1.0/c_C; kc = kap0/c_C
    dkap = kR - kL; inv_dk = 1.0/dkap; kap_c = kap_of_k(k1c, k2c)
    tc = (kap_c - kL)*inv_dk; tc_in = (0.0 <= tc <= 1.0)
    kap_lo = max(kL, kap_of_k(a1, a2)); kap_hi = min(kR, kap_of_k(c1, c2))
    dt_box = max(abs(kap_hi - kap_c), abs(kap_c - kap_lo))*inv_dk
    dt_dk1 = 0.5*(g1_signed(k1c+k2c) - g1_signed(k1c-k2c))*inv_dk
    dt_dk2 = 0.5*(g1_signed(k1c+k2c) + g1_signed(k1c-k2c))*inv_dk
    t_rem2 = ((d1+d2)**2)*(0.125*inv_dk)
    M0c, dM0c_th, dM0_k, c1c, dc1c_th, dc1_k = atbl.eval_center_and_dth(tc, thc)
    (M0c_b0, M0c_b1, M0c_b2), (M1c_b0, M1c_b1, M1c_b2), (D0_b0, D0_b1, D0_b2), (D1_b0, D1_b1, D1_b2) = atbl.query_bounds(tc, t0_, t1_)
    M1c = np.array([[c1c]]); dM1c_th = np.array([[dc1c_th]]); dM1_k = np.array([[dc1_k]])
    M0_dev1 = (M0c_b1 + dt_box*D0_b1)*dth + dt_box*D0_b0
    M0_rem2 = 0.5*(M0c_b2 + dt_box*D0_b2)*dth*dth + dt_box*D0_b1*dth + t_rem2*D0_b0
    M1_dev1 = (M1c_b1 + dt_box*D1_b1)*dth + dt_box*D1_b0
    M1_rem2 = 0.5*(M1c_b2 + dt_box*D1_b2)*dth*dth + dt_box*D1_b1*dth + t_rem2*D1_b0
    vpp_B = 2.0*db*dth + b1*dth*dth; g1_C = g1_s(c1+c2)
    gp_C = db + b1*dth + g1_C*(d1+d2); eta_C = 0.5*math.exp(gp_C)*(vpp_B + gp_C**2)
    gp_eB = db + b1*dth; eta_eB = 0.5*math.exp(gp_eB)*(vpp_B + gp_eB**2); d1_eB = math.exp(gp_eB) - 1.0
    gp_p = gp_C; eta_p = 0.5*math.exp(gp_p)*(vpp_B + 0.25*(d1+d2)**2 + gp_p**2); d1_p = math.exp(gp_p) - 1.0
    def eval_Geff(bv, k1v, k2v, thv, m):
        Y = tp_chk.sec[m][0]; cB, sB = math.cos(thv), math.sin(thv); dotB = cB*tp_chk.X1 + sB*tp_chk.X2
        rC = np.sqrt(np.maximum(1e-24, k1v*k1v+k2v*k2v+2*k1v*k2v*tp_chk.X1)); Z1_rC = Z1_arr(rC); eB = np.exp(bv*dotB)
        wC = tp_chk.W*eB/Z1_rC; weB = tp_chk.W*eB; p_raw = weB*Z1_rC; Z_C = float(np.sum(p_raw))
        GC = (Y.conj()*wC[None,:])@Y.T; GC = 0.5*(GC+GC.conj().T)
        tv = (kap_of_k(k1v, k2v) - kL)*inv_dk
        M0v, _, _, c1v, _, _ = atbl.eval_center_and_dth(tv, thv)
        Mp = M0v if m == 0 else np.array([[c1v]])
        Vc = (tp_chk.V_raw0 - ((p_raw @ tp_chk.V_raw0)/Z_C)[None,:]) if m == 0 else tp_chk.V_raw1
        C0 = (Vc.T*p_raw[None,:])@Vc; C0 = 0.5*(C0+C0.T)
        UV = (Y.conj()*weB[None,:])@Vc; S = tau_hi*Z_C*Mp + alpha*(Mp@C0@Mp); S = 0.5*(S+S.T)
        VM = UV@Mp; Ge = GC - kc*(VM@np.linalg.solve(S, VM.conj().T))
        return 0.5*(Ge+Ge.conj().T)
    cB, sB = math.cos(thc), math.sin(thc); dotB = cB*tp_chk.X1 + sB*tp_chk.X2; dotBp = -sB*tp_chk.X1 + cB*tp_chk.X2
    rC = np.sqrt(np.maximum(1e-24, k1c*k1c+k2c*k2c+2*k1c*k2c*tp_chk.X1)); Z1_rC = Z1_arr(rC); eB = np.exp(bc*dotB)
    wC = tp_chk.W*eB/Z1_rC; weB = tp_chk.W*eB; p_raw = weB*Z1_rC; Z_C = float(np.sum(p_raw)); pC = psi_arr(rC)
    dwC = [dotB*wC, -(k1c+k2c*tp_chk.X1)*pC*wC, -(k2c+k1c*tp_chk.X1)*pC*wC, (bc*dotBp)*wC]
    dp_raw = [dotB*p_raw, (k1c+k2c*tp_chk.X1)*pC*p_raw, (k2c+k1c*tp_chk.X1)*pC*p_raw, (bc*dotBp)*p_raw]
    deB = [dotB*weB, None, None, (bc*dotBp)*weB]; deltas = [db, d1, d2, dth]
    for m in (0, 1):
        Y = tp_chk.sec[m][0]; GC_0 = (Y.conj()*wC[None,:])@Y.T; GC_0 = 0.5*(GC_0+GC_0.conj().T); LC = np.linalg.cholesky(GC_0)
        M0_p = M0c if m == 0 else M1c; dM_1, R2_M = (M0_dev1, M0_rem2) if m == 0 else (M1_dev1, M1_rem2)
        dM_list = [None, dt_dk1*(dM0_k if m==0 else dM1_k), dt_dk2*(dM0_k if m==0 else dM1_k), dM0c_th if m==0 else dM1c_th]
        if m == 0:
            barV = (p_raw @ tp_chk.V_raw0)/Z_C; Vc = tp_chk.V_raw0 - barV[None,:]
            d_barV = [(dp_raw[i] @ Vc)/Z_C for i in range(4)]; u1_0 = Y.conj()@weB
        else:
            Vc = tp_chk.V_raw1
        C0 = (Vc.T*p_raw[None,:])@Vc; C0 = 0.5*(C0+C0.T); LC0 = np.linalg.cholesky(C0); nC0 = float(np.linalg.norm(C0, 2))
        UV0 = (Y.conj()*weB[None,:])@Vc; S0 = tau_hi*Z_C*M0_p + alpha*(M0_p@C0@M0_p); S0 = 0.5*(S0+S0.T)
        LS = np.linalg.cholesky(S0); LSi = np.linalg.inv(LS); VM0 = UV0@M0_p; Z0 = np.linalg.solve(S0, VM0.conj().T)
        Ge0 = 0.5*((GC_0 - kc*(VM0@Z0)) + (GC_0 - kc*(VM0@Z0)).conj().T)
        Le = np.linalg.cholesky(Ge0); Lei = np.linalg.inv(Le)
        dGe = []
        for i in range(4):
            dGC_i = (Y.conj()*dwC[i][None,:])@Y.T; dZC_i = float(np.sum(dp_raw[i]))
            dC0_i = (Vc.T*dp_raw[i][None,:])@Vc; dC0_i = 0.5*(dC0_i+dC0_i.T); dM_i = dM_list[i]
            dS_i = tau_hi*(dZC_i*M0_p + (Z_C*dM_i if dM_i is not None else 0.0)) + alpha*(M0_p@dC0_i@M0_p + (dM_i@C0@M0_p + M0_p@C0@dM_i if dM_i is not None else 0.0))
            dUV_i = ((Y.conj()*deB[i][None,:])@Vc) if deB[i] is not None else np.zeros_like(UV0)
            if m == 0: dUV_i = dUV_i - np.outer(u1_0, d_barV[i])
            dVM_i = dUV_i@M0_p + (UV0@dM_i if dM_i is not None else 0.0)
            g_ = dGC_i - kc*(dVM_i@Z0 + Z0.conj().T@dVM_i.conj().T - Z0.conj().T@dS_i@Z0)
            dGe.append(0.5*(g_+g_.conj().T))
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
            d1_UV_w = d1_UV0_w; R2_UV_w = R2_UV0_w; dC_mean = 0.0
        r2S_abs = eta_p + tau_hi*Z_C*(nLSi**2)*(R2_M + d1_p*dM_1) + 2*alpha*nLSi*nM0_w*(nC0*(R2_M+d1_p*dM_1) + dC_mean*dM_1) + alpha*(nLSi**2)*nC0*(1+d1_p)*(dM_1**2)
        r2VM_abs = n_UV0_w*nLSi*R2_M + R2_UV_w*nM0_w + d1_UV_w*nLSi*dM_1
        if tc_in:
            L1p_sl, L2p_sl, L1k_sl, L2kp_sl = bnds_z[6]
            s_lo = max(0, min(31, int(math.floor(t0_*(32.0/math.pi))))); s_hi = max(0, min(31, int(math.floor(t1_*(32.0/math.pi)))))
            L1p_m = float(np.max(L1p_sl[s_lo:s_hi+1])); L2p_m = float(np.max(L2p_sl[s_lo:s_hi+1]))
            L1k_m = float(np.max(L1k_sl[s_lo:s_hi+1])); L2kp_m = float(np.max(L2kp_sl[s_lo:s_hi+1]))
            dk_box = dt_box*dkap; eg = math.exp(L1p_m*dth + L1k_m*dk_box); dm_rel = eg - 1.0
            r2M_rel = eg*(0.5*L2p_m*dth*dth + L2kp_m*dk_box*dth + t_rem2*L1k_m*dkap)
            LM0 = np.linalg.cholesky(M0_p); u_M = float(np.linalg.svd(LSi@LM0, compute_uv=False)[0])
            u_MC = float(np.linalg.svd(LSi@M0_p@LC0, compute_uv=False)[0]); u_C = float(np.linalg.svd(LM0.T@LC0, compute_uv=False)[0])
            n_UVM_w = float(np.linalg.svd(Lei@UV0@LM0, compute_uv=False)[0]); n_LM0 = float(np.linalg.svd(LM0, compute_uv=False)[0])
            r2S_w = eta_p + min(tau_hi*Z_C*(nLSi**2)*(R2_M+d1_p*dM_1), tau_hi*Z_C*(u_M**2)*(r2M_rel+d1_p*dm_rel)) \
                  + min(2*alpha*nLSi*nM0_w*nC0*(R2_M+d1_p*dM_1), 2*alpha*u_M*u_C*u_MC*(r2M_rel+d1_p*dm_rel)) \
                  + min(2*alpha*nLSi*nM0_w*dC_mean*dM_1, 2*alpha*u_M*n_LM0*nM0_w*dC_mean*dm_rel) \
                  + min(alpha*(nLSi**2)*nC0*(1+d1_p)*(dM_1**2), alpha*(u_M**2)*(u_C**2)*(1+d1_p)*(dm_rel**2))
            r2VM_w = min(n_UV0_w*nLSi*R2_M, n_UVM_w*u_M*r2M_rel) + R2_UV_w*nM0_w + min(d1_UV_w*nLSi*dM_1, d1_UV_w*n_LM0*u_M*dm_rel)
        else:
            r2S_w = r2S_abs; r2VM_w = r2VM_abs
        eta_eff = eta_C*(n_LeLC**2) + kc*(2.0*r2VM_w*ntZ0 + (ntZ0**2)*r2S_w)
        # Also test MATRIX E_eff bound (for potential PW4D speedup!):
        LeLC = Lei @ LC
        GC_w = LeLC @ LeLC.conj().T; GC_w = 0.5*(GC_w + GC_w.conj().T)
        tZZ = tZ0.conj().T @ tZ0; tZZ = 0.5*(tZZ + tZZ.conj().T)
        # Optimal AM-GM: 2*kc*r2VM_w*ntZ0 vs kc*(al2 * r2VM_w^2 * I + (1/al2) * tZZ) with al2 = 0.35*ntZ0/max(1e-12,r2VM_w)!
        al2 = max(1e-12, 0.40 * ntZ0 / max(1e-12, r2VM_w))
        E_mat = eta_C*GC_w + kc*(r2S_w*tZZ + al2*(r2VM_w*r2VM_w)*np.eye(Ge0.shape[0]) + (1.0/al2)*tZZ)
        E_mat = 0.5*(E_mat + E_mat.conj().T)
        for _ in range(15):
            bv = float(rng.uniform(b0, b1)); k1v = float(rng.uniform(a1, c1))
            k2v = float(rng.uniform(a2, c2)); thv = float(rng.uniform(t0_, t1_))
            kv_kap = kap_of_k(k1v, k2v)
            if kv_kap < kL - 1e-12 or kv_kap > kR + 1e-12: continue
            pw_pts += 1
            Gep = eval_Geff(bv, k1v, k2v, thv, m)
            d1_Ge = (bv-bc)*dGe[0] + (k1v-k1c)*dGe[1] + (k2v-k2c)*dGe[2] + (thv-thc)*dGe[3]
            rem_w = Lei @ (Gep - Ge0 - d1_Ge) @ Lei.conj().T; rem_w = 0.5*(rem_w + rem_w.conj().T)
            lam_top = float(np.linalg.eigvalsh(rem_w)[-1])
            lam_mat = float(np.linalg.eigvalsh(rem_w - E_mat)[-1])
            max_pw_rat = max(max_pw_rat, lam_top / max(1e-15, eta_eff))
            if lam_top > eta_eff + 1e-10 or lam_mat > 1e-10:
                pw_viol += 1
print(f"  PW4D zero-clamp + matrix E_mat: pts={pw_pts}, viol={pw_viol}, max(true/eta_eff)={max_pw_rat:.4f}", flush=True)
assert pw_viol == 0

# ==============================================================================
# PART 2: 4-SECOND TRACE OF PW4D ON z0 [0, 0.8], z1 [1.5, 2.0], z2 [2.5, 2.8]
# ==============================================================================
print("\n=== [DIAG-PW] 4s TRACE OF o4_1 PW4D HOTSPOTS ===", flush=True)
pw_tiers = make_pw_j1_tiers()
def trace_pw_zone(zi, th_lo, th_hi):
    kL, kR, c0v, psL, d_ps, bnds_z = zones[zi]; atbl = atbls[zi]
    for tp in pw_tiers: tp.evals = 0
    ts = time.time(); leaves = 0; max_d = 0; fail_boxes = []
    wt_fac = 1.0 + 0.8 * bnds_z[2]; e_hi_cap = max(0.00035, 0.35*(g_fit - g_tgt))
    def rec(b0, b1, a1, c1, a2, c2, t0_, t1_, depth=0):
        nonlocal leaves, max_d
        if time.time() - ts > 4.0: raise TimeoutError
        if depth > max_d: max_d = depth
        if a1 > c2: return True
        if kap_of_k(c1, c2) < kL - 1e-12 or kap_of_k(a1, a2) > kR + 1e-12: return True
        db_ = 0.5*(b1-b0); d1_ = 0.5*(c1-a1); d2_ = 0.5*(c2-a2); dth_ = 0.5*(t1_-t0_)
        g1_U1 = g1_s(c2+b1); g1_U2 = g1_s(c1+b1); g1_C = g1_s(c1+c2); vpp_B = 2*db_*dth_+b1*dth_*dth_
        gp2 = d2_+g1_U2*(d1_+db_+b1*dth_); gp1 = d1_+g1_U1*(d2_+db_+b1*dth_); gpC = db_+b1*dth_+g1_C*(d1_+d2_)
        eta_mx = max(0.5*math.exp(gp2)*(g1_U2*vpp_B+gp2**2), 0.5*math.exp(gp1)*(g1_U1*vpp_B+gp1**2), 0.5*math.exp(gpC)*(vpp_B+gpC**2))
        if eta_mx <= 0.14:
            e_cap = 0.0025 if t1_ <= 1.80 else (0.0012 if t1_ <= 2.50 else e_hi_cap)
            chosen = None
            for idx_t, tp in enumerate(pw_tiers):
                e_t, q_t, ee_t = tp.eps_pw_be(b1, c1, c2, g_tgt*tau_hi, db_, d1_, d2_, dth_)
                if (e_t <= e_cap or idx_t == len(pw_tiers)-1) and q_t <= 0.015:
                    chosen = (idx_t, tp, e_t, q_t, ee_t); break
            if chosen is not None:
                idx_t, tp, e_t, q_t, ee_t = chosen
                if (c1+c2) < 0.70 and tp.check_4d_m0_fast(b0, b1, a1, c1, a2, c2, t0_, t1_, g_tgt, tau_hi, e_t, q_t):
                    leaves += 1; return True
                if tp.check_4d_j1(b0, b1, a1, c1, a2, c2, t0_, t1_, g_tgt, tau_hi, psL, d_ps, kL, kR, e_t, q_t, ee_t, arc_tbl=atbl, bnds_M=bnds_z):
                    leaves += 1; return True
                if depth >= 14 and len(fail_boxes) < 4:
                    fail_boxes.append((depth, tp.J, e_t, q_t, b0, b1, a1, c1, a2, c2, t0_, t1_))
        if depth >= 26: return False
        wb = 6.0*(b1-b0); w1 = (c1-a1); w2 = (c2-a2); wt = wt_fac*(t1_-t0_)
        mx = max(wb, w1, w2, wt)
        if mx == wb: m=0.5*(b0+b1); return rec(b0,m,a1,c1,a2,c2,t0_,t1_,depth+1) and rec(m,b1,a1,c1,a2,c2,t0_,t1_,depth+1)
        elif mx == w1: m=0.5*(a1+c1); return rec(b0,b1,a1,m,a2,c2,t0_,t1_,depth+1) and rec(b0,b1,m,c1,a2,c2,t0_,t1_,depth+1)
        elif mx == w2: m=0.5*(a2+c2); return rec(b0,b1,a1,c1,a2,m,t0_,t1_,depth+1) and rec(b0,b1,a1,c1,m,c2,t0_,t1_,depth+1)
        else: m=0.5*(t0_+t1_); return rec(b0,b1,a1,c1,a2,c2,t0_,m,depth+1) and rec(b0,b1,a1,c1,a2,c2,m,t1_,depth+1)
    status = "PASS"
    try:
        ok = rec(bL, bR, 0.0, km, 0.0, km, th_lo, th_hi, 0)
        if not ok: status = "FAIL"
    except TimeoutError:
        status = "TIME@4s"
    ev_str = ", ".join(f"J{tp.J}:{tp.evals}" for tp in pw_tiers)
    print(f"  z{zi} th=[{th_lo:.2f},{th_hi:.2f}]: {status} ({time.time()-ts:.2f}s) | leaves={leaves}, max_d={max_d}, evals=({ev_str})", flush=True)
    for fb in fail_boxes[:3]:
        dp, J_, et_, qt_, b0, b1, a1, c1, a2, c2, t0_, t1_ = fb
        print(f"    deep fail d={dp} J={J_} et={et_:.4f} qt={qt_:.4f} b=[{b0:.4f},{b1:.4f}] k1=[{a1:.3f},{c1:.3f}] k2=[{a2:.3f},{c2:.3f}] th=[{t0_:.3f},{t1_:.3f}]", flush=True)

for zi, th_lo, th_hi in [(0, 0.0, 0.8), (1, 1.5, 2.0), (2, 2.5, 2.8)]:
    trace_pw_zone(zi, th_lo, th_hi)
