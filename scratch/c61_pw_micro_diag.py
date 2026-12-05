import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, math
import numpy as np
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
from c2attack60_core import kap_of_k, Z1_arr, psi_arr, g1_s
from c2attack61_core import (
    build_lin_M_zone, compute_M4_lin_rel_bounds_certified, ExactPW4DJ1LinKap, PrecomputedArcBounds, g1_signed,
)
from c2attack61_verify import SLABS

peak_bytes = 150 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)

bL, bR, g_tgt, g_fit, zspecs, label = SLABS["o4_1"]
km = 5.0 * bR; kmax = kap_of_k(km, km); tau_hi = 0.58
pw = ExactPW4DJ1LinKap(J=5, Nx=20, Ns=16)
mu = 2.0 - g_tgt - 1e-4; lam_hi = g_tgt*tau_hi; c_C = mu/lam_hi - 1.0; kap0 = mu/lam_hi; alpha = 1.0/c_C; kc = kap0/c_C

for zi, box in [(0, (0.61, 0.62, 0.581, 0.775, 0.969, 1.066, 0.0, 0.098)),
                (2, (0.61, 0.62, 2.30, 2.50, 2.50, 2.70, 2.60, 2.80))]:
    fL, fR, c0v, sh = zspecs[zi]
    psL, psR, d_ps = build_lin_M_zone(bR, km, fL, fR, g_fit, 5, tau_hi, 0.001, sh)
    kL, kR = fL*kmax, fR*kmax; dkap = kR - kL; inv_dk = 1.0/dkap
    bnds = compute_M4_lin_rel_bounds_certified(psL, d_ps, dkap)
    arc = PrecomputedArcBounds(psL, psR, d_ps)
    b0, b1, k1L, k1R, k2L, k2R, th0, th1 = box
    bc, db = 0.5*(b0+b1), 0.5*(b1-b0); k1c, d1 = 0.5*(k1L+k1R), 0.5*(k1R-k1L)
    k2c, d2 = 0.5*(k2L+k2R), 0.5*(k2R-k2L); thc, dth = 0.5*(th0+th1), 0.5*(th1-th0)
    kap_c = kap_of_k(k1c, k2c); tc_raw = (kap_c-kL)*inv_dk; tc = min(1.0, max(0.0, tc_raw)); tc_cl = abs(tc_raw-tc)
    dt_box = max(abs(min(kR,kap_of_k(k1R,k2R))-kap_c), abs(kap_c-max(kL,kap_of_k(k1L,k2L))))*inv_dk + tc_cl
    t_rem2 = ((d1+d2)**2)*0.125*inv_dk + tc_cl
    M0c, _, _, c1c, _, _ = arc.eval_center_and_dth(tc, thc)
    (M0c_b0, M0c_b1, M0c_b2), _, (D0_b0, D0_b1, D0_b2), _ = arc.query_bounds(tc, th0, th1)
    M0_dev1 = (M0c_b1 + dt_box*D0_b1)*dth + dt_box*D0_b0
    M0_rem2 = 0.5*(M0c_b2 + dt_box*D0_b2)*dth*dth + dt_box*D0_b1*dth + t_rem2*D0_b0
    g1_C = g1_s(k1R+k2R); vpp_B = 2*db*dth + b1*dth*dth
    gp_C = db + b1*dth + g1_C*(d1+d2); eta_C = 0.5*math.exp(gp_C)*(vpp_B + gp_C**2)
    gp_eB = db + b1*dth; eta_eB = 0.5*math.exp(gp_eB)*(vpp_B + gp_eB**2); d1_eB = math.exp(gp_eB) - 1.0
    gp_p = gp_C; eta_p = 0.5*math.exp(gp_p)*(vpp_B + 0.25*(d1+d2)**2 + gp_p**2); d1_p = math.exp(gp_p) - 1.0
    cB, sB = math.cos(thc), math.sin(thc); dotB = cB*pw.X1 + sB*pw.X2; dotBp = -sB*pw.X1 + cB*pw.X2
    rC = np.sqrt(np.maximum(1e-24, k1c*k1c+k2c*k2c+2*k1c*k2c*pw.X1)); Z1_rC = Z1_arr(rC); eB = np.exp(bc*dotB)
    wC = pw.W*eB/Z1_rC; weB = pw.W*eB; p_raw = weB*Z1_rC; Z_C = float(np.sum(p_raw)); pC = psi_arr(rC)
    dp_raw = [dotB*p_raw, (k1c+k2c*pw.X1)*pC*p_raw, (k2c+k1c*pw.X1)*pC*p_raw, (bc*dotBp)*p_raw]
    Y = pw.sec[0][0]; GC_0 = (Y.conj()*wC[None,:])@Y.T; GC_0 = 0.5*(GC_0+GC_0.conj().T); LC = np.linalg.cholesky(GC_0)
    barV = (p_raw@pw.V_raw0)/Z_C; Vc = pw.V_raw0 - barV[None,:]; d_barV = [(dp_raw[i]@Vc)/Z_C for i in range(4)]
    C0 = (Vc.T*p_raw[None,:])@Vc; C0 = 0.5*(C0+C0.T); nC0 = float(np.linalg.norm(C0, 2)); LC0 = np.linalg.cholesky(C0)
    UV0 = (Y.conj()*weB[None,:])@Vc; S0 = tau_hi*Z_C*M0c + alpha*(M0c@C0@M0c); S0 = 0.5*(S0+S0.T)
    LS = np.linalg.cholesky(S0); LSi = np.linalg.inv(LS); VM0 = UV0@M0c; Z0 = np.linalg.solve(S0, VM0.conj().T)
    Geff_0 = GC_0 - kc*(VM0@Z0); Geff_0 = 0.5*(Geff_0+Geff_0.conj().T); L_eff = np.linalg.cholesky(Geff_0); L_eff_i = np.linalg.inv(L_eff)
    ntZ0 = float(np.linalg.svd(LSi@VM0.conj().T@L_eff_i.conj().T, compute_uv=False)[0])
    n_LeLC = float(np.linalg.svd(L_eff_i@LC, compute_uv=False)[0]); nLSi = float(np.linalg.svd(LSi, compute_uv=False)[0])
    nM0_w = float(np.linalg.svd(M0c@LSi.T, compute_uv=False)[0]); n_UV0_w = float(np.linalg.svd(L_eff_i@UV0, compute_uv=False)[0])
    deltas = [db, d1, d2, dth]
    v_l1 = float(np.sum(p_raw*np.linalg.norm(Vc, axis=1)))
    dZC_abs = sum(abs(float(np.sum(dp_raw[i])))*deltas[i] for i in range(4))/Z_C + eta_p
    relg_1 = sum(float(np.linalg.norm(d_barV[i]))*deltas[i] for i in range(4)) + eta_p*(v_l1/Z_C)
    n_dbarV = relg_1/(1-dZC_abs); R2_barV = (eta_p*(v_l1/Z_C) + dZC_abs*relg_1)/(1-dZC_abs)
    u1_0 = Y.conj()@weB; n_u1_w = float(np.linalg.norm(L_eff_i@u1_0)); d1_u1_w = d1_eB*n_LeLC*math.sqrt(Z_C)
    d1_UV0_w = d1_eB*n_LeLC*math.sqrt(nC0); R2_UV0_w = eta_eB*n_LeLC*math.sqrt(nC0)
    d1_UV_w = d1_UV0_w + (n_u1_w+d1_u1_w)*n_dbarV; R2_UV_w = R2_UV0_w + n_u1_w*R2_barV + d1_u1_w*n_dbarV
    dC_mean = Z_C*(1+d1_p)*n_dbarV**2
    _, _, L1p_m, L2p_m, L1k_m, L2kp_m = bnds
    dk_box = dt_box*dkap; eg = math.exp(L1p_m*dth + L1k_m*dk_box); dm_rel = eg - 1.0
    r2M_rel = eg*(0.5*L2p_m*dth**2 + L2kp_m*dk_box*dth + t_rem2*L1k_m*dkap)
    LM0 = np.linalg.cholesky(M0c); u_M = float(np.linalg.svd(LSi@LM0, compute_uv=False)[0])
    u_MC = float(np.linalg.svd(LSi@M0c@LC0, compute_uv=False)[0]); u_C = float(np.linalg.svd(LM0.T@LC0, compute_uv=False)[0])
    n_UVM_w = float(np.linalg.svd(L_eff_i@UV0@LM0, compute_uv=False)[0]); n_LM0 = float(np.linalg.svd(LM0, compute_uv=False)[0])
    t_tau = min(tau_hi*Z_C*nLSi**2*(M0_rem2+d1_p*M0_dev1), tau_hi*Z_C*u_M**2*(r2M_rel+d1_p*dm_rel))
    t_c1  = min(2*alpha*nLSi*nM0_w*nC0*(M0_rem2+d1_p*M0_dev1), 2*alpha*u_M*u_C*u_MC*(r2M_rel+d1_p*dm_rel))
    t_cm  = min(2*alpha*nLSi*nM0_w*dC_mean*M0_dev1, 2*alpha*u_M*n_LM0*nM0_w*dC_mean*dm_rel)
    t_c2  = min(alpha*nLSi**2*nC0*(1+d1_p)*M0_dev1**2, alpha*u_M**2*u_C**2*(1+d1_p)*dm_rel**2)
    r2S_w = eta_p + t_tau + t_c1 + t_cm + t_c2
    v_t1 = min(n_UV0_w*nLSi*M0_rem2, n_UVM_w*u_M*r2M_rel)
    v_t2 = R2_UV_w*nM0_w
    v_t3 = min(d1_UV_w*nLSi*M0_dev1, d1_UV_w*n_LM0*u_M*dm_rel)
    r2VM_w = v_t1 + v_t2 + v_t3
    eta_eff = eta_C*n_LeLC**2 + kc*(2*r2VM_w*ntZ0 + ntZ0**2*r2S_w)
    print(f"z{zi}: eta_eff={eta_eff:.4f} [eC={eta_C*n_LeLC**2:.4f}, VM={2*kc*r2VM_w*ntZ0:.4f}, S={kc*ntZ0**2*r2S_w:.4f}]")
    print(f"   VM sub: t1(UV*R2M)={v_t1:.4f}, t2(R2UV*M)={v_t2:.4f} [R2_UV0={R2_UV0_w:.4f}, nu1*R2bV={n_u1_w*R2_barV:.4f}, d1u1*nbV={d1_u1_w*n_dbarV:.4f}], t3(dUV*dM)={v_t3:.4f} [d1UV0={d1_UV0_w:.4f}, nu1*nbV={n_u1_w*n_dbarV:.4f}]")
    print(f"   S  sub: eta_p={eta_p:.4f}, t_tau={t_tau:.4f}, t_c1={t_c1:.4f}, t_cm={t_cm:.4f}, t_c2={t_c2:.4f} | nu1={n_u1_w:.2f}, nbV={n_dbarV:.4f}, R2bV={R2_barV:.4f}, dZC={dZC_abs:.4f}")
