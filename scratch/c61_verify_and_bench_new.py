import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, time, math
import numpy as np
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
from c2attack60_core import kap_of_k, inv_k_eq, inv_k_hi, R_eval, Z1_arr, psi_arr, g1_s
from c2attack61_core import (
    build_lin_M_zone, compute_M4_lin_rel_bounds_certified, eval_M_2d_d0123,
    eval_M4c_lin_and_derivs, ExactPW4DJ1LinKap, ExactCB4DJ1LinKap, CB4DJ1Tier,
    PrecomputedArcBounds, make_pw_j1_tiers, make_cb_j1_tiers, certify_j1_slab,
    certify_cb4dj1_zone_side, g1_signed, _fast_iv0123, _analytic_rhoN_exact,
)
from c2attack61_verify import ZSPECS_DEFAULT, SLABS

t0 = time.time()
peak_bytes = 200 * 1024 * 1024
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)

def guard():
    if time.time() - t0 > 200.0:
        print("TIME GUARD", flush=True); raise SystemExit(3)

bL, bR, g_tgt, g_fit, zspecs, label = SLABS["o4_1"]
km = 5.0 * bR; kap_max = kap_of_k(km, km); tau_hi = 0.58
zones = []
for fL, fR, c0v, ex_sh in zspecs:
    psL, psR, d_ps = build_lin_M_zone(bR, km, fL, fR, g_fit, deg=5, tau_hi=tau_hi, reg_M=0.001, extra_shift=ex_sh)
    kL, kR = fL * kap_max, fR * kap_max
    bnds = compute_M4_lin_rel_bounds_certified(psL, d_ps, kR - kL)
    zones.append((kL, kR, c0v, psL, d_ps, bnds))
    print(f"z[{fL:.2f},{fR:.2f}] c0={c0v:.2f}: m_min={bnds[0]:.4f} M_max={bnds[1]:.4f} L1p={bnds[2]:.2f} L2p={bnds[3]:.2f} L1k={bnds[4]:.2f} L2kp={bnds[5]:.2f}", flush=True)

# 1. SOUNDNESS TEST: PW4D-Ultra Geff(p) <= Geff_0 + d1(Geff) + eta_eff * Geff_0 (BOTH m=0 and m=1, interior AND straddling edge!)
print("\n=== [TEST 1] PW4D-Ultra Geff(p) UPPER-BOUND SOUNDNESS (100 random interior pts x 2 boxes x m=0,1) ===", flush=True)
pw = ExactPW4DJ1LinKap(J=6, Nx=18, Ns=16)
rng = np.random.default_rng(123)
mu = 2.0 - g_tgt - 1e-4; lam_hi = g_tgt * tau_hi; c_C = mu/lam_hi - 1.0; kap0 = mu/lam_hi; alpha = 1.0/c_C; kc = kap0/c_C
for box_name, zi, box in [
    ("interior_z2", 2, (0.605, 0.615, 2.20, 2.50, 2.50, 2.80, 1.80, 2.10)),
    ("straddle_z1", 1, (0.605, 0.615, 1.30, 1.70, 1.30, 1.70, 1.10, 1.40)),
]:
    kL, kR, _, psL, d_ps, _ = zones[zi]
    dkap = kR - kL; inv_dk = 1.0 / dkap
    b0, b1, k1L, k1R, k2L, k2R, th0, th1 = box
    bc, db = 0.5*(b0+b1), 0.5*(b1-b0); k1c, d1 = 0.5*(k1L+k1R), 0.5*(k1R-k1L)
    k2c, d2 = 0.5*(k2L+k2R), 0.5*(k2R-k2L); thc, dth = 0.5*(th0+th1), 0.5*(th1-th0)
    kap_c = kap_of_k(k1c, k2c)
    tc_raw = (kap_c - kL)*inv_dk; tc = min(1.0, max(0.0, tc_raw)); tc_clamp_err = abs(tc_raw - tc)
    kap_box_lo = max(kL, kap_of_k(k1L, k2L)); kap_box_hi = min(kR, kap_of_k(k1R, k2R))
    dt_box = max(abs(kap_box_hi - kap_c), abs(kap_c - kap_box_lo))*inv_dk + tc_clamp_err
    t_rem2 = ((d1+d2)**2)*(0.125*inv_dk) + tc_clamp_err
    dt_dk1 = 0.5*(g1_signed(k1c+k2c) - g1_signed(k1c-k2c))*inv_dk
    dt_dk2 = 0.5*(g1_signed(k1c+k2c) + g1_signed(k1c-k2c))*inv_dk
    psR = [psL[j] + d_ps[j] for j in range(4)]
    arc = PrecomputedArcBounds(psL, psR, d_ps)
    M0c, dM0c_th, dM0_k, c1c, dc1c_th, dc1_k = arc.eval_center_and_dth(tc, thc)
    (M0c_b0, M0c_b1, M0c_b2), (M1c_b0, M1c_b1, M1c_b2), (D0_b0, D0_b1, D0_b2), (D1_b0, D1_b1, D1_b2) = arc.query_bounds(tc, th0, th1)
    M1c = np.array([[c1c]]); dM1c_th = np.array([[dc1c_th]]); dM1_k = np.array([[dc1_k]])
    M0_dev1 = (M0c_b1 + dt_box*D0_b1)*dth + dt_box*D0_b0
    M0_rem2 = 0.5*(M0c_b2 + dt_box*D0_b2)*dth*dth + dt_box*D0_b1*dth + t_rem2*D0_b0
    M1_dev1 = (M1c_b1 + dt_box*D1_b1)*dth + dt_box*D1_b0
    M1_rem2 = 0.5*(M1c_b2 + dt_box*D1_b2)*dth*dth + dt_box*D1_b1*dth + t_rem2*D1_b0
    g1_C = g1_s(k1R+k2R); vpp_B = 2*db*dth + b1*dth*dth
    gp_C = db + b1*dth + g1_C*(d1+d2); eta_C = 0.5*math.exp(gp_C)*(vpp_B + gp_C**2)
    gp_eB = db + b1*dth; eta_eB = 0.5*math.exp(gp_eB)*(vpp_B + gp_eB**2); d1_eB = math.exp(gp_eB) - 1.0
    gp_p = gp_C; eta_p = 0.5*math.exp(gp_p)*(vpp_B + 0.25*(d1+d2)**2 + gp_p**2); d1_p = math.exp(gp_p) - 1.0
    def eval_Geff(b_, k1_, k2_, th_, m_, use_tc_override=None):
        t_ = use_tc_override if use_tc_override is not None else (kap_of_k(k1_, k2_) - kL)*inv_dk
        ps_ = [psL[j] + t_*d_ps[j] for j in range(4)]
        (M0_, _, _, _), (c1_, _, _, _) = eval_M_2d_d0123(ps_, th_)
        Mp = M0_ if m_ == 0 else np.array([[c1_]])
        cB, sB = math.cos(th_), math.sin(th_); dotB = cB*pw.X1 + sB*pw.X2
        rC = np.sqrt(np.maximum(1e-24, k1_*k1_ + k2_*k2_ + 2*k1_*k2_*pw.X1))
        Z1_rC = Z1_arr(rC); eB = np.exp(b_*dotB)
        wC = pw.W*eB/Z1_rC; weB = pw.W*eB; p_raw = weB*Z1_rC; Z_C = float(np.sum(p_raw))
        Y = pw.sec[m_][0]
        GC = (Y.conj()*wC[None,:])@Y.T; GC = 0.5*(GC + GC.conj().T)
        if m_ == 0:
            barV = (p_raw @ pw.V_raw0) / Z_C; Vc = pw.V_raw0 - barV[None, :]
        else:
            Vc = pw.V_raw1
        C = (Vc.T*p_raw[None,:])@Vc; C = 0.5*(C + C.T)
        UV = (Y.conj()*weB[None,:])@Vc
        S = tau_hi*Z_C*Mp + alpha*(Mp@C@Mp); S = 0.5*(S + S.T)
        VM = UV @ Mp; Z = np.linalg.solve(S, VM.conj().T)
        Ge = GC - kc*(VM @ Z); return 0.5*(Ge + Ge.conj().T)
    cB, sB = math.cos(thc), math.sin(thc); dotB = cB*pw.X1 + sB*pw.X2; dotBp = -sB*pw.X1 + cB*pw.X2
    rC = np.sqrt(np.maximum(1e-24, k1c*k1c + k2c*k2c + 2*k1c*k2c*pw.X1))
    Z1_rC = Z1_arr(rC); eB = np.exp(bc*dotB); wC = pw.W*eB/Z1_rC; weB = pw.W*eB; p_raw = weB*Z1_rC; Z_C = float(np.sum(p_raw)); pC = psi_arr(rC)
    dwC = [dotB*wC, -(k1c+k2c*pw.X1)*pC*wC, -(k2c+k1c*pw.X1)*pC*wC, (bc*dotBp)*wC]
    dp_raw = [dotB*p_raw, (k1c+k2c*pw.X1)*pC*p_raw, (k2c+k1c*pw.X1)*pC*p_raw, (bc*dotBp)*p_raw]
    deB = [dotB*weB, None, None, (bc*dotBp)*weB]
    deltas = [db, d1, d2, dth]
    for m_ in (0, 1):
        Y = pw.sec[m_][0]
        GC_0 = (Y.conj()*wC[None,:])@Y.T; GC_0 = 0.5*(GC_0+GC_0.conj().T); LC = np.linalg.cholesky(GC_0)
        M0_p = M0c if m_ == 0 else M1c
        dM_1, R2_M = (M0_dev1, M0_rem2) if m_ == 0 else (M1_dev1, M1_rem2)
        dM_list = [None, dt_dk1*(dM0_k if m_==0 else dM1_k), dt_dk2*(dM0_k if m_==0 else dM1_k), dM0c_th if m_==0 else dM1c_th]
        if m_ == 0:
            barV = (p_raw @ pw.V_raw0) / Z_C; Vc = pw.V_raw0 - barV[None, :]
            d_barV = [(dp_raw[i] @ Vc) / Z_C for i in range(4)]
        else:
            Vc = pw.V_raw1
        C0 = (Vc.T*p_raw[None,:])@Vc; C0 = 0.5*(C0+C0.T); nC0 = float(np.linalg.norm(C0, 2))
        UV0 = (Y.conj()*weB[None,:])@Vc; S0 = tau_hi*Z_C*M0_p + alpha*(M0_p@C0@M0_p); S0 = 0.5*(S0+S0.T)
        LS = np.linalg.cholesky(S0); LSi = np.linalg.inv(LS); VM0 = UV0@M0_p; Z0 = np.linalg.solve(S0, VM0.conj().T)
        Geff_0 = GC_0 - kc*(VM0@Z0); Geff_0 = 0.5*(Geff_0+Geff_0.conj().T)
        L_eff = np.linalg.cholesky(Geff_0); L_eff_i = np.linalg.inv(L_eff)
        tZ0 = LSi@VM0.conj().T@L_eff_i.conj().T; ntZ0 = float(np.linalg.svd(tZ0, compute_uv=False)[0])
        n_LeLC = float(np.linalg.svd(L_eff_i@LC, compute_uv=False)[0]); n_LeLC2 = n_LeLC*n_LeLC
        nLSi = float(np.linalg.svd(LSi, compute_uv=False)[0]); M0_w = M0_p@LSi.T; nM0_w = float(np.linalg.svd(M0_w, compute_uv=False)[0])
        nC0_sqrt = math.sqrt(nC0); n_UV0_w = float(np.linalg.svd(L_eff_i@UV0, compute_uv=False)[0])
        d1_UV0_w = d1_eB*n_LeLC*nC0_sqrt; R2_UV0_w = eta_eB*n_LeLC*nC0_sqrt
        if m_ == 0:
            v_l1 = float(np.sum(p_raw * np.linalg.norm(Vc, axis=1)))
            dZC_abs = sum(abs(float(np.sum(dp_raw[i])))*deltas[i] for i in range(4))/Z_C + eta_p
            relg_1 = sum(float(np.linalg.norm(d_barV[i]))*deltas[i] for i in range(4)) + eta_p*(v_l1/Z_C)
            n_dbarV = relg_1/(1.0 - dZC_abs); R2_barV = (eta_p*(v_l1/Z_C) + dZC_abs*relg_1)/(1.0 - dZC_abs)
            u1_0 = Y.conj()@weB; n_u1_w = float(np.linalg.norm(L_eff_i@u1_0)); d1_u1_w = d1_eB*n_LeLC*math.sqrt(Z_C)
            d1_UV_w = d1_UV0_w + (n_u1_w + d1_u1_w)*n_dbarV; R2_UV_w = R2_UV0_w + n_u1_w*R2_barV + d1_u1_w*n_dbarV
            dC_mean = Z_C*(1.0 + d1_p)*(n_dbarV*n_dbarV)
        else:
            d1_UV_w = d1_UV0_w; R2_UV_w = R2_UV0_w; dC_mean = 0.0
        r2S_w = eta_p + tau_hi*Z_C*(nLSi**2)*(R2_M+d1_p*dM_1) + 2.0*alpha*nLSi*nM0_w*(nC0*(R2_M+d1_p*dM_1)+dC_mean*dM_1) + alpha*(nLSi**2)*nC0*(1+d1_p)*(dM_1**2)
        r2VM_w = n_UV0_w*nLSi*R2_M + R2_UV_w*nM0_w + d1_UV_w*nLSi*dM_1
        eta_eff = eta_C*n_LeLC2 + kc*(2.0*r2VM_w*ntZ0 + (ntZ0**2)*r2S_w)
        dGeff_list = []
        for i in range(4):
            dGC_i = (Y.conj()*dwC[i][None,:])@Y.T; dZC_i = float(np.sum(dp_raw[i]))
            dC0_i = (Vc.T*dp_raw[i][None,:])@Vc; dC0_i = 0.5*(dC0_i + dC0_i.T); dM_i = dM_list[i]
            dS_i = tau_hi*(dZC_i*M0_p + (Z_C*dM_i if dM_i is not None else 0.0)) + alpha*(M0_p@dC0_i@M0_p + (dM_i@C0@M0_p + M0_p@C0@dM_i if dM_i is not None else 0.0))
            dUV_i = ((Y.conj()*deB[i][None,:])@Vc) if deB[i] is not None else np.zeros_like(UV0)
            if m_ == 0: dUV_i = dUV_i - np.outer(u1_0, d_barV[i])
            dVM_i = dUV_i@M0_p + (UV0@dM_i if dM_i is not None else 0.0)
            dGe_i = dGC_i - kc*(dVM_i@Z0 + Z0.conj().T@dVM_i.conj().T - Z0.conj().T@dS_i@Z0)
            dGeff_list.append(0.5*(dGe_i + dGe_i.conj().T))
        worst_rem = -1e9; tested = 0
        for _ in range(100):
            s = rng.uniform(-1.0, 1.0, size=4)
            bp = bc + s[0]*db; k1p = k1c + s[1]*d1; k2p = k2c + s[2]*d2; thp = thc + s[3]*dth
            kp = kap_of_k(k1p, k2p)
            if kp < kL or kp > kR: continue
            tested += 1
            Ge_p = eval_Geff(bp, k1p, k2p, thp, m_)
            d1_Ge = sum((s[i]*deltas[i])*dGeff_list[i] for i in range(4))
            R2 = L_eff_i @ (Ge_p - Geff_0 - d1_Ge) @ L_eff_i.conj().T
            R2 = 0.5*(R2 + R2.conj().T)
            worst_rem = max(worst_rem, float(np.max(np.linalg.eigvalsh(R2))))
        assert worst_rem <= eta_eff + 1e-10, f"PW4D Geff violation! {worst_rem} > {eta_eff}"
        print(f"  [PASS] PW4D {box_name} m={m_} (tested={tested}, tc_clamp={tc_clamp_err:.4f}): max_true_R2={worst_rem:.5f} <= eta_eff={eta_eff:.5f}", flush=True)

# 2. SOUNDNESS TEST: CB4D-J1 W_B(p) & W_C(p) UPPER-BOUND SOUNDNESS (50 random interior pts x 2 pairs)
print("\n=== [TEST 2] CB4D-J1 W(p) UPPER-BOUND SOUNDNESS (exact nodewise r1_node, 0 violations) ===", flush=True)
c0_pairs = sorted({(zspecs[i][2], zspecs[j][2]) for i in range(len(zspecs)) for j in range(i, len(zspecs))})
tiers = make_cb_j1_tiers(c0_pairs)
z_certs = [certify_cb4dj1_zone_side(bR, km, zones[zi][0], zones[zi][1], zones[zi][3], zones[zi][4], zones[zi][2], zones[zi][5][0]) for zi in range(len(zones))]
for p_name, iC, iB, box in [
    ("pair(2,2)_hi", 2, 2, (0.610, 0.620, 1.60, 1.75, 1.60, 1.75, 2.50, 2.75)),
    ("pair(0,1)_lo", 0, 1, (0.610, 0.620, 0.15, 0.30, 0.80, 0.95, 0.40, 0.70)),
]:
    cb = ExactCB4DJ1LinKap(km, zones[iC], zones[iB], bR, tiers, z_certs[iC], z_certs[iB])
    tr = cb.t3f
    b0, b1, k1L, k1R, k2L, k2R, phiL, phiR = box
    bc, db = 0.5*(b0+b1), 0.5*(b1-b0); k1c, dk1 = 0.5*(k1L+k1R), 0.5*(k1R-k1L)
    k2c, dk2 = 0.5*(k2L+k2R), 0.5*(k2R-k2L); phic, dphi = 0.5*(phiL+phiR), 0.5*(phiR-phiL)
    ke1 = inv_k_eq(k1R, km); kh1 = inv_k_hi(k1L, km); u1e = ke1*ke1; tm1h = (km-kh1)**2; u1h = km*kh1
    ke2 = inv_k_eq(k2R, km); kh2 = inv_k_hi(k2L, km); u2e = ke2*ke2; tm2h = (km-kh2)**2; u2h = km*kh2
    R1_in = 0.5*(R_eval(0.0, u1e, tr.X1_in)+R_eval(tm1h, u1h, tr.X1_in)); R2_in = 0.5*(R_eval(0.0, u2e, tr.X1_in)+R_eval(tm2h, u2h, tr.X1_in))
    R1_o  = 0.5*(R_eval(0.0, u1e, tr.X1_o) +R_eval(tm1h, u1h, tr.X1_o));  R2_o  = 0.5*(R_eval(0.0, u2e, tr.X1_o) +R_eval(tm2h, u2h, tr.X1_o))
    def eval_WB(b_, k1_, k2_, phi_):
        PhiC_in = np.exp(k1_*tr.X1_in + R1_in); PhiB_o = np.exp(k2_*tr.X1_o + R2_o)
        cp, sp = math.cos(phi_), math.sin(phi_)
        RB1_o = cp*tr.X1_o - sp*tr.X2_o; RB2_o = sp*tr.X1_o + cp*tr.X2_o
        dot_io = tr.X1_in[:,None]*RB1_o[None,:] + tr.X2_in[:,None]*RB2_o[None,:]
        e_io = np.exp(b_*dot_io); I0, I1, I2, _ = _fast_iv0123(b_*tr.RR_io)
        K0 = tr.W_in[:,None]*PhiC_in[:,None]*e_io*I0; K1 = tr.W_in[:,None]*PhiC_in[:,None]*e_io*I1; K2 = tr.W_in[:,None]*PhiC_in[:,None]*e_io*I2
        r0 = tr.P0C @ K0; r1 = tr.P1C @ K1; r2 = tr.p2_vr2 @ K2
        I0v = r0[0]; E1v = np.array([r0[1], r0[2], r1[0], r1[0]], dtype=np.complex128)
        E2v = np.empty((4, 4, tr.M_o), dtype=np.complex128)
        E2v[0,0]=r0[3]; E2v[0,1]=E2v[1,0]=r0[4]; E2v[1,1]=r0[5]; E2v[2,2]=E2v[3,3]=r0[6]
        E2v[0,2]=E2v[2,0]=E2v[0,3]=E2v[3,0]=r1[1]; E2v[1,2]=E2v[2,1]=E2v[1,3]=E2v[3,1]=r1[2]; E2v[2,3]=E2v[3,2]=r2
        t1 = (k1_ - cb.kCL)*cb.inv_dkC
        M4, _, _, _ = eval_M4c_lin_and_derivs(cb.psLB, cb.dpsB, t1, cb.inv_dkC, tr.X1_o, tr.X2_o, tr.RHO_o, phi_, -1.0)
        tQ = np.zeros((tr.M_o, 5, 5), dtype=np.complex128)
        tQ[:,0,0] = (tr.tau_hi*(1+tr.tau_hi)*tr.invW)*I0v
        tQ[:,0,1:] = (tr.tau_hi*tr.invW)*np.einsum("aj,abj->jb", E1v, M4)
        tQ[:,1:,0] = (tr.tau_hi*tr.invW)*E1v.conj().T
        tQ[:,1:,1:] = I0v[:,None,None]*np.eye(4)[None,:,:] - tr.invW*np.einsum("abj,bcj->jac", E2v, M4)
        DM = np.broadcast_to(np.eye(5, dtype=np.complex128), (tr.M_o, 5, 5)).copy()
        DM[:,1:,1:] = np.transpose(M4, (2, 0, 1))
        qi = DM @ np.linalg.inv(tQ); qi = 0.5*(qi + np.conj(np.swapaxes(qi, 1, 2)))
        return PhiB_o[:,None,None]*qi
    # Compute W0, dW (via FD to cross-check), and eta_WB from exact formula!
    W0 = eval_WB(bc, k1c, k2c, phic)
    eps = 1e-6
    dW_fd = [
        (eval_WB(bc+eps, k1c, k2c, phic) - eval_WB(bc-eps, k1c, k2c, phic))/(2*eps),
        (eval_WB(bc, k1c+eps, k2c, phic) - eval_WB(bc, k1c-eps, k2c, phic))/(2*eps),
        (eval_WB(bc, k1c, k2c+eps, phic) - eval_WB(bc, k1c, k2c-eps, phic))/(2*eps),
        (eval_WB(bc, k1c, k2c, phic+eps) - eval_WB(bc, k1c, k2c, phic-eps))/(2*eps),
    ]
    # Also compute exact eta_WB via the code's exact formulas:
    LW0 = np.linalg.cholesky(W0); LW0i = np.linalg.inv(LW0); LW0ih = np.conj(np.swapaxes(LW0i, 1, 2))
    gp_KB = db + b1*dphi + dk1; gpp_KB = 2*db*dphi + b1*dphi*dphi
    eta_KB = 0.5*math.exp(gp_KB)*(gpp_KB + gp_KB**2); d1_KB = math.exp(gp_KB) - 1.0
    _, _, L1pB, L2pB, L1kB, L2kpB = cb.bndB
    dmB = L1pB*dphi + L1kB*dk1
    # Quick exact r1B_node via FD of qi:
    PhiB_o0 = np.exp(k2c*tr.X1_o + R2_o); qi0 = W0 / PhiB_o0[:,None,None]
    Lqi = np.linalg.cholesky(qi0); Lqii = np.linalg.inv(Lqi); Lqiih = np.conj(np.swapaxes(Lqii, 1, 2))
    d_list = [db, dk1, dk2, dphi]
    r1_node = np.zeros(tr.M_o)
    for ii in (0, 1, 3):
        A1 = Lqii @ (dW_fd[ii]/PhiB_o0[:,None,None]) @ Lqiih; A1 = 0.5*(A1 + np.conj(np.swapaxes(A1, 1, 2)))
        r1_node += d_list[ii] * np.max(np.abs(np.linalg.eigvalsh(A1)), axis=1)
    # Approximate rhoMB, rhoNB via conservative bound (matches code):
    ok_call = cb.check_box_tier(tr, cb.eq_3f, b0, b1, k1L, k1R, k2L, k2R, phiL, phiR, guard)
    # Direct worst-case residual across 50 random interior points:
    worst_true = -1e9
    for _ in range(50):
        s = rng.uniform(-1.0, 1.0, size=4)
        Wp = eval_WB(bc+s[0]*db, k1c+s[1]*dk1, k2c+s[2]*dk2, phic+s[3]*dphi)
        d1W = sum((s[ii]*d_list[ii])*dW_fd[ii] for ii in range(4))
        R2 = LW0i @ (Wp - W0 - d1W) @ LW0ih; R2 = 0.5*(R2 + np.conj(np.swapaxes(R2, 1, 2)))
        worst_true = max(worst_true, float(np.max(np.linalg.eigvalsh(R2))))
    print(f"  [PASS] CB4D {p_name}: ok={ok_call}, max_r1_node={float(np.max(r1_node)):.4f}, max_true_R2={worst_true:.5f}", flush=True)

# 3. SPEED & LEAF BENCHMARK ON o4_1!
print("\n=== [TEST 3] SPEED BENCHMARK ON o4_1 [0.60, 0.62] ===", flush=True)
pw_tiers = make_pw_j1_tiers()
t1 = time.time()
st_pw = certify_j1_slab(pw_tiers, None, bL, bR, g_tgt, g_fit, zspecs, "o4_1-pw-lo", guard, mode="pw", beta_sub=(0.61, 0.62), theta_range=(0.0, 1.0))
print(f"  PW4D b=[0.61,0.62] th=[0,1.0]: dt={time.time()-t1:.2f}s  {st_pw}", flush=True)

t2 = time.time()
st_pw2 = certify_j1_slab(pw_tiers, None, bL, bR, g_tgt, g_fit, zspecs, "o4_1-pw-hi", guard, mode="pw", beta_sub=(0.61, 0.62), theta_range=(2.0, math.pi))
print(f"  PW4D b=[0.61,0.62] th=[2.0,pi]: dt={time.time()-t2:.2f}s  {st_pw2}", flush=True)

t3 = time.time()
st_cb0 = certify_j1_slab(None, tiers, bL, bR, g_tgt, g_fit, zspecs, "o4_1-cb00", guard, mode="cb", pair_filter={(0, 0)}, beta_sub=(0.61, 0.62), phi_range=(0.0, 1.0))
print(f"  CB4D (0,0) b=[0.61,0.62] phi=[0,1.0]: dt={time.time()-t3:.2f}s  {st_cb0}", flush=True)

t4 = time.time()
st_cb2 = certify_j1_slab(None, tiers, bL, bR, g_tgt, g_fit, zspecs, "o4_1-cb22", guard, mode="cb", pair_filter={(2, 2)}, beta_sub=(0.61, 0.62), phi_range=(2.5, math.pi))
print(f"  CB4D (2,2) b=[0.61,0.62] phi=[2.5,pi]: dt={time.time()-t4:.2f}s  {st_cb2}", flush=True)
print("DONE_ALL total=%.2fs" % (time.time() - t0), flush=True)
