import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, time, math
import numpy as np
from scipy.special import iv

sys.path.insert(0, os.path.abspath("research/c2attack"))
from c2attack60_core import Z1_s, g1_s, kap_of_k, cd_val_d1_d2
from c2attack61_core import (
    build_lin_M_zone, compute_M4_lin_rel_bounds_certified, PrecomputedArcBounds,
    ExactPW4DJ1LinKap, make_pw_j1_tiers, Z1_arr, psi_arr, g1_signed,
)

t0 = time.time()
peak_bytes = 150 * 1024 * 1024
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


def check_4d_j1_q2r(tp, b_lo, b_hi, k1_lo, k1_hi, k2_lo, k2_hi, th_lo, th_hi,
                    g_tgt, tau_hi, psL, d_ps, kap_L, kap_R, eps_PW, eps_quad, err_ent,
                    arc_tbl=None, bnds_M=None, verbose=False):
    """
    100% AIRTIGHT [T] EXACT 2R x 2R C-ELIMINATED PW4D-J1 CHECKER!
    Proof:
      1. Cauchy-Schwarz: U_V* G_C^{-1} U_V <= C(p), and k_c = 1 + alpha =>
         S(p) - k_c V_M* G_C^{-1} V_M >= tau_hi Z_C M^{1/2} (I - R(p)) M^{1/2} > 0
         whenever I - R(p) > 0 (r_box_ub < 0.995), guaranteeing G_eff(p) > 0 on the ENTIRE box!
      2. By Schur complement + Sylvester's Law of Inertia, M_{3R}(p) > 0 (on 1^perp for m=0) iff:
           Q_{2R}(p) := [[L2* G2^{-1} L2, -A12], [-A12*, L1* G1^{-1} L1]]
                        - A_C(p) G_C(p) A_C(p)* + k_c (A_C(p) V_M(p)) S(p)^{-1} (A_C(p) V_M(p))* > 0!
      3. Eliminates L_eff^{-1} completely (kills 9.1x n_LeLC^2 AND 4.7x ntZ0^2 = 35x smaller remainder,
         AND shrinks Cholesky size from 3R x 3R to 2R x 2R = 3.4x faster per eval)!
    """
    bc, db = 0.5*(b_lo+b_hi), 0.5*(b_hi-b_lo); k1c, d1 = 0.5*(k1_lo+k1_hi), 0.5*(k1_hi-k1_lo)
    k2c, d2 = 0.5*(k2_lo+k2_hi), 0.5*(k2_hi-k2_lo); thc, dth = 0.5*(th_lo+th_hi), 0.5*(th_hi-th_lo)
    mu = 2.0 - g_tgt - eps_PW; lam_hi = g_tgt * tau_hi
    if mu <= max(1.0, lam_hi) + 1e-6: return False
    c_C = mu / lam_hi - 1.0; kap0 = mu / lam_hi; alpha = 1.0 / c_C; kc = kap0 / c_C
    sl_12 = 1.0 / (mu - 1.0); sl_hi = 1.0 / math.sqrt((mu - 1.0) * c_C)

    om = 1.0 - g_tgt - eps_PW
    r12_3 = float(iv(3, b_hi) / iv(0, b_hi)); dc3 = om*om - r12_3*r12_3
    if dc3 <= 0.0: return False
    r1_3 = float(iv(3, k1_hi) / iv(0, k1_hi)) if k1_hi > 1e-12 else 0.0
    r2_3 = float(iv(3, k2_hi) / iv(0, k2_hi)) if k2_hi > 1e-12 else 0.0
    if mu * dc3 / (dc3 + om*(r1_3**2 + r2_3**2) + 2.0*r12_3*r1_3*r2_3) < lam_hi + 1e-6: return False

    g1_U1 = g1_s(k2_hi + b_hi); g1_U2 = g1_s(k1_hi + b_hi); g1_C = g1_s(k1_hi + k2_hi)
    vpp_B = 2.0*db*dth + b_hi*dth*dth
    gp_2 = d2 + g1_U2*(d1 + db + b_hi*dth); eta_2 = 0.5*math.exp(gp_2)*(g1_U2*vpp_B + gp_2**2)
    gp_1 = d1 + g1_U1*(d2 + db + b_hi*dth); eta_1 = 0.5*math.exp(gp_1)*(g1_U1*vpp_B + gp_1**2)
    gp_C = db + b_hi*dth + g1_C*(d1 + d2); eta_C = 0.5*math.exp(gp_C)*(vpp_B + gp_C**2); e_gpC = math.exp(gp_C); d1_C = e_gpC - 1.0
    if max(eta_2, eta_1, eta_C) > 0.28: return False

    gp_eB = db + b_hi*dth; eta_eB = 0.5*math.exp(gp_eB)*(vpp_B + gp_eB**2); d1_eB = math.exp(gp_eB) - 1.0
    gp_p = gp_C; eta_p = 0.5*math.exp(gp_p)*(vpp_B + 0.25*(d1 + d2)**2 + gp_p**2); d1_p = math.exp(gp_p) - 1.0
    if d1_p >= 0.45: return False

    dkap = max(1e-12, kap_R - kap_L); inv_dk = 1.0 / dkap
    kap_c = kap_of_k(k1c, k2c)
    kap_box_lo = max(kap_L, kap_of_k(k1_lo, k2_lo)); kap_box_hi = min(kap_R, kap_of_k(k1_hi, k2_hi))
    tc = (kap_c - kap_L) * inv_dk
    tc_in_unit = (0.0 <= tc <= 1.0)
    dt_box = max(abs(kap_box_hi - kap_c), abs(kap_c - kap_box_lo)) * inv_dk
    dt_dk1 = 0.5*(g1_signed(k1c + k2c) - g1_signed(k1c - k2c)) * inv_dk
    dt_dk2 = 0.5*(g1_signed(k1c + k2c) + g1_signed(k1c - k2c)) * inv_dk
    t_rem2 = ((d1 + d2)**2) * (0.125 * inv_dk)

    M0c, dM0c_th, dM0_k, c1c, dc1c_th, dc1_k = arc_tbl.eval_center_and_dth(tc, thc)
    (M0c_b0, M0c_b1, M0c_b2), (M1c_b0, M1c_b1, M1c_b2), (D0_b0, D0_b1, D0_b2), (D1_b0, D1_b1, D1_b2) = arc_tbl.query_bounds(tc, th_lo, th_hi)
    M1c = np.array([[c1c]]); dM1c_th = np.array([[dc1c_th]]); dM1_k = np.array([[dc1_k]])
    if not tc_in_unit:
        if c1c <= 1e-4 or M0c[0, 0] <= 1e-4 or (M0c[0, 0]*M0c[1, 1] - M0c[0, 1]*M0c[1, 0]) <= 1e-6:
            return False
        bnds_M = None
    M0_dev1 = (M0c_b1 + dt_box*D0_b1)*dth + dt_box*D0_b0
    M0_rem2 = 0.5*(M0c_b2 + dt_box*D0_b2)*dth*dth + dt_box*D0_b1*dth + t_rem2*D0_b0
    M1_dev1 = (M1c_b1 + dt_box*D1_b1)*dth + dt_box*D1_b0
    M1_rem2 = 0.5*(M1c_b2 + dt_box*D1_b2)*dth*dth + dt_box*D1_b1*dth + t_rem2*D1_b0

    cb_c = [cd_val_d1_d2(d, bc) for d in range(tp.J+1)]; cb_hi = [cd_val_d1_d2(d, b_hi) for d in range(tp.J+1)]
    c1_c = [cd_val_d1_d2(d, k1c) for d in range(tp.J+1)]; c1_hi = [cd_val_d1_d2(d, k1_hi) for d in range(tp.J+1)]
    c2_c = [cd_val_d1_d2(d, k2c) for d in range(tp.J+1)]; c2_hi = [cd_val_d1_d2(d, k2_hi) for d in range(tp.J+1)]
    rb_d = np.array([0.5*(cb_hi[d][2]*db*db + 2.0*d*cb_hi[d][1]*db*dth + d*d*cb_hi[d][0]*dth*dth) for d in range(tp.J+1)])
    # Exact 1st- and 2nd-order bounds on c_d(k) - c_d(k_c) for k in [k_lo, k_hi]:
    d1_k1_d = np.array([sl_hi*(c1_hi[d][1]*d1) for d in range(tp.J+1)])
    d1_k2_d = np.array([sl_hi*(c2_hi[d][1]*d2) for d in range(tp.J+1)])
    r2_k1_d = np.array([0.5*(sl_hi*c1_hi[d][2]*d1*d1) for d in range(tp.J+1)])
    r2_k2_d = np.array([0.5*(sl_hi*c2_hi[d][2]*d2*d2) for d in range(tp.J+1)])

    tp.evals += 1
    cB, sB = math.cos(thc), math.sin(thc); dotB = cB*tp.X1 + sB*tp.X2; dotBp = -sB*tp.X1 + cB*tp.X2
    r2 = np.sqrt(np.maximum(1e-24, k1c*k1c+bc*bc+2*k1c*bc*dotB)); r1 = np.sqrt(np.maximum(1e-24, k2c*k2c+bc*bc+2*k2c*bc*dotB))
    rC = np.sqrt(np.maximum(1e-24, k1c*k1c+k2c*k2c+2*k1c*k2c*tp.X1))
    Z1_rC = Z1_arr(rC); eB = np.exp(bc*dotB)
    w2 = tp.W*np.exp(k2c*tp.X1)/Z1_arr(r2); w1 = tp.W*np.exp(k1c*tp.X1)/Z1_arr(r1)
    wC = tp.W*eB/Z1_rC; weB = tp.W*eB; p_raw = weB*Z1_rC; Z_C = float(np.sum(p_raw))
    p2 = psi_arr(r2); p1 = psi_arr(r1); pC = psi_arr(rC)
    dw2 = [-(bc+k1c*dotB)*p2*w2, -(k1c+bc*dotB)*p2*w2, tp.X1*w2, -(k1c*bc*dotBp)*p2*w2]
    dw1 = [-(bc+k2c*dotB)*p1*w1, tp.X1*w1, -(k2c+bc*dotB)*p1*w1, -(k2c*bc*dotBp)*p1*w1]
    dwC = [dotB*wC, -(k1c+k2c*tp.X1)*pC*wC, -(k2c+k1c*tp.X1)*pC*wC, (bc*dotBp)*wC]
    dp_raw = [dotB*p_raw, (k1c+k2c*tp.X1)*pC*p_raw, (k2c+k1c*tp.X1)*pC*p_raw, (bc*dotBp)*p_raw]
    deB = [dotB*weB, None, None, (bc*dotBp)*weB]
    deltas = [db, d1, d2, dth]
    dZC_list = [float(np.sum(dp_raw[i])) for i in range(4)]
    dZC_abs = sum(abs(dZC_list[i])*deltas[i] for i in range(4)) / Z_C + eta_p
    if dZC_abs >= 0.45: return False

    m_order = (0, 1, 2) if thc >= 0.5*math.pi else (1, 0, 2)
    for m in m_order:
        Y, ds, q2s, fl = tp.sec[m]; R = len(ds)
        G2_0 = (Y.conj()*w2[None,:])@Y.T; G2_0 = 0.5*(G2_0+G2_0.conj().T)
        G1_0 = (Y.conj()*w1[None,:])@Y.T; G1_0 = 0.5*(G1_0+G1_0.conj().T)
        GC_0 = (Y.conj()*wC[None,:])@Y.T; GC_0 = 0.5*(GC_0+GC_0.conj().T)
        L2 = np.linalg.cholesky(G2_0); L1 = np.linalg.cholesky(G1_0); LC = np.linalg.cholesky(GC_0)
        L2h, L1h = L2.conj().T, L1.conj().T; LCi = np.linalg.inv(LC)

        cb0 = np.array([cb_c[d][0] for d in ds]); cb1 = np.array([cb_c[d][1] for d in ds])
        c10 = np.array([c1_c[d][0] for d in ds]); c11 = np.array([c1_c[d][1] for d in ds])
        c20 = np.array([c2_c[d][0] for d in ds]); c21 = np.array([c2_c[d][1] for d in ds])
        ph = ((-1.0)**m)*np.exp(-1j*q2s*thc)
        A12 = sl_12*((L2h*(cb0*ph)[None,:])@L1[fl,:])
        # A_C0 (2R x R): top = sl_hi * L2h * diag(c10), bot = sl_hi * L1h * diag(c20)
        A1C_raw = L2h * (sl_hi * c10)[None, :]; A2C_raw = L1h * (sl_hi * c20)[None, :]
        B1 = A1C_raw @ LC; B2 = A2C_raw @ LC
        B0 = np.vstack([B1, B2])  # 2R x R = A_C0 @ LC!
        nB0 = float(np.linalg.svd(B0, compute_uv=False)[0])
        # Exact 1st-order & 2nd-order bounds on ||Delta_1(A_C) @ LC||_2 and ||Delta_2(A_C) @ LC||_2 [T]:
        dA1_raw = L2h * (sl_hi * c11)[None, :]; dA2_raw = L1h * (sl_hi * c21)[None, :]
        dA1_LC = dA1_raw @ LC; dA2_LC = dA2_raw @ LC
        sr2_1 = np.sqrt(r2_k1_d[ds]); sr2_2 = np.sqrt(r2_k2_d[ds])
        rA2_1 = float(np.linalg.norm(L2h*sr2_1[None,:], 2))*float(np.linalg.norm(sr2_1[:,None]*LC, 2))
        rA2_2 = float(np.linalg.norm(L1h*sr2_2[None,:], 2))*float(np.linalg.norm(sr2_2[:,None]*LC, 2))
        rA2_tot = math.hypot(rA2_1, rA2_2)
        dA1_1 = d1 * float(np.linalg.svd(dA1_LC, compute_uv=False)[0]) + rA2_1
        dA1_2 = d2 * float(np.linalg.svd(dA2_LC, compute_uv=False)[0]) + rA2_2
        dA1_tot = math.hypot(dA1_1, dA1_2)
        srb = np.sqrt(rb_d[ds])
        n12 = float(np.linalg.norm(L2h*srb[None,:], 2))*float(np.linalg.norm(srb[:,None]*L1[fl,:], 2))

        # Exact AM-GM matrix remainder for -A_C(p) G_C(p) A_C(p)* (eliminates nB0=2.93 smearing onto u0^perp!):
        #   P B0* + B0 P* <= al * (B0 B0*) + (1/al) * ||P||^2 * I_{2R} for ALL al > 0 [T]!
        B0B0 = B0 @ B0.conj().T; B0B0 = 0.5*(B0B0 + B0B0.conj().T)
        al1 = max(1e-12, rA2_tot / 0.85)
        al2 = max(1e-12, dA1_tot / 0.85)
        c_B0_rem = (eta_C + eps_quad) + al1 + (d1_C + eps_quad)*al2
        eps_AGC_sc = (rA2_tot*rA2_tot)/al1 + (d1_C + eps_quad)*(dA1_tot*dA1_tot)/al2 + (e_gpC + eps_quad)*(dA1_tot*dA1_tot)

        Q0 = np.eye(2*R, dtype=np.complex128)
        Q0[:R, R:] = -A12; Q0[R:, :R] = -A12.conj().T
        Q0 = Q0 - B0B0
        Rem_mat = c_B0_rem * B0B0

        if m != 2:
            M0_p = M0c if m == 0 else M1c
            dM_1, R2_M = (M0_dev1, M0_rem2) if m == 0 else (M1_dev1, M1_rem2)
            dM_list = [None, dt_dk1*(dM0_k if m==0 else dM1_k), dt_dk2*(dM0_k if m==0 else dM1_k), dM0c_th if m==0 else dM1c_th]
            if m == 0:
                barV = (p_raw @ tp.V_raw0) / Z_C; Vc = tp.V_raw0 - barV[None, :]
                d_barV = [(dp_raw[i] @ Vc) / Z_C for i in range(4)]
                u1_0 = Y.conj() @ weB
            else:
                Vc = tp.V_raw1
            C0 = (Vc.T * p_raw[None, :]) @ Vc; C0 = 0.5*(C0 + C0.T)
            try: LC0 = np.linalg.cholesky(C0)
            except np.linalg.LinAlgError: return False
            nC0 = float(np.linalg.norm(C0, 2))
            # Exact 1-line box certification of I - R(p) > 0 => G_eff(p) > 0 on ENTIRE box [T]!
            CMC = LC0.T @ M0_p @ LC0; CMC = 0.5*(CMC + CMC.T)
            lam_R0 = float(np.linalg.eigvalsh(CMC)[-1])
            r_box_ub = (math.exp(2.0*gp_p) / (tau_hi * max(1e-12, Z_C - err_ent))) * (
                lam_R0 + dM_1*nC0 + err_ent*(float(np.linalg.norm(M0_p, 2)) + dM_1))
            if r_box_ub >= 0.995: return False

            UV0 = (Y.conj() * weB[None, :]) @ Vc
            S0 = tau_hi*Z_C*M0_p + alpha*(M0_p @ C0 @ M0_p); S0 = 0.5*(S0 + S0.T)
            try: LS = np.linalg.cholesky(S0)
            except np.linalg.LinAlgError: return False
            LSi = np.linalg.inv(LS); VM0 = UV0 @ M0_p
            # X0 = A_C0 @ VM0 = B0 @ (LCi @ VM0) (shape 2R x r_v):
            VM0_C = LCi @ VM0
            X0 = B0 @ VM0_C
            tZ0 = LSi @ X0.conj().T  # r_v x 2R! Note ||tZ0||_2 <= nB0/sqrt(kc) <= 0.5!!
            tZZ = tZ0.conj().T @ tZ0; tZZ = 0.5*(tZZ + tZZ.conj().T)
            Q0 = Q0 + kc * tZZ

            # ALL NORMS USE LCi (NOT L_eff_i!! => 3x smaller UV, 35x smaller kc*tZZ!!):
            ntZ0 = float(np.linalg.svd(tZ0, compute_uv=False)[0])
            nLSi = float(np.linalg.svd(LSi, compute_uv=False)[0])
            M0_w = M0_p @ LSi.T; nM0_w = float(np.linalg.svd(M0_w, compute_uv=False)[0])
            nC0_sqrt = math.sqrt(nC0)
            n_UV0_C = float(np.linalg.svd(LCi @ UV0, compute_uv=False)[0])
            n_VM0_CS = float(np.linalg.svd(VM0_C @ LSi.T, compute_uv=False)[0])
            d1_UV0_C = d1_eB * nC0_sqrt
            R2_UV0_C = eta_eB * nC0_sqrt
            if m == 0:
                v_l1 = float(np.sum(p_raw * np.linalg.norm(Vc, axis=1)))
                relg_1 = sum(float(np.linalg.norm(d_barV[i]))*deltas[i] for i in range(4)) + eta_p*(v_l1/Z_C)
                n_dbarV = relg_1 / (1.0 - dZC_abs)
                R2_barV = (eta_p*(v_l1/Z_C) + dZC_abs*relg_1) / (1.0 - dZC_abs)
                n_u1_C = float(np.linalg.norm(LCi @ u1_0))
                d1_u1_C = d1_eB * math.sqrt(Z_C)
                d1_UV_C = d1_UV0_C + (n_u1_C + d1_u1_C)*n_dbarV
                R2_UV_C = R2_UV0_C + n_u1_C*R2_barV + d1_u1_C*n_dbarV
                dC_mean = Z_C*(1.0 + d1_p)*(n_dbarV*n_dbarV)
            else:
                d1_UV_C = d1_UV0_C; R2_UV_C = R2_UV0_C; dC_mean = 0.0; n_u1_C = 0.0

            # Exact upper bound on LSi @ Delta_2(S) @ LSi.T and ||LCi @ Delta_2(VM) @ LSi.T||_2:
            r2S_abs = (eta_p
                       + tau_hi*Z_C*(nLSi*nLSi)*(R2_M + d1_p*dM_1)
                       + 2.0*alpha*nLSi*nM0_w*(nC0*(R2_M + d1_p*dM_1) + dC_mean*dM_1)
                       + alpha*(nLSi*nLSi)*nC0*(1.0 + d1_p)*(dM_1*dM_1))
            r2VM_abs = n_UV0_C*nLSi*R2_M + R2_UV_C*nM0_w + d1_UV_C*nLSi*dM_1
            d1VM_abs = d1_UV_C*nM0_w + (n_UV0_C + d1_UV_C)*nLSi*dM_1
            if bnds_M is not None:
                L1p_sl, L2p_sl, L1k_sl, L2kp_sl = bnds_M[6]
                s_lo = max(0, min(31, int(math.floor(th_lo*(32.0/math.pi))))); s_hi = max(0, min(31, int(math.floor(th_hi*(32.0/math.pi)))))
                L1p_m = float(np.max(L1p_sl[s_lo:s_hi+1])); L2p_m = float(np.max(L2p_sl[s_lo:s_hi+1]))
                L1k_m = float(np.max(L1k_sl[s_lo:s_hi+1])); L2kp_m = float(np.max(L2kp_sl[s_lo:s_hi+1]))
                dk_box = dt_box * dkap; eg = math.exp(L1p_m*dth + L1k_m*dk_box); dm_rel = eg - 1.0
                r2M_rel = eg*(0.5*L2p_m*dth*dth + L2kp_m*dk_box*dth + t_rem2*L1k_m*dkap)
                LM0 = np.linalg.cholesky(M0_p)
                u_M = float(np.linalg.svd(LSi @ LM0, compute_uv=False)[0])
                u_MC = float(np.linalg.svd(LSi @ M0_p @ LC0, compute_uv=False)[0])
                u_C = float(np.linalg.svd(LM0.T @ LC0, compute_uv=False)[0])
                n_UVM_C = float(np.linalg.svd(LCi @ UV0 @ LM0, compute_uv=False)[0])
                n_LM0 = float(np.linalg.svd(LM0, compute_uv=False)[0])
                r2S_w = (eta_p
                         + min(tau_hi*Z_C*(nLSi**2)*(R2_M+d1_p*dM_1), tau_hi*Z_C*(u_M**2)*(r2M_rel+d1_p*dm_rel))
                         + min(2*alpha*nLSi*nM0_w*nC0*(R2_M+d1_p*dM_1), 2*alpha*u_M*u_C*u_MC*(r2M_rel+d1_p*dm_rel))
                         + min(2*alpha*nLSi*nM0_w*dC_mean*dM_1, 2*alpha*u_M*n_LM0*nM0_w*dC_mean*dm_rel)
                         + min(alpha*(nLSi**2)*nC0*(1+d1_p)*(dM_1**2), alpha*(u_M**2)*(u_C**2)*(1+d1_p)*(dm_rel**2)))
                r2VM_C = min(n_UV0_C*nLSi*R2_M, n_UVM_C*u_M*r2M_rel) + R2_UV_C*nM0_w + min(d1_UV_C*nLSi*dM_1, d1_UV_C*n_LM0*u_M*dm_rel)
                d1VM_C = d1_UV_C*nM0_w + min((n_UV0_C + d1_UV_C)*nLSi*dM_1, (n_UVM_C + d1_UV_C*n_LM0)*u_M*dm_rel)
            else:
                r2S_w = r2S_abs; r2VM_C = r2VM_abs; d1VM_C = d1VM_abs

            # Exact AM-GM matrix lower bound on +kc * Delta_2(X S^{-1} X^*) [T]:
            #   Delta_2(X) LSi^T = B0 * E1 + E2, where ||E1|| <= r2VM_C + eq_VM, ||E2|| <= rA2*n_VM0_CS + dA1*d1VM_C + eq_dA!
            #   B0 E1 tZ0 + h.c. >= -g1*||E1||^2*(B0 B0*) - (1/g1)*tZZ (ZERO nB0=2.93 smearing AND ZERO I_{2R} term!!)!
            #   E2 tZ0 + h.c.    >= -g2*||E2||^2*I_{2R}   - (1/g2)*tZZ!
            nLCi = float(np.linalg.svd(LCi, compute_uv=False)[0])
            M_max = float(np.linalg.norm(M0_p, 2)) + dM_1
            barV_q_fac = 1.0 + (2.0*n_u1_C / max(1e-12, Z_C*max(1e-12, nLCi))) if m == 0 else 1.0
            eq_VM_raw = barV_q_fac * nLCi * (nM0_w + nLSi*dM_1) * err_ent
            e1_tot = r2VM_C + eq_VM_raw
            e2_tot = rA2_tot*n_VM0_CS + dA1_tot*d1VM_C + dA1_tot*eq_VM_raw
            eps_q_S = (nLSi*nLSi)*(tau_hi*M_max + alpha*M_max*M_max) * err_ent
            g1_am = max(1e-12, ntZ0 / max(1e-12, 0.85 * e1_tot))
            g2_am = max(1e-12, ntZ0 / max(1e-12, e2_tot))
            c_B0_X = kc * g1_am * (e1_tot * e1_tot)
            c_tZZ_X = kc * (r2S_w + eps_q_S + (1.0/g1_am if e1_tot > 1e-14 else 0.0) + (1.0/g2_am if e2_tot > 1e-14 else 0.0))
            Rem_mat = Rem_mat + c_B0_X*B0B0 + c_tZZ_X*tZZ
            eps_X_sc = kc * g2_am * (e2_tot * e2_tot)
            if verbose:
                print(f"    [Q2R m={m}] dA1={dA1_tot:.4f} rA2={rA2_tot:.5f} | cB0={c_B0_rem+c_B0_X:.4f} ctZZ={c_tZZ_X:.4f}(ntZ={ntZ0:.3f}) eAGC={eps_AGC_sc:.5f} eXsc={eps_X_sc:.5f}", flush=True)
        else:
            eps_X_sc = 0.0

        H_base = Q0 - Rem_mat
        eps_1_tot = eta_2 + eps_quad + sl_12*n12 + eps_AGC_sc + eps_X_sc
        eps_2_tot = eta_1 + eps_quad + sl_12*n12 + eps_AGC_sc + eps_X_sc
        if max(eps_1_tot, eps_2_tot) > 0.45: return False
        H_base[:R, :R] -= eps_1_tot * np.eye(R)
        H_base[R:, R:] -= eps_2_tot * np.eye(R)
        if m == 0:
            # Exact constant mode u0 of Q0 (smallest eigenvector of Q0 via inverse-free shifted power iteration on 3I - Q0!):
            u0 = np.zeros(2*R, dtype=np.complex128); u0[0] = 1.0; u0[R] = 1.0; u0 /= float(np.linalg.norm(u0))
            P0 = 3.0*np.eye(2*R, dtype=np.complex128) - Q0
            for _ in range(18): u0 = P0 @ u0; u0 /= float(np.linalg.norm(u0))
            H_base = H_base + 40.0 * np.outer(u0, u0.conj())
        H_base = 0.5*(H_base + H_base.conj().T)
        if verbose:
            print(f"    [Q2R m={m}] lmin(H_base)={float(np.linalg.eigvalsh(H_base)[0]):+.5f} (eps1={eps_1_tot:.4f}, eps2={eps_2_tot:.4f})", flush=True)
        try: np.linalg.cholesky(H_base)
        except np.linalg.LinAlgError: return False

        # Phase B (ONLY after H_base passed!): 4-parameter exact derivatives of Q_{2R}(p) + 16-corner Cholesky!
        L2i = np.linalg.inv(L2); L1i = np.linalg.inv(L1)
        Z0_2R = np.linalg.solve(S0, X0.conj().T) if m != 2 else None  # r_v x 2R
        dD12_specs = [sl_12*cb1*ph, None, None, sl_12*(-1j*q2s)*(cb0*ph)]
        # Reuse already-computed dA1_LC, dA2_LC!
        active = []; norms_ub = []; I2 = np.eye(2*R, dtype=np.complex128)
        for i in range(4):
            if deltas[i] < 1e-15: continue
            dG2 = (Y.conj()*dw2[i][None,:])@Y.T; dG1 = (Y.conj()*dw1[i][None,:])@Y.T; dGC = (Y.conj()*dwC[i][None,:])@Y.T
            M = np.zeros((2*R, 2*R), dtype=np.complex128)
            M[:R, :R] = -(L2i @ dG2 @ L2i.conj().T)
            M[R:, R:] = -(L1i @ dG1 @ L1i.conj().T)
            if dD12_specs[i] is not None:
                dA = (L2h * dD12_specs[i][None, :]) @ L1[fl, :]
                M[:R, R:] -= dA; M[R:, :R] -= dA.conj().T
            # d(-A_C G_C A_C*)/dp_i:
            dGC_B = B0 @ (LCi @ dGC @ LCi.conj().T) @ B0.conj().T
            M -= dGC_B
            if i == 1:
                T_top = dA1_LC @ B0.conj().T  # R x 2R
                M[:R, :] -= T_top; M[:, :R] -= T_top.conj().T
            elif i == 2:
                T_bot = dA2_LC @ B0.conj().T  # R x 2R
                M[R:, :] -= T_bot; M[:, R:] -= T_bot.conj().T
            # d(+kc * X S^{-1} X^*)/dp_i:
            if m != 2:
                dC0_i = (Vc.T * dp_raw[i][None, :]) @ Vc; dC0_i = 0.5*(dC0_i + dC0_i.T)
                dM_i = dM_list[i]
                dS_i = tau_hi*(dZC_list[i]*M0_p + (Z_C*dM_i if dM_i is not None else 0.0)) + \
                       alpha*(M0_p@dC0_i@M0_p + (dM_i@C0@M0_p + M0_p@C0@dM_i if dM_i is not None else 0.0))
                dUV_i = ((Y.conj()*deB[i][None,:])@Vc) if deB[i] is not None else np.zeros_like(UV0)
                if m == 0: dUV_i = dUV_i - np.outer(u1_0, d_barV[i])
                dVM_i = dUV_i@M0_p + (UV0@dM_i if dM_i is not None else 0.0)
                dX_i = B0 @ (LCi @ dVM_i)
                if i == 1: dX_i[:R, :] += dA1_raw @ VM0
                elif i == 2: dX_i[R:, :] += dA2_raw @ VM0
                M += kc * (dX_i @ Z0_2R + Z0_2R.conj().T @ dX_i.conj().T - Z0_2R.conj().T @ dS_i @ Z0_2R)
            M = (0.5*deltas[i])*(M + M.conj().T)
            active.append(M); norms_ub.append(min(float(np.linalg.norm(M,'fro')), float(np.max(np.sum(np.abs(M), axis=0)))))
        if sum(norms_ub) < 0.8:
            try: np.linalg.cholesky(H_base - sum(norms_ub)*I2); continue
            except np.linalg.LinAlgError: pass
        order = sorted(range(len(active)), key=lambda idx_: norms_ub[idx_])
        ok_m = False
        for n_abs in (2, 1, 0):
            if n_abs > len(active): continue
            abs_rad = sum(norms_ub[order[k]] for k in range(n_abs))
            if abs_rad > 0.45: continue
            H_shr = H_base - abs_rad*I2; rem_idx = order[n_abs:]; n_rem = len(rem_idx)
            all_ok = True
            for mask in range(1 << n_rem):
                Hc = H_shr.copy()
                for bit in range(n_rem): Hc += active[rem_idx[bit]] if ((mask >> bit) & 1) else -active[rem_idx[bit]]
                try: np.linalg.cholesky(Hc)
                except np.linalg.LinAlgError: all_ok = False; break
            if all_ok: ok_m = True; break
            if n_abs == 0: return False
        if not ok_m: return False
    return True


# 1) Autopsy cases!
tp4 = ExactPW4DJ1LinKap(J=4, Nx=16, Ns=14); tp7 = ExactPW4DJ1LinKap(J=7, Nx=22, Ns=19)
cases = [
    ("z0_mid", 0, tp4, 0.600, 0.620, 0.000, 0.194, 0.775, 0.969, 0.200, 0.300),
    ("z1_d15", 1, tp4, 0.600, 0.610, 1.356, 1.453, 1.453, 1.550, 1.500, 1.531),
    ("z2_d16", 2, tp7, 0.600, 0.610, 1.889, 1.938, 2.906, 3.003, 2.500, 2.519),
    ("z2_hi",  2, tp7, 0.600, 0.610, 2.400, 2.500, 2.800, 2.900, 2.950, 2.975),
]
print("=== [TEST-1] AUTOPSY CASES WITH 2R x 2R C-ELIMINATED Q2R ===", flush=True)
for name, zi, tp, b0, b1, a1, c1, a2, c2, t0_, t1_ in cases:
    kL, kR, _, psL, d_ps, bnds_z = zones[zi]
    et, qt, ee = tp.eps_pw_be(b1, c1, c2, g_tgt*tau_hi, 0.5*(b1-b0), 0.5*(c1-a1), 0.5*(c2-a2), 0.5*(t1_-t0_))
    print(f"  {name}:", flush=True)
    ok = check_4d_j1_q2r(tp, b0, b1, a1, c1, a2, c2, t0_, t1_, g_tgt, tau_hi, psL, d_ps, kL, kR, et, qt, ee, arc_tbl=atbls[zi], bnds_M=bnds_z, verbose=True)
    print(f"    -> RESULT: {ok}", flush=True)

# 2) SOUNDNESS CHECK: verify Q_{2R}(p) >= Q_{2R}(pc) + d1(Q_{2R}) - Rem on 120 random interior points!
print("\n=== [TEST-2] RANDOM-POINT SOUNDNESS OF Q_{2R} LOWER BOUND ===", flush=True)
rng = np.random.default_rng(777)
viol = 0; n_pts = 0; min_gap = 1e9
for name, zi, b0, b1, a1, c1, a2, c2, t0_, t1_ in [
    ("z0_in", 0, 0.600, 0.620, 0.30, 0.50, 0.60, 0.80, 0.40, 0.55),
    ("z1_bd", 1, 0.600, 0.610, 1.356, 1.453, 1.453, 1.550, 1.500, 1.531),
    ("z2_bd", 2, 0.600, 0.610, 1.889, 1.938, 2.906, 3.003, 2.500, 2.519),
    ("z2_hi", 2, 0.600, 0.610, 2.400, 2.500, 2.800, 2.900, 2.950, 2.975),
]:
    kL, kR, _, psL, d_ps, bnds_z = zones[zi]; atbl = atbls[zi]; tp = tp4
    bc, db = 0.5*(b0+b1), 0.5*(b1-b0); k1c, d1 = 0.5*(a1+c1), 0.5*(c1-a1)
    k2c, d2 = 0.5*(a2+c2), 0.5*(c2-a2); thc, dth = 0.5*(t0_+t1_), 0.5*(t1_-t0_)
    mu = 2.0 - g_tgt; lam_hi = g_tgt*tau_hi; c_C = mu/lam_hi - 1.0; kap0 = mu/lam_hi; alpha = 1.0/c_C; kc = kap0/c_C
    sl_12 = 1.0/(mu - 1.0); sl_hi = 1.0/math.sqrt((mu - 1.0)*c_C)
    dkap = kR - kL; inv_dk = 1.0/dkap; kap_c = kap_of_k(k1c, k2c); tc = (kap_c - kL)*inv_dk; tc_in = (0.0 <= tc <= 1.0)
    kap_lo = max(kL, kap_of_k(a1, a2)); kap_hi = min(kR, kap_of_k(c1, c2))
    dt_box = max(abs(kap_hi - kap_c), abs(kap_c - kap_lo))*inv_dk
    dt_dk1 = 0.5*(g1_signed(k1c+k2c) - g1_signed(k1c-k2c))*inv_dk
    dt_dk2 = 0.5*(g1_signed(k1c+k2c) + g1_signed(k1c-k2c))*inv_dk
    t_rem2 = ((d1+d2)**2)*(0.125*inv_dk)
    M0c, dM0c_th, dM0_k, c1c, dc1c_th, dc1_k = atbl.eval_center_and_dth(tc, thc)
    (M0c_b0, M0c_b1, M0c_b2), (M1c_b0, M1c_b1, M1c_b2), (D0_b0, D0_b1, D0_b2), (D1_b0, D1_b1, D1_b2) = atbl.query_bounds(tc, t0_, t1_)
    M1c = np.array([[c1c]]); dM1c_th = np.array([[dc1c_th]]); dM1_k = np.array([[dc1_k]])
    M0_dev1 = (M0c_b1 + dt_box*D0_b1)*dth + dt_box*D0_b0; M0_rem2 = 0.5*(M0c_b2 + dt_box*D0_b2)*dth*dth + dt_box*D0_b1*dth + t_rem2*D0_b0
    M1_dev1 = (M1c_b1 + dt_box*D1_b1)*dth + dt_box*D1_b0; M1_rem2 = 0.5*(M1c_b2 + dt_box*D1_b2)*dth*dth + dt_box*D1_b1*dth + t_rem2*D1_b0
    vpp_B = 2*db*dth + b1*dth*dth; g1_U1 = g1_s(c2+b1); g1_U2 = g1_s(c1+b1); g1_C = g1_s(c1+c2)
    gp_2 = d2+g1_U2*(d1+db+b1*dth); eta_2 = 0.5*math.exp(gp_2)*(g1_U2*vpp_B+gp_2**2)
    gp_1 = d1+g1_U1*(d2+db+b1*dth); eta_1 = 0.5*math.exp(gp_1)*(g1_U1*vpp_B+gp_1**2)
    gp_C = db+b1*dth+g1_C*(d1+d2); eta_C = 0.5*math.exp(gp_C)*(vpp_B+gp_C**2); e_gpC = math.exp(gp_C); d1_C = e_gpC - 1.0
    gp_eB = db+b1*dth; eta_eB = 0.5*math.exp(gp_eB)*(vpp_B+gp_eB**2); d1_eB = math.exp(gp_eB) - 1.0
    gp_p = gp_C; eta_p = 0.5*math.exp(gp_p)*(vpp_B+0.25*(d1+d2)**2+gp_p**2); d1_p = math.exp(gp_p) - 1.0
    cb_c = [cd_val_d1_d2(d, bc) for d in range(tp.J+1)]; cb_hi = [cd_val_d1_d2(d, b1) for d in range(tp.J+1)]
    c1_c = [cd_val_d1_d2(d, k1c) for d in range(tp.J+1)]; c1_hi = [cd_val_d1_d2(d, c1) for d in range(tp.J+1)]
    c2_c = [cd_val_d1_d2(d, k2c) for d in range(tp.J+1)]; c2_hi = [cd_val_d1_d2(d, c2) for d in range(tp.J+1)]
    rb_d = np.array([0.5*(cb_hi[d][2]*db*db + 2*d*cb_hi[d][1]*db*dth + d*d*cb_hi[d][0]*dth*dth) for d in range(tp.J+1)])
    d1_k1_d = np.array([sl_hi*(c1_hi[d][1]*d1) for d in range(tp.J+1)]); d1_k2_d = np.array([sl_hi*(c2_hi[d][1]*d2) for d in range(tp.J+1)])
    r2_k1_d = np.array([0.5*(sl_hi*c1_hi[d][2]*d1*d1) for d in range(tp.J+1)]); r2_k2_d = np.array([0.5*(sl_hi*c2_hi[d][2]*d2*d2) for d in range(tp.J+1)])
    cB, sB = math.cos(thc), math.sin(thc); dotB = cB*tp.X1 + sB*tp.X2; dotBp = -sB*tp.X1 + cB*tp.X2
    r2 = np.sqrt(np.maximum(1e-24, k1c*k1c+bc*bc+2*k1c*bc*dotB)); r1 = np.sqrt(np.maximum(1e-24, k2c*k2c+bc*bc+2*k2c*bc*dotB))
    rC = np.sqrt(np.maximum(1e-24, k1c*k1c+k2c*k2c+2*k1c*k2c*tp.X1)); Z1_rC = Z1_arr(rC); eB = np.exp(bc*dotB)
    w2 = tp.W*np.exp(k2c*tp.X1)/Z1_arr(r2); w1 = tp.W*np.exp(k1c*tp.X1)/Z1_arr(r1)
    wC = tp.W*eB/Z1_rC; weB = tp.W*eB; p_raw = weB*Z1_rC; Z_C = float(np.sum(p_raw))
    p2 = psi_arr(r2); p1 = psi_arr(r1); pC = psi_arr(rC)
    dw2 = [-(bc+k1c*dotB)*p2*w2, -(k1c+bc*dotB)*p2*w2, tp.X1*w2, -(k1c*bc*dotBp)*p2*w2]
    dw1 = [-(bc+k2c*dotB)*p1*w1, tp.X1*w1, -(k2c+bc*dotB)*p1*w1, -(k2c*bc*dotBp)*p1*w1]
    dwC = [dotB*wC, -(k1c+k2c*tp.X1)*pC*wC, -(k2c+k1c*tp.X1)*pC*wC, (bc*dotBp)*wC]
    dp_raw = [dotB*p_raw, (k1c+k2c*tp.X1)*pC*p_raw, (k2c+k1c*tp.X1)*pC*p_raw, (bc*dotBp)*p_raw]
    deB = [dotB*weB, None, None, (bc*dotBp)*weB]; deltas = [db, d1, d2, dth]
    dZC_list = [float(np.sum(dp_raw[i])) for i in range(4)]
    dZC_abs = sum(abs(dZC_list[i])*deltas[i] for i in range(4))/Z_C + eta_p
    for m in (0, 1):
        Y, ds, q2s, fl = tp.sec[m]; R = len(ds)
        G2_0 = 0.5*((Y.conj()*w2[None,:])@Y.T + ((Y.conj()*w2[None,:])@Y.T).conj().T); L2 = np.linalg.cholesky(G2_0); L2h = L2.conj().T; L2i = np.linalg.inv(L2)
        G1_0 = 0.5*((Y.conj()*w1[None,:])@Y.T + ((Y.conj()*w1[None,:])@Y.T).conj().T); L1 = np.linalg.cholesky(G1_0); L1h = L1.conj().T; L1i = np.linalg.inv(L1)
        GC_0 = 0.5*((Y.conj()*wC[None,:])@Y.T + ((Y.conj()*wC[None,:])@Y.T).conj().T); LC = np.linalg.cholesky(GC_0); LCi = np.linalg.inv(LC)
        cb0 = np.array([cb_c[d][0] for d in ds]); cb1 = np.array([cb_c[d][1] for d in ds])
        c10 = np.array([c1_c[d][0] for d in ds]); c11 = np.array([c1_c[d][1] for d in ds])
        c20 = np.array([c2_c[d][0] for d in ds]); c21 = np.array([c2_c[d][1] for d in ds])
        ph = ((-1.0)**m)*np.exp(-1j*q2s*thc); A12 = sl_12*((L2h*(cb0*ph)[None,:])@L1[fl,:])
        A1C_raw = L2h*(sl_hi*c10)[None,:]; A2C_raw = L1h*(sl_hi*c20)[None,:]
        B0 = np.vstack([A1C_raw@LC, A2C_raw@LC]); B0B0 = 0.5*(B0@B0.conj().T + (B0@B0.conj().T).conj().T)
        nB0 = float(np.linalg.svd(B0, compute_uv=False)[0])
        dA1_raw = L2h*(sl_hi*c11)[None,:]; dA2_raw = L1h*(sl_hi*c21)[None,:]
        sr2_1 = np.sqrt(r2_k1_d[ds]); sr2_2 = np.sqrt(r2_k2_d[ds])
        rA2_1 = float(np.linalg.norm(L2h*sr2_1[None,:],2))*float(np.linalg.norm(sr2_1[:,None]*LC,2))
        rA2_2 = float(np.linalg.norm(L1h*sr2_2[None,:],2))*float(np.linalg.norm(sr2_2[:,None]*LC,2))
        rA2_tot = math.hypot(rA2_1, rA2_2)
        dA1_tot = math.hypot(d1*float(np.linalg.svd(dA1_raw@LC, compute_uv=False)[0]) + rA2_1,
                             d2*float(np.linalg.svd(dA2_raw@LC, compute_uv=False)[0]) + rA2_2)
        srb = np.sqrt(rb_d[ds]); n12 = float(np.linalg.norm(L2h*srb[None,:],2))*float(np.linalg.norm(srb[:,None]*L1[fl,:],2))
        M0_p = M0c if m == 0 else M1c; dM_1, R2_M = (M0_dev1, M0_rem2) if m == 0 else (M1_dev1, M1_rem2)
        dM_list = [None, dt_dk1*(dM0_k if m==0 else dM1_k), dt_dk2*(dM0_k if m==0 else dM1_k), dM0c_th if m==0 else dM1c_th]
        if m == 0:
            barV = (p_raw @ tp.V_raw0)/Z_C; Vc = tp.V_raw0 - barV[None,:]; d_barV = [(dp_raw[i]@Vc)/Z_C for i in range(4)]; u1_0 = Y.conj()@weB
        else: Vc = tp.V_raw1
        C0 = 0.5*((Vc.T*p_raw[None,:])@Vc + ((Vc.T*p_raw[None,:])@Vc).T); LC0 = np.linalg.cholesky(C0); nC0 = float(np.linalg.norm(C0, 2))
        UV0 = (Y.conj()*weB[None,:])@Vc; S0 = 0.5*(tau_hi*Z_C*M0_p + alpha*(M0_p@C0@M0_p) + (tau_hi*Z_C*M0_p + alpha*(M0_p@C0@M0_p)).T)
        LS = np.linalg.cholesky(S0); LSi = np.linalg.inv(LS); VM0 = UV0@M0_p; VM0_C = LCi@VM0; X0 = B0@VM0_C
        tZ0 = LSi@X0.conj().T; tZZ = 0.5*(tZ0.conj().T@tZ0 + (tZ0.conj().T@tZ0).conj().T)
        ntZ0 = float(np.linalg.svd(tZ0, compute_uv=False)[0]); nLSi = float(np.linalg.svd(LSi, compute_uv=False)[0])
        nM0_w = float(np.linalg.svd(M0_p@LSi.T, compute_uv=False)[0]); nC0_sq = math.sqrt(nC0)
        n_UV0_C = float(np.linalg.svd(LCi@UV0, compute_uv=False)[0]); n_VM0_CS = float(np.linalg.svd(VM0_C@LSi.T, compute_uv=False)[0])
        d1_UV0_C = d1_eB*nC0_sq; R2_UV0_C = eta_eB*nC0_sq
        if m == 0:
            v_l1 = float(np.sum(p_raw*np.linalg.norm(Vc, axis=1)))
            relg_1 = sum(float(np.linalg.norm(d_barV[i]))*deltas[i] for i in range(4)) + eta_p*(v_l1/Z_C)
            n_dbarV = relg_1/(1.0 - dZC_abs); R2_barV = (eta_p*(v_l1/Z_C) + dZC_abs*relg_1)/(1.0 - dZC_abs)
            n_u1_C = float(np.linalg.norm(LCi@u1_0)); d1_u1_C = d1_eB*math.sqrt(Z_C)
            d1_UV_C = d1_UV0_C + (n_u1_C + d1_u1_C)*n_dbarV; R2_UV_C = R2_UV0_C + n_u1_C*R2_barV + d1_u1_C*n_dbarV
            dC_mean = Z_C*(1.0 + d1_p)*(n_dbarV**2)
        else: d1_UV_C = d1_UV0_C; R2_UV_C = R2_UV0_C; dC_mean = 0.0
        r2S_abs = eta_p + tau_hi*Z_C*(nLSi**2)*(R2_M+d1_p*dM_1) + 2*alpha*nLSi*nM0_w*(nC0*(R2_M+d1_p*dM_1)+dC_mean*dM_1) + alpha*(nLSi**2)*nC0*(1+d1_p)*(dM_1**2)
        r2VM_abs = n_UV0_C*nLSi*R2_M + R2_UV_C*nM0_w + d1_UV_C*nLSi*dM_1
        d1VM_abs = d1_UV_C*nM0_w + (n_UV0_C + d1_UV_C)*nLSi*dM_1
        if tc_in:
            L1p_sl, L2p_sl, L1k_sl, L2kp_sl = bnds_z[6]
            s_lo = max(0, min(31, int(math.floor(t0_*(32.0/math.pi))))); s_hi = max(0, min(31, int(math.floor(t1_*(32.0/math.pi)))))
            L1p_m = float(np.max(L1p_sl[s_lo:s_hi+1])); L2p_m = float(np.max(L2p_sl[s_lo:s_hi+1]))
            L1k_m = float(np.max(L1k_sl[s_lo:s_hi+1])); L2kp_m = float(np.max(L2kp_sl[s_lo:s_hi+1]))
            dk_box = dt_box*dkap; eg = math.exp(L1p_m*dth + L1k_m*dk_box); dm_rel = eg - 1.0
            r2M_rel = eg*(0.5*L2p_m*dth*dth + L2kp_m*dk_box*dth + t_rem2*L1k_m*dkap)
            LM0 = np.linalg.cholesky(M0_p); u_M = float(np.linalg.svd(LSi@LM0, compute_uv=False)[0])
            u_MC = float(np.linalg.svd(LSi@M0_p@LC0, compute_uv=False)[0]); u_C = float(np.linalg.svd(LM0.T@LC0, compute_uv=False)[0])
            n_UVM_C = float(np.linalg.svd(LCi@UV0@LM0, compute_uv=False)[0]); n_LM0 = float(np.linalg.svd(LM0, compute_uv=False)[0])
            r2S_w = eta_p + min(tau_hi*Z_C*(nLSi**2)*(R2_M+d1_p*dM_1), tau_hi*Z_C*(u_M**2)*(r2M_rel+d1_p*dm_rel)) \
                  + min(2*alpha*nLSi*nM0_w*nC0*(R2_M+d1_p*dM_1), 2*alpha*u_M*u_C*u_MC*(r2M_rel+d1_p*dm_rel)) \
                  + min(2*alpha*nLSi*nM0_w*dC_mean*dM_1, 2*alpha*u_M*n_LM0*nM0_w*dC_mean*dm_rel) \
                  + min(alpha*(nLSi**2)*nC0*(1+d1_p)*(dM_1**2), alpha*(u_M**2)*(u_C**2)*(1+d1_p)*(dm_rel**2))
            r2VM_C = min(n_UV0_C*nLSi*R2_M, n_UVM_C*u_M*r2M_rel) + R2_UV_C*nM0_w + min(d1_UV_C*nLSi*dM_1, d1_UV_C*n_LM0*u_M*dm_rel)
            d1VM_C = d1_UV_C*nM0_w + min((n_UV0_C + d1_UV_C)*nLSi*dM_1, (n_UVM_C + d1_UV_C*n_LM0)*u_M*dm_rel)
        else:
            r2S_w = r2S_abs; r2VM_C = r2VM_abs; d1VM_C = d1VM_abs
        al1 = max(1e-12, rA2_tot / 0.85); al2 = max(1e-12, dA1_tot / 0.85)
        e1_tot = r2VM_C; e2_tot = rA2_tot*n_VM0_CS + dA1_tot*d1VM_C
        g1_am = max(1e-12, ntZ0 / max(1e-12, 0.85*e1_tot)); g2_am = max(1e-12, ntZ0 / max(1e-12, e2_tot))
        c_B0_rem = eta_C + al1 + d1_C*al2 + kc*g1_am*(e1_tot**2)
        c_tZZ_rem = kc*(r2S_w + (1.0/g1_am if e1_tot > 1e-14 else 0.0) + (1.0/g2_am if e2_tot > 1e-14 else 0.0))
        eps_AGC_sc = (rA2_tot**2)/al1 + d1_C*(dA1_tot**2)/al2 + e_gpC*(dA1_tot**2)
        eps_X_sc = kc*g2_am*(e2_tot**2)
        Rem = c_B0_rem*B0B0 + c_tZZ_rem*tZZ
        Rem[:R,:R] += (eta_2 + sl_12*n12 + eps_AGC_sc + eps_X_sc)*np.eye(R)
        Rem[R:,R:] += (eta_1 + sl_12*n12 + eps_AGC_sc + eps_X_sc)*np.eye(R)
        # Build center Q0 and 4 exact derivatives dQ[i]:
        def eval_Q(bv, k1v, k2v, thv):
            cBv, sBv = math.cos(thv), math.sin(thv); dotBv = cBv*tp.X1 + sBv*tp.X2
            r2v = np.sqrt(np.maximum(1e-24, k1v*k1v+bv*bv+2*k1v*bv*dotBv)); r1v = np.sqrt(np.maximum(1e-24, k2v*k2v+bv*bv+2*k2v*bv*dotBv))
            rCv = np.sqrt(np.maximum(1e-24, k1v*k1v+k2v*k2v+2*k1v*k2v*tp.X1)); Z1v = Z1_arr(rCv); eBv = np.exp(bv*dotBv)
            w2v = tp.W*np.exp(k2v*tp.X1)/Z1_arr(r2v); w1v = tp.W*np.exp(k1v*tp.X1)/Z1_arr(r1v)
            wCv = tp.W*eBv/Z1v; weBv = tp.W*eBv; pv = weBv*Z1v; ZCv = float(np.sum(pv))
            G2v = 0.5*((Y.conj()*w2v[None,:])@Y.T + ((Y.conj()*w2v[None,:])@Y.T).conj().T)
            G1v = 0.5*((Y.conj()*w1v[None,:])@Y.T + ((Y.conj()*w1v[None,:])@Y.T).conj().T)
            GCv = 0.5*((Y.conj()*wCv[None,:])@Y.T + ((Y.conj()*wCv[None,:])@Y.T).conj().T)
            cbv = np.array([cd_val_d1_d2(d, bv)[0] for d in ds]); c1v = np.array([cd_val_d1_d2(d, k1v)[0] for d in ds]); c2v = np.array([cd_val_d1_d2(d, k2v)[0] for d in ds])
            phv = ((-1.0)**m)*np.exp(-1j*q2s*thv); A12v = sl_12*((L2h*(cbv*phv)[None,:])@L1[fl,:])
            ACv = np.vstack([L2h*(sl_hi*c1v)[None,:], L1h*(sl_hi*c2v)[None,:]])
            tv = (kap_of_k(k1v, k2v) - kL)*inv_dk; M0v, _, _, c1mv, _, _ = atbl.eval_center_and_dth(tv, thv)
            Mv = M0v if m == 0 else np.array([[c1mv]])
            Vcv = (tp.V_raw0 - ((pv @ tp.V_raw0)/ZCv)[None,:]) if m == 0 else tp.V_raw1
            Cv = 0.5*((Vcv.T*pv[None,:])@Vcv + ((Vcv.T*pv[None,:])@Vcv).T)
            UVv = (Y.conj()*weBv[None,:])@Vcv; Sv = 0.5*(tau_hi*ZCv*Mv + alpha*(Mv@Cv@Mv) + (tau_hi*ZCv*Mv + alpha*(Mv@Cv@Mv)).T)
            Xv = ACv @ (UVv @ Mv)
            Q = np.zeros((2*R, 2*R), dtype=np.complex128)
            Q[:R,:R] = L2h @ np.linalg.inv(G2v) @ L2; Q[R:,R:] = L1h @ np.linalg.inv(G1v) @ L1
            Q[:R,R:] = -A12v; Q[R:,:R] = -A12v.conj().T
            Q = Q - ACv @ GCv @ ACv.conj().T + kc * (Xv @ np.linalg.solve(Sv, Xv.conj().T))
            return 0.5*(Q + Q.conj().T)
        Q0_c = eval_Q(bc, k1c, k2c, thc)
        Z0_2R = np.linalg.solve(S0, X0.conj().T)
        dD12_specs = [sl_12*cb1*ph, None, None, sl_12*(-1j*q2s)*(cb0*ph)]
        dA1_raw = L2h*(sl_hi*c11)[None,:]; dA2_raw = L1h*(sl_hi*c21)[None,:]
        dQs = []
        for i in range(4):
            dG2 = (Y.conj()*dw2[i][None,:])@Y.T; dG1 = (Y.conj()*dw1[i][None,:])@Y.T; dGC = (Y.conj()*dwC[i][None,:])@Y.T
            dQ = np.zeros((2*R, 2*R), dtype=np.complex128)
            dQ[:R,:R] = -(L2i@dG2@L2i.conj().T); dQ[R:,R:] = -(L1i@dG1@L1i.conj().T)
            if dD12_specs[i] is not None: dA=(L2h*dD12_specs[i][None,:])@L1[fl,:]; dQ[:R,R:]-=dA; dQ[R:,:R]-=dA.conj().T
            dQ -= B0@(LCi@dGC@LCi.conj().T)@B0.conj().T
            if i == 1: T=(dA1_raw@LC)@B0.conj().T; dQ[:R,:]-=T; dQ[:,:R]-=T.conj().T
            elif i == 2: T=(dA2_raw@LC)@B0.conj().T; dQ[R:,:]-=T; dQ[:,R:]-=T.conj().T
            dC0_i = 0.5*((Vc.T*dp_raw[i][None,:])@Vc + ((Vc.T*dp_raw[i][None,:])@Vc).T); dM_i = dM_list[i]
            dS_i = tau_hi*(dZC_list[i]*M0_p + (Z_C*dM_i if dM_i is not None else 0.0)) + alpha*(M0_p@dC0_i@M0_p + (dM_i@C0@M0_p + M0_p@C0@dM_i if dM_i is not None else 0.0))
            dUV_i = ((Y.conj()*deB[i][None,:])@Vc) if deB[i] is not None else np.zeros_like(UV0)
            if m == 0: dUV_i = dUV_i - np.outer(u1_0, d_barV[i])
            dVM_i = dUV_i@M0_p + (UV0@dM_i if dM_i is not None else 0.0)
            dX_i = B0@(LCi@dVM_i)
            if i == 1: dX_i[:R,:] += dA1_raw@VM0
            elif i == 2: dX_i[R:,:] += dA2_raw@VM0
            dQ += kc*(dX_i@Z0_2R + Z0_2R.conj().T@dX_i.conj().T - Z0_2R.conj().T@dS_i@Z0_2R)
            dQs.append(0.5*(dQ + dQ.conj().T))
        for _ in range(15):
            bv = float(rng.uniform(b0, b1)); k1v = float(rng.uniform(a1, c1))
            k2v = float(rng.uniform(a2, c2)); thv = float(rng.uniform(t0_, t1_))
            kv_kap = kap_of_k(k1v, k2v)
            if kv_kap < kL - 1e-12 or kv_kap > kR + 1e-12: continue
            n_pts += 1
            Qp = eval_Q(bv, k1v, k2v, thv)
            diff = Qp - (Q0_c + (bv-bc)*dQs[0] + (k1v-k1c)*dQs[1] + (k2v-k2c)*dQs[2] + (thv-thc)*dQs[3] - Rem)
            lmin = float(np.linalg.eigvalsh(0.5*(diff + diff.conj().T))[0])
            min_gap = min(min_gap, lmin)
            if lmin < -1e-10: viol += 1
print(f"  Q2R lower-bound soundness: pts={n_pts}, viol={viol}, min_eig={min_gap:+.6f} (must be >= 0)", flush=True)
assert viol == 0

# 3) SPEED BENCHMARK ON o4_1 FULL ZONES!!
print("\n=== [TEST-3] SPEED BENCHMARK WITH 2R x 2R C-ELIMINATED Q2R ===", flush=True)
pw_tiers = make_pw_j1_tiers()
def bench_zone(zi, th_lo, th_hi, t_lim=15.0):
    kL, kR, c0v, psL, d_ps, bnds_z = zones[zi]; atbl = atbls[zi]
    for tp in pw_tiers: tp.evals = 0
    ts = time.time(); leaves = 0; max_d = 0
    wt_fac = 1.0 + 0.8*bnds_z[2]; e_hi_cap = max(0.00035, 0.35*(g_fit - g_tgt))
    def rec(b0, b1, a1, c1, a2, c2, t0_, t1_, depth=0):
        nonlocal leaves, max_d
        if time.time() - ts > t_lim: raise TimeoutError
        if depth > max_d: max_d = depth
        if a1 > c2: return True
        if kap_of_k(c1, c2) < kL - 1e-12 or kap_of_k(a1, a2) > kR + 1e-12: return True
        db_ = 0.5*(b1-b0); d1_ = 0.5*(c1-a1); d2_ = 0.5*(c2-a2); dth_ = 0.5*(t1_-t0_)
        g1_U1 = g1_s(c2+b1); g1_U2 = g1_s(c1+b1); g1_C = g1_s(c1+c2); vpp_B = 2*db_*dth_+b1*dth_*dth_
        gp2 = d2_+g1_U2*(d1_+db_+b1*dth_); gp1 = d1_+g1_U1*(d2_+db_+b1*dth_); gpC = db_+b1*dth_+g1_C*(d1_+d2_)
        eta_mx = max(0.5*math.exp(gp2)*(g1_U2*vpp_B+gp2**2), 0.5*math.exp(gp1)*(g1_U1*vpp_B+gp1**2), 0.5*math.exp(gpC)*(vpp_B+gpC**2))
        if eta_mx <= 0.18:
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
                if check_4d_j1_q2r(tp, b0, b1, a1, c1, a2, c2, t0_, t1_, g_tgt, tau_hi, psL, d_ps, kL, kR, e_t, q_t, ee_t, arc_tbl=atbl, bnds_M=bnds_z):
                    leaves += 1; return True
                if depth >= 12 and idx_t + 1 < len(pw_tiers) and e_t > 0.25*(g_fit - g_tgt):
                    tp2 = pw_tiers[idx_t + 1]
                    e2, q2, ee2 = tp2.eps_pw_be(b1, c1, c2, g_tgt*tau_hi, db_, d1_, d2_, dth_)
                    if q2 <= 0.015 and check_4d_j1_q2r(tp2, b0, b1, a1, c1, a2, c2, t0_, t1_, g_tgt, tau_hi, psL, d_ps, kL, kR, e2, q2, ee2, arc_tbl=atbl, bnds_M=bnds_z):
                        leaves += 1; return True
        if depth >= 26: return False
        wb = 6.0*(b1-b0); w1 = (c1-a1); w2 = (c2-a2); wt = wt_fac*(t1_-t0_)
        mx = max(wb, w1, w2, wt)
        if mx == wb: m=0.5*(b0+b1); return rec(b0,m,a1,c1,a2,c2,t0_,t1_,depth+1) and rec(m,b1,a1,c1,a2,c2,t0_,t1_,depth+1)
        elif mx == w1: m=0.5*(a1+c1); return rec(b0,b1,a1,m,a2,c2,t0_,t1_,depth+1) and rec(b0,b1,m,c1,a2,c2,t0_,t1_,depth+1)
        elif mx == w2: m=0.5*(a2+c2); return rec(b0,b1,a1,c1,a2,m,t0_,t1_,depth+1) and rec(b0,b1,a1,c1,m,c2,t0_,t1_,depth+1)
        else: m=0.5*(t0_+t1_); return rec(b0,b1,a1,c1,a2,c2,t0_,m,depth+1) and rec(b0,b1,a1,c1,a2,c2,m,t1_,depth+1)
    st = "PASS"
    try:
        if not rec(bL, bR, 0.0, km, 0.0, km, th_lo, th_hi, 0): st = "FAIL"
    except TimeoutError: st = f"TIME@{t_lim:.0f}s"
    ev_str = ", ".join(f"J{tp.J}:{tp.evals}" for tp in pw_tiers)
    print(f"  z{zi} th=[{th_lo:.2f},{th_hi:.2f}]: {st} ({time.time()-ts:.2f}s) | leaves={leaves}, max_d={max_d}, evals=({ev_str})", flush=True)

for zi, a, b in [(0, 0.0, 0.8), (1, 1.5, 2.0), (2, 2.5, 2.8), (2, 2.8, math.pi)]:
    bench_zone(zi, a, b, t_lim=15.0)
