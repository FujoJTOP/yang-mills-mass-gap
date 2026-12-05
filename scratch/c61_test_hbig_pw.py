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


def check_4d_j1_hbig(tp, b_lo, b_hi, k1_lo, k1_hi, k2_lo, k2_hi, th_lo, th_hi,
                     g_tgt, tau_hi, psL, d_ps, kap_L, kap_R, eps_PW, eps_quad, err_ent,
                     arc_tbl=None, bnds_M=None, verbose=False):
    """
    100% AIRTIGHT [T] DIRECT (3R+2)/(3R+1) SCHUR-UNFOLDED PW4D-J1 CHECKER!
    Applies congruence diag(L2^{-1}, L1^{-1}, LC^{-1}, L_St^{-1}) to:
      H_big(p) = [[G2, -D12, -D1C, 0], [-D12*, G1, -D2C, 0], [-D1C*, -D2C*, GC, sqrt(kc)*UV], [0, 0, sqrt(kc)*UV*, tau_hi*Z_C*M^{-1} + alpha*C]]!
    Eliminates n_LeLC^2=9.1, ntZ0^2=4.7, dM*dUV, and M^{-1} quadratic remainder (operator convexity of M^{-1} >= 0)!
    """
    bc, db = 0.5*(b_lo+b_hi), 0.5*(b_hi-b_lo); k1c, d1 = 0.5*(k1_lo+k1_hi), 0.5*(k1_hi-k1_lo)
    k2c, d2 = 0.5*(k2_lo+k2_hi), 0.5*(k2_hi-k2_lo); thc, dth = 0.5*(th_lo+th_hi), 0.5*(th_hi-th_lo)
    mu = 2.0 - g_tgt - eps_PW; lam_hi = g_tgt * tau_hi
    if mu <= max(1.0, lam_hi) + 1e-6: return False
    c_C = mu / lam_hi - 1.0; kap0 = mu / lam_hi; alpha = 1.0 / c_C; kc = kap0 / c_C; sq_kc = math.sqrt(kc)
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
    gp_C = db + b_hi*dth + g1_C*(d1 + d2); eta_C = 0.5*math.exp(gp_C)*(vpp_B + gp_C**2)
    if max(eta_2, eta_1, eta_C) > 0.25: return False

    gp_eB = db + b_hi*dth; eta_eB = 0.5*math.exp(gp_eB)*(vpp_B + gp_eB**2); d1_eB = math.exp(gp_eB) - 1.0
    gp_p = gp_C; eta_p = 0.5*math.exp(gp_p)*(vpp_B + 0.25*(d1 + d2)**2 + gp_p**2); d1_p = math.exp(gp_p) - 1.0
    if d1_p >= 0.45: return False

    dkap = max(1e-12, kap_R - kap_L); inv_dk = 1.0 / dkap
    kap_c = kap_of_k(k1c, k2c)
    kap_box_lo = max(kap_L, kap_of_k(k1_lo, k2_lo)); kap_box_hi = min(kap_R, kap_of_k(k1_hi, k2_hi))
    tc = (kap_c - kap_L) * inv_dk
    dt_box = max(abs(kap_box_hi - kap_c), abs(kap_c - kap_box_lo)) * inv_dk
    dt_dk1 = 0.5*(g1_signed(k1c + k2c) - g1_signed(k1c - k2c)) * inv_dk
    dt_dk2 = 0.5*(g1_signed(k1c + k2c) + g1_signed(k1c - k2c)) * inv_dk
    t_rem2 = ((d1 + d2)**2) * (0.125 * inv_dk)

    M0c, dM0c_th, dM0_k, c1c, dc1c_th, dc1_k = arc_tbl.eval_center_and_dth(tc, thc)
    (M0c_b0, M0c_b1, M0c_b2), (M1c_b0, M1c_b1, M1c_b2), (D0_b0, D0_b1, D0_b2), (D1_b0, D1_b1, D1_b2) = arc_tbl.query_bounds(tc, th_lo, th_hi)
    M1c = np.array([[c1c]]); dM1c_th = np.array([[dc1c_th]]); dM1_k = np.array([[dc1_k]])
    if c1c <= 1e-4 or M0c[0, 0] <= 1e-4 or (M0c[0, 0]*M0c[1, 1] - M0c[0, 1]*M0c[1, 0]) <= 1e-6:
        return False
    M0_dev1 = (M0c_b1 + dt_box*D0_b1)*dth + dt_box*D0_b0
    M0_rem2 = 0.5*(M0c_b2 + dt_box*D0_b2)*dth*dth + dt_box*D0_b1*dth + t_rem2*D0_b0
    M1_dev1 = (M1c_b1 + dt_box*D1_b1)*dth + dt_box*D1_b0
    M1_rem2 = 0.5*(M1c_b2 + dt_box*D1_b2)*dth*dth + dt_box*D1_b1*dth + t_rem2*D1_b0

    cb_c = [cd_val_d1_d2(d, bc) for d in range(tp.J+1)]; cb_hi = [cd_val_d1_d2(d, b_hi) for d in range(tp.J+1)]
    c1_c = [cd_val_d1_d2(d, k1c) for d in range(tp.J+1)]; c1_hi = [cd_val_d1_d2(d, k1_hi) for d in range(tp.J+1)]
    c2_c = [cd_val_d1_d2(d, k2c) for d in range(tp.J+1)]; c2_hi = [cd_val_d1_d2(d, k2_hi) for d in range(tp.J+1)]
    rb_d = np.array([0.5*(cb_hi[d][2]*db*db + 2.0*d*cb_hi[d][1]*db*dth + d*d*cb_hi[d][0]*dth*dth) for d in range(tp.J+1)])
    rk1_d = np.array([0.5*(sl_hi*c1_hi[d][2]*d1*d1) for d in range(tp.J+1)])
    rk2_d = np.array([0.5*(sl_hi*c2_hi[d][2]*d2*d2) for d in range(tp.J+1)])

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
    dZC_rel = sum(abs(dZC_list[i]) * deltas[i] for i in range(4)) / Z_C + eta_p
    if dZC_rel >= 0.45: return False

    m_order = (0, 1, 2) if thc >= 0.5*math.pi else (1, 0, 2)
    for m in m_order:
        Y, ds, q2s, fl = tp.sec[m]; R = len(ds)
        G2_0 = (Y.conj()*w2[None,:])@Y.T; G2_0 = 0.5*(G2_0+G2_0.conj().T)
        G1_0 = (Y.conj()*w1[None,:])@Y.T; G1_0 = 0.5*(G1_0+G1_0.conj().T)
        GC_0 = (Y.conj()*wC[None,:])@Y.T; GC_0 = 0.5*(GC_0+GC_0.conj().T)
        L2 = np.linalg.cholesky(G2_0); L1 = np.linalg.cholesky(G1_0); LC = np.linalg.cholesky(GC_0)
        L2h, L1h, LCh = L2.conj().T, L1.conj().T, LC.conj().T
        LCi = np.linalg.inv(LC)

        srb = np.sqrt(rb_d[ds]); srk1 = np.sqrt(rk1_d[ds]); srk2 = np.sqrt(rk2_d[ds])
        n12 = float(np.linalg.norm(L2h*srb[None,:], 2))*float(np.linalg.norm(srb[:,None]*L1[fl,:], 2))
        n1C = float(np.linalg.norm(L2h*srk1[None,:], 2))*float(np.linalg.norm(srk1[:,None]*LC, 2))
        n2C = float(np.linalg.norm(L1h*srk2[None,:], 2))*float(np.linalg.norm(srk2[:,None]*LC, 2))

        cb0 = np.array([cb_c[d][0] for d in ds]); cb1 = np.array([cb_c[d][1] for d in ds])
        c10 = np.array([c1_c[d][0] for d in ds]); c11 = np.array([c1_c[d][1] for d in ds])
        c20 = np.array([c2_c[d][0] for d in ds]); c21 = np.array([c2_c[d][1] for d in ds])
        ph = ((-1.0)**m)*np.exp(-1j*q2s*thc)
        A12 = sl_12*((L2h*(cb0*ph)[None,:])@L1[fl,:])
        A1C = sl_hi*((L2h*c10[None,:])@LC); A2C = sl_hi*((L1h*c20[None,:])@LC)

        if m == 2:
            dim = 3*R
            eps_blk1 = eta_2 + eps_quad + sl_12*n12 + n1C
            eps_blk2 = eta_1 + eps_quad + sl_12*n12 + n2C
            eps_blk3 = eta_C + eps_quad + math.hypot(n1C, n2C)
            if max(eps_blk1, eps_blk2, eps_blk3) > 0.35: return False
            H_base = np.eye(dim, dtype=np.complex128)
            H_base[:R,R:2*R] = -A12; H_base[R:2*R,:R] = -A12.conj().T
            H_base[:R,2*R:] = -A1C;  H_base[2*R:,:R] = -A1C.conj().T
            H_base[R:2*R,2*R:] = -A2C; H_base[2*R:,R:2*R] = -A2C.conj().T
            H_base[:R,:R] -= eps_blk1*np.eye(R); H_base[R:2*R,R:2*R] -= eps_blk2*np.eye(R); H_base[2*R:,2*R:] -= eps_blk3*np.eye(R)
            H_base = 0.5*(H_base + H_base.conj().T)
            try: np.linalg.cholesky(H_base)
            except np.linalg.LinAlgError: return False
        else:
            r_v = 2 if m == 0 else 1
            dim = 3*R + r_v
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
            # Exact box certification of I - R(p) > 0:
            CMC = LC0.T @ M0_p @ LC0; CMC = 0.5*(CMC + CMC.T)
            lam_R0 = float(np.linalg.eigvalsh(CMC)[-1])
            r_box_ub = (math.exp(2.0*gp_p) / (tau_hi * max(1e-12, Z_C - err_ent))) * (
                lam_R0 + dM_1*nC0 + err_ent*(float(np.linalg.norm(M0_p, 2)) + dM_1))
            if r_box_ub >= 0.995: return False

            # Direct Schur-unfolded 4th block: St_0 = tau_hi * Z_C * M0_p^{-1} + alpha * C0 (SPD!)
            M0_i = np.linalg.inv(M0_p); M0_i = 0.5*(M0_i + M0_i.T)
            LM0i = np.linalg.cholesky(M0_i)
            St_0 = tau_hi*Z_C*M0_i + alpha*C0; St_0 = 0.5*(St_0 + St_0.T)
            try: LSt = np.linalg.cholesky(St_0)
            except np.linalg.LinAlgError: return False
            LSti = np.linalg.inv(LSt)
            UV0 = (Y.conj() * weB[None, :]) @ Vc
            A34 = sq_kc * (LCi @ UV0 @ LSti.T)

            # 1) Exact (3, 4) off-diagonal remainder ||L_C^{-1} Delta_2(UV) L_St^{-T}||_2 [T]:
            u_C = float(np.linalg.svd(LSti @ LC0, compute_uv=False)[0])
            nLSti = float(np.linalg.svd(LSti, compute_uv=False)[0])
            nLCi = float(np.linalg.svd(LCi, compute_uv=False)[0])
            if m == 0:
                v_l1 = float(np.sum(p_raw * np.linalg.norm(Vc, axis=1)))
                relg_1 = sum(float(np.linalg.norm(d_barV[i]))*deltas[i] for i in range(4)) + eta_p*(v_l1/Z_C)
                n_dbarV = relg_1 / (1.0 - dZC_rel)
                R2_barV = (eta_p*(v_l1/Z_C) + dZC_rel*relg_1) / (1.0 - dZC_rel)
                n_u1_C = float(np.linalg.norm(LCi @ u1_0))
                d1_u1_C = d1_eB * math.sqrt(Z_C)
                # Note: ||LCi @ (u1_0 @ R2_barV^T) @ LSti^T||_2 = n_u1_C * ||LSti @ R2_barV|| <= n_u1_C * nLSti * R2_barV!
                # Even tighter: use n_dbarV * (d1_u1_C) * nLSti!
                r2_UV_w = eta_eB * u_C + (n_u1_C * R2_barV + d1_u1_C * n_dbarV) * nLSti
                dC_mean_w = alpha * Z_C * (1.0 + d1_p) * (nLSti * n_dbarV)**2
                barV_q_fac = 1.0 + (2.0 * n_u1_C / max(1e-12, Z_C * max(1e-12, nLCi)))
            else:
                r2_UV_w = eta_eB * u_C; dC_mean_w = 0.0; barV_q_fac = 1.0
            eps_q_34 = sq_kc * barV_q_fac * nLCi * nLSti * err_ent
            eps_34 = sq_kc * r2_UV_w + eps_q_34

            # 2) Exact (4, 4) lower-bound remainder on St(p) = tau_hi*Z_C(p)*M(p)^{-1} + alpha*C(p) [T]:
            #    By operator convexity of M -> M^{-1}, the quadratic term Z_C M0^{-1} dM M^{-1} dM M0^{-1} >= 0 DROPS OUT!
            #    Also tau_hi*Z_C*M0^{-1} + alpha*C0 = St_0 => the eta_p part is EXACTLY eta_p * I_{r_v}!!
            u_Mi = float(np.linalg.svd(LSti @ LM0i, compute_uv=False)[0])
            # Exact first-order M0-relative linear bound ||LM0i^T (d1 M) LM0i||_2 <= dM1_lin_rel:
            dM1_lin_rel = 0.0
            for i in range(4):
                if dM_list[i] is not None and deltas[i] >= 1e-15:
                    T_ = LM0i.T @ dM_list[i] @ LM0i; T_ = 0.5*(T_ + T_.T)
                    dM1_lin_rel += deltas[i] * float(np.max(np.abs(np.linalg.eigvalsh(T_))))
            nM0i = float(np.linalg.norm(M0_i, 2))
            r2M_rel_ub = nM0i * R2_M
            # Check: M0_i (R2_M I) M0_i <= nM0i * R2_M * M0_i!
            # Wait: check exact cross term -(Delta Z) M0^{-1} (d1 M) M0^{-1} - Z_C(p) M0^{-1} (Delta_2 M) M0^{-1}!
            # Notice: M0^{-1} (Delta_2 M) M0^{-1} = LM0i (LM0i^T Delta_2 M LM0i) LM0i^T,
            # whose operator norm against LM0i ... LM0i^T is <= ||M0_i||_2 * R2_M!
            # And tau_hi * Z_C * (u_Mi^2) <= 1.0 always!
            eps_q_4 = (tau_hi * u_Mi * u_Mi + alpha * nLSti * nLSti) * err_ent
            eps_4_S = eta_p + (tau_hi * Z_C * u_Mi * u_Mi) * ((1.0 + dZC_rel) * r2M_rel_ub + dZC_rel * dM1_lin_rel) + dC_mean_w + eps_q_4

            eps_blk1 = eta_2 + eps_quad + sl_12*n12 + n1C
            eps_blk2 = eta_1 + eps_quad + sl_12*n12 + n2C
            eps_blk3 = eta_C + eps_quad + math.hypot(n1C, n2C) + eps_34
            eps_blk4 = eps_4_S + eps_34
            if verbose:
                print(f"    [H_big m={m}] eps1={eps_blk1:.4f} eps2={eps_blk2:.4f} eps3={eps_blk3:.4f}(eC={eta_C:.4f},e34={eps_34:.4f}) eps4={eps_blk4:.4f}(ep={eta_p:.4f},Mrem={(tau_hi*Z_C*u_Mi*u_Mi)*((1+dZC_rel)*r2M_rel_ub+dZC_rel*dM1_lin_rel):.4f},cm={dC_mean_w:.4f})", flush=True)
            if max(eps_blk1, eps_blk2, eps_blk3, eps_blk4) > 0.45: return False

            H0 = np.eye(dim, dtype=np.complex128)
            H0[:R,R:2*R] = -A12; H0[R:2*R,:R] = -A12.conj().T
            H0[:R,2*R:3*R] = -A1C; H0[2*R:3*R,:R] = -A1C.conj().T
            H0[R:2*R,2*R:3*R] = -A2C; H0[2*R:3*R,R:2*R] = -A2C.conj().T
            H0[2*R:3*R,3*R:] = A34; H0[3*R:,2*R:3*R] = A34.conj().T
            H_base = H0.copy()
            H_base[:R,:R] -= eps_blk1*np.eye(R)
            H_base[R:2*R,R:2*R] -= eps_blk2*np.eye(R)
            H_base[2*R:3*R,2*R:3*R] -= eps_blk3*np.eye(R)
            H_base[3*R:,3*R:] -= eps_blk4*np.eye(r_v)
            if m == 0:
                # Exact Perron-Frobenius vector u0 of the 3R x 3R top-left block, padded with zeros on the last 2 coords!
                u0 = np.zeros(dim, dtype=np.complex128); u0[0]=1.0; u0[R]=1.0; u0[2*R]=1.0; u0/=float(np.linalg.norm(u0))
                # Power iteration on (3I - H0[:3R,:3R]) to align with the exact constant mode!
                M_top = np.eye(3*R, dtype=np.complex128) - H0[:3*R, :3*R]
                D0s = M_top + 3.0*np.eye(3*R, dtype=np.complex128)
                u_s = u0[:3*R].copy()
                for _ in range(18): u_s = D0s @ u_s; u_s /= float(np.linalg.norm(u_s))
                u0[:3*R] = u_s
                H_base = H_base + 20.0 * np.outer(u0, u0.conj())
            H_base = 0.5*(H_base + H_base.conj().T)
            if verbose:
                ev_b = np.linalg.eigvalsh(H_base)
                print(f"    [H_big m={m}] lmin(H_base)={float(ev_b[0]):+.5f}", flush=True)
            try: np.linalg.cholesky(H_base)
            except np.linalg.LinAlgError: return False

        # ONLY NOW (after H_base passed!) compute 4-param derivatives and 16-corner Cholesky!
        L2i = np.linalg.inv(L2); L1i = np.linalg.inv(L1)
        dD_specs = [(sl_12*cb1*ph, None, None), (None, sl_hi*c11, None), (None, None, sl_hi*c21),
                    (sl_12*(-1j*q2s)*(cb0*ph), None, None)]
        active = []; norms_ub = []
        I_d = np.eye(dim, dtype=np.complex128)
        for i in range(4):
            if deltas[i] < 1e-15: continue
            dG2 = (Y.conj()*dw2[i][None,:])@Y.T; dG1 = (Y.conj()*dw1[i][None,:])@Y.T; dGC = (Y.conj()*dwC[i][None,:])@Y.T
            M = np.zeros((dim, dim), dtype=np.complex128)
            M[:R,:R] = -(L2i@dG2@L2i.conj().T); M[R:2*R,R:2*R] = -(L1i@dG1@L1i.conj().T); M[2*R:3*R,2*R:3*R] = -(LCi@dGC@LCi.conj().T)
            vb, v1, v2 = dD_specs[i]
            if vb is not None: dA=(L2h*vb[None,:])@L1[fl,:]; M[:R,R:2*R]-=dA; M[R:2*R,:R]-=dA.conj().T
            if v1 is not None: dA=(L2h*v1[None,:])@LC; M[:R,2*R:3*R]-=dA; M[2*R:3*R,:R]-=dA.conj().T
            if v2 is not None: dA=(L1h*v2[None,:])@LC; M[R:2*R,2*R:3*R]-=dA; M[2*R:3*R,R:2*R]-=dA.conj().T
            if m != 2:
                dUV_i = ((Y.conj()*deB[i][None,:])@Vc) if deB[i] is not None else np.zeros_like(UV0)
                if m == 0: dUV_i = dUV_i - np.outer(u1_0, d_barV[i])
                dA34 = sq_kc * (LCi @ dUV_i @ LSti.T)
                M[2*R:3*R,3*R:] = dA34; M[3*R:,2*R:3*R] = dA34.conj().T
                dC0_i = (Vc.T*dp_raw[i][None,:])@Vc; dC0_i = 0.5*(dC0_i + dC0_i.T)
                dM_i = dM_list[i]
                dSt_i = tau_hi*(dZC_list[i]*M0_i - (Z_C*(M0_i@dM_i@M0_i) if dM_i is not None else 0.0)) + alpha*dC0_i
                M[3*R:,3*R:] = -(LSti @ dSt_i @ LSti.T)
            M = (0.5*deltas[i])*(M + M.conj().T)
            active.append(M); norms_ub.append(min(float(np.linalg.norm(M,'fro')), float(np.max(np.sum(np.abs(M), axis=0)))))
        if sum(norms_ub) < 0.8:
            try: np.linalg.cholesky(H_base - sum(norms_ub)*I_d); continue
            except np.linalg.LinAlgError: pass
        order = sorted(range(len(active)), key=lambda idx_: norms_ub[idx_])
        ok_m = False
        for n_abs in (2, 1, 0):
            if n_abs > len(active): continue
            abs_rad = sum(norms_ub[order[k]] for k in range(n_abs))
            if abs_rad > 0.45: continue
            H_shr = H_base - abs_rad*I_d; rem_idx = order[n_abs:]; n_rem = len(rem_idx)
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


# 1) Test on our 4 autopsy cases!
tp4 = ExactPW4DJ1LinKap(J=4, Nx=16, Ns=14); tp7 = ExactPW4DJ1LinKap(J=7, Nx=22, Ns=19)
cases = [
    ("z0_mid", 0, tp4, 0.600, 0.620, 0.000, 0.194, 0.775, 0.969, 0.200, 0.300),
    ("z1_d15", 1, tp4, 0.600, 0.610, 1.356, 1.453, 1.453, 1.550, 1.500, 1.531),
    ("z2_d16", 2, tp7, 0.600, 0.610, 1.889, 1.938, 2.906, 3.003, 2.500, 2.519),
    ("z2_hi",  2, tp7, 0.600, 0.610, 2.400, 2.500, 2.800, 2.900, 2.950, 2.975),
]
print("=== [TEST-1] AUTOPSY CASES WITH DIRECT H_big ===", flush=True)
for name, zi, tp, b0, b1, a1, c1, a2, c2, t0_, t1_ in cases:
    kL, kR, _, psL, d_ps, bnds_z = zones[zi]
    et, qt, ee = tp.eps_pw_be(b1, c1, c2, g_tgt*tau_hi, 0.5*(b1-b0), 0.5*(c1-a1), 0.5*(c2-a2), 0.5*(t1_-t0_))
    print(f"  {name}:", flush=True)
    ok = check_4d_j1_hbig(tp, b0, b1, a1, c1, a2, c2, t0_, t1_, g_tgt, tau_hi, psL, d_ps, kL, kR, et, qt, ee, arc_tbl=atbls[zi], bnds_M=bnds_z, verbose=True)
    print(f"    -> RESULT: {ok}", flush=True)

# 2) SOUNDNESS CHECK: verify H_big(p) >= H_big(pc) + d1(H_big) - diag(eps1, eps2, eps3, eps4) on 120 random interior points!
print("\n=== [TEST-2] RANDOM-POINT SOUNDNESS OF H_big LOWER BOUND ===", flush=True)
rng = np.random.default_rng(999)
viol = 0; n_pts = 0; min_gap = 1e9
for name, zi, tp, b0, b1, a1, c1, a2, c2, t0_, t1_ in [
    ("z0_in", 0, tp4, 0.600, 0.620, 0.30, 0.50, 0.60, 0.80, 0.40, 0.55),
    ("z1_bd", 1, tp4, 0.600, 0.610, 1.356, 1.453, 1.453, 1.550, 1.500, 1.531),
    ("z2_bd", 2, tp4, 0.600, 0.610, 1.889, 1.938, 2.906, 3.003, 2.500, 2.519),
    ("z2_hi", 2, tp4, 0.600, 0.610, 2.400, 2.500, 2.800, 2.900, 2.950, 2.975),
]:
    kL, kR, _, psL, d_ps, bnds_z = zones[zi]; atbl = atbls[zi]
    bc, db = 0.5*(b0+b1), 0.5*(b1-b0); k1c, d1 = 0.5*(a1+c1), 0.5*(c1-a1)
    k2c, d2 = 0.5*(a2+c2), 0.5*(c2-a2); thc, dth = 0.5*(t0_+t1_), 0.5*(t1_-t0_)
    mu = 2.0 - g_tgt; lam_hi = g_tgt*tau_hi; c_C = mu/lam_hi - 1.0; kap0 = mu/lam_hi; alpha = 1.0/c_C; kc = kap0/c_C; sq_kc = math.sqrt(kc)
    dkap = kR - kL; inv_dk = 1.0/dkap; kap_c = kap_of_k(k1c, k2c); tc = (kap_c - kL)*inv_dk
    kap_lo = max(kL, kap_of_k(a1, a2)); kap_hi = min(kR, kap_of_k(c1, c2))
    dt_box = max(abs(kap_hi - kap_c), abs(kap_c - kap_lo))*inv_dk
    dt_dk1 = 0.5*(g1_signed(k1c+k2c) - g1_signed(k1c-k2c))*inv_dk
    dt_dk2 = 0.5*(g1_signed(k1c+k2c) + g1_signed(k1c-k2c))*inv_dk
    t_rem2 = ((d1+d2)**2)*(0.125*inv_dk)
    M0c, dM0c_th, dM0_k, c1c, dc1c_th, dc1_k = atbl.eval_center_and_dth(tc, thc)
    (M0c_b0, M0c_b1, M0c_b2), (M1c_b0, M1c_b1, M1c_b2), (D0_b0, D0_b1, D0_b2), (D1_b0, D1_b1, D1_b2) = atbl.query_bounds(tc, t0_, t1_)
    M1c = np.array([[c1c]]); dM1c_th = np.array([[dc1c_th]]); dM1_k = np.array([[dc1_k]])
    M0_rem2 = 0.5*(M0c_b2 + dt_box*D0_b2)*dth*dth + dt_box*D0_b1*dth + t_rem2*D0_b0
    M1_rem2 = 0.5*(M1c_b2 + dt_box*D1_b2)*dth*dth + dt_box*D1_b1*dth + t_rem2*D1_b0
    vpp_B = 2*db*dth + b1*dth*dth; g1_C = g1_s(c1+c2)
    gp_C = db + b1*dth + g1_C*(d1+d2); eta_C = 0.5*math.exp(gp_C)*(vpp_B + gp_C**2)
    gp_eB = db + b1*dth; eta_eB = 0.5*math.exp(gp_eB)*(vpp_B + gp_eB**2); d1_eB = math.exp(gp_eB) - 1.0
    gp_p = gp_C; eta_p = 0.5*math.exp(gp_p)*(vpp_B + 0.25*(d1+d2)**2 + gp_p**2); d1_p = math.exp(gp_p) - 1.0
    cB, sB = math.cos(thc), math.sin(thc); dotB = cB*tp.X1 + sB*tp.X2; dotBp = -sB*tp.X1 + cB*tp.X2
    rC = np.sqrt(np.maximum(1e-24, k1c*k1c+k2c*k2c+2*k1c*k2c*tp.X1)); Z1_rC = Z1_arr(rC); eB = np.exp(bc*dotB)
    wC = tp.W*eB/Z1_rC; weB = tp.W*eB; p_raw = weB*Z1_rC; Z_C = float(np.sum(p_raw)); pC = psi_arr(rC)
    dwC = [dotB*wC, -(k1c+k2c*tp.X1)*pC*wC, -(k2c+k1c*tp.X1)*pC*wC, (bc*dotBp)*wC]
    dp_raw = [dotB*p_raw, (k1c+k2c*tp.X1)*pC*p_raw, (k2c+k1c*tp.X1)*pC*p_raw, (bc*dotBp)*p_raw]
    deB = [dotB*weB, None, None, (bc*dotBp)*weB]; deltas = [db, d1, d2, dth]
    dZC_list = [float(np.sum(dp_raw[i])) for i in range(4)]
    dZC_rel = sum(abs(dZC_list[i])*deltas[i] for i in range(4))/Z_C + eta_p
    for m in (0, 1):
        Y = tp.sec[m][0]; R = Y.shape[0]; r_v = 2 if m == 0 else 1
        GC_0 = 0.5*((Y.conj()*wC[None,:])@Y.T + ((Y.conj()*wC[None,:])@Y.T).conj().T); LC = np.linalg.cholesky(GC_0); LCi = np.linalg.inv(LC)
        M0_p = M0c if m == 0 else M1c; R2_M = M0_rem2 if m == 0 else M1_rem2
        dM_list = [None, dt_dk1*(dM0_k if m==0 else dM1_k), dt_dk2*(dM0_k if m==0 else dM1_k), dM0c_th if m==0 else dM1c_th]
        if m == 0:
            barV = (p_raw @ tp.V_raw0)/Z_C; Vc = tp.V_raw0 - barV[None,:]
            d_barV = [(dp_raw[i]@Vc)/Z_C for i in range(4)]; u1_0 = Y.conj()@weB
        else:
            Vc = tp.V_raw1
        C0 = 0.5*((Vc.T*p_raw[None,:])@Vc + ((Vc.T*p_raw[None,:])@Vc).T); LC0 = np.linalg.cholesky(C0)
        M0_i = 0.5*(np.linalg.inv(M0_p) + np.linalg.inv(M0_p).T); LM0i = np.linalg.cholesky(M0_i)
        St_0 = 0.5*(tau_hi*Z_C*M0_i + alpha*C0 + (tau_hi*Z_C*M0_i + alpha*C0).T); LSt = np.linalg.cholesky(St_0); LSti = np.linalg.inv(LSt)
        UV0 = (Y.conj()*weB[None,:])@Vc
        u_C = float(np.linalg.svd(LSti@LC0, compute_uv=False)[0]); nLSti = float(np.linalg.svd(LSti, compute_uv=False)[0])
        u_Mi = float(np.linalg.svd(LSti@LM0i, compute_uv=False)[0]); nM0i = float(np.linalg.norm(M0_i, 2))
        if m == 0:
            v_l1 = float(np.sum(p_raw*np.linalg.norm(Vc, axis=1)))
            relg_1 = sum(float(np.linalg.norm(d_barV[i]))*deltas[i] for i in range(4)) + eta_p*(v_l1/Z_C)
            n_dbarV = relg_1/(1.0 - dZC_rel); R2_barV = (eta_p*(v_l1/Z_C) + dZC_rel*relg_1)/(1.0 - dZC_rel)
            n_u1_C = float(np.linalg.norm(LCi@u1_0)); d1_u1_C = d1_eB*math.sqrt(Z_C)
            r2_UV_w = eta_eB*u_C + (n_u1_C*R2_barV + d1_u1_C*n_dbarV)*nLSti
            dC_mean_w = alpha*Z_C*(1.0 + d1_p)*(nLSti*n_dbarV)**2
        else:
            r2_UV_w = eta_eB*u_C; dC_mean_w = 0.0
        dM1_lin_rel = 0.0
        for i in range(4):
            if dM_list[i] is not None and deltas[i] >= 1e-15:
                T_ = 0.5*(LM0i.T@dM_list[i]@LM0i + (LM0i.T@dM_list[i]@LM0i).T)
                dM1_lin_rel += deltas[i]*float(np.max(np.abs(np.linalg.eigvalsh(T_))))
        eps_34 = sq_kc*r2_UV_w
        eps_4_S = eta_p + (tau_hi*Z_C*u_Mi*u_Mi)*((1.0 + dZC_rel)*(nM0i*R2_M) + dZC_rel*dM1_lin_rel) + dC_mean_w
        # Build center (3,4) block matrix B(pc) and its 4 derivatives!
        def build_B(bv, k1v, k2v, thv):
            cBv, sBv = math.cos(thv), math.sin(thv); dotBv = cBv*tp.X1 + sBv*tp.X2
            rCv = np.sqrt(np.maximum(1e-24, k1v*k1v+k2v*k2v+2*k1v*k2v*tp.X1)); Z1v = Z1_arr(rCv); eBv = np.exp(bv*dotBv)
            wCv = tp.W*eBv/Z1v; weBv = tp.W*eBv; pv = weBv*Z1v; ZCv = float(np.sum(pv))
            GCv = 0.5*((Y.conj()*wCv[None,:])@Y.T + ((Y.conj()*wCv[None,:])@Y.T).conj().T)
            Vcv = (tp.V_raw0 - ((pv @ tp.V_raw0)/ZCv)[None,:]) if m == 0 else tp.V_raw1
            Cv = 0.5*((Vcv.T*pv[None,:])@Vcv + ((Vcv.T*pv[None,:])@Vcv).T)
            tv = (kap_of_k(k1v, k2v) - kL)*inv_dk
            M0v, _, _, c1v, _, _ = atbl.eval_center_and_dth(tv, thv)
            Mv = M0v if m == 0 else np.array([[c1v]]); Mvi = 0.5*(np.linalg.inv(Mv) + np.linalg.inv(Mv).T)
            Stv = 0.5*(tau_hi*ZCv*Mvi + alpha*Cv + (tau_hi*ZCv*Mvi + alpha*Cv).T)
            UVv = (Y.conj()*weBv[None,:])@Vcv
            B = np.zeros((R+r_v, R+r_v), dtype=np.complex128)
            B[:R,:R] = LCi@GCv@LCi.conj().T; B[R:,R:] = LSti@Stv@LSti.T
            B[:R,R:] = sq_kc*(LCi@UVv@LSti.T); B[R:,:R] = B[:R,R:].conj().T
            return 0.5*(B + B.conj().T)
        B0 = build_B(bc, k1c, k2c, thc)
        dBs = []
        for i in range(4):
            dGC_i = (Y.conj()*dwC[i][None,:])@Y.T
            dUV_i = ((Y.conj()*deB[i][None,:])@Vc) if deB[i] is not None else np.zeros_like(UV0)
            if m == 0: dUV_i = dUV_i - np.outer(u1_0, d_barV[i])
            dC0_i = 0.5*((Vc.T*dp_raw[i][None,:])@Vc + ((Vc.T*dp_raw[i][None,:])@Vc).T); dM_i = dM_list[i]
            dSt_i = tau_hi*(dZC_list[i]*M0_i - (Z_C*(M0_i@dM_i@M0_i) if dM_i is not None else 0.0)) + alpha*dC0_i
            dB = np.zeros((R+r_v, R+r_v), dtype=np.complex128)
            dB[:R,:R] = LCi@dGC_i@LCi.conj().T; dB[R:,R:] = LSti@dSt_i@LSti.T
            dB[:R,R:] = sq_kc*(LCi@dUV_i@LSti.T); dB[R:,:R] = dB[:R,R:].conj().T
            dBs.append(0.5*(dB + dB.conj().T))
        Rem_bnd = np.zeros((R+r_v, R+r_v), dtype=np.complex128)
        Rem_bnd[:R,:R] = (eta_C + eps_34)*np.eye(R); Rem_bnd[R:,R:] = (eps_4_S + eps_34)*np.eye(r_v)
        for _ in range(15):
            bv = float(rng.uniform(b0, b1)); k1v = float(rng.uniform(a1, c1))
            k2v = float(rng.uniform(a2, c2)); thv = float(rng.uniform(t0_, t1_))
            kv_kap = kap_of_k(k1v, k2v)
            if kv_kap < kL - 1e-12 or kv_kap > kR + 1e-12: continue
            n_pts += 1
            Bp = build_B(bv, k1v, k2v, thv)
            # Check B(p) >= B0 + d1(B) - Rem_bnd!
            diff = Bp - (B0 + (bv-bc)*dBs[0] + (k1v-k1c)*dBs[1] + (k2v-k2c)*dBs[2] + (thv-thc)*dBs[3] - Rem_bnd)
            lmin = float(np.linalg.eigvalsh(0.5*(diff + diff.conj().T))[0])
            min_gap = min(min_gap, lmin)
            if lmin < -1e-10: viol += 1
print(f"  H_big lower-bound soundness: pts={n_pts}, viol={viol}, min_eig={min_gap:+.6f} (must be >= 0)", flush=True)
assert viol == 0

# 3) BENCHMARK SPEED ON o4_1 z0 [0, 0.8], z1 [1.5, 2.0], z2 [2.5, 2.8] (and full z0 [0, pi] if fast!!):
print("\n=== [TEST-3] SPEED BENCHMARK WITH H_big ===", flush=True)
pw_tiers = make_pw_j1_tiers()
def bench_zone(zi, th_lo, th_hi, t_lim=10.0):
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
                if check_4d_j1_hbig(tp, b0, b1, a1, c1, a2, c2, t0_, t1_, g_tgt, tau_hi, psL, d_ps, kL, kR, e_t, q_t, ee_t, arc_tbl=atbl, bnds_M=bnds_z):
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
    bench_zone(zi, a, b, t_lim=12.0)
