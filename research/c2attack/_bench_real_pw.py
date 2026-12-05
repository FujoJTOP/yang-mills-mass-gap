import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

peak_bytes = int(2.0e8)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2f GB" % (peak_bytes / 1e9), flush=True)

import time, math
import numpy as np
t0 = time.time()
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import c2attack61_core as c61

ISQ2 = 1.0 / math.sqrt(2.0)

def make_real_sec(J, m, X1, X2):
    Y, ds, q2s, fl = c61.build_wigner_basis(J, m, X1, X2)
    R = len(ds); dq = q2s + m
    Q = np.zeros((R, R), dtype=np.complex128)
    fixed_k, pair_k, pair_fk, pair_dq = [], [], [], []
    for k in range(R):
        fk = int(fl[k])
        if fk == k:
            Q[k, k] = 1.0; fixed_k.append(k)
        elif k < fk:
            Q[k, k] = ISQ2; Q[k, fk] = ISQ2
            Q[fk, k] = -1j * ISQ2; Q[fk, fk] = +1j * ISQ2
            pair_k.append(k); pair_fk.append(fk); pair_dq.append(int(dq[k]))
    Yr = np.ascontiguousarray((Q @ Y.conj()).real, dtype=np.float64)
    YrT = np.ascontiguousarray(Yr.T, dtype=np.float64)
    return (Yr, YrT, ds,
            np.array(fixed_k, dtype=np.int64),
            np.array(pair_k, dtype=np.int64),
            np.array(pair_fk, dtype=np.int64),
            np.array(pair_dq, dtype=np.float64))

def rot_apply(X, fixed_k, pair_k, pair_fk, c_vec, s_vec):
    out = np.empty_like(X)
    if len(fixed_k): out[fixed_k] = X[fixed_k]
    if len(pair_k):
        xk = X[pair_k]; xfk = X[pair_fk]
        out[pair_k]  =  c_vec[:, None] * xk - s_vec[:, None] * xfk
        out[pair_fk] = -s_vec[:, None] * xk - c_vec[:, None] * xfk
    return out

def drot_apply(X, fixed_k, pair_k, pair_fk, pdq, c_vec, s_vec):
    out = np.zeros_like(X)
    if len(pair_k):
        dc = (-pdq * s_vec)[:, None]; ds_ = (pdq * c_vec)[:, None]
        xk = X[pair_k]; xfk = X[pair_fk]
        out[pair_k]  =  dc * xk - ds_ * xfk
        out[pair_fk] = -ds_ * xk - dc * xfk
    return out

tp = c61.ExactPW4DJ1LinKap(J=8, Nx=25, Ns=21)
rsec = {m: make_real_sec(8, m, tp.X1, tp.X2) for m in (0, 1, 2)}
psL, psR, d_ps = c61.build_lin_M_zone(0.63, 3.15, 0.65, 1.00, 0.8348, deg=5, tau_hi=0.58)
km = 3.15; kap_max = c61.kap_of_k(km, km); kL, kR = 0.65 * kap_max, 1.00 * kap_max
bnds = c61.compute_M4_lin_rel_bounds_certified(psL, d_ps, kR - kL)
atbl = c61.PrecomputedArcBounds(psL, psR, d_ps, n_slabs=32)

b_lo, b_hi = 0.625, 0.630; k1_lo, k1_hi = 2.40, 2.44; k2_lo, k2_hi = 2.75, 2.79; th_lo, th_hi = 1.10, 1.13
g_tgt = 5.0/6.0 + 0.0003; tau_hi = 0.58
eps_PW, eps_quad, err_ent = tp.eps_pw_be(b_hi, k1_hi, k2_hi, g_tgt*tau_hi, 0.5*(b_hi-b_lo), 0.5*(k1_hi-k1_lo), 0.5*(k2_hi-k2_lo), 0.5*(th_hi-th_lo))

bc, db = 0.5*(b_lo+b_hi), 0.5*(b_hi-b_lo); k1c, d1 = 0.5*(k1_lo+k1_hi), 0.5*(k1_hi-k1_lo)
k2c, d2 = 0.5*(k2_lo+k2_hi), 0.5*(k2_hi-k2_lo); thc, dth = 0.5*(th_lo+th_hi), 0.5*(th_hi-th_lo)
mu = 2.0 - g_tgt - eps_PW; lam_hi = g_tgt * tau_hi
c_C = mu / lam_hi - 1.0; kap0 = mu / lam_hi; alpha = 1.0 / c_C; kc = kap0 / c_C
sl_12 = 1.0 / (mu - 1.0); sl_hi = 1.0 / math.sqrt((mu - 1.0) * c_C)
g1_U1 = c61.g1_s(k2_hi + b_hi); g1_U2 = c61.g1_s(k1_hi + b_hi); g1_C = c61.g1_s(k1_hi + k2_hi)
vpp_B = 2.0 * db * dth + b_hi * dth * dth
gp_2 = d2 + g1_U2 * (d1 + db + b_hi * dth); eta_2 = 0.5 * math.exp(gp_2) * (g1_U2 * vpp_B + gp_2**2)
gp_1 = d1 + g1_U1 * (d2 + db + b_hi * dth); eta_1 = 0.5 * math.exp(gp_1) * (g1_U1 * vpp_B + gp_1**2)
gp_C = db + b_hi * dth + g1_C * (d1 + d2); eta_C = 0.5 * math.exp(gp_C) * (vpp_B + gp_C**2)
gp_eB = db + b_hi * dth; eta_eB = 0.5 * math.exp(gp_eB) * (vpp_B + gp_eB**2); d1_eB = math.exp(gp_eB) - 1.0
gp_p = gp_C; eta_p = 0.5 * math.exp(gp_p) * (vpp_B + 0.25 * (d1 + d2)**2 + gp_p**2); d1_p = math.exp(gp_p) - 1.0
dkap = kR - kL; inv_dk = 1.0 / dkap; kap_c = c61.kap_of_k(k1c, k2c)
kap_box_lo = max(kL, c61.kap_of_k(k1_lo, k2_lo)); kap_box_hi = min(kR, c61.kap_of_k(k1_hi, k2_hi))
tc = (kap_c - kL) * inv_dk
dt_box = max(abs(kap_box_hi - kap_c), abs(kap_c - kap_box_lo)) * inv_dk
dt_dk1 = 0.5 * (c61.g1_signed(k1c + k2c) - c61.g1_signed(k1c - k2c)) * inv_dk
dt_dk2 = 0.5 * (c61.g1_signed(k1c + k2c) + c61.g1_signed(k1c - k2c)) * inv_dk
t_rem2 = ((d1 + d2) ** 2) * (0.125 * inv_dk)
M0c, dM0c_th, dM0_k, c1c, dc1c_th, dc1_k = atbl.eval_center_and_dth(tc, thc)
(M0c_b0, M0c_b1, M0c_b2), (M1c_b0, M1c_b1, M1c_b2), (D0_b0, D0_b1, D0_b2), (D1_b0, D1_b1, D1_b2) = atbl.query_bounds(tc, th_lo, th_hi)
M1c = np.array([[c1c]]); dM1c_th = np.array([[dc1c_th]]); dM1_k = np.array([[dc1_k]])
M0_dev1 = (M0c_b1 + dt_box * D0_b1) * dth + dt_box * D0_b0
M0_rem2 = 0.5 * (M0c_b2 + dt_box * D0_b2) * dth * dth + dt_box * D0_b1 * dth + t_rem2 * D0_b0
M1_dev1 = (M1c_b1 + dt_box * D1_b1) * dth + dt_box * D1_b0
M1_rem2 = 0.5 * (M1c_b2 + dt_box * D1_b2) * dth * dth + dt_box * D1_b1 * dth + t_rem2 * D1_b0
cb_c = c61._cd_vec(8, bc); cb_hi = c61._cd_vec(8, b_hi)
c1_c = c61._cd_vec(8, k1c); c1_hi = c61._cd_vec(8, k1_hi)
c2_c = c61._cd_vec(8, k2c); c2_hi = c61._cd_vec(8, k2_hi)
rb_d = np.array([0.5*(cb_hi[d][2]*db*db + 2.0*d*cb_hi[d][1]*db*dth + d*d*cb_hi[d][0]*dth*dth) for d in range(9)])
rk1_d = np.array([0.5*(sl_hi*c1_hi[d][2]*d1*d1) for d in range(9)])
rk2_d = np.array([0.5*(sl_hi*c2_hi[d][2]*d2*d2) for d in range(9)])
cB, sB = math.cos(thc), math.sin(thc); dotB = cB*tp.X1 + sB*tp.X2; dotBp = -sB*tp.X1 + cB*tp.X2
r2 = np.sqrt(np.maximum(1e-24, k1c*k1c+bc*bc+2*k1c*bc*dotB)); r1 = np.sqrt(np.maximum(1e-24, k2c*k2c+bc*bc+2*k2c*bc*dotB))
Z1_r2, p2 = c61._z1_and_psi(r2); Z1_r1, p1 = c61._z1_and_psi(r1)
rC = np.sqrt(np.maximum(1e-24, k1c*k1c+k2c*k2c+2*k1c*k2c*tp.X1)); Z1_rC, pC = c61._z1_and_psi(rC)
eB = np.exp(bc*dotB)
w2 = tp.W*np.exp(k2c*tp.X1)/Z1_r2; w1 = tp.W*np.exp(k1c*tp.X1)/Z1_r1
wC = tp.W*eB/Z1_rC; weB = tp.W*eB; p_raw = weB*Z1_rC; Z_C = float(np.sum(p_raw))
dw2 = [-(bc+k1c*dotB)*p2*w2, -(k1c+bc*dotB)*p2*w2, tp.X1*w2, -(k1c*bc*dotBp)*p2*w2]
dw1 = [-(bc+k2c*dotB)*p1*w1, tp.X1*w1, -(k2c+bc*dotB)*p1*w1, -(k2c*bc*dotBp)*p1*w1]
dwC = [dotB*wC, -(k1c+k2c*tp.X1)*pC*wC, -(k2c+k1c*tp.X1)*pC*wC, (bc*dotBp)*wC]
dp_raw = [dotB*p_raw, (k1c+k2c*tp.X1)*pC*p_raw, (k2c+k1c*tp.X1)*pC*p_raw, (bc*dotBp)*p_raw]
deB = [dotB*weB, None, None, (bc*dotBp)*weB]
deltas = [db, d1, d2, dth]
dZC_list = [float(np.sum(dp_raw[i])) for i in range(4)]

for m in (0, 1, 2):
    # --- Complex reference ---
    Y, ds, q2s, fl = tp.sec[m]; R = len(ds); Yc, YT = tp.sec_cT[m]
    G2_0 = 0.5*((Yc*w2[None,:])@YT + ((Yc*w2[None,:])@YT).conj().T)
    G1_0 = 0.5*((Yc*w1[None,:])@YT + ((Yc*w1[None,:])@YT).conj().T)
    GC_0 = 0.5*((Yc*wC[None,:])@YT + ((Yc*wC[None,:])@YT).conj().T)
    L2 = np.linalg.cholesky(G2_0); L1 = np.linalg.cholesky(G1_0); LC = np.linalg.cholesky(GC_0)
    L2h, L1h = L2.conj().T, L1.conj().T
    if m == 2:
        L_eff = LC; L_eff_i = np.linalg.inv(LC); E_mat_C = (eta_C + eps_quad)*np.eye(R, dtype=np.complex128)
        dGeff_c = [((Yc*dwC[i][None,:])@YT) for i in range(4)]
    else:
        M0_p = M0c if m == 0 else M1c
        dM_1, R2_M = (M0_dev1, M0_rem2) if m == 0 else (M1_dev1, M1_rem2)
        dM_list = [None, dt_dk1*(dM0_k if m==0 else dM1_k), dt_dk2*(dM0_k if m==0 else dM1_k), dM0c_th if m==0 else dM1c_th]
        if m == 0:
            barV = (p_raw @ tp.V_raw0) / Z_C; Vc = tp.V_raw0 - barV[None, :]
            d_barV = [(dp_raw[i] @ Vc) / Z_C for i in range(4)]; u1_0 = Yc @ weB
        else:
            Vc = tp.V_raw1
        C0 = 0.5*((Vc.T * p_raw[None, :]) @ Vc + ((Vc.T * p_raw[None, :]) @ Vc).T)
        UV0 = (Yc * weB[None, :]) @ Vc
        S0 = 0.5*(tau_hi*Z_C*M0_p + alpha*(M0_p @ C0 @ M0_p) + (tau_hi*Z_C*M0_p + alpha*(M0_p @ C0 @ M0_p)).T)
        VM0 = UV0 @ M0_p; Z0 = np.linalg.solve(S0, VM0.conj().T)
        Geff_0 = 0.5*(GC_0 - kc*(VM0 @ Z0) + (GC_0 - kc*(VM0 @ Z0)).conj().T)
        L_eff = np.linalg.cholesky(Geff_0); L_eff_i = np.linalg.inv(L_eff)
        dC0_list = [0.5*((Vc.T * dp_raw[i][None, :]) @ Vc + ((Vc.T * dp_raw[i][None, :]) @ Vc).T) for i in range(4)]
        dGeff_c = []
        for i in range(4):
            dGC_i = (Yc*dwC[i][None,:])@YT; dC0_i = dC0_list[i]; dM_i = dM_list[i]
            dS_i = tau_hi*(dZC_list[i]*M0_p + (Z_C*dM_i if dM_i is not None else 0.0)) + alpha*(M0_p@dC0_i@M0_p + (dM_i@C0@M0_p + M0_p@C0@dM_i if dM_i is not None else 0.0))
            dUV_i = ((Yc*deB[i][None,:])@Vc) if deB[i] is not None else np.zeros_like(UV0)
            if m == 0: dUV_i = dUV_i - np.outer(u1_0, d_barV[i])
            dVM_i = dUV_i@M0_p + (UV0@dM_i if dM_i is not None else 0.0)
            dGe_i = dGC_i - kc*(dVM_i@Z0 + Z0.conj().T@dVM_i.conj().T - Z0.conj().T@dS_i@Z0)
            dGeff_c.append(0.5*(dGe_i + dGe_i.conj().T))
    L2i = np.linalg.inv(L2); L1i = np.linalg.inv(L1)
    cb0 = np.array([cb_c[d][0] for d in ds]); cb1 = np.array([cb_c[d][1] for d in ds])
    c11 = np.array([c1_c[d][1] for d in ds]); c21 = np.array([c2_c[d][1] for d in ds])
    ph = ((-1.0)**m)*np.exp(-1j*q2s*thc)
    dD_specs = [(sl_12*cb1*ph, None, None), (None, sl_hi*c11, None), (None, None, sl_hi*c21), (sl_12*(-1j*q2s)*(cb0*ph), None, None)]
    Ms_c = []
    for i in range(4):
        dG2 = (Yc*dw2[i][None,:])@YT; dG1 = (Yc*dw1[i][None,:])@YT
        M = np.zeros((3*R, 3*R), dtype=np.complex128)
        M[:R,:R] = -(L2i@dG2@L2i.conj().T); M[R:2*R,R:2*R] = -(L1i@dG1@L1i.conj().T); M[2*R:,2*R:] = -(L_eff_i@dGeff_c[i]@L_eff_i.conj().T)
        vb, v1, v2 = dD_specs[i]
        if vb is not None: A12=(L2h*vb[None,:])@L1[fl,:]; M[:R,R:2*R]-=A12; M[R:2*R,:R]-=A12.conj().T
        if v1 is not None: A1C=(L2h*v1[None,:])@L_eff; M[:R,2*R:]-=A1C; M[2*R:,:R]-=A1C.conj().T
        if v2 is not None: A2C=(L1h*v2[None,:])@L_eff; M[R:2*R,2*R:]-=A2C; M[2*R:,R:2*R]-=A2C.conj().T
        Ms_c.append((0.5*deltas[i])*(M+M.conj().T))

    # --- Real basis ---
    Yr, YrT, _, fk0, pk, pfk, pdq = rsec[m]
    G2_r = 0.5*((Yr*w2[None,:])@YrT + ((Yr*w2[None,:])@YrT).T)
    G1_r = 0.5*((Yr*w1[None,:])@YrT + ((Yr*w1[None,:])@YrT).T)
    GC_r = 0.5*((Yr*wC[None,:])@YrT + ((Yr*wC[None,:])@YrT).T)
    L2r = np.linalg.cholesky(G2_r); L1r = np.linalg.cholesky(G1_r); LCr = np.linalg.cholesky(GC_r)
    if m == 2:
        Ler = LCr; Leir = np.linalg.inv(LCr)
        dGeff_r = [0.5*((Yr*dwC[i][None,:])@YrT + ((Yr*dwC[i][None,:])@YrT).T) for i in range(4)]
    else:
        UV0r = (Yr * weB[None, :]) @ Vc
        u1_0r = (Yr @ weB) if m == 0 else None
        VM0r = UV0r @ M0_p; Z0r = np.linalg.solve(S0, VM0r.T)
        Geff_r = 0.5*(GC_r - kc*(VM0r @ Z0r) + (GC_r - kc*(VM0r @ Z0r)).T)
        Ler = np.linalg.cholesky(Geff_r); Leir = np.linalg.inv(Ler)
        dGeff_r = []
        for i in range(4):
            dGC_i = (Yr*dwC[i][None,:])@YrT; dC0_i = dC0_list[i]; dM_i = dM_list[i]
            dS_i = tau_hi*(dZC_list[i]*M0_p + (Z_C*dM_i if dM_i is not None else 0.0)) + alpha*(M0_p@dC0_i@M0_p + (dM_i@C0@M0_p + M0_p@C0@dM_i if dM_i is not None else 0.0))
            dUV_i = ((Yr*deB[i][None,:])@Vc) if deB[i] is not None else np.zeros_like(UV0r)
            if m == 0: dUV_i = dUV_i - np.outer(u1_0r, d_barV[i])
            dVM_i = dUV_i@M0_p + (UV0r@dM_i if dM_i is not None else 0.0)
            dGe_i = dGC_i - kc*(dVM_i@Z0r + Z0r.T@dVM_i.T - Z0r.T@dS_i@Z0r)
            dGeff_r.append(0.5*(dGe_i + dGe_i.T))
    L2ir = np.linalg.inv(L2r); L1ir = np.linalg.inv(L1r)
    c_v = np.cos(pdq * thc); s_v = np.sin(pdq * thc)
    L1r_rot = rot_apply(L1r, fk0, pk, pfk, c_v, s_v)
    L1r_drot = drot_apply(L1r, fk0, pk, pfk, pdq, c_v, s_v)
    zeta = 1.0 if m == 0 else ((-1.0)**m) * complex(math.cos(m*thc), math.sin(m*thc))
    Ms_r = []
    for i in range(4):
        dG2 = (Yr*dw2[i][None,:])@YrT; dG1 = (Yr*dw1[i][None,:])@YrT
        M11 = -(L2ir @ dG2 @ L2ir.T); M11 = 0.5*(M11 + M11.T)
        M22 = -(L1ir @ dG1 @ L1ir.T); M22 = 0.5*(M22 + M22.T)
        M33 = -(Leir @ dGeff_r[i] @ Leir.T); M33 = 0.5*(M33 + M33.T)
        dt_M = np.float64 if m == 0 else np.complex128
        M = np.zeros((3*R, 3*R), dtype=dt_M)
        M[:R,:R] = M11; M[R:2*R,R:2*R] = M22; M[2*R:,2*R:] = M33
        if i == 0:
            A_r = sl_12 * ((L2r.T * cb1[None,:]) @ L1r_rot)
            A12 = A_r if m == 0 else (zeta * A_r)
            M[:R,R:2*R] = -A12; M[R:2*R,:R] = -A12.T if m == 0 else -A12.conj().T
            n_off = float(np.linalg.svd(A_r, compute_uv=False)[0])
        elif i == 1:
            A1C = sl_hi * ((L2r.T * c11[None,:]) @ Ler)
            M[:R,2*R:] = -A1C; M[2*R:,:R] = -A1C.T
            n_off = float(np.linalg.svd(A1C, compute_uv=False)[0])
        elif i == 2:
            A2C = sl_hi * ((L1r.T * c21[None,:]) @ Ler)
            M[R:2*R,2*R:] = -A2C; M[2*R:,R:2*R] = -A2C.T
            n_off = float(np.linalg.svd(A2C, compute_uv=False)[0])
        else:
            A_d = sl_12 * ((L2r.T * cb0[None,:]) @ L1r_drot)
            if m == 0:
                A12 = A_d; n_off = float(np.linalg.svd(A_d, compute_uv=False)[0])
                M[:R,R:2*R] = -A12; M[R:2*R,:R] = -A12.T
            else:
                A_b = sl_12 * ((L2r.T * cb0[None,:]) @ L1r_rot)
                A12 = zeta * (A_d + (1j * m) * A_b)
                n_off = float(np.linalg.svd(A_d + (1j * m) * A_b, compute_uv=False)[0])
                M[:R,R:2*R] = -A12; M[R:2*R,:R] = -A12.conj().T
        M *= deltas[i]
        Ms_r.append(M)
        # Check spectral norm bound vs exact ||M||_2 and old Frobenius!
        n_diag = max(float(np.max(np.abs(np.linalg.eigvalsh(M11)))),
                     float(np.max(np.abs(np.linalg.eigvalsh(M22)))),
                     float(np.max(np.abs(np.linalg.eigvalsh(M33)))))
        ub_new = deltas[i] * (n_diag + n_off)
        ex_2 = float(np.max(np.abs(np.linalg.eigvalsh(M))))
        ub_old = float(np.linalg.norm(Ms_c[i], 'fro'))
        assert ex_2 <= ub_new + 1e-13, f"ex_2={ex_2} > ub_new={ub_new}"
        ev_mc = np.linalg.eigvalsh(Ms_c[i]); ev_mr = np.linalg.eigvalsh(M)
        diff_m = float(np.max(np.abs(ev_mc - ev_mr)))
        assert diff_m < 1e-13, f"m={m} i={i}: diff_m={diff_m}"
        if i == 3:
            print(f"m={m} i=3: diff_eig={diff_m:.2e} | exact ||M||_2={ex_2:.4e} <= ub_new={ub_new:.4e} vs ub_old(fro)={ub_old:.4e} ({ub_old/ub_new:.1f}x tighter!)", flush=True)
print("ALL 4 DERIVATIVES ACROSS ALL 3 SECTORS MATCH TO <1e-13!", flush=True)
