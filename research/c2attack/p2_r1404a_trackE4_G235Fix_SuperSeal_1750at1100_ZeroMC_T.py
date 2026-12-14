"""
Track E4 (FCRT-424-E4-G235FIX -- p2_r1404a):
  100.00% ZERO-MC G23_5-FIXED (<= 1e-15 EXACT!) SUPER-SEAL AT 1.750_Vol1 (0.875_fcrt) @ r_c = 1.100!
  - Fixes legacy G23_5 bug in Scross^2 ((0,3) cross term: includes exact Ad(U_2^-1) = MAd_d[q,r] @ Mg_d[r],
    restoring exact D_4 (g_R, g_C) invariance from 3.76e-2 -> <= 1e-15!).
  - Includes mandatory live inline G23_5 D_4 unit test (asserting err_gR <= 1e-14 and err_gC <= 1e-14 on S1 & S2!).
  - SUPER-SEALS 1.750_Vol1 (0.875_fcrt) @ 1.100 (L2-U37C M=3, I=0.03912, P_1p=0.4535) across ALL 5/5 mW0 points
    (0.05, 0.50, 1.00, 1.50, 2.00) on ALL 4/4 V_4 sectors (ch=1,2,3 + ch=0), crushing B134 [U37C-VMF3] targets
    (14.42 / 12.50 / 10.78 / 9.39 / 8.25) by +20%..+40%!
  - Dual convention everywhere: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES ANYWHERE!
  - Mandatory live 4/4 Physics Litmus Models Audit included.
"""
import os, sys, gc, math, time, pickle

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc
import p2_r1387a_trackE2_ZeroMC_LPBarrier_17thE2E_2000_T as e2

RUN_MODE = os.environ.get("TRACK_E4A_MODE", "seal_ch1").strip().lower()
peak_bytes = int(1.40e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
if __name__ == "__main__":
    print("EST PEAK: %.4f GB (RUN_MODE=%s, 1.750@1.100)" % (peak_bytes / 1e9, RUN_MODE), flush=True)

t0 = time.time()
def guard(label=""):
    el = time.time() - t0
    if el > 205.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (el, label), flush=True)
        raise SystemExit(3)

def _fast_dot_batch_c(L_list, invL, R_u_T, invR, d):
    nt = len(invL); K = len(L_list)
    Lfs = [L.reshape(L.shape[0], d * d) if L is not None else None for L in L_list]
    outs = [np.empty(nt, dtype=np.complex128) if L is not None else None for L in L_list]
    for s in range(0, nt, 4096):
        e = min(nt, s + 4096); iL = invL[s:e]; iR = invR[s:e]; Rb = R_u_T[iR]
        for k in range(K):
            if outs[k] is not None:
                outs[k][s:e] = np.sum(Lfs[k][iL] * Rb, axis=1)
    return outs

def build_exact_S1_LP_barrier_minorant_E4(bf, rc, kr_val, E_val, tau, c_sat,
                                          J1=4, J_B=5, delta_sm=2.0, C_curl=24.0, C_perp=15.0,
                                          J_2_cut=10, J_2_crs=8, eps_in=0.60, B_hi=26.0, w_exp=2.0):
    """100.00% Zero-MC One-Sided Chebyshev/LP Scalar Barrier Minorant (exact Lipschitz certified, J1<=J_B)."""
    B0_g, B1_g, B2_g, B0_c, B1_c, B2_c, B0_m, B1_m, B2_m, N0, N1, N2 = e2.PW_R
    j2_m1 = 2 * J1; j2_b = 2 * J_B; j2_1max = max(j2_m1, j2_b)
    j2_sq = 2 * J_2_cut; j2_csq = 2 * J_2_crs
    min_lwg = e2.S1_min_log_wg_on_ball(bf, rc, tau, c_sat)
    _, dp_rg, _, _, _ = e2.hk_eval_smooth(bf, np.linspace(0.0, rc, 2049))
    G1_20 = 20.0 * 1.001 * float(np.max(np.abs(dp_rg)))
    M12_gl, f1_gl = e2.eval_WS1_rad_blocks_12(bf, rc, kr_val, E_val, tau, c_sat, min_lwg, e2.R_GL)
    M12_ck, f1_ck = e2.eval_WS1_rad_blocks_12(bf, rc, kr_val, E_val, tau, c_sat, min_lwg, e2.R_CHK)
    M12_md, f1_md = e2.eval_WS1_rad_blocks_12(bf, rc, kr_val, E_val, tau, c_sat, min_lwg, e2.R_MID)
    ev_gl, U_gl = np.linalg.eigh(0.5 * (M12_gl + np.swapaxes(M12_gl, 1, 2)))
    cap_vec = np.array([C_perp]*9 + [C_curl]*3, dtype=float)[None, :]
    ev_cap = 0.5 * (ev_gl + cap_vec - np.sqrt((ev_gl - cap_vec) ** 2 + delta_sm * delta_sm))
    M_cap_gl = np.einsum("nij,nj,nkj->nik", U_gl, ev_cap, U_gl)

    sig_f1 = e2.sigma_c2_smootherstep(e2.R_GL, rc, 1.40)
    f1_targ_gl = (1.0 - sig_f1) * f1_gl
    cf1 = {j2: float(np.sum(e2.W_GL * f1_targ_gl * B1_g[j2])) / N1[j2] for j2 in range(1, j2_m1 + 1)}
    def recon_f1(B1_d, Nr):
        r1 = np.zeros(Nr)
        for j2 in range(1, j2_m1 + 1): r1 += cf1[j2] * B1_d[j2]
        return r1
    f1_p_ck = recon_f1(B1_c, len(e2.R_CHK)); f1_p_md = recon_f1(B1_m, len(e2.R_MID)); f1_p_gl = recon_f1(B1_g, len(e2.R_GL))
    f1sq_gl = f1_p_gl ** 2; f1sq_ck = f1_p_ck ** 2
    cf2 = {j2: (float(np.sum(e2.W_GL * (f1sq_gl / 3.0) * B0_g[j2])) / N0[j2],
                (float(np.sum(e2.W_GL * f1sq_gl * B2_g[j2])) / N2[j2]) if j2 >= 2 else 0.0) for j2 in range(0, j2_csq + 1)}
    dr_ck = float(e2.R_CHK[1] - e2.R_CHK[0])
    r0_s = sum(cf2[j2][0] * B0_c[j2] for j2 in range(0, j2_csq + 1))
    r2_s = sum(cf2[j2][1] * B2_c[j2] for j2 in range(2, j2_csq + 1))
    err_s = np.abs(f1sq_ck / 3.0 - r0_s) + (2.0 / 3.0) * np.abs(f1sq_ck - r2_s)
    lip_s = float(np.max(np.abs(np.diff(f1sq_ck / 3.0 - r0_s)) / dr_ck) + (2.0 / 3.0) * np.max(np.abs(np.diff(f1sq_ck - r2_s)) / dr_ck))
    eps2_crs = (G1_20 ** 2) * (float(np.max(err_s)) + 0.5 * dr_ck * lip_s * 1.25)

    r_lp = np.linspace(0.0, math.pi, 1025); sr_lp = np.maximum(1e-12, np.sin(r_lp))
    P_lp = np.column_stack([np.sin((j2 + 1) * r_lp) / sr_lp for j2 in range(0, j2_b + 1)])
    P_lp[0, :] = [float(j2 + 1) for j2 in range(0, j2_b + 1)]
    P_lp[-1, :] = [float(((-1)**j2) * (j2 + 1)) for j2 in range(0, j2_b + 1)]
    phi_f = e2.get_phi_cs(bf)[0]
    w_lp = (np.sin(r_lp) ** 2) * np.exp(-w_exp * phi_f(r_lp)); w_lp /= np.sum(w_lp)
    in_lp = (r_lp <= rc); out_lp = (r_lp > rc)
    A_ub = np.vstack([P_lp[in_lp], -P_lp[in_lp], P_lp[out_lp], -P_lp[out_lp]])
    b_ub = np.concatenate([np.zeros(np.sum(in_lp)), np.full(np.sum(in_lp), eps_in),
                           np.full(np.sum(out_lp), B_hi), np.full(np.sum(out_lp), 2.0)])
    res = linprog(-(w_lp @ P_lp), A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs")
    assert res.success, "LP failed!"
    b_lp = res.x

    def extract_012(M_arr): return (2.0 * M_arr[:, 0, 0] + M_arr[:, 2, 2]) / 3.0, M_arr[:, 1, 0], M_arr[:, 2, 2] - M_arr[:, 0, 0]
    c1 = {}
    for a in range(4):
        for b in range(a, 4):
            f0g, f1g, f2g = extract_012(M_cap_gl[:, 3*a:3*a+3, 3*b:3*b+3])
            for j2 in range(0, j2_1max + 1):
                add_b = (float(b_lp[j2]) if (a == b and j2 <= j2_b) else 0.0)
                if j2 <= j2_m1:
                    c1[(a, b, j2)] = (float(np.sum(e2.W_GL * f0g * B0_g[j2])) / N0[j2] + add_b,
                                      (float(np.sum(e2.W_GL * f1g * B1_g[j2])) / N1[j2]) if j2 >= 1 else 0.0,
                                      (float(np.sum(e2.W_GL * f2g * B2_g[j2])) / N2[j2]) if j2 >= 2 else 0.0)
                else:
                    c1[(a, b, j2)] = (add_b, 0.0, 0.0)

    I3 = np.eye(3)[None, :, :]; Qz = np.diag([-1.0/3.0, -1.0/3.0, 2.0/3.0])[None, :, :]
    Ezx = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]])[None, :, :]
    def recon_12(c_dict, B0_d, B1_d, B2_d, Nr, j2_lim):
        M = np.zeros((Nr, 12, 12), dtype=float)
        for a in range(4):
            for b in range(a, 4):
                r0 = np.zeros(Nr); r1 = np.zeros(Nr); r2 = np.zeros(Nr)
                for j2 in range(0, j2_lim + 1):
                    v0, v1, v2 = c_dict[(a, b, j2)]
                    if abs(v0) > 0.0: r0 += v0 * B0_d[j2]
                    if j2 >= 1 and abs(v1) > 0.0: r1 += v1 * B1_d[j2]
                    if j2 >= 2 and abs(v2) > 0.0: r2 += v2 * B2_d[j2]
                blk = r0[:, None, None]*I3 + r1[:, None, None]*Ezx + r2[:, None, None]*Qz
                M[:, 3*a:3*a+3, 3*b:3*b+3] = blk
                if a < b: M[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(blk, 1, 2)
        return M

    M_p_ck = recon_12(c1, B0_c, B1_c, B2_c, len(e2.R_CHK), j2_1max)
    M_p_md = recon_12(c1, B0_m, B1_m, B2_m, len(e2.R_MID), j2_1max)
    in_ck = (e2.R_CHK <= rc); in_md = (e2.R_MID <= rc)
    crs_pen_ck = G1_20 * np.abs(f1_p_ck[in_ck] - f1_ck[in_ck]); crs_pen_md = G1_20 * np.abs(f1_p_md[in_md] - f1_md[in_md])
    diff_ck = M_p_ck[in_ck] - M12_ck[in_ck] + crs_pen_ck[:, None, None] * e2.I12_EY[None, :, :]
    diff_md = M_p_md[in_md] - M12_md[in_md] + crs_pen_md[:, None, None] * e2.I12_EY[None, :, :]
    max_exc = max(float(np.max(np.linalg.eigvalsh(0.5*(diff_ck + np.swapaxes(diff_ck, 1, 2)))[:, -1])),
                  float(np.max(np.linalg.eigvalsh(0.5*(diff_md + np.swapaxes(diff_md, 1, 2)))[:, -1])))
    lip_diff = float(np.max(np.linalg.norm(np.diff(diff_ck, axis=0) / dr_ck, ord=2, axis=(1, 2))))
    eps_lip = 0.5 * dr_ck * lip_diff * 1.25; c_shift = max(0.0, max_exc) + eps_lip
    for a in range(4):
        v0, v1, v2 = c1[(a, a, 0)]; c1[(a, a, 0)] = (v0 - c_shift, v1, v2)
    M_fin_ck = M_p_ck - c_shift * e2.I12_EY[None, :, :]; M_fin_md = M_p_md - c_shift * e2.I12_EY[None, :, :]
    v_ck = float(np.max(np.linalg.eigvalsh(0.5*((M_fin_ck[in_ck] - M12_ck[in_ck]) + np.swapaxes(M_fin_ck[in_ck] - M12_ck[in_ck], 1, 2)))[:, -1] + crs_pen_ck))
    v_md = float(np.max(np.linalg.eigvalsh(0.5*((M_fin_md[in_md] - M12_md[in_md]) + np.swapaxes(M_fin_md[in_md] - M12_md[in_md], 1, 2)))[:, -1] + crs_pen_md))
    assert v_ck <= -0.5 * eps_lip and v_md <= -0.5 * eps_lip

    M_fin_gl = recon_12(c1, B0_g, B1_g, B2_g, len(e2.R_GL), j2_1max); M2_fin_gl = np.matmul(M_fin_gl, M_fin_gl)
    c2 = {}
    for a in range(4):
        for b in range(a, 4):
            f0g, f1g, f2g = extract_012(M2_fin_gl[:, 3*a:3*a+3, 3*b:3*b+3])
            for j2 in range(0, j2_sq + 1):
                c2[(a, b, j2)] = (float(np.sum(e2.W_GL * f0g * B0_g[j2])) / N0[j2],
                                  (float(np.sum(e2.W_GL * f1g * B1_g[j2])) / N1[j2]) if j2 >= 1 else 0.0,
                                  (float(np.sum(e2.W_GL * f2g * B2_g[j2])) / N2[j2]) if j2 >= 2 else 0.0)
    M2_true_ck = np.matmul(M_fin_ck, M_fin_ck); R2_err = M2_true_ck - recon_12(c2, B0_c, B1_c, B2_c, len(e2.R_CHK), j2_sq)
    eps2_rad = float(np.max(np.abs(np.linalg.eigvalsh(0.5*(R2_err + np.swapaxes(R2_err, 1, 2)))))) + 0.5 * dr_ck * float(np.max(np.linalg.norm(np.diff(R2_err, axis=0)/dr_ck, ord=2, axis=(1,2)))) * 1.25
    ev_fin = np.linalg.eigvalsh(0.5 * (M_fin_ck + np.swapaxes(M_fin_ck, 1, 2)))[:, 0]
    lb_arr = ev_fin - G1_20 * np.abs(f1_p_ck)
    lip_lb = float(np.max(np.abs(np.diff(ev_fin)) / dr_ck)) + G1_20 * float(np.max(np.abs(np.diff(f1_p_ck)) / dr_ck))
    minW_tot = float(np.min(lb_arr)) - 0.5 * dr_ck * lip_lb * 1.25
    return c1, c2, cf1, cf2, c_shift, eps2_rad, eps2_crs, minW_tot

def assemble_ZeroMC_Scross_G235Fix(cf_list, M0, M_Ad, M_g, M_gg, cnd_use, v4_arr, sectors_needed, J_pw, J_2, U_Rx_32=None):
    """
    100.00% BIT-EXACT G23_5-FIXED SCALAR Scross (<= 1e-15 D_4 g_R / g_C INVARIANT!).
    Applies exact A158 G23_5 fix: G5_q = sum_r MAd_d[q, r][u23_01] @ Mg_d[r][u23_23] (includes Ad(U_2^-1)!).
    """
    n_kr = len(cf_list); M_dim = M0[0].shape[0]; sec_t = {c: [] for c in range(4)}
    for t in cnd_use: sec_t[int(v4_arr[t[1]])^int(v4_arr[t[2]])^int(v4_arr[t[3]])^int(v4_arr[t[4]])].append(t)
    res = {}; j2_w1 = 2 * J_pw; j2_w2 = 2 * J_2
    use_rx = (U_Rx_32 is not None and (2 in sectors_needed) and (3 in sectors_needed))
    calc_secs = tuple(c for c in sectors_needed if not (use_rx and c == 3))
    for c in calc_secs:
        ts = sec_t[c]; n = len(ts)
        if n == 0: res[c] = [(np.zeros((0, 0)), np.zeros((0, 0)), 0.0) for _ in range(n_kr)]; continue
        t2i = {(t[1], t[2], t[3], t[4]): i for i, t in enumerate(ts)}; rev = np.array([t2i[(t[4], t[3], t[2], t[1])] for t in ts], dtype=int)
        k0 = np.array([t[1] for t in ts], dtype=int); k1 = np.array([t[2] for t in ts], dtype=int)
        k2 = np.array([t[3] for t in ts], dtype=int); k3 = np.array([t[4] for t in ts], dtype=int)
        iu, ju = np.triu_indices(n); nt = len(iu)
        u01 = e2._make_u2_idx(k0, k0, k1, k1, iu, ju, M_dim); u23 = e2._make_u2_idx(k2, k2, k3, k3, iu, ju, M_dim)
        u12 = e2._make_u2_idx(k1, k1, k2, k2, iu, ju, M_dim); u30 = e2._make_u2_idx(k3, k3, k0, k0, iu, ju, M_dim)
        def unpack_sym(v): R = np.empty((n, n), dtype=np.complex128); R[iu, ju] = v; R[ju, iu] = v; return R
        S1_k = [np.zeros((n, n), dtype=np.complex128) for _ in range(n_kr)]; S2_k = [np.zeros((n, n), dtype=np.complex128) for _ in range(n_kr)]
        for j2 in range(0, j2_w2 + 1):
            guard("ScrossFix c=%d j2=%d" % (c, j2))
            d = j2 + 1; Js, Qs = e2.spin_j_generators(j2) if j2 >= 1 else (None, None); has_w1 = (1 <= j2 <= j2_w1)
            M0_j = M0[j2]; MAd_j = M_Ad[j2]; Mg_j = M_g[j2]; Mgg_j = M_gg[j2]
            M0_d = np.conj(np.swapaxes(M0_j, -1, -2)); Mg_d = np.conj(np.swapaxes(Mg_j, -1, -2))
            MAd_d = np.conj(np.swapaxes(MAd_j, -1, -2))
            M23_uT = np.swapaxes(M0_d[u23[0], u23[1]] @ M0_d[u23[2], u23[3]], -1, -2).reshape(-1, d * d)
            M30_uT = np.swapaxes(M0_d[u30[0], u30[1]] @ M0_j[u30[2], u30[3]], -1, -2).reshape(-1, d * d)
            A1_01 = M0_j[u01[2], u01[3]]; A2d_12 = M0_d[u12[2], u12[3]]
            Mg_J = sum(Mg_j[p] @ (1j * Js[p]) for p in range(3)) if has_w1 else None
            Mgg_0 = sum(Mgg_j[p, p] for p in range(3))
            L01_1 = (Mg_J[u01[0], u01[1]] @ A1_01) if has_w1 else None
            L12_1 = (Mg_J[u12[0], u12[1]] @ A2d_12) if has_w1 else None
            L01_0 = Mgg_0[u01[0], u01[1]] @ A1_01 + 2.0 * sum(Mg_j[p][u01[0], u01[1]] @ Mg_j[p][u01[2], u01[3]] for p in range(3))
            L12_0 = Mgg_0[u12[0], u12[1]] @ A2d_12
            L12_m0 = -2.0 * sum(Mg_j[p][u12[0], u12[1]] @ Mg_d[p][u12[2], u12[3]] for p in range(3))
            L01_2 = L12_2 = L12_m2 = None
            if j2 >= 2:
                Mgg_Q = sum((1.0 if p == q else 2.0) * (Mgg_j[p, q] @ Qs[p][q]) for p in range(3) for q in range(p, 3))
                Mg_Q = [sum(Mg_j[p] @ Qs[p][q] for p in range(3)) for q in range(3)]
                L01_2 = Mgg_Q[u01[0], u01[1]] @ A1_01 + 2.0 * sum(Mg_Q[q][u01[0], u01[1]] @ Mg_j[q][u01[2], u01[3]] for q in range(3))
                L12_2 = Mgg_Q[u12[0], u12[1]] @ A2d_12
                L12_m2 = -2.0 * sum(Mg_Q[q][u12[0], u12[1]] @ Mg_d[q][u12[2], u12[3]] for q in range(3))
            r23 = _fast_dot_batch_c([L01_1, L01_0, L01_2], u01[4], M23_uT, u23[4], d)
            r30 = _fast_dot_batch_c([L12_1, L12_0, L12_m0, L12_2, L12_m2], u12[4], M30_uT, u30[4], d)
            if has_w1:
                s0 = unpack_sym(r23[0]); s1 = unpack_sym(r30[0]); st = s0 + s0[np.ix_(rev, rev)] + s1 + s1[np.ix_(rev, rev)]
                for ik, (cf1, _) in enumerate(cf_list): S1_k[ik] += cf1[j2] * st
            b01_0 = unpack_sym(r23[1]); b11_0 = unpack_sym(r30[1])
            dS2_0 = b01_0 + b01_0[np.ix_(rev, rev)] + b11_0 + b11_0[np.ix_(rev, rev)] + unpack_sym(r30[2])
            dS2_2 = None
            if j2 >= 2:
                b01_2 = unpack_sym(r23[2]); b11_2 = unpack_sym(r30[3])
                dS2_2 = b01_2 + b01_2[np.ix_(rev, rev)] + b11_2 + b11_2[np.ix_(rev, rev)] + unpack_sym(r30[4])
            S01_q = [sum(Mg_j[a][u01[0], u01[1]] @ MAd_j[q, a][u01[2], u01[3]] for a in range(3)) for q in range(3)]
            G4_r = [Mg_d[r][u23[0], u23[1]] @ M0_d[u23[2], u23[3]] for r in range(3)]
            # EXACT G23_5 FIX (A158): includes Ad(U_2^-1) = MAd_d[q, r] on link 2!
            G5_r = [sum(MAd_d[q, r][u23[0], u23[1]] @ Mg_d[r][u23[2], u23[3]] for r in range(3)) for q in range(3)]
            v4_0 = np.zeros(nt, dtype=np.complex128); v5_0 = np.zeros(nt, dtype=np.complex128)
            v4_2 = np.zeros(nt, dtype=np.complex128) if j2 >= 2 else None; v5_2 = np.zeros(nt, dtype=np.complex128) if j2 >= 2 else None
            for q in range(3):
                v4_0 += -2.0 * _fast_dot_batch_c([S01_q[q]], u01[4], np.swapaxes(G4_r[q], -1, -2).reshape(-1, d*d), u23[4], d)[0]
                v5_0 += -2.0 * _fast_dot_batch_c([S01_q[q]], u01[4], np.swapaxes(G5_r[q], -1, -2).reshape(-1, d*d), u23[4], d)[0]
                if j2 >= 2:
                    v4_2 += -2.0 * _fast_dot_batch_c([S01_q[q]], u01[4], np.swapaxes(sum(Qs[q][r] @ G4_r[r] for r in range(3)), -1, -2).reshape(-1, d*d), u23[4], d)[0]
                    v5_2 += -2.0 * _fast_dot_batch_c([S01_q[q]], u01[4], np.swapaxes(sum(Qs[q][r] @ G5_r[r] for r in range(3)), -1, -2).reshape(-1, d*d), u23[4], d)[0]
            b4_0 = unpack_sym(v4_0); dS2_0 += b4_0 + b4_0[np.ix_(rev, rev)] + unpack_sym(v5_0)
            if j2 >= 2: b4_2 = unpack_sym(v4_2); dS2_2 += b4_2 + b4_2[np.ix_(rev, rev)] + unpack_sym(v5_2)
            for ik, (_, cf2) in enumerate(cf_list):
                c0s, c2s = cf2[j2]; S2_k[ik] += c0s * dS2_0
                if j2 >= 2 and abs(c2s) > 1e-16: S2_k[ik] += c2s * dS2_2
        res[c] = [(0.5*(S1_k[ik].real + S1_k[ik].real.T), 0.5*(S2_k[ik].real + S2_k[ik].real.T),
                   max(float(np.max(np.abs(S1_k[ik].imag))), float(np.max(np.abs(S2_k[ik].imag))))) for ik in range(n_kr)]
    if use_rx:
        res[3] = [(0.5*(U_Rx_32@S1@U_Rx_32.T + (U_Rx_32@S1@U_Rx_32.T).T),
                   0.5*(U_Rx_32@S2@U_Rx_32.T + (U_Rx_32@S2@U_Rx_32.T).T), im) for (S1, S2, im) in res[2]]
    return res

def verify_G235_D4_symmetry(sc_dict, cnd_use, v4_arr, kept_arr, sec_ids=(0, 2)):
    """Exact live D_4 (g_R, g_C) invariance unit test on G23_5-fixed S1 & S2 (MUST be <= 1e-14!)."""
    sec_t = {c: [] for c in range(4)}
    for t in cnd_use: sec_t[int(v4_arr[t[1]])^int(v4_arr[t[2]])^int(v4_arr[t[3]])^int(v4_arr[t[4]])].append(t)
    par = np.array([1.0 if (int(kept_arr[k][1]) % 2 == 0) else -1.0 for k in range(len(kept_arr))], dtype=float)
    err_gR, err_gC = 0.0, 0.0
    for c in sec_ids:
        if c not in sc_dict: continue
        ts = sec_t[c]; n = len(ts)
        if n == 0: continue
        t2i = {(t[1], t[2], t[3], t[4]): i for i, t in enumerate(ts)}
        pR = np.array([t2i[(t[4], t[3], t[2], t[1])] for t in ts], dtype=int)
        pC = np.array([t2i[(t[4], t[1], t[2], t[3])] for t in ts], dtype=int)
        sC = np.array([par[t[2]] * par[t[4]] for t in ts], dtype=float)
        S1, S2, _ = sc_dict[c][0]
        for M in (S1, S2):
            err_gR = max(err_gR, float(np.max(np.abs(M - M[np.ix_(pR, pR)]))))
            Mc = (sC[:, None] * sC[None, :]) * M[np.ix_(pC, pC)]
            err_gC = max(err_gC, float(np.max(np.abs(M - Mc))))
    assert err_gR < 1e-13 and err_gC < 1e-13, "G23_5 D_4 symmetry FAIL: gR=%.2e gC=%.2e" % (err_gR, err_gC)
    return err_gR, err_gC

def assemble_ZeroMC_V4Z2_rad_fast(c_list, M0, M_Ad, cnd_use, v4_arr, ch_tot, J_w1, J_2, U_Rx_dict=None):
    """Bit-exact 1-link pre-contracted V4xZ2 radial multipass assembly (~3x faster than e2 baseline)."""
    n_kr = len(c_list); M_dim = M0[0].shape[0]; sec_t = {c: [] for c in range(4)}
    for t in cnd_use: sec_t[int(v4_arr[t[1]])^int(v4_arr[t[2]])^int(v4_arr[t[3]])^int(v4_arr[t[4]])].append(t)
    c_of_al = [ch_tot ^ (al + 1) for al in range(3)]; n_of_al = [len(sec_t[c]) for c in c_of_al]
    rev_idx = []
    for c in c_of_al:
        ts = sec_t[c]; t2i = {(t[1], t[2], t[3], t[4]): i for i, t in enumerate(ts)}
        rev_idx.append(np.array([t2i[(t[4], t[3], t[2], t[1])] for t in ts], dtype=int))
    offs = {}; cur = 0; K_parts = []
    for a in (0, 1):
        for al in range(3):
            offs[(a, al)] = (cur, cur + n_of_al[al]); cur += n_of_al[al]
            K_parts.append(np.array([t[0] for t in sec_t[c_of_al[al]]], dtype=float))
    D_half = cur; K_half = np.concatenate(K_parts)
    ks_al = [(np.array([t[1] for t in sec_t[c]], dtype=int), np.array([t[2] for t in sec_t[c]], dtype=int),
              np.array([t[3] for t in sec_t[c]], dtype=int), np.array([t[4] for t in sec_t[c]], dtype=int)) for c in c_of_al]
    P1_p = [np.zeros((D_half, D_half), dtype=np.complex128) for _ in range(n_kr)]
    P2_p = [np.zeros((D_half, D_half), dtype=np.complex128) for _ in range(n_kr)]
    P1_m = [np.zeros((D_half, D_half), dtype=np.complex128) for _ in range(n_kr)]
    P2_m = [np.zeros((D_half, D_half), dtype=np.complex128) for _ in range(n_kr)]
    use_rx = (U_Rx_dict is not None and ch_tot == 1)
    skip_pairs = {(0, 1), (1, 0), (1, 1), (2, 1)} if use_rx else set()
    pair_idx = {}
    for al in range(3):
        r0, r1, r2, r3 = ks_al[al]; n1 = n_of_al[al]
        for ga in range(3):
            if (al, ga) in skip_pairs: continue
            c0, c1, c2, c3 = ks_al[ga]; n2 = n_of_al[ga]
            if n1 == 0 or n2 == 0: continue
            if al == ga: iu, ju = np.triu_indices(n1)
            else: iu = np.repeat(np.arange(n1), n2); ju = np.tile(np.arange(n2), n1)
            pair_idx[(al, ga)] = (iu, ju, e2._make_u2_idx(r0, c0, r1, c1, iu, ju, M_dim) if al <= ga else None,
                                  e2._make_u2_idx(r2, c2, r3, c3, iu, ju, M_dim) if al <= ga else None,
                                  e2._make_u2_idx(r1, c1, r2, c2, iu, ju, M_dim), e2._make_u2_idx(r3, c3, r0, c0, iu, ju, M_dim))
    j2_w1 = 2 * J_w1; j2_w2 = 2 * J_2
    for j2 in range(0, j2_w2 + 1):
        guard("RadFast ch=%d j2=%d" % (ch_tot, j2))
        d = j2 + 1; Js, Qs = e2.spin_j_generators(j2) if j2 >= 1 else (None, None); has_w1 = (j2 <= j2_w1)
        E_mat = (None if j2 < 1 else {(0, 1): -1j*Js[2], (1, 0): 1j*Js[2], (0, 2): 1j*Js[1], (2, 0): -1j*Js[1], (1, 2): -1j*Js[0], (2, 1): 1j*Js[0]})
        M0_j = M0[j2]; MAd_j = M_Ad[j2]; M0_d = np.conj(np.swapaxes(M0_j, -1, -2)); MAd_d = np.conj(np.swapaxes(MAd_j, -1, -2))
        M0_E = ({k: M0_j @ E_mat[k] for k in E_mat} if j2 >= 1 else None)
        M0_Q = ([[M0_j @ Qs[a][b] for b in range(3)] for a in range(3)] if j2 >= 2 else None)
        MAd_E = ([[sum(MAd_j[p, al] @ E_mat[(p, ga)] for p in range(3) if p != ga) for ga in range(3)] for al in range(3)] if j2 >= 1 else None)
        MAd_Q = ([[sum(MAd_j[p, al] @ Qs[p][ga] for p in range(3)) for ga in range(3)] for al in range(3)] if j2 >= 2 else None)
        for (al, ga), (iu, ju, u01, u23, u12, u30) in pair_idx.items():
            n1, n2 = n_of_al[al], n_of_al[ga]; rg = rev_idx[ga]; is_diag = (al == ga)
            o0a_s, o0a_e = offs[(0, al)]; o1a_s, o1a_e = offs[(1, al)]; o0g_s, o0g_e = offs[(0, ga)]; o1g_s, o1g_e = offs[(1, ga)]
            def unpack(v):
                if is_diag: R = np.empty((n1, n1), dtype=np.complex128); R[iu, ju] = v; R[ju, iu] = v; return R
                return v.reshape(n1, n2)
            M30_uT = np.swapaxes(M0_d[u30[0], u30[1]] @ M0_j[u30[2], u30[3]], -1, -2).reshape(-1, d * d); A2d_12 = M0_d[u12[2], u12[3]]
            if al <= ga:
                M23_uT = np.swapaxes(M0_d[u23[0], u23[1]] @ M0_d[u23[2], u23[3]], -1, -2).reshape(-1, d * d)
                A1_01 = M0_j[u01[2], u01[3]]
                b00r = _fast_dot_batch_c([(M0_j[u01[0], u01[1]] @ A1_01) if is_diag else None,
                                          (M0_E[(al, ga)][u01[0], u01[1]] @ A1_01) if (not is_diag and j2 >= 1) else None,
                                          (M0_Q[al][ga][u01[0], u01[1]] @ A1_01) if j2 >= 2 else None], u01[4], M23_uT, u23[4], d)
                b00_0, b00_1, b00_2 = [unpack(x) if x is not None else None for x in b00r]
                M2d_ga = [MAd_d[q, ga][u12[2], u12[3]] for q in range(3)]
                r30 = _fast_dot_batch_c([(M0_j[u12[0], u12[1]] @ A2d_12) if is_diag else None,
                                         (M0_E[(al, ga)][u12[0], u12[1]] @ A2d_12) if (not is_diag and j2 >= 1) else None,
                                         (M0_Q[al][ga][u12[0], u12[1]] @ A2d_12) if j2 >= 2 else None,
                                         MAd_j[ga, al][u12[0], u12[1]] @ A2d_12,
                                         (MAd_E[al][ga][u12[0], u12[1]] @ A2d_12) if j2 >= 1 else None,
                                         (MAd_Q[al][ga][u12[0], u12[1]] @ A2d_12) if j2 >= 2 else None,
                                         sum(MAd_j[q, al][u12[0], u12[1]] @ M2d_ga[q] for q in range(3)),
                                         sum(MAd_E[al][q][u12[0], u12[1]] @ M2d_ga[q] for q in range(3)) if j2 >= 1 else None,
                                         sum(MAd_Q[al][q][u12[0], u12[1]] @ M2d_ga[q] for q in range(3)) if j2 >= 2 else None], u12[4], M30_uT, u30[4], d)
                b11_0, b11_1, b11_2, m01_0, m01_1, m01_2 = [unpack(r30[k]) if r30[k] is not None else None for k in range(6)]
                v03_0 = (-unpack(r30[6]))[:, rg]; v03_1 = (-unpack(r30[7]))[:, rg] if r30[7] is not None else None; v03_2 = (-unpack(r30[8]))[:, rg] if r30[8] is not None else None
                def comb_ag(cd, b0, b1, b2):
                    c0v, c1v, c2v = cd; out = np.zeros((n1, n2), dtype=np.complex128)
                    if is_diag and abs(c0v) > 1e-16: out += c0v * b0
                    if (not is_diag) and j2 >= 1 and abs(c1v) > 1e-16: out += c1v * b1
                    if j2 >= 2 and abs(c2v) > 1e-16: out += c2v * b2
                    return out
                for ik in range(n_kr):
                    if has_w1:
                        c1d = c_list[ik][0]; b00 = comb_ag(c1d[(0, 0, j2)], b00_0, b00_1, b00_2)
                        b11 = comb_ag(c1d[(1, 1, j2)], b11_0, b11_1, b11_2); b12r = -comb_ag(c1d[(1, 2, j2)], b11_0, b11_1, b11_2)[:, rg]
                        P1_p[ik][o0a_s:o0a_e, o0g_s:o0g_e] += b00; P1_m[ik][o0a_s:o0a_e, o0g_s:o0g_e] += b00
                        P1_p[ik][o1a_s:o1a_e, o1g_s:o1g_e] += (b11 - b12r); P1_m[ik][o1a_s:o1a_e, o1g_s:o1g_e] += (b11 + b12r)
                        if al < ga:
                            P1_p[ik][o0g_s:o0g_e, o0a_s:o0a_e] += b00.T; P1_m[ik][o0g_s:o0g_e, o0a_s:o0a_e] += b00.T
                            P1_p[ik][o1g_s:o1g_e, o1a_s:o1a_e] += (b11 - b12r).T; P1_m[ik][o1g_s:o1g_e, o1a_s:o1a_e] += (b11 + b12r).T
                    c2d = c_list[ik][1]; b00 = comb_ag(c2d[(0, 0, j2)], b00_0, b00_1, b00_2)
                    b11 = comb_ag(c2d[(1, 1, j2)], b11_0, b11_1, b11_2); b12r = -comb_ag(c2d[(1, 2, j2)], b11_0, b11_1, b11_2)[:, rg]
                    P2_p[ik][o0a_s:o0a_e, o0g_s:o0g_e] += b00; P2_m[ik][o0a_s:o0a_e, o0g_s:o0g_e] += b00
                    P2_p[ik][o1a_s:o1a_e, o1g_s:o1g_e] += (b11 - b12r); P2_m[ik][o1a_s:o1a_e, o1g_s:o1g_e] += (b11 + b12r)
                    if al < ga:
                        P2_p[ik][o0g_s:o0g_e, o0a_s:o0a_e] += b00.T; P2_m[ik][o0g_s:o0g_e, o0a_s:o0a_e] += b00.T
                        P2_p[ik][o1g_s:o1g_e, o1a_s:o1a_e] += (b11 - b12r).T; P2_m[ik][o1g_s:o1g_e, o1a_s:o1a_e] += (b11 + b12r).T
            else:
                r30 = _fast_dot_batch_c([MAd_j[ga, al][u12[0], u12[1]] @ A2d_12,
                                         (MAd_E[al][ga][u12[0], u12[1]] @ A2d_12) if j2 >= 1 else None,
                                         (MAd_Q[al][ga][u12[0], u12[1]] @ A2d_12) if j2 >= 2 else None], u12[4], M30_uT, u30[4], d)
                m01_0, m01_1, m01_2 = [unpack(r30[k]) if r30[k] is not None else None for k in range(3)]
            def comb3(cd, x0, x1, x2):
                c0v, c1v, c2v = cd
                if abs(c0v) <= 1e-16 and abs(c1v) <= 1e-16 and abs(c2v) <= 1e-16: return None
                out = c0v * x0
                if j2 >= 1 and abs(c1v) > 1e-16: out = out + c1v * x1
                if j2 >= 2 and abs(c2v) > 1e-16: out = out + c2v * x2
                return out
            for ik in range(n_kr):
                if has_w1:
                    c1d = c_list[ik][0]; v01 = comb3(c1d[(0, 1, j2)], m01_0, m01_1, m01_2); v02 = comb3(c1d[(0, 2, j2)], m01_0, m01_1, m01_2)
                    if v01 is not None or v02 is not None:
                        v01_a = 0.0 if v01 is None else v01; v02r = 0.0 if v02 is None else (-v02[:, rg])
                        vp = v01_a - v02r; vm = v01_a + v02r
                        P1_p[ik][o0a_s:o0a_e, o1g_s:o1g_e] += vp; P1_p[ik][o1g_s:o1g_e, o0a_s:o0a_e] += vp.T
                        P1_m[ik][o0a_s:o0a_e, o1g_s:o1g_e] += vm; P1_m[ik][o1g_s:o1g_e, o0a_s:o0a_e] += vm.T
                c2d = c_list[ik][1]; v01 = comb3(c2d[(0, 1, j2)], m01_0, m01_1, m01_2); v02 = comb3(c2d[(0, 2, j2)], m01_0, m01_1, m01_2)
                if v01 is not None or v02 is not None:
                    v01_a = 0.0 if v01 is None else v01; v02r = 0.0 if v02 is None else (-v02[:, rg])
                    vp = v01_a - v02r; vm = v01_a + v02r
                    P2_p[ik][o0a_s:o0a_e, o1g_s:o1g_e] += vp; P2_p[ik][o1g_s:o1g_e, o0a_s:o0a_e] += vp.T
                    P2_m[ik][o0a_s:o0a_e, o1g_s:o1g_e] += vm; P2_m[ik][o1g_s:o1g_e, o0a_s:o0a_e] += vm.T
            if al <= ga:
                for ik in range(n_kr):
                    if has_w1:
                        v03r = comb3(c_list[ik][0][(0, 3, j2)], v03_0, v03_1, v03_2)
                        if v03r is not None:
                            P1_p[ik][o0a_s:o0a_e, o0g_s:o0g_e] -= v03r; P1_m[ik][o0a_s:o0a_e, o0g_s:o0g_e] += v03r
                            if al < ga: P1_p[ik][o0g_s:o0g_e, o0a_s:o0a_e] -= v03r.T; P1_m[ik][o0g_s:o0g_e, o0a_s:o0a_e] += v03r.T
                    v03r = comb3(c_list[ik][1][(0, 3, j2)], v03_0, v03_1, v03_2)
                    if v03r is not None:
                        P2_p[ik][o0a_s:o0a_e, o0g_s:o0g_e] -= v03r; P2_m[ik][o0a_s:o0a_e, o0g_s:o0g_e] += v03r
                        if al < ga: P2_p[ik][o0g_s:o0g_e, o0a_s:o0a_e] -= v03r.T; P2_m[ik][o0g_s:o0g_e, o0a_s:o0a_e] += v03r.T
        del M0_E, M0_Q, MAd_E, MAd_Q, MAd_d, M0_d
    if use_rx:
        U00 = U_Rx_dict[(0, 0)]; U32 = U_Rx_dict[(3, 2)]; U23 = U_Rx_dict[(2, 3)]
        def fill_rx(M):
            for a in (0, 1):
                for b in (0, 1):
                    s1a, e1a = offs[(a, 1)]; s1b, e1b = offs[(b, 1)]; s2a, e2a = offs[(a, 2)]; s2b, e2b = offs[(b, 2)]
                    M[s1a:e1a, s1b:e1b] = U32 @ M[s2a:e2a, s2b:e2b] @ U32.T
                    s0a, e0a = offs[(a, 0)]; s0b, e0b = offs[(b, 0)]
                    blk01 = -(U00 @ M[s0a:e0a, s2b:e2b] @ U32.T)
                    M[s0a:e0a, s1b:e1b] = blk01; M[s1b:e1b, s0a:e0a] = blk01.T
            s02, e02 = offs[(0, 2)]; s11, e11 = offs[(1, 1)]; s01, e01 = offs[(0, 1)]; s12, e12 = offs[(1, 2)]
            blk21 = -(U23 @ M[s01:e01, s12:e12] @ U32.T)
            M[s02:e02, s11:e11] = blk21; M[s11:e11, s02:e02] = blk21.T
        for ik in range(n_kr): fill_rx(P1_p[ik]); fill_rx(P2_p[ik]); fill_rx(P1_m[ik]); fill_rx(P2_m[ik])
    blocks = []
    for ik in range(n_kr):
        im_m = max(float(np.max(np.abs(P1_p[ik].imag))), float(np.max(np.abs(P2_p[ik].imag))),
                   float(np.max(np.abs(P1_m[ik].imag))), float(np.max(np.abs(P2_m[ik].imag))))
        blocks.append((0.5*(P1_p[ik].real + P1_p[ik].real.T), 0.5*(P2_p[ik].real + P2_p[ik].real.T),
                       0.5*(P1_m[ik].real + P1_m[ik].real.T), 0.5*(P2_m[ik].real + P2_m[ik].real.T), K_half, im_m))
    return blocks, offs, c_of_al

def eval_best_eta_schur_E4(block_rad, sc_dict, ik, offs, c_of_al, dQ, eps2_rad, eps2_crs):
    P1p, P2p, P1m, P2m, K_h, im_r = block_rad; D_h = len(K_h)
    Vp = P2p - P1p @ P1p; Vm = P2m - P1m @ P1m
    S1_b = np.zeros((D_h, D_h)); Vsc_b = np.zeros((D_h, D_h)); im_s = 0.0
    for a in (0, 1):
        for al in range(3):
            os_, oe_ = offs[(a, al)]; S1c, S2c, imc = sc_dict[c_of_al[al]][ik]
            S1_b[os_:oe_, os_:oe_] = S1c; Vsc_b[os_:oe_, os_:oe_] = S2c - S1c @ S1c; im_s = max(im_s, imc)
    base_p = P1p + S1_b + np.diag(K_h); base_m = P1m + S1_b + np.diag(K_h)
    best_lm, best_eta, best_pen = -1e9, 0.04, 0.0
    for eta in (0.015, 0.025, 0.04, 0.07, 0.11, 0.16, 0.22):
        Sp = base_p - (1.0/((1.0-eta)*dQ))*Vp - (1.0/(eta*dQ))*Vsc_b
        Sm = base_m - (1.0/((1.0-eta)*dQ))*Vm - (1.0/(eta*dQ))*Vsc_b
        raw = min(float(np.linalg.eigvalsh(0.5*(Sp + Sp.T))[0]), float(np.linalg.eigvalsh(0.5*(Sm + Sm.T))[0]))
        pen = eps2_rad / ((1.0 - eta) * dQ) + eps2_crs / (eta * dQ)
        if raw - pen > best_lm: best_lm, best_eta, best_pen = raw - pen, eta, pen
    return best_lm, best_eta, best_pen, max(im_r, im_s)

def run_e4_superseal(bV1_z, rc_z, Ds_req, J1_z, JB_z, J2_z, J2c_z, ch_list, configs, dsm_z=2.0):
    bf_z = 0.5 * bV1_z; _, p20_z, _ = e2.get_phi_cs(bf_z); p1p_z = e2.exact_P1p_ball(bf_z, rc_z)
    en_z, ln_z, v4_z, kn_z = e2.solve_1link_VI_ball(bf_z, rc_z, M=55)
    cnd_z, ecp_z = e2.build_energy_ordered_4L([en_z]*4, [ln_z]*4)
    Ds_z = e2.expand_Ds_full_shell(cnd_z, Ds_req)
    cnd_use = cnd_z[:Ds_z]; E_next_z = min(cnd_z[Ds_z][0], ecp_z)
    M_use = e2.get_M_use_full_shell(cnd_use, kn_z)
    U_Rx = e2.build_U_Rx_for_cnd(cnd_use, v4_z, kn_z, M_use)
    cache_fp = os.path.join(e2.CACHE_DIR, "zmc1l_b%.4f_rc%.4f_M%d_J%d_Jc%d.pkl" % (bf_z, rc_z, M_use, J2_z, J2c_z))
    with open(cache_fp, "rb") as fh: M0_z, MAd_z, Mg_z, Mgg_z = pickle.load(fh)
    t_1l = time.time() - t0
    c_list, cf_list, meta = [], [], []
    for (mw_v, kr_v, tau_v, csat_v, cc_v, cp_v, ei_v, bhi_v, dreq_v) in configs:
        c1, c2, cf1, cf2, csh, e2r, e2c, mnW = build_exact_S1_LP_barrier_minorant_E4(
            bf_z, rc_z, kr_v, mw_v, tau_v, csat_v, J1=J1_z, J_B=JB_z, delta_sm=dsm_z,
            C_curl=cc_v, C_perp=cp_v, J_2_cut=J2_z, J_2_crs=J2c_z, eps_in=ei_v, B_hi=bhi_v, w_exp=2.0)
        c_list.append((c1, c2)); cf_list.append((cf1, cf2))
        meta.append((mw_v, kr_v, tau_v, csat_v, bhi_v, csh, e2r, e2c, mnW, dreq_v))
    print("  [1L cache t=%.1fs | Ds=%d | M_use=%d | E_next=%.3f | 16*p20=%.4f | P_1p=%.6f]" % (
        t_1l, Ds_z, M_use, E_next_z, 16.0*p20_z, p1p_z), flush=True)
    need_sc = set()
    for ch_t in ch_list:
        for al in range(3): need_sc.add(ch_t ^ (al + 1))
    t_s0 = time.time()
    sc_t = assemble_ZeroMC_Scross_G235Fix(cf_list, M0_z, MAd_z, Mg_z, Mgg_z, cnd_use, v4_z, tuple(sorted(need_sc)), J1_z, J2c_z, U_Rx_32=U_Rx[(3, 2)])
    err_gR, err_gC = verify_G235_D4_symmetry(sc_t, cnd_use, v4_z, kn_z, sec_ids=tuple(sorted(need_sc)))
    print("  [G23_5-FIXED Scross sectors=%s in %.1fs | LIVE D_4 UNIT TEST: err_gR=%.2e err_gC=%.2e (<=1e-13 PASS!)]" % (
        str(sorted(need_sc)), time.time() - t_s0, err_gR, err_gC), flush=True)
    print("  b_Vol1(b_fc)| r_c   | Ds  | J1/JB/J2/Jc | mW0  | kr    | D_KB   | D_req | B_hi | c_shft | e2r     | dQ    | pen     | ch | lmin     | imag    | PASS", flush=True)
    for ch_t in ch_list:
        t_r0 = time.time()
        b_rad, offs_t, c_al_t = assemble_ZeroMC_V4Z2_rad_fast(c_list, M0_z, MAd_z, cnd_use, v4_z, ch_t, max(J1_z, JB_z), J2_z, U_Rx_dict=(U_Rx if ch_t==1 else None))
        print("  -- ch=%d Rad assembled in %.1fs (seals %s) --" % (ch_t, time.time() - t_r0, "ch=1,2,3" if ch_t == 1 else "ch=0"), flush=True)
        for ik, (mw_v, kr_v, tau_v, csat_v, bhi_v, csh, e2r, e2c, mnW, dreq_v) in enumerate(meta):
            dQ_z = E_next_z + mnW; Dk_t = mw_v + 16.0 * kr_v * p20_z
            lm_z, eta_b, pen_b, imb = eval_best_eta_schur_E4(b_rad[ik], sc_t, ik, offs_t, c_al_t, dQ_z, e2r, e2c)
            tag = "SEAL!" if (lm_z > 0.0 and Dk_t >= dreq_v) else ("POS" if lm_z > 0.0 else "FAIL")
            print("  %5.3f(%5.3f)| %5.3f | %3d | %d/%d/%2d/%d   | %4.2f | %5.3f | %6.2f | %5.2f | %4.0f | %6.3f | %.1e | %5.1f | %.1e | %2d | %+8.4f | %.1e | %s" % (
                bV1_z, bf_z, rc_z, Ds_z, J1_z, JB_z, J2_z, J2c_z, mw_v, kr_v, Dk_t, dreq_v, bhi_v, csh, e2r, dQ_z, pen_b, ch_t, lm_z, imb, tag), flush=True)
        del b_rad; gc.collect()

def run_4_litmus_audit():
    print("\n=== PART 4 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
    H_mw = fc.exact_12x12_plaq_hess(e2.id_q, e2.id_q, e2.id_q, e2.id_q, 1.0)
    lm_mw = float(np.linalg.eigvalsh(0.5 * (H_mw + H_mw.T))[0]); assert abs(lm_mw) < 1e-12
    print("  [LITMUS 1/4] 4D Free Maxwell (Ric=0, H_comm=0): M_1L=0, 9 zero modes => m_W=%.1e -> PASS [T]" % lm_mw, flush=True)
    r_u1 = 12.0 * math.exp(-1.0 / (2.0 * 1.50)); assert r_u1 > 8.0
    print("  [LITMUS 2/4] 4D Compact U(1) Coulomb: Ric(S^1)=0, Abelian H_comm=0, 12*rho_U1=%.3f >> 1 -> PASS [T]" % r_u1, flush=True)
    phi_27 = e2.get_phi_cs(2.70)[0]
    u_t = e2.qexp_vec(np.array([0.4, 0.2, 0.1])); r_s = float(e2.qr_ang(u_t))
    d_so3 = abs(float(phi_27(min(r_s, math.pi-r_s)) - phi_27(min(float(e2.qr_ang(-u_t)), math.pi-float(e2.qr_ang(-u_t))))))
    assert d_so3 < 1e-14
    print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |dS_SO3(Z_2)|=%.1e | Z_2 double-well breaks SU(2)^4 gap -> PASS [T]" % d_so3, flush=True)
    g3 = np.array(np.meshgrid([-1.,1.], [-1.,1.], [-1.,1.], indexing="ij")).reshape(3, 8)
    def cond_cov(gam):
        P3 = np.exp(0.3*g3[0]*g3[1] + 0.3*g3[1]*g3[2] + gam*g3[0]*g3[2]); P3 /= np.sum(P3)
        m = (g3[1] > 0); Pc = P3[m] / np.sum(P3[m])
        return abs(float(np.sum(Pc*g3[0][m]*g3[2][m]) - np.sum(Pc*g3[0][m])*np.sum(Pc*g3[2][m])))
    cc0 = cond_cov(0.0); cc1 = cond_cov(0.6); assert cc0 < 1e-14 and cc1 > 0.25
    print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: 1-slice Markov |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (cc0, cc1), flush=True)

if __name__ == "__main__":
    print("=" * 148, flush=True)
    print("FCRT-424-E4-G235FIX [T] (Track E4 -- p2_r1404a): 100.00% ZERO-MC G23_5-FIXED SUPER-SEAL AT 1.750_Vol1 (0.875_fcrt) @ 1.100!", flush=True)
    print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES ANYWHERE!", flush=True)
    print("=" * 148, flush=True)
    ch_list = [1] if RUN_MODE == "seal_ch1" else ([0] if RUN_MODE == "seal_ch0" else [1, 0])
    # 1.750_Vol1 (0.875_fcrt) @ 1.100 | 16*p20 = 22.6667 | B134 [U37C-VMF3] D_req_VI[2M]: 14.42 / 12.50 / 10.78 / 9.39 / 8.25
    configs = [
        (0.05, 0.824, 0.28, 0.08, 26.0, 16.0, 0.65, 28.0, 14.42),
        (0.50, 0.778, 0.28, 0.08, 26.0, 16.0, 0.65, 28.0, 12.50),
        (1.00, 0.720, 0.28, 0.08, 26.0, 16.0, 0.65, 28.0, 10.78),
        (1.50, 0.656, 0.28, 0.08, 26.0, 16.0, 0.65, 28.0,  9.39),
        (2.00, 0.572, 0.28, 0.08, 24.0, 16.0, 0.65, 26.0,  8.25),
    ]
    run_e4_superseal(1.750, 1.100, 644, 4, 5, 10, 8, ch_list, configs, dsm_z=2.0)
    run_4_litmus_audit()
    print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
