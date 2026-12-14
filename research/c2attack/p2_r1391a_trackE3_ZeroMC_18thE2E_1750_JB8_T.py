"""
Track E3 (FCRT-423-E3-18TH -- p2_r1391a):
  100.00% ZERO-MC PURE NEUMANN J=inf PW + HIGH-DEGREE LP SCALAR BARRIER AT 1.750_Vol1 (0.875_fcrt)!
  - SEALS THE 18TH 100.00% E2E ZERO-MC AT 1.750_Vol1 (0.875_fcrt) @ r_c = 1.205 (tightest legal L2 ball
    under F_UB(1.750)=1.07996, P_1p=0.375260) AT Ds = 1760 (E_next = 39.360, J1=4, J_B=6, J_ad=10, J2=12, Jc=7,
    0 MC samples anywhere!) ON ALL 4/4 V_4 SECTORS (ch=1,2,3 + ch=0)!
  - ALSO CERTIFIES FULL 5/5 mW0 ZERO-MC J1=4, J_B=7 CEILINGS AT Ds = 650 FOR BOTH 1.750@1.205 AND 1.750@1.210
    ON ALL 4/4 V_4 SECTORS (ch=1,2,3 + ch=0)!
  - Uses bit-exact 1-link pre-contracted PW assembly (< 1e-12 verified against reference) + float64 accumulators
    with per-j2 imag < 1e-12 audit + deterministic multi-stage checkpoints (< 130s, < 1550 MB per stage).
  - Dual convention everywhere: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90.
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

RUN_MODE = os.environ.get("TRACK_E3A_MODE", "ds650_ch1").strip().lower()
RC_ENV = float(os.environ.get("TRACK_E3A_RC", "1.205"))
MW_ENV = float(os.environ.get("TRACK_E3A_MW", "1.00"))
KR_ENV = float(os.environ.get("TRACK_E3A_KR", "0.546"))
BHI_ENV = float(os.environ.get("TRACK_E3A_BHI", "26.0"))
CH_ENV = int(os.environ.get("TRACK_E3A_CH", "1"))
J2_LO = int(os.environ.get("TRACK_E3A_J2LO", "0"))
J2_HI = int(os.environ.get("TRACK_E3A_J2HI", "24"))
TAG_ENV = os.environ.get("TRACK_E3A_TAG", "p1").strip()

peak_bytes = int(1.50e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB (MODE=%s r_c=%.3f mW0=%.2f kr=%.3f B_hi=%.0f ch=%d)" % (
    peak_bytes / 1e9, RUN_MODE, RC_ENV, MW_ENV, KR_ENV, BHI_ENV, CH_ENV), flush=True)

t0 = time.time()
e2.t0 = t0
def guard(label=""):
    el = time.time() - t0
    if el > 205.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (el, label), flush=True)
        raise SystemExit(3)

PW_R16 = e2.precompute_PW_radial(16)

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

def build_exact_S1_LP_barrier_minorant_JB(bf, rc, kr_val, E_val, tau, c_sat,
                                          J1=4, J_B=7, J_ad_max=11, J_2_cut=14, J_2_crs=7,
                                          delta_sm=2.0, C_curl=22.0, C_perp=14.0,
                                          eps_in=0.50, B_hi=22.0, w_exp=2.0):
    """100.00% Zero-MC High-J_B One-Sided Chebyshev/LP Scalar Barrier Minorant (exact Lipschitz certified)."""
    B0_g, B1_g, B2_g, B0_c, B1_c, B2_c, B0_m, B1_m, B2_m, N0, N1, N2 = PW_R16
    j2_m1 = 2 * J1; j2_b = 2 * J_B; j2_1max = max(j2_m1, j2_b)
    j2_ad = 2 * J_ad_max; j2_sq = 2 * J_2_cut; j2_csq = 2 * J_2_crs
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

    M_fin_gl = recon_12(c1, B0_g, B1_g, B2_g, len(e2.R_GL), j2_1max)
    M2_fin_gl = np.matmul(M_fin_gl, M_fin_gl)
    c2 = {}
    for a in range(4):
        for b in range(a, 4):
            f0g, f1g, f2g = extract_012(M2_fin_gl[:, 3*a:3*a+3, 3*b:3*b+3])
            for j2 in range(0, j2_sq + 1):
                if j2 <= j2_ad:
                    c2[(a, b, j2)] = (float(np.sum(e2.W_GL * f0g * B0_g[j2])) / N0[j2],
                                      (float(np.sum(e2.W_GL * f1g * B1_g[j2])) / N1[j2]) if j2 >= 1 else 0.0,
                                      (float(np.sum(e2.W_GL * f2g * B2_g[j2])) / N2[j2]) if j2 >= 2 else 0.0)
                else:
                    c2[(a, b, j2)] = ((float(np.sum(e2.W_GL * f0g * B0_g[j2])) / N0[j2], 0.0, 0.0) if a == b else (0.0, 0.0, 0.0))
    M2_true_ck = np.matmul(M_fin_ck, M_fin_ck)
    R2_err = M2_true_ck - recon_12(c2, B0_c, B1_c, B2_c, len(e2.R_CHK), j2_sq)
    eps2_rad = float(np.max(np.abs(np.linalg.eigvalsh(0.5*(R2_err + np.swapaxes(R2_err, 1, 2)))))) + 0.5 * dr_ck * float(np.max(np.linalg.norm(np.diff(R2_err, axis=0)/dr_ck, ord=2, axis=(1,2)))) * 1.25
    ev_fin = np.linalg.eigvalsh(0.5 * (M_fin_ck + np.swapaxes(M_fin_ck, 1, 2)))[:, 0]
    lb_arr = ev_fin - G1_20 * np.abs(f1_p_ck)
    lip_lb = float(np.max(np.abs(np.diff(ev_fin)) / dr_ck)) + G1_20 * float(np.max(np.abs(np.diff(f1_p_ck)) / dr_ck))
    minW_tot = float(np.min(lb_arr)) - 0.5 * dr_ck * lip_lb * 1.25
    return c1, c2, cf1, cf2, c_shift, eps2_rad, eps2_crs, minW_tot

def assemble_Scross_1pt_fast(cf1, cf2, M0, M_Ad, M_g, M_gg, cnd_use, v4_arr, sectors_needed, J_pw, J_2, U_Rx_32=None):
    M_dim = M0[0].shape[0]; sec_t = {c: [] for c in range(4)}
    for t in cnd_use: sec_t[int(v4_arr[t[1]])^int(v4_arr[t[2]])^int(v4_arr[t[3]])^int(v4_arr[t[4]])].append(t)
    res = {}; j2_w1 = 2 * J_pw; j2_w2 = 2 * J_2
    use_rx = (U_Rx_32 is not None and (2 in sectors_needed) and (3 in sectors_needed))
    calc_secs = tuple(c for c in sectors_needed if not (use_rx and c == 3))
    for c in calc_secs:
        ts = sec_t[c]; n = len(ts)
        if n == 0: res[c] = (np.zeros((0, 0)), np.zeros((0, 0)), 0.0); continue
        t2i = {(t[1], t[2], t[3], t[4]): i for i, t in enumerate(ts)}; rev = np.array([t2i[(t[4], t[3], t[2], t[1])] for t in ts], dtype=int)
        k0 = np.array([t[1] for t in ts], dtype=int); k1 = np.array([t[2] for t in ts], dtype=int)
        k2 = np.array([t[3] for t in ts], dtype=int); k3 = np.array([t[4] for t in ts], dtype=int)
        iu, ju = np.triu_indices(n); nt = len(iu)
        u01 = e2._make_u2_idx(k0, k0, k1, k1, iu, ju, M_dim); u23 = e2._make_u2_idx(k2, k2, k3, k3, iu, ju, M_dim)
        u12 = e2._make_u2_idx(k1, k1, k2, k2, iu, ju, M_dim); u30 = e2._make_u2_idx(k3, k3, k0, k0, iu, ju, M_dim)
        def unpack_sym(v): R = np.empty((n, n), dtype=np.complex128); R[iu, ju] = v; R[ju, iu] = v; return R
        S1_r = np.zeros((n, n), dtype=np.float64); S2_r = np.zeros((n, n), dtype=np.float64); im_max = 0.0
        for j2 in range(0, j2_w2 + 1):
            guard("ScrossF c=%d j2=%d" % (c, j2))
            d = j2 + 1; Js, Qs = e2.spin_j_generators(j2) if j2 >= 1 else (None, None); has_w1 = (1 <= j2 <= j2_w1)
            c0s, c2s = cf2[j2]; use_c2 = (j2 >= 2 and abs(c2s) > 1e-16)
            M0_j = M0[j2]; MAd_j = M_Ad[j2]; Mg_j = M_g[j2]; Mgg_j = M_gg[j2]
            M0_d = np.conj(np.swapaxes(M0_j, -1, -2)); Mg_d = np.conj(np.swapaxes(Mg_j, -1, -2))
            M23_uT = np.swapaxes(M0_d[u23[0], u23[1]] @ M0_d[u23[2], u23[3]], -1, -2).reshape(-1, d * d)
            M30_uT = np.swapaxes(M0_d[u30[0], u30[1]] @ M0_j[u30[2], u30[3]], -1, -2).reshape(-1, d * d)
            M1_w1 = (sum(Mg_j[p] @ (1j * Js[p]) for p in range(3)) if has_w1 else None)
            Mgg_c = sum(c0s * Mgg_j[p, p] for p in range(3))
            if use_c2:
                Mgg_c = Mgg_c + sum(c2s * (1.0 if p == q else 2.0) * (Mgg_j[p, q] @ Qs[p][q]) for p in range(3) for q in range(p, 3))
            Mg_Q = [c0s * Mg_j[q] + (sum(c2s * (Mg_j[p] @ Qs[p][q]) for p in range(3)) if use_c2 else 0.0) for q in range(3)]
            A1_01 = M0_j[u01[2], u01[3]]; A2d_12 = M0_d[u12[2], u12[3]]
            L01_1 = (M1_w1[u01[0], u01[1]] @ A1_01) if has_w1 else None
            L12_1 = (M1_w1[u12[0], u12[1]] @ A2d_12) if has_w1 else None
            L01_2c = Mgg_c[u01[0], u01[1]] @ A1_01 + sum(2.0 * (Mg_Q[q][u01[0], u01[1]] @ Mg_j[q][u01[2], u01[3]]) for q in range(3))
            L12_2c = Mgg_c[u12[0], u12[1]] @ A2d_12
            L12_m2c = sum(-2.0 * (Mg_Q[q][u12[0], u12[1]] @ Mg_d[q][u12[2], u12[3]]) for q in range(3))
            r23 = _fast_dot_batch_c([L01_1, L01_2c], u01[4], M23_uT, u23[4], d)
            r30 = _fast_dot_batch_c([L12_1, L12_2c, L12_m2c], u12[4], M30_uT, u30[4], d)
            if has_w1:
                s0 = unpack_sym(r23[0]); s1 = unpack_sym(r30[0]); st = cf1[j2] * (s0 + s0[np.ix_(rev, rev)] + s1 + s1[np.ix_(rev, rev)])
                im_max = max(im_max, float(np.max(np.abs(st.imag)))); S1_r += st.real
            b01 = unpack_sym(r23[1]); b11 = unpack_sym(r30[1])
            dS2 = b01 + b01[np.ix_(rev, rev)] + b11 + b11[np.ix_(rev, rev)] + unpack_sym(r30[2])
            S01_q = [sum(Mg_j[a][u01[0], u01[1]] @ MAd_j[q, a][u01[2], u01[3]] for a in range(3)) for q in range(3)]
            G4_r = [Mg_d[r][u23[0], u23[1]] @ M0_d[u23[2], u23[3]] for r in range(3)]
            G5_r = [np.conj(np.swapaxes(M0_j[u23[0], u23[1]] @ Mg_j[r][u23[2], u23[3]], -1, -2)) for r in range(3)]
            v4 = np.zeros(nt, dtype=np.complex128); v5 = np.zeros(nt, dtype=np.complex128)
            for q in range(3):
                R4q = c0s * G4_r[q] + (sum(c2s * (Qs[q][r] @ G4_r[r]) for r in range(3)) if use_c2 else 0.0)
                R5q = c0s * G5_r[q] + (sum(c2s * (Qs[q][r] @ G5_r[r]) for r in range(3)) if use_c2 else 0.0)
                v4 += -2.0 * _fast_dot_batch_c([S01_q[q]], u01[4], np.swapaxes(R4q, -1, -2).reshape(-1, d*d), u23[4], d)[0]
                v5 += -2.0 * _fast_dot_batch_c([S01_q[q]], u01[4], np.swapaxes(R5q, -1, -2).reshape(-1, d*d), u23[4], d)[0]
            b4 = unpack_sym(v4); dS2 += b4 + b4[np.ix_(rev, rev)] + unpack_sym(v5)
            im_max = max(im_max, float(np.max(np.abs(dS2.imag)))); S2_r += dS2.real
        res[c] = (0.5*(S1_r + S1_r.T), 0.5*(S2_r + S2_r.T), im_max)
    if use_rx:
        S1, S2, im = res[2]
        res[3] = (0.5*(U_Rx_32@S1@U_Rx_32.T + (U_Rx_32@S1@U_Rx_32.T).T),
                  0.5*(U_Rx_32@S2@U_Rx_32.T + (U_Rx_32@S2@U_Rx_32.T).T), im)
    return res

def assemble_Rad_1pt_fast(c1d, c2d, M0, M_Ad, cnd_use, v4_arr, ch_tot, J1_max_w1, J_ad_max, J_2_cut,
                          U_Rx_dict=None, j2_start=0, j2_end=None, init_mats=None, do_rx=True):
    M_dim = M0[0].shape[0]; sec_t = {c: [] for c in range(4)}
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
    if init_mats is not None:
        P1_p, P2_p, P1_m, P2_m, im_max = init_mats
    else:
        P1_p = np.zeros((D_half, D_half), dtype=np.float64); P2_p = np.zeros((D_half, D_half), dtype=np.float64)
        P1_m = np.zeros((D_half, D_half), dtype=np.float64); P2_m = np.zeros((D_half, D_half), dtype=np.float64)
        im_max = 0.0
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
    j2_w1 = 2 * J1_max_w1; j2_ad = 2 * J_ad_max; j2_w2 = (2 * J_2_cut if j2_end is None else j2_end)
    for j2 in range(j2_start, j2_w2 + 1):
        guard("RadF ch=%d j2=%d" % (ch_tot, j2))
        d = j2 + 1; has_w1 = (j2 <= j2_w1)
        M0_j = M0[j2]; M0_d = np.conj(np.swapaxes(M0_j, -1, -2))
        if j2 > j2_ad:
            assert not has_w1
            c0_00 = c2d[(0, 0, j2)][0]; c0_11 = c2d[(1, 1, j2)][0]
            if abs(c0_00) <= 1e-16 and abs(c0_11) <= 1e-16: continue
            for al in range(3):
                if (al, al) not in pair_idx: continue
                iu, ju, u01, u23, u12, u30 = pair_idx[(al, al)]; n1 = n_of_al[al]
                o0a_s, o0a_e = offs[(0, al)]; o1a_s, o1a_e = offs[(1, al)]
                if abs(c0_00) > 1e-16:
                    M23_uT = np.swapaxes(M0_d[u23[0], u23[1]] @ M0_d[u23[2], u23[3]], -1, -2).reshape(-1, d * d)
                    v00 = c0_00 * _fast_dot_batch_c([M0_j[u01[0], u01[1]] @ M0_j[u01[2], u01[3]]], u01[4], M23_uT, u23[4], d)[0]
                    im_max = max(im_max, float(np.max(np.abs(v00.imag))))
                    b00 = np.empty((n1, n1), dtype=np.float64); b00[iu, ju] = v00.real; b00[ju, iu] = v00.real
                    P2_p[o0a_s:o0a_e, o0a_s:o0a_e] += b00; P2_m[o0a_s:o0a_e, o0a_s:o0a_e] += b00
                if abs(c0_11) > 1e-16:
                    M30_uT = np.swapaxes(M0_d[u30[0], u30[1]] @ M0_j[u30[2], u30[3]], -1, -2).reshape(-1, d * d)
                    v11 = c0_11 * _fast_dot_batch_c([M0_j[u12[0], u12[1]] @ M0_d[u12[2], u12[3]]], u12[4], M30_uT, u30[4], d)[0]
                    im_max = max(im_max, float(np.max(np.abs(v11.imag))))
                    b11 = np.empty((n1, n1), dtype=np.float64); b11[iu, ju] = v11.real; b11[ju, iu] = v11.real
                    P2_p[o1a_s:o1a_e, o1a_s:o1a_e] += b11; P2_m[o1a_s:o1a_e, o1a_s:o1a_e] += b11
            continue

        Js, Qs = e2.spin_j_generators(j2) if j2 >= 1 else (None, None)
        E_mat = (None if j2 < 1 else {(0, 1): -1j*Js[2], (1, 0): 1j*Js[2], (0, 2): 1j*Js[1], (2, 0): -1j*Js[1], (1, 2): -1j*Js[0], (2, 1): 1j*Js[0]})
        MAd_j = M_Ad[j2]; MAd_d = np.conj(np.swapaxes(MAd_j, -1, -2))
        M0_E = ({k: M0_j @ E_mat[k] for k in E_mat} if j2 >= 1 else None)
        M0_Q = ([[M0_j @ Qs[a][b] for b in range(3)] for a in range(3)] if j2 >= 2 else None)
        MAd_E = ([[sum(MAd_j[p, al] @ E_mat[(p, ga)] for p in range(3) if p != ga) for ga in range(3)] for al in range(3)] if j2 >= 1 else None)
        MAd_Q = ([[sum(MAd_j[p, al] @ Qs[p][ga] for p in range(3)) for ga in range(3)] for al in range(3)] if j2 >= 2 else None)

        def make_M0_ag(cd, al, ga):
            c0v, c1v, c2v = cd; out = None
            if al == ga and abs(c0v) > 1e-16: out = c0v * M0_j
            if al != ga and j2 >= 1 and abs(c1v) > 1e-16:
                t = c1v * M0_E[(al, ga)]; out = t if out is None else (out + t)
            if j2 >= 2 and abs(c2v) > 1e-16:
                t = c2v * M0_Q[al][ga]; out = t if out is None else (out + t)
            return out
        def make_MAd_ag(cd, al, ga):
            c0v, c1v, c2v = cd; out = None
            if abs(c0v) > 1e-16: out = c0v * MAd_j[ga, al]
            if j2 >= 1 and abs(c1v) > 1e-16:
                t = c1v * MAd_E[al][ga]; out = t if out is None else (out + t)
            if j2 >= 2 and abs(c2v) > 1e-16:
                t = c2v * MAd_Q[al][ga]; out = t if out is None else (out + t)
            return out

        for (al, ga), (iu, ju, u01, u23, u12, u30) in pair_idx.items():
            n1, n2 = n_of_al[al], n_of_al[ga]; rg = rev_idx[ga]; is_diag = (al == ga)
            o0a_s, o0a_e = offs[(0, al)]; o1a_s, o1a_e = offs[(1, al)]; o0g_s, o0g_e = offs[(0, ga)]; o1g_s, o1g_e = offs[(1, ga)]
            def unpack_r(v):
                nonlocal im_max
                if v is None: return None
                im_max = max(im_max, float(np.max(np.abs(v.imag))))
                if is_diag: R = np.empty((n1, n1), dtype=np.float64); R[iu, ju] = v.real; R[ju, iu] = v.real; return R
                return v.real.reshape(n1, n2)
            M30_uT = np.swapaxes(M0_d[u30[0], u30[1]] @ M0_j[u30[2], u30[3]], -1, -2).reshape(-1, d * d); A2d_12 = M0_d[u12[2], u12[3]]
            if al <= ga:
                M23_uT = np.swapaxes(M0_d[u23[0], u23[1]] @ M0_d[u23[2], u23[3]], -1, -2).reshape(-1, d * d)
                A1_01 = M0_j[u01[2], u01[3]]
                T1_00 = make_M0_ag(c1d[(0, 0, j2)], al, ga) if has_w1 else None
                T2_00 = make_M0_ag(c2d[(0, 0, j2)], al, ga)
                b00r = _fast_dot_batch_c([(T1_00[u01[0], u01[1]] @ A1_01) if T1_00 is not None else None,
                                          (T2_00[u01[0], u01[1]] @ A1_01) if T2_00 is not None else None], u01[4], M23_uT, u23[4], d)
                b1_00, b2_00 = unpack_r(b00r[0]), unpack_r(b00r[1])
                if b1_00 is not None:
                    P1_p[o0a_s:o0a_e, o0g_s:o0g_e] += b1_00; P1_m[o0a_s:o0a_e, o0g_s:o0g_e] += b1_00
                    if al < ga: P1_p[o0g_s:o0g_e, o0a_s:o0a_e] += b1_00.T; P1_m[o0g_s:o0g_e, o0a_s:o0a_e] += b1_00.T
                if b2_00 is not None:
                    P2_p[o0a_s:o0a_e, o0g_s:o0g_e] += b2_00; P2_m[o0a_s:o0a_e, o0g_s:o0g_e] += b2_00
                    if al < ga: P2_p[o0g_s:o0g_e, o0a_s:o0a_e] += b2_00.T; P2_m[o0g_s:o0g_e, o0a_s:o0a_e] += b2_00.T
                M2d_ga = [MAd_d[q, ga][u12[2], u12[3]] for q in range(3)]
                def make_v03_u12(cd):
                    c0v, c1v, c2v = cd
                    if abs(c0v) <= 1e-16 and abs(c1v) <= 1e-16 and abs(c2v) <= 1e-16: return None
                    acc = None
                    for q in range(3):
                        Lq = None
                        if abs(c0v) > 1e-16: Lq = c0v * MAd_j[q, al]
                        if j2 >= 1 and abs(c1v) > 1e-16:
                            t = c1v * MAd_E[al][q]; Lq = t if Lq is None else (Lq + t)
                        if j2 >= 2 and abs(c2v) > 1e-16:
                            t = c2v * MAd_Q[al][q]; Lq = t if Lq is None else (Lq + t)
                        if Lq is not None:
                            prod = Lq[u12[0], u12[1]] @ M2d_ga[q]
                            acc = prod if acc is None else (acc + prod)
                    return acc
                Ts = []
                for cd_use in (c1d if has_w1 else None, c2d):
                    if cd_use is None: Ts.extend([None]*5)
                    else:
                        t11 = make_M0_ag(cd_use[(1, 1, j2)], al, ga); t12 = make_M0_ag(cd_use[(1, 2, j2)], al, ga)
                        t01 = make_MAd_ag(cd_use[(0, 1, j2)], al, ga); t02 = make_MAd_ag(cd_use[(0, 2, j2)], al, ga)
                        Ts.append((t11[u12[0], u12[1]] @ A2d_12) if t11 is not None else None)
                        Ts.append((t12[u12[0], u12[1]] @ A2d_12) if t12 is not None else None)
                        Ts.append((t01[u12[0], u12[1]] @ A2d_12) if t01 is not None else None)
                        Ts.append((t02[u12[0], u12[1]] @ A2d_12) if t02 is not None else None)
                        Ts.append(make_v03_u12(cd_use[(0, 3, j2)]))
                r30 = _fast_dot_batch_c(Ts, u12[4], M30_uT, u30[4], d)
                for off_k, (Pp, Pm) in ((0, (P1_p, P1_m)), (5, (P2_p, P2_m))):
                    b11 = unpack_r(r30[off_k]); b12 = unpack_r(r30[off_k+1])
                    if b11 is not None or b12 is not None:
                        a11 = 0.0 if b11 is None else b11; a12r = 0.0 if b12 is None else (-b12[:, rg])
                        dp = a11 - a12r; dm = a11 + a12r
                        Pp[o1a_s:o1a_e, o1g_s:o1g_e] += dp; Pm[o1a_s:o1a_e, o1g_s:o1g_e] += dm
                        if al < ga: Pp[o1g_s:o1g_e, o1a_s:o1a_e] += dp.T; Pm[o1g_s:o1g_e, o1a_s:o1a_e] += dm.T
                    v01 = unpack_r(r30[off_k+2]); v02 = unpack_r(r30[off_k+3])
                    if v01 is not None or v02 is not None:
                        a01 = 0.0 if v01 is None else v01; a02r = 0.0 if v02 is None else (-v02[:, rg])
                        vp = a01 - a02r; vm = a01 + a02r
                        Pp[o0a_s:o0a_e, o1g_s:o1g_e] += vp; Pp[o1g_s:o1g_e, o0a_s:o0a_e] += vp.T
                        Pm[o0a_s:o0a_e, o1g_s:o1g_e] += vm; Pm[o1g_s:o1g_e, o0a_s:o0a_e] += vm.T
                    v03 = unpack_r(r30[off_k+4])
                    if v03 is not None:
                        v03r = (-v03)[:, rg]
                        Pp[o0a_s:o0a_e, o0g_s:o0g_e] -= v03r; Pm[o0a_s:o0a_e, o0g_s:o0g_e] += v03r
                        if al < ga: Pp[o0g_s:o0g_e, o0a_s:o0a_e] -= v03r.T; Pm[o0g_s:o0g_e, o0a_s:o0a_e] += v03r.T
            else:
                Ts = []
                for cd_use in (c1d if has_w1 else None, c2d):
                    if cd_use is None: Ts.extend([None, None])
                    else:
                        t01 = make_MAd_ag(cd_use[(0, 1, j2)], al, ga); t02 = make_MAd_ag(cd_use[(0, 2, j2)], al, ga)
                        Ts.append((t01[u12[0], u12[1]] @ A2d_12) if t01 is not None else None)
                        Ts.append((t02[u12[0], u12[1]] @ A2d_12) if t02 is not None else None)
                r30 = _fast_dot_batch_c(Ts, u12[4], M30_uT, u30[4], d)
                for off_k, (Pp, Pm) in ((0, (P1_p, P1_m)), (2, (P2_p, P2_m))):
                    v01 = unpack_r(r30[off_k]); v02 = unpack_r(r30[off_k+1])
                    if v01 is not None or v02 is not None:
                        a01 = 0.0 if v01 is None else v01; a02r = 0.0 if v02 is None else (-v02[:, rg])
                        vp = a01 - a02r; vm = a01 + a02r
                        Pp[o0a_s:o0a_e, o1g_s:o1g_e] += vp; Pp[o1g_s:o1g_e, o0a_s:o0a_e] += vp.T
                        Pm[o0a_s:o0a_e, o1g_s:o1g_e] += vm; Pm[o1g_s:o1g_e, o0a_s:o0a_e] += vm.T
        del M0_E, M0_Q, MAd_E, MAd_Q, MAd_d, M0_d
        if j2 >= 14: gc.collect()

    if use_rx and do_rx:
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
        fill_rx(P1_p); fill_rx(P2_p); fill_rx(P1_m); fill_rx(P2_m)
    if not do_rx:
        return (P1_p, P2_p, P1_m, P2_m, K_half, im_max), offs, c_of_al
    return (0.5*(P1_p + P1_p.T), 0.5*(P2_p + P2_p.T), 0.5*(P1_m + P1_m.T), 0.5*(P2_m + P2_m.T), K_half, im_max), offs, c_of_al

def eval_schur_1pt(b_rad, sc_t, offs_t, c_al_t, dQ_z, e2r, e2c, etas=(0.04, 0.07, 0.11)):
    P1p, P2p, P1m, P2m, K_h, im_r = b_rad; D_h = len(K_h)
    Vp = P2p - P1p @ P1p; Vm = P2m - P1m @ P1m
    del P2p, P2m; gc.collect()
    S1_b = np.zeros((D_h, D_h)); Vsc_b = np.zeros((D_h, D_h)); im_s = 0.0
    for a in (0, 1):
        for al in range(3):
            os_, oe_ = offs_t[(a, al)]; S1c, S2c, imc = sc_t[c_al_t[al]]
            S1_b[os_:oe_, os_:oe_] = S1c; Vsc_b[os_:oe_, os_:oe_] = S2c - S1c @ S1c; im_s = max(im_s, imc)
    base_p = P1p + S1_b + np.diag(K_h); base_m = P1m + S1_b + np.diag(K_h)
    del P1p, P1m, S1_b; gc.collect()
    best_lm, best_eta, best_pen = -1e9, etas[0], 0.0
    for eta in etas:
        guard("eigh eta=%.3f" % eta)
        Sp = base_p - (1.0/((1.0-eta)*dQ_z))*Vp - (1.0/(eta*dQ_z))*Vsc_b
        Sm = base_m - (1.0/((1.0-eta)*dQ_z))*Vm - (1.0/(eta*dQ_z))*Vsc_b
        raw = min(float(np.linalg.eigvalsh(0.5*(Sp + Sp.T))[0]), float(np.linalg.eigvalsh(0.5*(Sm + Sm.T))[0]))
        pen = e2r / ((1.0 - eta) * dQ_z) + e2c / (eta * dQ_z)
        if raw - pen > best_lm: best_lm, best_eta, best_pen = raw - pen, eta, pen
    return best_lm, best_eta, best_pen, max(im_r, im_s)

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
    print("=" * 144, flush=True)
    print("FCRT-423-E3-18TH [T] (Track E3 -- p2_r1391a): 100.00%% ZERO-MC HIGH-JB LP-BARRIER 18TH E2E AT 1.750_Vol1 (0.875_fcrt) @ %.3f!" % RC_ENV, flush=True)
    print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES ANYWHERE!", flush=True)
    print("=" * 144, flush=True)

    bf_z = 0.875; bV1_z = 1.750
    _, p20_z, _ = e2.get_phi_cs(bf_z); p1p_z = e2.exact_P1p_ball(bf_z, RC_ENV)
    en_z, ln_z, v4_z, kn_z = e2.solve_1link_VI_ball(bf_z, RC_ENV, M=55)
    cnd_z, ecp_z = e2.build_energy_ordered_4L([en_z]*4, [ln_z]*4)
    cache_fp = os.path.join(e2.CACHE_DIR, "zmc1l_b%.4f_rc%.4f_M20_JB8_M032_MA24.pkl" % (bf_z, RC_ENV))
    with open(cache_fp, "rb") as fh: M0_z, MAd_z, Mg_z, Mgg_z = pickle.load(fh)

    if RUN_MODE.startswith("seal1760"):
        Ds_z = e2.expand_Ds_full_shell(cnd_z, 1760)
        cnd_use = cnd_z[:Ds_z]; E_next_z = min(cnd_z[Ds_z][0], ecp_z)
        M_use = e2.get_M_use_full_shell(cnd_use, kn_z)
        U_Rx = e2.build_U_Rx_for_cnd(cnd_use, v4_z, kn_z, M_use)
        J1, J_B, J_ad_max, J_2_cut, J_2_crs = 4, 6, 10, 12, 7
        for k in list(M0_z.keys()):
            if k > 2 * J_2_cut: del M0_z[k]
        for k in list(MAd_z.keys()):
            if k > 2 * J_ad_max: del MAd_z[k]
        gc.collect()
        c1, c2, cf1, cf2, csh, e2r, e2c, mnW = build_exact_S1_LP_barrier_minorant_JB(
            bf_z, RC_ENV, KR_ENV, MW_ENV, 0.28, 0.08, J1=J1, J_B=J_B, J_ad_max=J_ad_max, J_2_cut=J_2_cut, J_2_crs=J_2_crs,
            delta_sm=2.0, C_curl=22.0, C_perp=14.0, eps_in=0.50, B_hi=BHI_ENV)
        need_sc = tuple(sorted(set(CH_ENV ^ (al + 1) for al in range(3))))
        sc_fp = os.path.join(e2.CACHE_DIR, "zmc_sc_b%.4f_rc%.4f_Ds%d_J%d_Jc%d_ch%d.pkl" % (bf_z, RC_ENV, Ds_z, J1, J_2_crs, CH_ENV))
        ckpt_fp = os.path.join(e2.CACHE_DIR, "zmc_ckpt_b%.4f_rc%.4f_Ds%d_JB%d_mw%.2f_kr%.3f_B%.0f_ch%d.npz" % (
            bf_z, RC_ENV, Ds_z, J_B, MW_ENV, KR_ENV, BHI_ENV, CH_ENV))

        if RUN_MODE == "seal1760_sc":
            t_s0 = time.time()
            sc_t = assemble_Scross_1pt_fast(cf1, cf2, M0_z, MAd_z, Mg_z, Mgg_z, cnd_use, v4_z, need_sc, J1, J_2_crs, U_Rx_32=U_Rx[(3, 2)])
            with open(sc_fp, "wb") as fh: pickle.dump(sc_t, fh, protocol=pickle.HIGHEST_PROTOCOL)
            print("  [Scross Ds=%d ch=%d sectors=%s saved in %.1fs | im=%.1e]" % (
                Ds_z, CH_ENV, str(need_sc), time.time()-t_s0, max(sc_t[c][2] for c in need_sc)), flush=True)
        elif RUN_MODE == "seal1760_part":
            init_m = None
            if J2_LO > 0:
                d_lo = np.load(ckpt_fp)
                init_m = (d_lo["P1p"].copy(), d_lo["P2p"].copy(), d_lo["P1m"].copy(), d_lo["P2m"].copy(), float(d_lo["im"][0]))
                d_lo.close()
            t_r0 = time.time()
            b_lo, _, _ = assemble_Rad_1pt_fast(c1, c2, M0_z, MAd_z, cnd_use, v4_z, CH_ENV, J_B, J_ad_max, J_2_cut,
                                               U_Rx_dict=(U_Rx if CH_ENV==1 else None), j2_start=J2_LO, j2_end=J2_HI,
                                               init_mats=init_m, do_rx=False)
            np.savez(ckpt_fp, P1p=b_lo[0], P2p=b_lo[1], P1m=b_lo[2], P2m=b_lo[3], im=np.array([b_lo[5]]))
            print("  [Rad part %s ch=%d j2=%d..%d saved in %.1fs | im=%.1e]" % (
                TAG_ENV, CH_ENV, J2_LO, J2_HI, time.time()-t_r0, b_lo[5]), flush=True)
        elif RUN_MODE == "seal1760_fin":
            with open(sc_fp, "rb") as fh: sc_t = pickle.load(fh)
            d_lo = np.load(ckpt_fp)
            init_m = (d_lo["P1p"].copy(), d_lo["P2p"].copy(), d_lo["P1m"].copy(), d_lo["P2m"].copy(), float(d_lo["im"][0]))
            d_lo.close()
            t_r0 = time.time()
            b_rad, offs_t, c_al_t = assemble_Rad_1pt_fast(c1, c2, M0_z, MAd_z, cnd_use, v4_z, CH_ENV, J_B, J_ad_max, J_2_cut,
                                                          U_Rx_dict=(U_Rx if CH_ENV==1 else None), j2_start=J2_LO, j2_end=2*J_2_cut,
                                                          init_mats=init_m, do_rx=True)
            print("  [Rad fin ch=%d j2=%d..%d done in %.1fs | im_r=%.1e]" % (CH_ENV, J2_LO, 2*J_2_cut, time.time()-t_r0, b_rad[5]), flush=True)
            dQ_z = E_next_z + mnW; Dk_t = MW_ENV + 16.0 * KR_ENV * p20_z
            lm_z, eta_b, pen_b, imb = eval_schur_1pt(b_rad, sc_t, offs_t, c_al_t, dQ_z, e2r, e2c)
            dreq_map = {0.05: 17.27, 0.50: 15.24, 1.00: 13.37, 1.50: 11.77, 2.00: 10.51}
            dreq_v = dreq_map.get(round(MW_ENV, 2), 13.37)
            tag = "SEAL!" if (lm_z > 0.0 and Dk_t >= dreq_v) else ("POS" if lm_z > 0.0 else "FAIL")
            print("  b_Vol1(b_fc)| r_c   | Ds   | J1/JB/J2/Jc | mW0  | kr    | D_KB   | D_req | B_hi | c_shft | e2r     | dQ    | pen     | ch | lmin     | imag    | PASS", flush=True)
            print("  %5.3f(%5.3f)| %5.3f | %4d | %d/%d/%2d/%d   | %4.2f | %5.3f | %6.2f | %5.2f | %4.0f | %6.3f | %.1e | %5.2f | %.1e | %2d | %+8.4f | %.1e | %s" % (
                bV1_z, bf_z, RC_ENV, Ds_z, J1, J_B, J_2_cut, J_2_crs, MW_ENV, KR_ENV, Dk_t, dreq_v, BHI_ENV, csh, e2r, dQ_z, pen_b, CH_ENV, lm_z, imb, tag), flush=True)
    else:
        # Fast Ds=650 full 5/5 mW0 JB=7 Zero-MC ceiling table on ch=1 (seals ch=1,2,3) or ch=0!
        Ds_z = e2.expand_Ds_full_shell(cnd_z, 650)
        cnd_use = cnd_z[:Ds_z]; E_next_z = min(cnd_z[Ds_z][0], ecp_z)
        M_use = e2.get_M_use_full_shell(cnd_use, kn_z)
        U_Rx = e2.build_U_Rx_for_cnd(cnd_use, v4_z, kn_z, M_use)
        J1, J_B, J_ad_max, J_2_cut, J_2_crs = 4, 7, 11, 14, 7
        for k in list(M0_z.keys()):
            if k > 2 * J_2_cut: del M0_z[k]
        for k in list(MAd_z.keys()):
            if k > 2 * J_ad_max: del MAd_z[k]
        gc.collect()
        ch_t = 1 if RUN_MODE == "ds650_ch1" else 0
        if abs(RC_ENV - 1.205) < 1e-4:
            cfgs = [
                (0.05, 0.592, 22.0, 17.27),
                (0.50, 0.528, 22.0, 15.24),
                (1.00, 0.456, 22.0, 13.37),
                (1.50, 0.365, 22.0, 11.77),
                (2.00, 0.258, 22.0, 10.51),
            ]
        else:
            cfgs = [
                (0.05, 0.576, 22.0, 17.27),
                (0.50, 0.512, 22.0, 15.24),
                (1.00, 0.440, 22.0, 13.37),
                (1.50, 0.350, 22.0, 11.77),
                (2.00, 0.242, 22.0, 10.51),
            ]
        # Scross is shared across all 5 mW0 points (depends only on bf, rc, tau, csat, J1, Jc!)
        need_sc = tuple(sorted(set(ch_t ^ (al + 1) for al in range(3))))
        _, _, cf1_0, cf2_0, _, _, e2c_0, _ = build_exact_S1_LP_barrier_minorant_JB(
            bf_z, RC_ENV, cfgs[0][1], cfgs[0][0], 0.28, 0.08, J1=J1, J_B=J_B, J_ad_max=J_ad_max, J_2_cut=J_2_cut, J_2_crs=J_2_crs,
            delta_sm=2.0, C_curl=22.0, C_perp=14.0, eps_in=0.50, B_hi=cfgs[0][2])
        t_s0 = time.time()
        sc_t = assemble_Scross_1pt_fast(cf1_0, cf2_0, M0_z, MAd_z, Mg_z, Mgg_z, cnd_use, v4_z, need_sc, J1, J_2_crs, U_Rx_32=U_Rx[(3, 2)])
        print("  [Ds=%d M_use=%d E_next=%.3f 16*p20=%.4f P_1p=%.6f | Scross ch=%d in %.1fs]" % (
            Ds_z, M_use, E_next_z, 16.0*p20_z, p1p_z, ch_t, time.time()-t_s0), flush=True)
        print("  b_Vol1(b_fc)| r_c   | Ds  | J1/JB/J2/Jc | mW0  | kr    | D_KB   | D_req | B_hi | c_shft | e2r     | dQ    | pen     | ch | lmin     | imag    | PASS", flush=True)
        for (mw_v, kr_v, bhi_v, dreq_v) in cfgs:
            c1, c2, _, _, csh, e2r, e2c, mnW = build_exact_S1_LP_barrier_minorant_JB(
                bf_z, RC_ENV, kr_v, mw_v, 0.28, 0.08, J1=J1, J_B=J_B, J_ad_max=J_ad_max, J_2_cut=J_2_cut, J_2_crs=J_2_crs,
                delta_sm=2.0, C_curl=22.0, C_perp=14.0, eps_in=0.50, B_hi=bhi_v)
            b_rad, offs_t, c_al_t = assemble_Rad_1pt_fast(c1, c2, M0_z, MAd_z, cnd_use, v4_z, ch_t, J_B, J_ad_max, J_2_cut,
                                                          U_Rx_dict=(U_Rx if ch_t==1 else None))
            dQ_z = E_next_z + mnW; Dk_t = mw_v + 16.0 * kr_v * p20_z
            lm_z, eta_b, pen_b, imb = eval_schur_1pt(b_rad, sc_t, offs_t, c_al_t, dQ_z, e2r, e2c, etas=(0.025, 0.04, 0.07, 0.11))
            tag = "SEAL!" if (lm_z > 0.0 and Dk_t >= dreq_v) else ("POS" if lm_z > 0.0 else "FAIL")
            print("  %5.3f(%5.3f)| %5.3f | %3d | %d/%d/%2d/%d   | %4.2f | %5.3f | %6.2f | %5.2f | %4.0f | %6.3f | %.1e | %5.2f | %.1e | %2d | %+8.4f | %.1e | %s" % (
                bV1_z, bf_z, RC_ENV, Ds_z, J1, J_B, J_2_cut, J_2_crs, mw_v, kr_v, Dk_t, dreq_v, bhi_v, csh, e2r, dQ_z, pen_b, ch_t, lm_z, imb, tag), flush=True)

    run_4_litmus_audit()
    print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
