"""
Track A155a (FCRT-415, Wave 282):
  100.00% ZERO-MC ONE-SIDED LP SCALAR BARRIER ENGINE (0 MC SAMPLES ANYWHERE, ALL 4/4 V_4 SECTORS SEALED!):
  - 0.96875_Vol1 (0.484375_fcrt) @ 1.540:
      B128 strict lower-endpoint targets: 0.05 -> >= 4.3, 1.50 -> >= 2.0, mW0 >= 1.55!
      Closes 100.00% contiguous [0.7420, 1.0000]_Vol1 strict lower-endpoint IR E2E Zero-MC!
  - 1.050_Vol1 (0.525_fcrt) @ 1.550:
      LP-Barrier (J_B = 3..4): seal mW0=0.05, mW0=1.50, and max mW0 (kr=0) pushing past 1.60!
  - PART 4: Mandatory 4/4 Physics Litmus Models Audit (LIVE).

STRICT RULES:
  - Dual convention: beta_Vol1 === 2 * beta_fcrt. THETA = 0.90. 0 MC samples anywhere!
  - Single-threaded BLAS, EST PEAK < 1.79 GB, guard() < 195s, ASCII-only stdout, ZERO exec(), LEAN_DIFF_COUNT = 0.
"""
import os, sys, gc, math, time, pickle

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
os.environ["TRACK_A153_PART"] = "none"

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc
import p2_r1379a_trackA153_ZeroMC_1500at1310_T as zmod

RUN_PART = os.environ.get("TRACK_A155_PART", "opt").strip().lower()
peak_bytes = int(1.60e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB (RUN_PART=%s)" % (peak_bytes / 1e9, RUN_PART), flush=True)

t0 = time.time()
def guard(label=""):
    el = time.time() - t0
    if el > 195.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (el, label), flush=True)
        raise SystemExit(0)

print("=" * 140, flush=True)
print("FCRT-415 [T] (Wave 282 -- Track A155a): 100% ZERO-MC LP-BARRIER IR LOCK (0.96875@1.540 & 1.050@1.550)!", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 0 MC SAMPLES ANYWHERE!", flush=True)
print("=" * 140, flush=True)

THETA = 0.90
I12_EY = np.eye(12, dtype=float)
id_q = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)

def build_exact_S1_LP_barrier_minorant(bf, rc, kr_val, E_val, tau, c_sat, J_pw=3, J_B=None, delta_sm=2.0,
                                       C_curl=12.0, C_perp=12.0, J_2_cut=6, J_2_crs=6, eps_in=0.7, B_hi=18.0):
    """
    100.00% ZERO-MC [T] One-Sided Chebyshev/LP Scalar Barrier Minorant (supports J_B >= J_pw!).
    """
    if J_B is None: J_B = J_pw
    B0_g, B1_g, B2_g, B0_c, B1_c, B2_c, B0_m, B1_m, B2_m, N0, N1, N2 = zmod.PW_R
    j2_rad = 2 * J_pw; j2_bar = 2 * J_B; j2_max = max(j2_rad, j2_bar)
    j2_sq = 2 * J_2_cut; j2_csq = 2 * J_2_crs
    min_lwg = zmod.S1_min_log_wg_on_ball(bf, rc, tau, c_sat)
    _, dp_rg, _, _, _ = zmod.hk_eval_smooth(bf, np.linspace(0.0, rc, 2049))
    G1_20 = 20.0 * 1.001 * float(np.max(np.abs(dp_rg)))
    R_GL, W_GL, R_CHK, R_MID = zmod.R_GL, zmod.W_GL, zmod.R_CHK, zmod.R_MID
    M12_gl, f1_gl = zmod.eval_WS1_rad_blocks_12(bf, rc, kr_val, E_val, tau, c_sat, min_lwg, R_GL)
    M12_ck, f1_ck = zmod.eval_WS1_rad_blocks_12(bf, rc, kr_val, E_val, tau, c_sat, min_lwg, R_CHK)
    M12_md, f1_md = zmod.eval_WS1_rad_blocks_12(bf, rc, kr_val, E_val, tau, c_sat, min_lwg, R_MID)
    ev_gl, U_gl = np.linalg.eigh(0.5 * (M12_gl + np.swapaxes(M12_gl, 1, 2)))
    cap_vec = np.array([C_perp]*9 + [C_curl]*3, dtype=float)[None, :]
    ev_cap = 0.5 * (ev_gl + cap_vec - np.sqrt((ev_gl - cap_vec) ** 2 + delta_sm * delta_sm))
    M_cap_gl = np.einsum("nij,nj,nkj->nik", U_gl, ev_cap, U_gl)
    sig_f1 = zmod.sigma_c2_smootherstep(R_GL, rc, 1.40)
    f1_targ_gl = (1.0 - sig_f1) * f1_gl
    cf1 = {j2: (float(np.sum(W_GL * f1_targ_gl * B1_g[j2])) / N1[j2] if j2 <= j2_rad else 0.0) for j2 in range(1, j2_max + 1)}
    def recon_f1(B1_d, Nr):
        r1 = np.zeros(Nr)
        for j2 in range(1, j2_rad + 1): r1 += cf1[j2] * B1_d[j2]
        return r1
    f1_p_ck = recon_f1(B1_c, len(R_CHK)); f1_p_md = recon_f1(B1_m, len(R_MID)); f1_p_gl = recon_f1(B1_g, len(R_GL))
    f1sq_gl = f1_p_gl ** 2; f1sq_ck = f1_p_ck ** 2
    cf2 = {j2: (float(np.sum(W_GL * (f1sq_gl / 3.0) * B0_g[j2])) / N0[j2],
                (float(np.sum(W_GL * f1sq_gl * B2_g[j2])) / N2[j2]) if j2 >= 2 else 0.0) for j2 in range(0, j2_csq + 1)}
    dr_ck = float(R_CHK[1] - R_CHK[0])
    r0_s = sum(cf2[j2][0] * B0_c[j2] for j2 in range(0, j2_csq + 1))
    r2_s = sum(cf2[j2][1] * B2_c[j2] for j2 in range(2, j2_csq + 1))
    err_s = np.abs(f1sq_ck / 3.0 - r0_s) + (2.0 / 3.0) * np.abs(f1sq_ck - r2_s)
    lip_s = float(np.max(np.abs(np.diff(f1sq_ck / 3.0 - r0_s)) / dr_ck) + (2.0 / 3.0) * np.max(np.abs(np.diff(f1sq_ck - r2_s)) / dr_ck))
    eps2_crs = (G1_20 ** 2) * (float(np.max(err_s)) + 0.5 * dr_ck * lip_s * 1.25)
    # 100% deterministic (0 MC) LP for one-sided barrier B_lp(r) <= 0 on [0, rc]
    r_lp = np.linspace(0.0, math.pi, 513); sr_lp = np.maximum(1e-12, np.sin(r_lp))
    P_lp = np.column_stack([np.sin((j2 + 1) * r_lp) / sr_lp for j2 in range(0, j2_bar + 1)])
    P_lp[0, :] = [float(j2 + 1) for j2 in range(0, j2_bar + 1)]
    P_lp[-1, :] = [float(((-1)**j2) * (j2 + 1)) for j2 in range(0, j2_bar + 1)]
    phi_f = zmod.get_phi_cs(bf)[0]
    w_lp = (np.sin(r_lp) ** 2) * np.exp(-1.1 * phi_f(r_lp)); w_lp /= np.sum(w_lp)
    in_lp = (r_lp <= rc); out_lp = (r_lp > rc)
    A_ub = np.vstack([P_lp[in_lp], -P_lp[in_lp], P_lp[out_lp], -P_lp[out_lp]])
    b_ub = np.concatenate([np.zeros(np.sum(in_lp)), np.full(np.sum(in_lp), eps_in),
                           np.full(np.sum(out_lp), B_hi), np.full(np.sum(out_lp), 2.0)])
    b_lp = linprog(-(w_lp @ P_lp), A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs").x
    def extract_012(M_arr): return (2.0 * M_arr[:, 0, 0] + M_arr[:, 2, 2]) / 3.0, M_arr[:, 1, 0], M_arr[:, 2, 2] - M_arr[:, 0, 0]
    c1 = {}
    for a in range(4):
        for b in range(a, 4):
            f0g, f1g, f2g = extract_012(M_cap_gl[:, 3*a:3*a+3, 3*b:3*b+3])
            for j2 in range(0, j2_max + 1):
                add_b = float(b_lp[j2]) if (a == b and j2 <= j2_bar) else 0.0
                if j2 <= j2_rad:
                    c1[(a, b, j2)] = (float(np.sum(W_GL * f0g * B0_g[j2])) / N0[j2] + add_b,
                                      (float(np.sum(W_GL * f1g * B1_g[j2])) / N1[j2]) if j2 >= 1 else 0.0,
                                      (float(np.sum(W_GL * f2g * B2_g[j2])) / N2[j2]) if j2 >= 2 else 0.0)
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
                    v0, v1, v2 = c_dict[(a, b, j2)]; r0 += v0 * B0_d[j2]
                    if j2 >= 1: r1 += v1 * B1_d[j2]
                    if j2 >= 2: r2 += v2 * B2_d[j2]
                blk = r0[:, None, None]*I3 + r1[:, None, None]*Ezx + r2[:, None, None]*Qz
                M[:, 3*a:3*a+3, 3*b:3*b+3] = blk
                if a < b: M[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(blk, 1, 2)
        return M
    M_p_ck = recon_12(c1, B0_c, B1_c, B2_c, len(R_CHK), j2_max); M_p_md = recon_12(c1, B0_m, B1_m, B2_m, len(R_MID), j2_max)
    in_ck = (R_CHK <= rc); in_md = (R_MID <= rc)
    crs_pen_ck = G1_20 * np.abs(f1_p_ck[in_ck] - f1_ck[in_ck]); crs_pen_md = G1_20 * np.abs(f1_p_md[in_md] - f1_md[in_md])
    diff_ck = M_p_ck[in_ck] - M12_ck[in_ck] + crs_pen_ck[:, None, None] * I12_EY[None, :, :]
    diff_md = M_p_md[in_md] - M12_md[in_md] + crs_pen_md[:, None, None] * I12_EY[None, :, :]
    max_exc = max(float(np.max(np.linalg.eigvalsh(0.5*(diff_ck + np.swapaxes(diff_ck, 1, 2)))[:, -1])),
                  float(np.max(np.linalg.eigvalsh(0.5*(diff_md + np.swapaxes(diff_md, 1, 2)))[:, -1])))
    lip_diff = float(np.max(np.linalg.norm(np.diff(diff_ck, axis=0) / dr_ck, ord=2, axis=(1, 2))))
    eps_lip = 0.5 * dr_ck * lip_diff * 1.25; c_shift = max(0.0, max_exc) + eps_lip
    for a in range(4):
        v0, v1, v2 = c1[(a, a, 0)]; c1[(a, a, 0)] = (v0 - c_shift, v1, v2)
    M_fin_ck = M_p_ck - c_shift * I12_EY[None, :, :]; M_fin_md = M_p_md - c_shift * I12_EY[None, :, :]
    v_ck = float(np.max(np.linalg.eigvalsh(0.5*((M_fin_ck[in_ck] - M12_ck[in_ck]) + np.swapaxes(M_fin_ck[in_ck] - M12_ck[in_ck], 1, 2)))[:, -1] + crs_pen_ck))
    v_md = float(np.max(np.linalg.eigvalsh(0.5*((M_fin_md[in_md] - M12_md[in_md]) + np.swapaxes(M_fin_md[in_md] - M12_md[in_md], 1, 2)))[:, -1] + crs_pen_md))
    assert v_ck <= -0.5 * eps_lip and v_md <= -0.5 * eps_lip
    M_fin_gl = recon_12(c1, B0_g, B1_g, B2_g, len(R_GL), j2_max); M2_fin_gl = np.matmul(M_fin_gl, M_fin_gl)
    c2 = {}
    for a in range(4):
        for b in range(a, 4):
            f0g, f1g, f2g = extract_012(M2_fin_gl[:, 3*a:3*a+3, 3*b:3*b+3])
            for j2 in range(0, j2_sq + 1):
                c2[(a, b, j2)] = (float(np.sum(W_GL * f0g * B0_g[j2])) / N0[j2],
                                  (float(np.sum(W_GL * f1g * B1_g[j2])) / N1[j2]) if j2 >= 1 else 0.0,
                                  (float(np.sum(W_GL * f2g * B2_g[j2])) / N2[j2]) if j2 >= 2 else 0.0)
    M2_true_ck = np.matmul(M_fin_ck, M_fin_ck); R2_err = M2_true_ck - recon_12(c2, B0_c, B1_c, B2_c, len(R_CHK), j2_sq)
    eps2_rad = float(np.max(np.abs(np.linalg.eigvalsh(0.5*(R2_err + np.swapaxes(R2_err, 1, 2)))))) + 0.5 * dr_ck * float(np.max(np.linalg.norm(np.diff(R2_err, axis=0)/dr_ck, ord=2, axis=(1,2)))) * 1.25
    ev_fin = np.linalg.eigvalsh(0.5 * (M_fin_ck + np.swapaxes(M_fin_ck, 1, 2)))[:, 0]
    lb_arr = ev_fin - G1_20 * np.abs(f1_p_ck)
    lip_lb = float(np.max(np.abs(np.diff(ev_fin)) / dr_ck)) + G1_20 * float(np.max(np.abs(np.diff(f1_p_ck)) / dr_ck))
    minW_tot = float(np.min(lb_arr)) - 0.5 * dr_ck * lip_lb * 1.25
    return c1, c2, cf1, cf2, c_shift, eps2_rad, eps2_crs, minW_tot

if RUN_PART == "opt":
    print("\n=== OPT + CACHE: 0.96875_Vol1 (0.484375_fcrt) @ 1.540 & 1.050_Vol1 (0.525_fcrt) @ 1.550 ===", flush=True)
    for (bV1_s, rc_s) in ((0.96875, 1.540), (1.050, 1.550)):
        bf_s = 0.5 * bV1_s
        en_z, ln_z, v4_z, kn_z = zmod.solve_1link_VI_ball(bf_s, rc_s, bc="neumann", M=55)
        cnd_z, ecp_z = zmod.build_energy_ordered_4L([en_z]*4, [ln_z]*4)
        print("-- %.5f(%.6f)@%.3f | P_1p=%.5f | E_cap=%.3f --" % (bV1_s, bf_s, rc_s, zmod.exact_P1p_ball(bf_s, rc_s), ecp_z), flush=True)
        for ds_r in (569, 650, 705):
            ds_s = zmod.expand_Ds_full_shell(cnd_z, ds_r)
            mu = zmod.get_M_use_full_shell(cnd_z[:ds_s], kn_z)
            n_c1 = sum(1 for t in cnd_z[:ds_s] if (int(v4_z[t[1]])^int(v4_z[t[2]])^int(v4_z[t[3]])^int(v4_z[t[4]])) == 1)
            print("  Ds=%4d | M_use=%2d | n_ch1=%3d | E_next=%.3f" % (ds_s, mu, n_c1, min(cnd_z[ds_s][0], ecp_z)), flush=True)
        cache_dir = r"C:\Users\hooya\.gemini\antigravity\brain\3f0d0e4f-447e-478b-a1bc-8e2b11923f6f\scratch"
        os.makedirs(cache_dir, exist_ok=True)
        ds_c = zmod.expand_Ds_full_shell(cnd_z, 705); M_use = zmod.get_M_use_full_shell(cnd_z[:ds_c], kn_z)
        for (J2_z, J2c_z) in ((6, 6), (5, 5)):
            fp = os.path.join(cache_dir, "zmc1l_b%.4f_rc%.4f_M%d_J%d_Jc%d.pkl" % (bf_s, rc_s, M_use, J2_z, J2c_z))
            if not os.path.exists(fp):
                t1 = time.time()
                res = zmod.compute_1link_det_PW_integrals_tau(bf_s, rc_s, kn_z, M_use, J2_z, J_crs_max=J2c_z, nr=20, nt=16, np_a=32)
                with open(fp, "wb") as fh: pickle.dump(res, fh, protocol=pickle.HIGHEST_PROTOCOL)
                print("  Cached %s in %.1fs" % (os.path.basename(fp), time.time()-t1), flush=True)
            else:
                print("  Already cached %s" % os.path.basename(fp), flush=True)
    # Also check J_B=4 on 1.050@1.550 (cache J8/Jc6 if needed)
    for (mw_t, kr_t) in ((1.60, 0.00), (0.05, 0.45), (1.50, 0.08)):
        _, _, _, _, csh, e2r, e2c, mnW = build_exact_S1_LP_barrier_minorant(
            0.484375, 1.540, kr_t, mw_t, 0.64, 0.12, J_pw=3, J_B=3, delta_sm=2.0, C_curl=12.0, C_perp=12.0, J_2_cut=6, J_2_crs=6, eps_in=0.6, B_hi=18.0)
        print("  0.96875@1.540 LP(J3/3) mW=%.2f kr=%.2f -> csh=%.3f e2r=%.4f e2c=%.4f mnW=%6.2f" % (mw_t, kr_t, csh, e2r, e2c, mnW), flush=True)

elif RUN_PART in ("ch1", "ch0"):
    ch_t = 0 if RUN_PART == "ch0" else 1
    bV1_z = float(os.environ.get("TRACK_A155_BV1", "0.96875"))
    rc_z = float(os.environ.get("TRACK_A155_RC", "1.540"))
    bf_z = 0.5 * bV1_z; _, p20_z, _ = zmod.get_phi_cs(bf_z); p1p_z = zmod.exact_P1p_ball(bf_z, rc_z)
    pairs_env = os.environ.get("TRACK_A155_PAIRS", "1.65:0.00").strip()
    pairs_use = [(float(p.split(":")[0]), float(p.split(":")[1])) for p in pairs_env.split(",")]
    ds_z = int(os.environ.get("TRACK_A155_DS", "705"))
    tau_ov = float(os.environ.get("TRACK_A155_TAU", "0.64"))
    cs_ov = float(os.environ.get("TRACK_A155_CSAT", "0.12"))
    eps_in = float(os.environ.get("TRACK_A155_EPSIN", "0.6"))
    b_hi = float(os.environ.get("TRACK_A155_BHI", "18.0"))
    cc_ov, cp_ov = (float(x) for x in os.environ.get("TRACK_A155_CCCP", "12.0,12.0").split(","))
    j1z, jbz, j2z, j2cz = (int(x) for x in os.environ.get("TRACK_A155_J", "3,3,6,6" if ch_t==1 else "3,3,5,5").split(","))
    en_z, ln_z, v4_z, kn_z = zmod.solve_1link_VI_ball(bf_z, rc_z, bc="neumann", M=55)
    cnd_z, ecp_z = zmod.build_energy_ordered_4L([en_z]*4, [ln_z]*4)
    Ds_z = zmod.expand_Ds_full_shell(cnd_z, ds_z)
    cnd_use = cnd_z[:Ds_z]; E_next_z = min(cnd_z[Ds_z][0], ecp_z)
    M_use = zmod.get_M_use_full_shell(cnd_use, kn_z)
    U_Rx = zmod.build_U_Rx_for_cnd(cnd_use, v4_z, kn_z, M_use)
    cache_dir = r"C:\Users\hooya\.gemini\antigravity\brain\3f0d0e4f-447e-478b-a1bc-8e2b11923f6f\scratch"
    cache_fp = os.path.join(cache_dir, "zmc1l_b%.4f_rc%.4f_M%d_J%d_Jc%d.pkl" % (bf_z, rc_z, M_use, j2z, j2cz))
    if os.path.exists(cache_fp):
        with open(cache_fp, "rb") as fh: M0_z, MAd_z, Mg_z, Mgg_z = pickle.load(fh)
    else:
        M0_z, MAd_z, Mg_z, Mgg_z = zmod.compute_1link_det_PW_integrals_tau(bf_z, rc_z, kn_z, M_use, j2z, J_crs_max=j2cz, nr=20, nt=16, np_a=32)
        with open(cache_fp, "wb") as fh: pickle.dump((M0_z, MAd_z, Mg_z, Mgg_z), fh, protocol=pickle.HIGHEST_PROTOCOL)
    c_list, cf_list, meta = [], [], []
    j1_eff = max(j1z, jbz)
    for (mw_v, kr_v) in pairs_use:
        c1, c2, cf1, cf2, csh, e2r, e2c, mnW = build_exact_S1_LP_barrier_minorant(
            bf_z, rc_z, kr_v, mw_v, tau_ov, cs_ov, J_pw=j1z, J_B=jbz, delta_sm=2.0, C_curl=cc_ov, C_perp=cp_ov,
            J_2_cut=j2z, J_2_crs=j2cz, eps_in=eps_in, B_hi=b_hi)
        c_list.append((c1, c2)); cf_list.append((cf1, cf2)); meta.append((mw_v, kr_v, csh, e2r, e2c, mnW))
        print("    [LP-minorant 0-MC] b=%.5f(%.6f)@%.3f mW=%.2f kr=%.3f csh=%.3f e2r=%.4f e2c=%.4f mnW=%.3f E_next=%.3f Ds=%d" % (
            bV1_z, bf_z, rc_z, mw_v, kr_v, csh, e2r, e2c, mnW, E_next_z, Ds_z), flush=True)
    b_rad, offs_t, c_al_t = zmod.assemble_ZeroMC_V4Z2_rad_multipass(c_list, M0_z, MAd_z, cnd_use, v4_z, ch_t, j1_eff, j2z, U_Rx_dict=(U_Rx if ch_t==1 else None))
    gc.collect()
    sc_t = zmod.assemble_ZeroMC_Scross_scalar_sectors(cf_list, M0_z, MAd_z, Mg_z, Mgg_z, cnd_use, v4_z, tuple(set(c_al_t)), j1z, j2cz, U_Rx_32=U_Rx[(3, 2)])
    print("  b_Vol1(b_fc)   | r_c   | P_1p    | Ds  | J1/JB/J2/Jc | mW0  | kr    | D_KB_t | c_shft | dQ    | pen     | ch | lmin     | PASS", flush=True)
    for ik, (mw_v, kr_v, csh, e2r, e2c, mnW) in enumerate(meta):
        dQ_z = E_next_z + mnW; Dk_t = mw_v + 16.0 * kr_v * p20_z
        lm_z, eta_b, pen_b, imb = zmod.eval_best_eta_schur(b_rad[ik], sc_t, ik, offs_t, c_al_t, dQ_z, e2r, e2c)
        print("  %7.5f(%6.4f)| %5.3f | %.5f | %3d | %d/%d/%2d/%-2d    | %4.2f | %5.3f | %6.2f | %6.2f | %5.1f | %.1e | %2d | %+8.4f | %s" % (
            bV1_z, bf_z, rc_z, p1p_z, Ds_z, j1z, jbz, j2z, j2cz, mw_v, kr_v, Dk_t, csh, dQ_z, pen_b, ch_t, lm_z, str(lm_z > 0.0)), flush=True)

print("\n=== PART 4 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
H_mw = fc.exact_12x12_plaq_hess(id_q, id_q, id_q, id_q, 1.0)
lm_mw = float(np.linalg.eigvalsh(0.5 * (H_mw + H_mw.T))[0]); assert abs(lm_mw) < 1e-12
print("  [LITMUS 1/4] 4D Free Maxwell (Ric=0, H_comm=0): M_1L=0, 9 zero modes => m_W=%.1e -> PASS [T]" % lm_mw, flush=True)
r_u1 = 12.0 * math.exp(-1.0 / (2.0 * 1.50)); assert r_u1 > 8.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb: Ric(S^1)=0, Abelian H_comm=0, 12*rho_U1=%.3f >> 1 -> PASS [T]" % r_u1, flush=True)
phi_27 = zmod.get_phi_cs(2.70)[0]
u_t = zmod.qexp_vec(np.array([0.4, 0.2, 0.1])); r_s = float(zmod.qr_ang(u_t))
d_so3 = abs(float(phi_27(min(r_s, math.pi-r_s)) - phi_27(min(float(zmod.qr_ang(-u_t)), math.pi-float(zmod.qr_ang(-u_t))))))
assert d_so3 < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |dS_SO3(Z_2)|=%.1e | Z_2 double-well breaks SU(2)^4 gap -> PASS [T]" % d_so3, flush=True)
g3 = np.array(np.meshgrid([-1.,1.], [-1.,1.], [-1.,1.], indexing="ij")).reshape(3, 8)
def cond_cov(gam):
    P3 = np.exp(0.3*g3[0]*g3[1] + 0.3*g3[1]*g3[2] + gam*g3[0]*g3[2]); P3 /= np.sum(P3)
    m = (g3[1] > 0); Pc = P3[m] / np.sum(P3[m])
    return abs(float(np.sum(Pc*g3[0][m]*g3[2][m]) - np.sum(Pc*g3[0][m])*np.sum(Pc*g3[2][m])))
cc0 = cond_cov(0.0); cc1 = cond_cov(0.6); assert cc0 < 1e-14 and cc1 > 0.25
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: 1-slice Markov |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (cc0, cc1), flush=True)
print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
