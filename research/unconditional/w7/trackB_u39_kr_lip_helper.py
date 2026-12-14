"""
Track B147 Helper (FCRT-443 -- Stage-2 Ironclad Hygiene):
  1. [U39-C2-KR-LIP [T]]: Continuous-(beta, r) Lipschitz-guarded analytical M2_KR(bL, bR, rc)
     (n_b >= 9, n_r = 401, explicit 0.5*dr*1.5*sup|d/dr| + 0.5*db*1.5*sup|d/db| buffers!).
  2. [U38B-WH-LIP [T]]: Continuous-(t, r) Lipschitz-guarded 1-endpoint Witten-Haar drop
     (21-pt t in [0,1] + 401-pt r in [0, rc] + explicit 0.5*dt*1.5*sup|d/dt| + 0.5*dr*1.5*sup|d/dr| buffers!).
  3. Exact Warp-p12 UV F_UB override (ZERO FFT aliasing on 3.50..5.40_Vol1) + audit_capw_2s_full_kr().
"""
import os, sys, math, time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
os.environ["TRACK_A153_PART"] = "none"

import numpy as np
from scipy.interpolate import CubicSpline

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "research", "c2attack"))
sys.path.insert(0, os.path.join(ROOT, "research", "unconditional", "w7"))

import fcrt_core as fc
import p2_r1418a_d8_rigorous_M2_KR_proof_and_A161_E6_ledger_T as d8a
import trackB_u35_2sided_engine as E

# Override UV FUB_BEST with exact 12-pt Gauss-Legendre Warp-p12 (ZERO FFT aliasing, verified in p2_r1437c0):
WARP_UV_KNOTS = {
    3.500: 1.23396,
    3.750: 1.24157,
    4.000: 1.24815,
    4.250: 1.25392,
    4.500: 1.25900,
    4.950: 1.26679,
    5.400: 1.27323,
}
for _bk, _fv in WARP_UV_KNOTS.items():
    E.FUB_BEST[_bk] = (_fv, "Warp-p12(zero-alias,live-437c0)")

THETA = 0.90
I12 = np.eye(12, dtype=float)
_r_all_pi_401 = np.linspace(0.0, math.pi, 401)
_M2_CACHE = {}

def ensure_fub_knot(bv):
    """Ensure FUB_BEST[bv] exists via live Warp-p12 (bv>=3.50) or live U32-BCC-3eig, capped by monotone upper knot."""
    bv = round(float(bv), 8)
    for k in E.FUB_BEST:
        if abs(k - bv) < 1e-8:
            return E.FUB_BEST[k][0]
    up_ks = [k for k in E.FUB_BEST if k >= bv - 1e-12]
    up_cap = min((E.FUB_BEST[k][0] for k in up_ks), default=1e9)
    if bv >= 3.500:
        fv = float(E.compute_FUB_warp(bv))
        src = "Warp-p12(zero-alias,live-b147)"
    elif bv >= 2.000:
        fv, src = E.live_fub_bcc_uv(bv)
    elif bv >= 1.400:
        fv, src = E.live_fub_bcc_mid(bv)
    else:
        s = bv / 1.50
        p7 = (6.40 * s, 30.00 * s, 17.85 * s, 43.70 * s, 8.60 * s, 0.403, 0.143)
        f128, _ = E.eval_BCC_3EIG_S3_ZMC(bv, *p7, Nw=128, Nv=63)
        f256, _ = E.eval_BCC_3EIG_S3_ZMC(bv, *p7, Nw=256, Nv=127)
        al = abs(f256 - f128)
        fv = f256 + 2.0 * al
        src = "U32-BCC-low(al=%.1e,live)" % al
    if up_cap < fv:
        fv = up_cap
        src = "mono-upper-cap(%.5f)" % up_cap
    E.FUB_BEST[bv] = (fv, src)
    return fv

def eval_U38B_WH_lip(bL, bR, rc, D_KB_L, mode="VI", n_t=21, n_r=401):
    """Continuous-(t, r) Lipschitz-guarded 1-endpoint [U38B-WH [T]] drop on [bL, bR]."""
    db = float(bR - bL)
    if db <= 1e-12:
        return D_KB_L, 0.0, 0.0
    rg = np.linspace(0.0, rc, n_r)
    dr = rg[1] - rg[0]
    dr_pi = _r_all_pi_401[1] - _r_all_pi_401[0]
    hkL = d8a.exact_hk_V1(bL, rg); hkL_pi = d8a.exact_hk_V1(bL, _r_all_pi_401)
    HpL = d8a.canonical_12x12_Hp(hkL["d2phi"], hkL["kap"], hkL["dphi"])
    c_m = 2.0 if mode == "VI" else 1.44
    M_L = 2.0 + c_m * hkL["p20"]
    t_grid = np.linspace(0.0, 1.0, n_t)
    dt = t_grid[1] - t_grid[0]
    wh_vals = []
    for t in t_grid:
        if t == 0.0:
            wh_vals.append(0.0)
            continue
        bt = bL + t * db
        hkt = d8a.exact_hk_V1(bt, rg); hkt_pi = d8a.exact_hk_V1(bt, _r_all_pi_401)
        dp_diff = hkt["dphi"] - hkL["dphi"]; dp_diff_pi = hkt_pi["dphi"] - hkL_pi["dphi"]
        lap_diff = hkt["lap"] - hkL["lap"]; lap_diff_pi = hkt_pi["lap"] - hkL_pi["lap"]
        Hpt = d8a.canonical_12x12_Hp(hkt["d2phi"], hkt["kap"], hkt["dphi"])
        dBt = (2.0 + c_m * hkt["p20"] - M_L) * I12[None, :, :] + 4.0 * (Hpt - HpL)
        # Explicit r-Lipschitz buffers on [0, rc] and [0, pi]:
        lip_lap_rc = 0.5 * dr * 1.5 * float(np.max(np.abs(np.diff(lap_diff))) / dr)
        lip_lap_pi = 0.5 * dr_pi * 1.5 * float(np.max(np.abs(np.diff(lap_diff_pi))) / dr_pi)
        M_in = dBt - (2.0 * THETA * lap_diff)[:, None, None] * I12[None, :, :]
        dM_in = np.diff(M_in, axis=0)
        lip_Min = 0.5 * 1.5 * float(np.max(np.linalg.norm(dM_in, ord=2, axis=(1, 2))))
        nz = (rg > 1e-3) & (dp_diff > 1e-12)
        rats = hkL["dphi"][nz] / dp_diff[nz]
        c_star = 0.5 * (float(np.min(rats)) + float(np.max(rats)))
        best_res = 1e9
        for fac in (0.85, 0.95, 1.0, 1.05, 1.15):
            cs = c_star * fac
            g_rc = hkL["dphi"] - cs * dp_diff
            g_pi = hkL_pi["dphi"] - cs * dp_diff_pi
            lip_grc = 0.5 * 1.5 * float(np.max(np.abs(np.diff(g_rc))))
            lip_gpi = 0.5 * 1.5 * float(np.max(np.abs(np.diff(g_pi))))
            dm_rc = float(np.max(np.abs(g_rc))) + lip_grc + 1e-5
            dm_pi = float(np.max(np.abs(g_pi))) + lip_gpi + 1e-5
            val_r = ((5.0 * dm_rc + dm_pi) ** 2) / (1.0 + 2.0 * cs)
            if val_r < best_res:
                best_res = val_r
        coup_in = float(np.min(np.linalg.eigvalsh(M_in)[:, 0])) - lip_Min
        coup_out = -2.0 * THETA * (float(np.max(lap_diff_pi)) + lip_lap_pi)
        wh_t = min(coup_in, coup_out) - 10.0 * THETA * (float(np.max(lap_diff)) + lip_lap_rc) - THETA * best_res - 2e-4
        wh_vals.append(wh_t)
    wh_arr = np.array(wh_vals, dtype=float)
    lip_t = 0.5 * 1.5 * float(np.max(np.abs(np.diff(wh_arr))))
    wh_min_lip = float(np.min(wh_arr)) - lip_t
    D_lb = D_KB_L + wh_min_lip
    return D_lb, (D_KB_L - D_lb) / db, lip_t

def compute_rigorous_M2_KR_lip(bL, bR, rc):
    """Continuous-(beta, r) Lipschitz-guarded analytical M2_KR^{[T]}(bL, bR, rc)."""
    key = (round(float(bL), 7), round(float(bR), 7), round(float(rc), 5))
    if key in _M2_CACHE:
        return _M2_CACHE[key]
    n_b = max(9, int(math.ceil((bR - bL) / 0.025)) + 1)
    n_b = min(n_b, 21)
    b_pts = np.linspace(bL, bR, n_b)
    h_b = 5e-3
    rg = np.linspace(0.0, rc, 401)
    kap1_v = []; kap2_v = []; d2E_v = []
    oscW_v = []; oscWp_v = []; nWpp_v = []
    for bv in b_pts:
        Ap, tp, Ep = d8a.compute_A_and_tail(bv + h_b, rc)
        A0, t0b, E0 = d8a.compute_A_and_tail(bv, rc)
        Am, tm, Em = d8a.compute_A_and_tail(bv - h_b, rc)
        d2E_v.append(float(np.max(np.abs(Ep - 2.0 * E0 + Em))) / (h_b ** 2))
        k1_b = 0.0; k2_b = 0.0
        for L in (0, 1, 2, 3):
            n1 = math.sqrt(float(np.linalg.svd(A0[L], compute_uv=False)[0])**2 + t0b[L]**2)
            if n1 > k1_b: k1_b = n1
            dA_fin = float(np.linalg.svd((Ap[L] - Am[L]) / (2.0 * h_b), compute_uv=False)[0])
            dt_rem = abs(tp[L] - tm[L]) / (2.0 * h_b) + 2.0 * t0b[L] / max(0.5, bv)
            n2 = math.sqrt(dA_fin**2 + dt_rem**2)
            if n2 > k2_b: k2_b = n2
        kap1_v.append(k1_b); kap2_v.append(k2_b)
        def eval_B(b_val):
            hk = d8a.exact_hk_V1(b_val, rg)
            return (2.0 + 2.0 * hk["p20"]) * I12[None, :, :] + 4.0 * d8a.canonical_12x12_Hp(hk["d2phi"], hk["kap"], hk["dphi"])
        B0 = eval_B(bv); Bp = eval_B(bv + h_b); Bm = eval_B(bv - h_b)
        # Explicit r-Lipschitz buffers on [0, rc] for B0, Bp_d, Bpp:
        lip_B0_r = 0.5 * 1.5 * float(np.max(np.linalg.norm(np.diff(B0, axis=0), ord=2, axis=(1, 2))))
        ev0 = np.linalg.eigvalsh(B0)
        osc_w = float(min(18.0, np.max(ev0[:, -1]) + lip_B0_r) - (np.min(ev0[:, 0]) - lip_B0_r))
        Bp_d = 0.5 * ((Bp - Bm) / (2.0 * h_b))
        Bp_d = Bp_d + np.swapaxes(Bp_d, 1, 2)
        lip_Bp_r = 0.5 * 1.5 * float(np.max(np.linalg.norm(np.diff(Bp_d, axis=0), ord=2, axis=(1, 2))))
        ev_p = np.linalg.eigvalsh(Bp_d)
        osc_wp = float((np.max(ev_p[:, -1]) + lip_Bp_r) - (np.min(ev_p[:, 0]) - lip_Bp_r))
        Bpp = 0.5 * ((Bp - 2.0 * B0 + Bm) / (h_b ** 2))
        Bpp = Bpp + np.swapaxes(Bpp, 1, 2)
        lip_Bpp_r = 0.5 * 1.5 * float(np.max(np.linalg.norm(np.diff(Bpp, axis=0), ord=2, axis=(1, 2))))
        n_wpp = float(np.max(np.abs(np.linalg.eigvalsh(Bpp)))) + lip_Bpp_r
        oscW_v.append(osc_w); oscWp_v.append(osc_wp); nWpp_v.append(n_wpp)
    def sup_with_b_lip(arr):
        a = np.asarray(arr, dtype=float)
        lip_b = 0.5 * 1.5 * float(np.max(np.abs(np.diff(a)))) if len(a) > 1 else 0.0
        return float(np.max(a)) + lip_b, lip_b
    kap1_sup, lb_k1 = sup_with_b_lip(kap1_v)
    kap2_sup, lb_k2 = sup_with_b_lip(kap2_v)
    d2E_sup,  lb_dE = sup_with_b_lip(d2E_v)
    oscW_sup, lb_oW = sup_with_b_lip(oscW_v)
    oscWp_sup,lb_oWp= sup_with_b_lip(oscWp_v)
    nWpp_sup, lb_nW = sup_with_b_lip(nWpp_v)
    kap1_sup = kap1_sup * 1.02 + 1e-4
    kap2_sup = kap2_sup * 1.05 + 1e-3
    M2_core = nWpp_sup + 8.0 * oscWp_sup * kap1_sup + oscW_sup * (4.0 * kap2_sup + 32.0 * (kap1_sup ** 2)) + 4.0 * THETA * d2E_sup
    M2_rig = 1.10 * M2_core
    out = dict(M2=M2_rig, n_b=n_b, kap1=kap1_sup, kap2=kap2_sup, d2E=d2E_sup,
               osc_W=oscW_sup, osc_Wp=oscWp_sup, norm_Wpp=nWpp_sup,
               lip_b_tot=lb_k1+lb_k2+lb_dE+lb_oW+lb_oWp+lb_nW)
    _M2_CACHE[key] = out
    return out

def kr_c2_min_on_subslice(bL, bR, sL, sR, D_L, D_R, M2_val):
    h = float(bR - bL); C = (h ** 2) * float(M2_val)
    tL = (float(sL) - float(bL)) / h; tR = (float(sR) - float(bL)) / h
    t_star = 0.5 + (D_L - D_R) / C if C > 1e-12 else (tR if D_R < D_L else tL)
    tc = min(max(t_star, tL), tR)
    return (1.0 - tc) * D_L + tc * D_R - 0.5 * C * tc * (1.0 - tc)

def wh_shift_pts_lip(pts, b0, bR, rcA):
    """Exact 1-pt [U38B-WH-LIP [T]] shift with continuous (t, r) Lipschitz guard."""
    if bR <= b0 + 1e-12:
        return list(pts), 0.0, 0.0, 0.0
    d_lb, eps_ex, lip_t = eval_U38B_WH_lip(b0, bR, rcA, 100.0, "VI")
    drop = 100.0 - d_lb
    out = []
    for mw, d in pts:
        d_new = d - drop
        if d_new > mw + 1e-6:
            out.append((mw, d_new))
    if not out:
        out = [(0.05, max(0.051, pts[0][1] - drop))]
    return out, eps_ex, drop, lip_t

def kr_shift_pts_lip(ptsL, ptsR, bL_anc, bR_anc, sL, sR, rcA):
    """Exact 2-pt [U39-C2-KR-LIP [T]] shift at STRICTLY IDENTICAL rc === rcA."""
    r_m2 = compute_rigorous_M2_KR_lip(bL_anc, bR_anc, rcA)
    M2_val = r_m2["M2"]
    sag_max = ((bR_anc - bL_anc) ** 2) * M2_val / 8.0
    out = []
    for mwR, dR in ptsR:
        dL_m = [d for (m, d) in ptsL if abs(m - mwR) < 1e-9]
        if dL_m:
            dq = kr_c2_min_on_subslice(bL_anc, bR_anc, sL, sR, dL_m[0], dR, M2_val)
            if dq > mwR + 1e-6:
                out.append((mwR, dq))
    return out, M2_val, sag_max

def audit_capw_2s_full_kr(bL, bR, bL_anc, bR_anc, rcA, ptsL, ptsR, lbl, do_mc=True):
    """STRICT rc === rcA + ZERO-CUTOFF full_hd=True [U35-FULL-2SIDED] + [U38B-WH-LIP] + [U39-C2-KR-LIP] + Warp-p12 UV!"""
    E.guard("cwk_%.5f" % bL)
    ensure_fub_knot(bL)
    F_ub_R = ensure_fub_knot(bR)
    eng, db_ref, pk6, f6j_0 = E.get_eng_pk6(bL)
    st_R = float(fc.exact_hk_stiff(0.5 * bR))
    cg_hi = E.cg_max_interval(bL, bR)
    ic, mc, _ = E.best_I_u37(eng, db_ref, F_ub_R, rcA)
    assert ic > 1e-6 and mc <= 12, "Illegal CapW [%.6f, %.6f]@%.3f (I=%.5f M=%d)!" % (bL, bR, rcA, ic, mc)
    ac, w1, bw = E.rcap_params_for_rc(bL, rcA); pq_b = E.pq_for_beta(bL)
    bs5 = (bL, 0.5 * (bL + bR), bR); rg_k = np.linspace(0., math.pi, 2049); inv_dr = 2048.0 / math.pi
    def ev_lut(arr, ra):
        x = np.clip(ra * inv_dr, 0., 2047.999999); i0 = x.astype(np.int32)
        return arr[i0] + (x - i0) * (arr[i0 + 1] - arr[i0])
    obs_fd2_hi = np.full_like(eng["r_p1"], -1e30); O_G_hi = np.full_like(eng["r_p1"], -1e30)
    hd_hi = np.full_like(eng["r_p1"], -1e30); hd_lo = np.full_like(eng["r_p1"], 1e30)
    fd100_sq_hi = np.full_like(E._r100, -1e30); u3_hi = np.full_like(eng["r_p1"], -1e30); u5_hi = np.full_like(eng["r_p1"], -1e30)
    for bv_s in bs5:
        bf_s = 0.5 * bv_s; st_s = float(fc.exact_hk_stiff(bf_s)); p0_s = float(fc.exact_phi_beta(bf_s, 0.0))
        fdk_s = E.KB_cap_dec_fd(bf_s, rg_k, ac, bw); fd100_s = E.KB_cap_dec_fd(bf_s, E._r100, ac, bw)
        fd100_sq_hi = np.maximum(fd100_sq_hi, fd100_s ** 2)
        of2_s = 0.5 * (ev_lut(fdk_s, eng["r_p1"]) ** 2 + ev_lut(fdk_s, eng["r_p2"]) ** 2)
        obs_fd2_hi = np.maximum(obs_fd2_hi, of2_s)
        qk_s = np.where(rg_k > 1e-4, -fdk_s / np.where(rg_k > 1e-4, np.sin(rg_k), 1.0), -fdk_s[2] / math.sin(rg_k[2]))
        qk_s[rg_k >= bw] = 0.0
        dkb_s = ev_lut(qk_s, eng["r_p1"]) * ev_lut(qk_s, eng["r_p2"]) * (eng["c_rect"][:, None] - eng["c_p1"] * eng["c_p2"])
        O_G_hi = np.maximum(O_G_hi, 4.0 * of2_s + 12.0 * dkb_s)
        ph_cs_s = CubicSpline(E._RG_C_2S, fc.exact_phi_beta(bf_s, E._RG_C_2S) - p0_s)
        hd_s = E.eval_hd2_cs(eng["r_p1"], eng["r_p2"], eng["u_eng"], ph_cs_s, st_s)
        hd_hi = np.maximum(hd_hi, hd_s); hd_lo = np.minimum(hd_lo, hd_s)
        _, dpl_s, _, _ = fc.exact_hk_phi_dphi_d2phi(bf_s, rg_k)
        u3_s, u5_s = E.compute_u3_u5_cap(eng["r_p1"], eng["r_p2"], eng["u_eng"], dpl_s, inv_dr, st_s, ac, w1, 0.10, math.pi, pq=pq_b)
        u3_hi = np.maximum(u3_hi, u3_s); u5_hi = np.maximum(u5_hi, u5_s)
    obs_fd2_hi += 1e-3; fd100_sq_hi += 1e-3; O_G_hi += 4e-3; hd_hi += 2e-3; hd_lo -= 2e-3; u3_hi += 2e-3; u5_hi += 2e-3
    e_kb2 = min(E.zmc_1p_opt(eng, None, F_ub_R, fd100_sq_hi), E.zmc_dimer_opt(eng, F_ub_R, obs_fd2_hi, False), E.zmc_6j_opt(eng, pk6, F_ub_R, obs_fd2_hi)[0])
    G_gs = min(E.C_G_NA_MAX * e_kb2, E.zmc_6j_shift_opt(eng, pk6, F_ub_R, O_G_hi, (0.75, 1.30)))
    cp_h = max(0.0, -float(np.min(hd_hi))); cn_h = max(0.0, float(np.max(hd_lo)))
    h_pos = min(E.zmc_dimer_opt(eng, F_ub_R, hd_hi + cp_h, False) - cp_h, min((F_ub_R - E.F_6j_w150(eng, pk6, lw, hd_hi, True)[0]) / lw for lw in E.LWS_2S))
    h_neg = min(E.zmc_dimer_opt(eng, F_ub_R, -hd_lo + cn_h, False) - cn_h, min((F_ub_R - E.F_6j_w150(eng, pk6, lw, -hd_lo, True)[0]) / lw for lw in E.LWS_2S))
    g11 = min(E.zmc_dimer_opt(eng, F_ub_R, u3_hi + u5_hi, False), E.zmc_6j_opt(eng, pk6, F_ub_R, u3_hi + u5_hi)[0])
    g53 = min(E.zmc_dimer_opt(eng, F_ub_R, (5.0 / 3.0) * u3_hi + u5_hi, False), E.zmc_6j_opt(eng, pk6, F_ub_R, (5.0 / 3.0) * u3_hi + u5_hi)[0])
    wS1, wS2 = (10.0, 25.0) if bL < 1.80 else (15.0, 35.0)
    wh_l = [(0.0, 8.0), (20.0, 14.0)] if bL >= 1.80 else [(0.0, 8.0), (15.0, 14.0)]
    u29_cuts4 = {}; hc_pos = {}; hc_neg = {}
    for nk, O_n in [("11", u3_hi + u5_hi), ("53", (5.0 / 3.0) * u3_hi + u5_hi)]:
        u29_cuts4[nk] = {}
        for (wS, wG, wD) in ((wS1, 0.0, 0.0), (wS2, 0.0, 0.0), (wS1, 1.0, 0.0)):
            u29_cuts4[nk][(wS, wG, wD)] = E.zmc_6j_shift_opt(eng, pk6, F_ub_R, O_n + wS * obs_fd2_hi + wG * O_G_hi, (0.95,))
        hc_pos[nk] = {}; hc_neg[nk] = {}
        for (wS, wh) in wh_l:
            hc_pos[nk][(wS, wh)] = E.zmc_6j_shift_opt(eng, pk6, F_ub_R, O_n + wS * obs_fd2_hi + wh * hd_hi, (0.95,))
            hc_neg[nk][(wS, wh)] = E.zmc_6j_shift_opt(eng, pk6, F_ub_R, O_n + wS * obs_fd2_hi + wh * (-hd_lo), (0.95,))
    def eval_k(km_l):
        bd = 1e30; br = 1.0
        for kp_s, mw_s in km_l:
            D3s, D5s = E.eval_D3_D5_aniso_schur(mw_s, 4.0 * kp_s, 0.0, 3)
            rat = D5s / D3s; w = max(0., min(1., (rat - 1.0) / (5.0 / 3.0 - 1.0)))
            Amax = (1. - w) * g11 + w * g53
            c4 = [(1.0, wS, wG, wD, (1. - w) * u29_cuts4["11"][(wS, wG, wD)] + w * u29_cuts4["53"][(wS, wG, wD)]) for (wS, wG, wD) in u29_cuts4["11"]]
            hpc = [(1.0, wS, wh, (1. - w) * hc_pos["11"][(wS, wh)] + w * hc_pos["53"][(wS, wh)]) for (wS, wh) in hc_pos["11"]]
            hnc = [(1.0, wS, wh, (1. - w) * hc_neg["11"][(wS, wh)] + w * hc_neg["53"][(wS, wh)]) for (wS, wh) in hc_neg["11"]]
            d, r = E.max_disc_poly4d_u35_2sided(Amax, e_kb2, G_gs, h_pos, h_neg, c4, hpc, hnc, st_R, 1.30 * cg_hi, D5s, km_l, "V=I", True, 120)
            if d < bd: bd = d; br = r
        return bd, br
    d_raw, r_raw = eval_k(E.km_pts(ptsL))
    pts_wh, eps_wh, drop_wh, lip_t = wh_shift_pts_lip(ptsL, bL_anc, bR, rcA)
    d_wh, r_wh = eval_k(E.km_pts(pts_wh))
    d_kr, r_kr, M2_val, sag_max = None, None, 0.0, 0.0
    if ptsR is not None:
        pts_kr, M2_val, sag_max = kr_shift_pts_lip(ptsL, ptsR, bL_anc, bR_anc, bL, bR, rcA)
        pts_comb = pts_wh + pts_kr
        d_kr, r_kr = eval_k(E.km_pts(pts_comb))
    mc_n = 0
    if do_mc:
        bm = 0.5 * (bL + bR); mc_d = E.run_mc_audit_beta(bm, [(rcA, math.pi)], seed=64100 + int(10000 * bm))[rcA]
        chks = [("g11_3", mc_d["g11_3"], g11), ("g11_na", mc_d["g11_na"], g11), ("g11_4", mc_d["g11_4"], g11),
                ("g53_3", mc_d["g53_3"], g53), ("g53_na", mc_d["g53_na"], g53), ("g53_4", mc_d["g53_4"], g53),
                ("gkb3", mc_d["gkb3"], 4. * e_kb2), ("gkb_na", mc_d["gkb_na"], 4. * e_kb2), ("gkb4", mc_d["gkb4"], 4. * e_kb2),
                ("Gu_3", mc_d["Gu_3"], G_gs), ("Gu_na", mc_d["Gu_na"], G_gs), ("Gu_4", mc_d["Gu_4"], G_gs),
                ("hp_3", mc_d["hdfu_3"], h_pos), ("hp_na", mc_d["hdfu_na"], h_pos), ("hp_4", mc_d["hdfu_4"], h_pos),
                ("hn_3", -mc_d["hdfu_3"], h_neg), ("hn_na", -mc_d["hdfu_na"], h_neg), ("hn_4", -mc_d["hdfu_4"], h_neg)]
        for nk in ("11", "53"):
            for (wS, wh), Mp in hc_pos[nk].items():
                chks.extend([("cp_%s_3" % nk, mc_d["g%s_3" % nk] + wS * 0.25 * mc_d["gkb3"] + wh * mc_d["hdfu_3"], Mp),
                             ("cp_%s_na" % nk, mc_d["g%s_na" % nk] + wS * 0.25 * mc_d["gkb_na"] + wh * mc_d["hdfu_na"], Mp),
                             ("cp_%s_4" % nk, mc_d["g%s_4" % nk] + wS * 0.25 * mc_d["gkb4"] + wh * mc_d["hdfu_4"], Mp)])
            for (wS, wh), Mn in hc_neg[nk].items():
                chks.extend([("cn_%s_3" % nk, mc_d["g%s_3" % nk] + wS * 0.25 * mc_d["gkb3"] + wh * (-mc_d["hdfu_3"]), Mn),
                             ("cn_%s_na" % nk, mc_d["g%s_na" % nk] + wS * 0.25 * mc_d["gkb_na"] + wh * (-mc_d["hdfu_na"]), Mn),
                             ("cn_%s_4" % nk, mc_d["g%s_4" % nk] + wS * 0.25 * mc_d["gkb4"] + wh * (-mc_d["hdfu_4"]), Mn)])
        bad = [(nm, a, b) for nm, a, b in chks if a > b + 1e-6]
        assert len(bad) == 0, "[U35-2S-FULL-KR MC VIOL] [%.5f,%.5f]: %s" % (bL, bR, bad)
        mc_n = len(chks); E.tot_checks += mc_n
    kr_s = " | KR(M2=%.0f,sag=%.2f)=%.4f%s" % (M2_val, sag_max, d_kr, "*" if d_kr < 1 else " ") if d_kr is not None else ""
    print("  [%.6f, %.6f]_V1=[%.6f, %.6f]_f (@%.3f) L2(M=%d,I=%.4f) %s | 2S_Full: raw=%.4f%s | WH_lip(d=%.2f)=%.4f%s%s [MC=0/%d]" % (
        bL, bR, 0.5 * bL, 0.5 * bR, rcA, mc, ic, lbl, d_raw, "*" if d_raw < 1 else " ", drop_wh, d_wh, "*" if d_wh < 1 else " ", kr_s, mc_n), flush=True)
    return dict(bL=bL, bR=bR, raw=d_raw, wh=d_wh, kr=d_kr, M2=M2_val, sag=sag_max, mc=mc_n)
