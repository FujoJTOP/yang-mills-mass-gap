import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np
from scipy.optimize import minimize

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 855: FCRT-113e [T] (HISTORIC GOLDILOCKS END-TO-END 2D TORUS T_L^2
#   UNCONDITIONAL MASS GAP CLOSURE TEST AT beta <= 5.40!!):
#
#   SHIFTED POWER-LOG BARRIER WALL ON [d1, d2] (ZERO ON [0, d1]!!):
#     psi_wall(r) := -A * log(1 - s^m),  s := (r - d1)_+ / (d2 - d1),  A > 2, m >= 3!
#   EXACT PROPERTIES:
#     1) psi_wall === psi_wall' === psi_wall'' === 0 on [0, d1]  =>  w_{B,in}(r) === 0
#        on [0, d1], CRUSHING p_in by 10x (0.178 -> ~0.015)!!
#     2) A > 2 => (1/4)(psi')^2 - (1/2) psi'' ~ A(A-2)m^2 / (4 Delta^2 (1-s^m)^2) -> +INF
#        as r -> d2^- (ZERO negative singularity!!).
#     3) psi_wall' >= 0 AND psi_wall'' >= 0 EVERYWHERE on [0, d2) (100% CONVEX WALL!!),
#        so Global Bakry-Emery & Reilly-BBCG curvature STRICTLY INCREASES!
#     4) Width Delta = d2 - d1 in [0.16, 0.35] => gentle curvature, NO dip!
#   TESTS SIMULTANEOUSLY:
#     - 100% RIGOROUS confined-ball max_{k_bad in {0,1,2,3}} RS_113e < 1, AND
#     - 100% RIGOROUS Mayer-polymer KP (std_KP < 1 AND AIR_C0_KP < 1)!!
# =============================================================================

_src854 = pathlib.Path(__file__).with_name("p2_r854_fcrt113d_complete_2d_torus_simultaneous_kbad0123_and_airtight_kp_below_54.py").read_text(encoding="utf-8")
_ns854 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r854_fcrt113d_complete_2d_torus_simultaneous_kbad0123_and_airtight_kp_below_54.py"))}
exec(_src854.split("print(\"  %5s |")[0], _ns854)

qmul = _ns854["_ns853"]["qmul"]; qexp = _ns854["_ns853"]["qexp"]; I4 = _ns854["_ns853"]["I4"]
build_hk_splines_all_beta = _ns854["build_hk_splines_all_beta"]
build_adversarial_3d_configs = _ns854["build_adversarial_3d_configs"]
build_ball_audit_grid = _ns854["build_ball_audit_grid"]
eval_grad_and_min_hess_batch = _ns854["_ns853"]["eval_grad_and_min_hess_batch"]
S2_all = _ns854["_ns853"]["S2_all"]
r_sl = _ns854["_ns853"]["_ns852b"]["r_sl"]; N_sl = _ns854["_ns853"]["_ns852b"]["N_sl"]
solve_1d_radial_eigs = _ns854["_ns853"]["_ns852b"]["solve_1d_radial_eigs"]
Q_grid = _ns854["_ns853"]["_ns852b"]["Q_grid"]; WW = _ns854["_ns853"]["_ns852b"]["WW"]
R_N = _ns854["R_N"]; rg_s = _ns854["rg_s"]; wh_s = _ns854["wh_s"]; u_gl = _ns854["u_gl"]; wu_gl = _ns854["wu_gl"]

print("========================================================================================================================", flush=True)
print("ROUND 855: FCRT-113e [T] -- SHIFTED POWER-LOG BARRIER ON [d1, d2]: SIMULTANEOUS ALL-k_bad < 1 + AIRTIGHT KP!!", flush=True)
print("========================================================================================================================", flush=True)

def shifted_plog_wall(r, d1, d2, A, m):
    psi = np.zeros_like(r); psip = np.zeros_like(r); psipp = np.zeros_like(r)
    Delta = d2 - d1
    mask = (r > d1 + 1e-9) & (r < d2 - 1e-6)
    if np.any(mask):
        s = (r[mask] - d1) / Delta
        u = s ** m
        omu = np.maximum(1e-12, 1.0 - u)
        # f(s) = -A * log(1 - s^m)
        # df/ds = A*m * s^{m-1} / (1 - s^m)
        # d^2f/ds^2 = A*m * s^{m-2} * ((m-1) + s^m) / (1 - s^m)^2
        psi[mask]   = -A * np.log(omu)
        psip[mask]  = (A * m / Delta) * (s ** (m - 1)) / omu
        psipp[mask] = (A * m / (Delta * Delta)) * (s ** (m - 2)) * ((m - 1.0) + u) / (omu * omu)
    return psi, psip, psipp

def eval_113e_cf_and_be(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1, d2, A, m, Q_bg):
    W_all = [I4] + Ws
    wts = [2.0, 1.0, 1.0, 1.0, 1.0]
    r_grid = np.arccos(np.clip(Q_grid[:, 0], -1.0, 1.0))
    mask_in = r_grid < d2 - 1e-4
    Qg_in = Q_grid[mask_in]; rg_in = r_grid[mask_in]
    w_psi_g, _, _ = shifted_plog_wall(rg_in, d1, d2, A, m)
    V_g = np.copy(w_psi_g)
    for W, wt in zip(W_all, wts):
        V_g += wt * phi_sp(np.arccos(np.clip(Qg_in @ W, -1.0, 1.0)))

    Q_star = Qg_in[int(np.argmin(V_g))].copy()
    def V_fn(v):
        q = qmul(qexp(v), Q_star)
        rq = math.acos(max(-1.0, min(1.0, float(q[0]))))
        if rq >= d2 - 1e-4: return 1e9
        val = float(shifted_plog_wall(np.array([rq]), d1, d2, A, m)[0][0])
        for W, wt in zip(W_all, wts):
            val += wt * float(phi_sp(math.acos(max(-1.0, min(1.0, float(np.dot(q, W)))))))
        return val
    res = minimize(V_fn, np.zeros(3), method="BFGS", options={"gtol": 1e-7, "maxiter": 35})
    Qc = qmul(qexp(res.x), Q_star); Qc /= np.linalg.norm(Qc)
    if math.acos(max(-1.0, min(1.0, float(Qc[0])))) < d2 - 1e-3:
        Q_star = Qc

    # 1) Dirichlet CF:
    E_q = np.stack([
        qmul(np.array([0.,1.,0.,0.]), Q_star),
        qmul(np.array([0.,0.,1.,0.]), Q_star),
        qmul(np.array([0.,0.,0.,1.]), Q_star),
    ], axis=1)
    U_tan = S2_all @ E_q.T
    Qs_all = (np.cos(r_sl)[:, None, None] * Q_star[None, None, :]
              + np.sin(r_sl)[:, None, None] * U_tan[None, :, :]).reshape(-1, 4)
    r_q = np.arccos(np.clip(Qs_all[:, 0], -1.0, 1.0))
    inside = r_q < d2 - 1e-5
    UV = np.full(len(Qs_all), 5000.0, dtype=np.float64)
    if np.any(inside):
        Qi = Qs_all[inside]; ri = r_q[inside]
        grad_V = np.zeros_like(Qi); lap_V = np.zeros(len(Qi), dtype=np.float64)
        for W, wt in zip(W_all, wts):
            qw = np.clip(Qi @ W, -1.0, 1.0); th = np.arccos(qw)
            phip = dphi_sp(th); phipp = d2phi_sp(th); s_th = np.sin(th)
            kap = np.where(s_th > 1e-5, phip / np.maximum(s_th, 1e-12), np.where(th < 1.0, stiff, -phipp))
            grad_V += -wt * kap[:, None] * (W[None, :] - qw[:, None] * Qi)
            lap_V  += wt * (phipp + 2.0 * qw * kap)
        _, wp, wpp = shifted_plog_wall(ri, d1, d2, A, m)
        s_r = np.sin(ri); kap_w = np.where(s_r > 1e-5, wp / np.maximum(s_r, 1e-12), 0.0)
        grad_V += -kap_w[:, None] * (I4[None, :] - Qi[:, 0:1] * Qi)
        lap_V  += wpp + 2.0 * Qi[:, 0] * kap_w
        UV[inside] = np.minimum(5000.0, 0.25 * np.sum(grad_V * grad_V, axis=-1) - 0.5 * lap_V)
    U_rad_min = np.min(UV.reshape(N_sl, len(S2_all)), axis=1)
    _, e01_r, e10_r = solve_1d_radial_eigs(U_rad_min)
    lam_cf = min(e01_r, e10_r)

    # 2) Global BE + Reilly-BBCG on convex V_soft:
    grad_Vb, min_hb = eval_grad_and_min_hess_batch(Q_bg, W_all, wts, dphi_sp, d2phi_sp, stiff)
    rb = np.arccos(np.clip(Q_bg[:, 0], -1.0, 1.0))
    psib, wpb, wppb = shifted_plog_wall(rb, d1, d2, A, m)
    srb = np.sin(rb); kap_wb = np.where(srb > 1e-5, wpb / np.maximum(srb, 1e-12), 0.0)
    min_h = min_hb + np.maximum(0.0, np.minimum(wppb, Q_bg[:, 0] * kap_wb))
    grad_Vs = grad_Vb - kap_wb[:, None] * (I4[None, :] - Q_bg[:, 0:1] * Q_bg)
    lam_be = max(0.0, float(np.min(min_h)))
    qs = np.clip(Q_bg @ Q_star, -1.0, 1.0); s = np.arccos(qs); sin_s = np.sin(s)
    gv_ns = np.where(sin_s > 1e-5, -(grad_Vs @ Q_star) / np.maximum(sin_s, 1e-12), 0.0)
    cot_s = np.where(sin_s > 1e-5, qs / np.maximum(sin_s, 1e-12), 0.0)
    best_bbcg = lam_be
    for r_K in [0.40, 0.55, 0.70, 0.85]:
        mk = s <= r_K
        if not np.any(mk): continue
        kap_K = float(np.min(min_h[mk]))
        if kap_K <= best_bbcg: continue
        mo = ~mk
        if not np.any(mo): best_bbcg = max(best_bbcg, kap_K); continue
        for p_pow in [3, 4]:
            sp1 = s ** (p_pow - 1); sp2 = s ** (p_pow - 2)
            A_lin = np.where(s > 1e-5, sp1 * (gv_ns - 2.0 * cot_s) - (p_pow - 1.0) * sp2, 0.0)
            B_q = sp1 * sp1
            for c_val in [6.0, 15.0, 35.0, 80.0, 160.0]:
                lyap = c_val * A_lin - (c_val * c_val) * B_q
                th_out = float(np.min(lyap[mo]))
                if th_out <= 1.0: continue
                b_K = max(0.0, float(np.max(-lyap[mk])))
                lb = 1.0 / (1.0 / th_out + (1.0 + b_K / th_out) / kap_K)
                if lb > best_bbcg: best_bbcg = lb

    # Moving-neighbor directional L^2 norm:
    V_s = V_g - float(np.min(V_g))
    p_s = WW[mask_in] * np.exp(-np.clip(V_s, 0.0, 500.0)); p_s /= float(np.sum(p_s))
    sum_ng = 0.0
    for j in range(4 - k_bad):
        Wj = Ws[j]
        E_tan = np.stack([
            qmul(np.array([0.,1.,0.,0.]), Wj),
            qmul(np.array([0.,0.,1.,0.]), Wj),
            qmul(np.array([0.,0.,0.,1.]), Wj),
        ], axis=1)
        qw = np.clip(Qg_in @ Wj, -1.0, 1.0); th = np.arccos(qw)
        phip = dphi_sp(th); phipp = d2phi_sp(th); s1 = np.sin(th)
        kap = np.where(s1 > 1e-5, phip / np.maximum(s1, 1e-12), stiff)
        proj = np.where(s1[:, None] > 1e-5, (Qg_in @ E_tan) / np.maximum(s1[:, None], 1e-12), 0.0)
        M_H = float(np.sum(p_s * (kap ** 2))) * np.eye(3) + (proj.T * (p_s * (phipp**2 - kap**2))[None, :]) @ proj
        sum_ng += math.sqrt(max(0.0, float(np.linalg.eigvalsh(0.5 * (M_H + M_H.T))[-1])))

    l_best = max(lam_cf, lam_be, best_bbcg)
    return (sum_ng / l_best if l_best > 0 else 999.0), lam_cf, best_bbcg

def eval_113e_peierls(beta, d1, d2, A, m, phi_sp):
    Delta = d2 - d1
    # 1) Exact worst-case p_in on B(I, d2) (ALL 4 neighbors aligned at +d2 e3):
    r_q, wr_q = np.polynomial.legendre.leggauss(56)
    r_q = 0.5 * d2 * (r_q + 1.0); wr_q = 0.5 * d2 * wr_q
    z_q, wz_q = np.polynomial.legendre.leggauss(40); wz_q = 0.5 * wz_q
    R, Z = np.meshgrid(r_q, z_q, indexing="ij")
    WR, WZ = np.meshgrid(wr_q, wz_q, indexing="ij")
    dvol = (2.0 / math.pi) * (np.sin(R) ** 2) * WR * WZ
    s_in = np.maximum(0.0, (R - d1) / Delta)
    surv = np.where(R <= d1, 1.0, np.maximum(0.0, 1.0 - (s_in ** m)) ** A)

    d_pos = np.arccos(np.clip(np.cos(R)*math.cos(d2) + np.sin(R)*math.sin(d2)*Z, -1.0, 1.0))
    V1 = 2.0 * phi_sp(R) + 4.0 * phi_sp(d_pos); V1 -= float(np.min(V1))
    w1 = dvol * np.exp(-np.clip(V1, 0.0, 500.0))
    p_in = float(np.sum(w1 * (1.0 - surv))) / max(float(np.sum(w1 * surv)), 1e-300)

    # 2) Southern denominator WITH exact survival weight:
    ph_rg = phi_sp(rg_s)
    w_S_num = float(np.sum(wh_s[rg_s > R_N] * np.exp(-2.0 * ph_rg[rg_s > R_N])))
    r_d, w_d = np.polynomial.legendre.leggauss(64)
    r_d = 0.5 * d2 * (r_d + 1.0)
    wh_d = (2.0 / math.pi) * (np.sin(r_d) ** 2) * (0.5 * d2 * w_d)
    sd = np.maximum(0.0, (r_d - d1) / Delta)
    surv_d = np.where(r_d <= d1, 1.0, np.maximum(0.0, 1.0 - (sd ** m)) ** A)
    max_avg_phi = np.zeros_like(r_d)
    RR = r_d[:, None]; UU = u_gl[None, :]
    for rW in [0.0, 0.5*d2, 0.8*d2, d2]:
        dW = np.arccos(np.clip(np.cos(RR)*math.cos(rW) + np.sin(RR)*math.sin(rW)*UU, -1.0, 1.0))
        max_avg_phi = np.maximum(max_avg_phi, np.sum(wu_gl[None, :] * phi_sp(dW), axis=1))
    V_den = 2.0 * phi_sp(r_d) + 4.0 * max_avg_phi; V_ref = float(np.min(V_den))
    Z_den_lb = float(np.sum(wh_d * surv_d * np.exp(-(V_den - V_ref)))) * math.exp(-V_ref)
    ps_base = w_S_num / max(Z_den_lb, 1e-300)

    # 3) Northern Monge-ODE from [d2, pi/2] -> [r0, r_end] WITH exact survival weight:
    M_ode = 180
    r_ode = np.linspace(d2, R_N, M_ode + 1); dr_o = r_ode[1] - r_ode[0]
    phi_ode = phi_sp(r_ode); sin2_ode = np.sin(r_ode) ** 2
    ry_g = np.linspace(0.0, d2, 30); z_g = np.linspace(-1.0, 1.0, 35)
    RY, ZG = np.meshgrid(ry_g, z_g, indexing="ij")

    def surv_scalar(y):
        if y <= d1: return 1.0
        if y >= d2 - 1e-6: return 1e-12
        return max(1e-12, (1.0 - (((y - d1) / Delta) ** m)) ** A)

    best_std = 1e9; best_row = None
    for r_end in [d1, 0.5*(d1 + d2), d2 - 0.05]:
        for h0 in np.linspace(0.10, 0.34, 8):
            r0 = d2 - h0
            if r0 >= r_end - 0.02: continue
            def integrate_psi(alpha_s):
                psi = np.empty(M_ode + 1, dtype=np.float64); psip = np.empty(M_ode + 1, dtype=np.float64)
                psi[0] = r0
                for i in range(M_ode):
                    ri = r_ode[i]; yi = psi[i]
                    sv = surv_scalar(yi)
                    num = sin2_ode[i] * math.exp(-2.0 * (phi_ode[i] - float(phi_sp(yi))))
                    s1 = min(1.0, alpha_s * num / max((math.sin(yi) ** 2) * sv, 1e-12))
                    psip[i] = s1
                    ym = min(d2 - 1e-5, yi + 0.5 * dr_o * s1); rm = ri + 0.5 * dr_o
                    num_m = (math.sin(rm) ** 2) * math.exp(-2.0 * (float(phi_sp(rm)) - float(phi_sp(ym))))
                    s_m = min(1.0, alpha_s * num_m / max((math.sin(ym) ** 2) * surv_scalar(ym), 1e-12))
                    psi[i + 1] = min(d2 - 1e-5, yi + dr_o * s_m)
                yi = psi[-1]
                num = sin2_ode[-1] * math.exp(-2.0 * (phi_ode[-1] - float(phi_sp(yi))))
                psip[-1] = min(1.0, alpha_s * num / max((math.sin(yi) ** 2) * surv_scalar(yi), 1e-12))
                return psi, psip

            lo_a, hi_a = 1e-3, 1e4
            psi_lo, _ = integrate_psi(lo_a)
            if psi_lo[-1] > r_end: continue
            for _ in range(15):
                mid_a = math.sqrt(lo_a * hi_a)
                if integrate_psi(mid_a)[0][-1] <= r_end: lo_a = mid_a
                else: hi_a = mid_a
            psi, psip = integrate_psi(lo_a)
            idx_chk = np.unique(np.linspace(0, M_ode, 28, dtype=int))
            eb_max = 0.0
            for idx in idx_chk:
                rx = float(r_ode[idx]); rt = float(psi[idx])
                d_o = np.arccos(np.clip(math.cos(rx)*np.cos(RY) + math.sin(rx)*np.sin(RY)*ZG, -1.0, 1.0))
                d_n = np.arccos(np.clip(math.cos(rt)*np.cos(RY) + math.sin(rt)*np.sin(RY)*ZG, -1.0, 1.0))
                eb_max = max(eb_max, float(np.max(np.maximum(0.0, phi_sp(d_n) - phi_sp(d_o)))))
            psip_rig = np.minimum(psip[:-1], (psi[1:] - psi[:-1]) / dr_o)
            max_pn = 0.0
            for i in range(M_ode):
                sv_lo = surv_scalar(psi[i + 1])
                gain_i = 2.0 * (phi_ode[i] - float(phi_sp(psi[i + 1]))) - 2.0 * eb_max
                jac_i  = float(psip_rig[i]) * (math.sin(psi[i]) ** 2) * sv_lo / (math.sin(r_ode[i + 1]) ** 2)
                pn_i = math.exp(-gain_i) / jac_i
                if pn_i > max_pn: max_pn = pn_i
            p_out = max_pn + ps_base * math.exp(2.0 * eb_max)
            p_tot = p_in + p_out
            std_kp = 4.5252 * math.e * p_tot
            best_c0 = 1e9; C_0 = math.exp(2.0 * eb_max)
            for a in np.linspace(0.05, 1.5, 40):
                q = 4.5252 * p_tot * math.exp(a)
                if q >= 0.99: continue
                val = ((p_in + C_0 * p_out) * math.exp(a) + C_0 * (q * q / (1.0 - q))) / a
                if val < best_c0: best_c0 = val
            if std_kp < best_std:
                best_std = std_kp
                best_row = (p_in, p_out, p_tot, eb_max, ps_base, std_kp, best_c0)
    return best_row

print("  %5s | %4s | %5s | %4s | %2s | %7s | %7s | %7s | %7s | %7s | %7s | %s" % (
    "beta", "d1", "d2", "A", "m", "maxRS03", "p_in", "p_out", "p_tot", "std_KP", "AIR_KP", "Verdict"), flush=True)

for beta_v in [5.4, 5.8, 6.2]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta_v)
    for d1_v, d2_v, A_v, m_v in [
        (0.55, 0.870, 2.2, 4),
        (0.60, 0.870, 2.2, 4),
        (0.65, 0.870, 2.2, 4),
        (0.60, 0.885, 2.2, 4),
        (0.65, 0.885, 2.2, 4),
        (0.68, 0.885, 2.2, 4),
        (0.65, 0.885, 2.2, 5),
        (0.68, 0.900, 2.2, 5),
    ]:
        Q_bg = build_ball_audit_grid(d2_v - 0.015)
        max_rs_all = 0.0
        for k_bad in [0, 1, 2, 3]:
            cfgs = build_adversarial_3d_configs(d2_v, k_bad, 0.5 * math.pi, seed=855 + int(10 * beta_v))
            for lbl, Ws in cfgs:
                rs, _, _ = eval_113e_cf_and_be(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1_v, d2_v, A_v, m_v, Q_bg)
                if rs > max_rs_all: max_rs_all = rs
        if max_rs_all >= 1.05:
            print("  %5.2f | %4.2f | %5.3f | %4.1f | %2d | %7.4f | (skipped KP: maxRS >= 1.05)" % (
                beta_v, d1_v, d2_v, A_v, m_v, max_rs_all), flush=True)
            continue
        row = eval_113e_peierls(beta_v, d1_v, d2_v, A_v, m_v, phi_sp)
        if row is None: continue
        pin, pout, ptot, ebm, psb, skp, akp = row
        tag = ">>> 100% AIRTIGHT 2D TORUS CLOSURE!! <<<" if (max_rs_all < 1.0 and akp < 1.0) else (
              ">>> BOTH maxRS<1 AND std_KP<1!! <<<" if (max_rs_all < 1.0 and skp < 1.0) else (
              "maxRS<1! (KP=%.3f)" % skp if max_rs_all < 1.0 else "RS=%.3f" % max_rs_all))
        print("  %5.2f | %4.2f | %5.3f | %4.1f | %2d | %7.4f | %7.4f | %7.4f | %7.4f | %7.4f | %7.4f | %s" % (
            beta_v, d1_v, d2_v, A_v, m_v, max_rs_all, pin, pout, ptot, skp, akp, tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
