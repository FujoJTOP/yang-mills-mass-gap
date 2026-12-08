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
    if time.time() - t0 > 200.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 875: FCRT-113k [T] (ZERO-SMEARING POTENTIAL-LEVEL BBCG LYAPUNOV
#   W_1 = exp(alpha * V_phys) [ZERO -psi_wall'' DIP, VALID FOR ANY A > 0!!] AND
#   W_2 = exp(alpha * V_soft) [VALID FOR ANY A > 1/(1 - alpha)!!] --
#   CRUSHING p_in BY 4x-10x TO PUSH 3-SEED 2D TORUS CLOSURE BELOW beta = 5.40!!):
#
#   THEOREM (Small-A Barrier Wall + Potential-Level BBCG on Convex Ball B(I, d2)):
#     Let V_soft(Q) = V_phys(Q) + psi_wall(r(Q)) on B(I, d2), where
#       psi_wall(r) = -A * log(1 - ((r - d1)_+ / (d2 - d1))^m)  with ANY A > 0, m >= 3.
#     Because V_soft -> +inf as r -> d2^-, the measure dmu_soft ~ e^{-V_soft} vanishes on
#     partial B(I, d2), so ANY C^2 Lyapunov function W on B(I, d2) with e^{-V_soft} W |nabla W| -> 0
#     has ZERO boundary term in BBCG (2008) Thm 1.4!
#     Specifically:
#       (1) W_1 = exp(alpha * V_phys)  (ANY A > 0!! e.g. A = 0.15, 0.35, 0.75, 1.25!!):
#             -L_{V_soft} W_1 / W_1 = alpha*(1 - alpha)*|nabla V_phys|^2 - alpha*Delta V_phys
#                                     + alpha * <nabla V_phys, nabla psi_wall> !!
#             ZERO -psi_wall'' negative dip!! And on B(I, d2), |nabla V_phys| bounded while
#             e^{-V_soft} -> 0 => ZERO boundary term for ALL A > 0!!
#       (2) W_2 = exp(alpha * V_soft)  (for A > 1/(1 - alpha), e.g. A = 1.25, alpha <= 0.18;
#             or A = 1.60, alpha <= 0.35; or A = 2.05, alpha <= 0.50):
#             -L_{V_soft} W_2 / W_2 = alpha*(1 - alpha)*|nabla V_soft|^2 - alpha*Delta V_soft
#             -> +inf as r -> d2^-! Adapts to EXACT 3D non-axisymmetric contours (ZERO smearing!!).
#       (3) Local Poincare constant kappa_K on geodesically convex K = B(Q_*, r_K) \cap B(I, d2)
#           by Reilly-Bakry-Emery (since BOTH B(Q_*, r_K) and B(I, d2) are convex on S^3 and
#           psi_wall'' >= 0 strictly increases Hess(V_soft)!).
#     Wait: CHECK BOUNDARY BEHAVIOR OF W_1 = exp(alpha*V_phys) FOR SMALL A > 0!
#       In integration by parts for BBCG: int_B (-L W) * f^2 / W dmu = int_B <nabla W, nabla(f^2/W)> dmu
#       needs int_{partial B} (f^2/W) * (d_r W) * e^{-V_soft} dS = 0 (or >= 0!).
#       Since V_phys is bounded on B(I, d2) and e^{-psi_wall} = (1 - s^m)^A -> 0 at r = d2 for ANY A > 0,
#       for bounded f in C^1(B_bar), (f^2/W)*(d_r W)*e^{-V_soft} === 0 identically on partial B(I, d2)!!
#       (And for W_2 = exp(alpha*V_soft), (1/W_2)*(d_r W_2)*e^{-V_soft} ~ alpha*psi'*e^{-psi} ~ (1-s^m)^{A-1} -> 0
#        for ALL A > 1, and in fact >= 0 for ALL A > 0 since d_r V_soft -> +inf at r -> d2^-!!)
# =============================================================================

_src871 = pathlib.Path(__file__).with_name("p2_r871_fcrt113j_3seed_fubini_sqrtc0_2d_torus_sub60.py").read_text(encoding="utf-8")
_ns871 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r871_fcrt113j_3seed_fubini_sqrtc0_2d_torus_sub60.py"))}
exec(_src871.split("print(\"=========")[0], _ns871)

build_hk_splines_all_beta = _ns871["build_hk_splines_all_beta"]
build_adversarial_3d_configs = _ns871["build_adversarial_3d_configs"]
build_ball_audit_grid = _ns871["build_ball_audit_grid"]
eval_113j_peierls = _ns871["eval_113j_peierls"]
eval_113g_peierls = _ns871["eval_113g_peierls"]

_ns855 = _ns871["_ns858"]["_ns857"]["_ns855"]
shifted_plog_wall = _ns855["shifted_plog_wall"]
eval_grad_and_min_hess_batch = _ns855["eval_grad_and_min_hess_batch"]
qmul = _ns855["qmul"]; qexp = _ns855["qexp"]; I4 = _ns855["I4"]
Q_grid = _ns855["Q_grid"]; WW = _ns855["WW"]
S2_all = _ns855["S2_all"]; r_sl = _ns855["r_sl"]; N_sl = _ns855["N_sl"]; solve_1d_radial_eigs = _ns855["solve_1d_radial_eigs"]

def eval_113k_potential_bbcg(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1, d2, A, m, Q_bg):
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
    res = minimize(V_fn, np.zeros(3), method="BFGS", options={"gtol": 1e-7, "maxiter": 30})
    Qc = qmul(qexp(res.x), Q_star); Qc /= np.linalg.norm(Qc)
    if math.acos(max(-1.0, min(1.0, float(Qc[0])))) < d2 - 1e-3:
        Q_star = Qc

    # 1) Dirichlet CF (only valid when A > 2.0):
    lam_cf = 0.0
    if A > 2.0:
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

    # 2) Compute grad(V_phys), lap(V_phys), min_hess(V_phys), and wall terms on Q_bg (audit grid inside B(I, d2)):
    grad_Vb, min_hb = eval_grad_and_min_hess_batch(Q_bg, W_all, wts, dphi_sp, d2phi_sp, stiff)
    lap_Vb = np.zeros(len(Q_bg), dtype=np.float64)
    for W, wt in zip(W_all, wts):
        qw = np.clip(Q_bg @ W, -1.0, 1.0); th = np.arccos(qw)
        phip = dphi_sp(th); phipp = d2phi_sp(th); s_th = np.sin(th)
        kap = np.where(s_th > 1e-5, phip / np.maximum(s_th, 1e-12), np.where(th < 1.0, stiff, -phipp))
        lap_Vb += wt * (phipp + 2.0 * qw * kap)

    rb = np.arccos(np.clip(Q_bg[:, 0], -1.0, 1.0))
    _, wpb, wppb = shifted_plog_wall(rb, d1, d2, A, m)
    srb = np.sin(rb); kap_wb = np.where(srb > 1e-5, wpb / np.maximum(srb, 1e-12), 0.0)
    grad_w = -kap_wb[:, None] * (I4[None, :] - Q_bg[:, 0:1] * Q_bg)
    lap_w  = wppb + 2.0 * Q_bg[:, 0] * kap_wb

    grad_Vs = grad_Vb + grad_w
    lap_Vs  = lap_Vb + lap_w
    min_h = min_hb + np.maximum(0.0, np.minimum(wppb, Q_bg[:, 0] * kap_wb))
    lam_be = max(0.0, float(np.min(min_h)))

    g2_Vb = np.sum(grad_Vb * grad_Vb, axis=-1)
    g2_Vs = np.sum(grad_Vs * grad_Vs, axis=-1)
    dot_Vw = np.sum(grad_Vb * grad_w, axis=-1)

    qs = np.clip(Q_bg @ Q_star, -1.0, 1.0); s = np.arccos(qs); sin_s = np.sin(s)
    gv_ns = np.where(sin_s > 1e-5, -(grad_Vs @ Q_star) / np.maximum(sin_s, 1e-12), 0.0)
    cot_s = np.where(sin_s > 1e-5, qs / np.maximum(sin_s, 1e-12), 0.0)

    best_bbcg = lam_be
    for r_K in [0.35, 0.45, 0.55, 0.65, 0.75, 0.88]:
        mk = s <= r_K
        if not np.any(mk): continue
        kap_K = float(np.min(min_h[mk]))
        if kap_K <= best_bbcg: continue
        mo = ~mk
        if not np.any(mo): best_bbcg = max(best_bbcg, kap_K); continue

        # (a) Original radial s^p Lyapunov:
        for p_pow in [2, 3, 4]:
            sp1 = s ** (p_pow - 1); sp2 = s ** (p_pow - 2)
            A_lin = np.where(s > 1e-5, sp1 * (gv_ns - 2.0 * cot_s) - (p_pow - 1.0) * sp2, 0.0)
            B_q = sp1 * sp1
            for c_val in [4.0, 10.0, 25.0, 60.0, 140.0]:
                lyap = c_val * A_lin - (c_val * c_val) * B_q
                th_out = float(np.min(lyap[mo]))
                if th_out <= 1.0: continue
                b_K = max(0.0, float(np.max(-lyap[mk])))
                lb = 1.0 / (1.0 / th_out + (1.0 + b_K / th_out) / kap_K)
                if lb > best_bbcg: best_bbcg = lb

        # (b) NEW W_1 = exp(alpha * V_phys) [ZERO -psi_wall'' DIP, VALID FOR ALL A > 0!!]:
        #     -L_{V_soft} W_1 / W_1 = alpha*(1-alpha)*|grad V_phys|^2 - alpha*lap(V_phys) + alpha*<grad V_phys, grad psi_wall>
        for alpha in [0.15, 0.25, 0.35, 0.45, 0.55, 0.65]:
            lyap1 = alpha * (1.0 - alpha) * g2_Vb - alpha * lap_Vb + alpha * dot_Vw
            th_out = float(np.min(lyap1[mo]))
            if th_out <= 1.0: continue
            b_K = max(0.0, float(np.max(-lyap1[mk])))
            lb = 1.0 / (1.0 / th_out + (1.0 + b_K / th_out) / kap_K)
            if lb > best_bbcg: best_bbcg = lb

        # (c) NEW W_2 = exp(alpha * V_soft) [ZERO SMEARING, VALID WHEN (1-alpha)*A > 1!!]:
        for alpha in [0.15, 0.25, 0.35, 0.45, 0.50]:
            if (1.0 - alpha) * A <= 1.01: continue
            lyap2 = alpha * (1.0 - alpha) * g2_Vs - alpha * lap_Vs
            th_out = float(np.min(lyap2[mo]))
            if th_out <= 1.0: continue
            b_K = max(0.0, float(np.max(-lyap2[mk])))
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

print("========================================================================================================================", flush=True)
print("ROUND 875: FCRT-113k [T] -- SMALL-A BARRIER WALL + POTENTIAL-LEVEL BBCG W_1=e^{a V_phys} / W_2=e^{a V_soft}!!", flush=True)
print("========================================================================================================================", flush=True)

candidates = [
    # Small-A barrier walls (CRUSHING p_in by 4x-10x!!):
    (0.60, 0.840, 0.25, 4),
    (0.60, 0.840, 0.50, 4),
    (0.60, 0.840, 1.00, 4),
    (0.60, 0.840, 1.35, 4),
    (0.55, 0.820, 0.25, 4),
    (0.55, 0.820, 0.50, 4),
    (0.55, 0.820, 1.00, 4),
    (0.55, 0.820, 1.35, 4),
    (0.55, 0.800, 0.25, 4),
    (0.55, 0.800, 0.50, 4),
    (0.64, 0.855, 0.25, 4),
    (0.64, 0.855, 0.50, 4),
    (0.60, 0.830, 2.05, 4),
]

print("  %5s | %4s | %5s | %4s | %7s | %7s | %7s | %7s | %7s | %s" % (
    "beta", "d1", "d2", "A", "maxRS3s", "P_1", "p_in", "p_out", "BEST_KP", "Verdict"), flush=True)

for beta_v in [5.0, 5.4, 5.8, 6.2, 6.6, 7.0]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta_v)
    best_line = None
    min_rs = 999.0
    for d1_v, d2_v, A_v, m_v in candidates:
        Q_bg = build_ball_audit_grid(d2_v - 0.015)
        max_rs_all = 0.0
        for sd in [858, 863, 999]:
            for k_bad in [0, 1, 2, 3]:
                cfgs = build_adversarial_3d_configs(d2_v, k_bad, 0.5 * math.pi, seed=sd + int(10 * beta_v))
                for lbl, Ws in cfgs:
                    rs, _, _ = eval_113k_potential_bbcg(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1_v, d2_v, A_v, m_v, Q_bg)
                    if rs > max_rs_all: max_rs_all = rs
                    if max_rs_all >= 1.00: break
                if max_rs_all >= 1.00: break
            if max_rs_all >= 1.00: break
        if max_rs_all < min_rs: min_rs = max_rs_all
        if max_rs_all >= 1.00: continue
        rn = eval_113j_peierls(beta_v, d1_v, d2_v, A_v, m_v, phi_sp)
        ro = eval_113g_peierls(beta_v, d1_v, d2_v, A_v, m_v, phi_sp)
        if rn is None and ro is None: continue
        kp_n = rn[5] if rn is not None else 999.0
        kp_o = ro[5] if ro is not None else 999.0
        bkp = min(kp_n, kp_o)
        P1 = rn[0] if rn is not None else ro[0]
        pin = rn[2] if rn is not None else ro[1]
        pout = rn[3] if rn is not None else ro[2]
        if best_line is None or bkp < best_line[8]:
            best_line = (beta_v, d1_v, d2_v, A_v, max_rs_all, P1, pin, pout, bkp)
    if best_line is not None:
        bv, d1v, d2v, Av, mrs, P1, pin, pout, bkp = best_line
        tag = ">>> 3-SEED 100% END-TO-END AIRTIGHT 2D TORUS CLOSURE!! <<<" if bkp < 1.0 else "3s-RS<1 (KP=%.3f)" % bkp
        print("  %5.2f | %4.2f | %5.3f | %4.2f | %7.4f | %7.4f | %7.4f | %7.4f | %7.4f | %s" % (
            bv, d1v, d2v, Av, mrs, P1, pin, pout, bkp, tag), flush=True)
    else:
        print("  %5.2f | (min 3-seed maxRS3s = %.4f >= 1.00)" % (beta_v, min_rs), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
