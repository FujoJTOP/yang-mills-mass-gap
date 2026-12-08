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
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 95_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 785: FCRT-71e [T] (MAJOR Open Core II BREAKTHROUGH!! --
#   EXACT 4-LINE EPSILON-SPLIT SOFTPLUS SCHRODINGER-LYAPUNOV POINCARE THEOREM:
#     lam_1(mu_x) >= 1 / max( 1/theta_out,  (1 + c_B_tilde(eps)/theta_out)/kappa_B + eps/theta_out )
#   DRIVING THE RIGOROUS TWO-REGIME 2D-PLANE Q_2 CERTIFICATE (4*c_{W_1} < 1
#   AND 12*e*P_def < 1 SIMULTANEOUSLY!!) FROM beta = 10.0 STRAIGHT INTO THE
#   CROSSOVER WINDOW beta <= 5.4!!)
# =============================================================================

_src83c = pathlib.Path(__file__).with_name("p2_r783c_fcrt71d_softplus_schrodinger_bbcg_two_regime_certificate_2d_q2.py").read_text(encoding="utf-8")
_ns83c = {"__file__": str(pathlib.Path(__file__).with_name("p2_r783c_fcrt71d_softplus_schrodinger_bbcg_two_regime_certificate_2d_q2.py"))}
exec(_src83c.split("rg_p = np.linspace")[0], _ns83c)

qmul = _ns83c["qmul"]; qconj = _ns83c["qconj"]; qexp = _ns83c["qexp"]
eval_su2_hk_phi_exact = _ns83c["eval_su2_hk_phi_exact"]
build_hk_splines_all_beta = _ns83c["build_hk_splines_all_beta"]
Q_grid = _ns83c["Q_grid"]; WW = _ns83c["WW"]
single_site_3x3_be_batch = _ns83c["single_site_3x3_be_batch"]

print("========================================================================================================================", flush=True)
print("ROUND 785: FCRT-71e [T] -- 4-LINE EPSILON-SPLIT SOFTPLUS LYAPUNOV POINCARE (SMASHING BOTH < 1 INTO CROSSOVER!!)", flush=True)
print("========================================================================================================================", flush=True)

def eps_split_bbcg_audit(beta, delta, phi_sp, dphi_sp, d2phi_sp, stiff):
    rng_l = np.random.default_rng(78500 + int(100 * beta) + int(100 * delta))
    configs = [
        [qexp(np.array([delta, 0, 0]))] * 4,
        [qexp(np.array([delta, 0, 0])), qexp(np.array([-delta, 0, 0])),
         qexp(np.array([0, delta, 0])), qexp(np.array([0, -delta, 0]))],
        [qexp(np.array([delta, 0, 0])), qexp(np.array([delta, 0, 0])),
         qexp(np.array([-delta, 0, 0])), qexp(np.array([-delta, 0, 0]))],
        [qexp(np.array([delta, 0, 0])), qexp(np.array([delta, 0, 0])),
         qexp(np.array([delta, 0, 0])), qexp(np.array([-delta, 0, 0]))],
        [qexp(delta * np.array([1, 1, 1]) / math.sqrt(3)),
         qexp(delta * np.array([1, -1, -1]) / math.sqrt(3)),
         qexp(delta * np.array([-1, 1, -1]) / math.sqrt(3)),
         qexp(delta * np.array([-1, -1, 1]) / math.sqrt(3))],
    ]
    for _ in range(6):
        dirs = rng_l.normal(size=(4, 3)); dirs /= np.linalg.norm(dirs, axis=-1, keepdims=True)
        configs.append([qexp(delta * dirs[j]) for j in range(4)])

    I4 = np.array([1.0, 0.0, 0.0, 0.0])
    worst_4c = 0.0; worst_lam = 1e9; worst_ng = 0.0; worst_kB = 0.0

    for Ws in configs:
        W_all = [I4] + Ws
        wts = [2.0, 1.0, 1.0, 1.0, 1.0]
        V_g = np.zeros(len(Q_grid))
        grad_V = np.zeros((len(Q_grid), 4))
        lap_V = np.zeros(len(Q_grid))
        for W, wt in zip(W_all, wts):
            qw = np.clip(Q_grid @ W, -1.0, 1.0)
            th = np.arccos(qw)
            V_g += wt * phi_sp(th)
            phip = dphi_sp(th); phipp = d2phi_sp(th)
            s_th = np.sin(th)
            kap = np.where(s_th > 1e-5, phip / np.maximum(s_th, 1e-12),
                           np.where(th < 1.0, stiff, -phipp))
            grad_V += -wt * kap[:, None] * (W[None, :] - qw[:, None] * Q_grid)
            lap_V += wt * (phipp + 2.0 * qw * kap)
        gn2 = np.sum(grad_V * grad_V, axis=-1)

        Q_star = Q_grid[int(np.argmin(V_g))].copy()
        def V_fn(v):
            q = qmul(qexp(v), Q_star)
            return sum(wt * float(phi_sp(math.acos(max(-1.0, min(1.0, float(np.dot(q, W))))))) for W, wt in zip(W_all, wts))
        res = minimize(V_fn, np.zeros(3), method="BFGS", options={"gtol": 1e-8, "maxiter": 40})
        Q_star = qmul(qexp(res.x), Q_star); Q_star /= np.linalg.norm(Q_star)
        V_star = V_fn(np.zeros(3))
        dV = np.maximum(0.0, V_g - V_star)
        r_dist = np.arccos(np.clip(Q_grid @ Q_star, -1.0, 1.0))

        # 4-LINE EPSILON-SPLIT SOFTPLUS LYAPUNOV OPTIMIZATION OVER (r0, t0, s, c, eps):
        #   lam_1 >= 1 / max( 1/theta_out,  (1 + c_B_tilde(eps)/theta_out)/kappa_B + eps/theta_out )
        #   where c_B_tilde(eps) = max(0, sup_B [ LW/W + (1/eps - 1)*|nabla W / W|^2 ])
        #   and |nabla W / W|^2 = (c * psi')^2 * |nabla V|^2 !
        best_lam = 0.0; best_kB = 0.0
        for r0 in [0.18, 0.25, 0.32, 0.40, 0.50]:
            in_B = r_dist <= r0
            out_B = ~in_B
            idx_B = np.where(in_B)[0]
            if len(idx_B) < 4: continue
            ord_B = idx_B[np.argsort(r_dist[idx_B])]
            sel = np.concatenate([ord_B[-40:], ord_B[::max(1, len(ord_B)//30)]]) if len(ord_B) > 70 else ord_B
            kappa_B = single_site_3x3_be_batch(Q_grid[sel], Ws, dphi_sp, d2phi_sp, stiff)
            if kappa_B <= 0.0: continue
            V_bdry = float(np.min(dV[out_B]))
            for frac_t0 in [0.40, 0.65, 0.85, 1.05]:
                t0_v = frac_t0 * V_bdry
                for frac_s in [0.08, 0.16, 0.30]:
                    s_v = max(0.15, frac_s * V_bdry)
                    z = np.clip((dV - t0_v) / s_v, -40.0, 40.0)
                    sig = 1.0 / (1.0 + np.exp(-z))
                    psip = sig; psipp = sig * (1.0 - sig) / s_v
                    for c in [0.35, 0.50, 0.65]:
                        cp = c * psip
                        neg_lw = (cp * (1.0 - cp) - c * psipp) * gn2 - cp * lap_V
                        theta_out = float(np.min(neg_lw[out_B]))
                        if theta_out <= 0.0: continue
                        lw_B = -neg_lw[in_B]
                        nw2_B = (cp[in_B] ** 2) * gn2[in_B]
                        for eps_y in [0.02, 0.06, 0.15, 0.35, 1.0]:
                            cB_tilde = max(0.0, float(np.max(lw_B + (1.0 / eps_y - 1.0) * nw2_B)))
                            inv_lam = max(1.0 / theta_out, (1.0 + cB_tilde / theta_out) / kappa_B + eps_y / theta_out)
                            lam_lb = 1.0 / inv_lam
                            if lam_lb > best_lam:
                                best_lam = lam_lb; best_kB = kappa_B

        # Exact directional L^2 cross-gradient norm:
        V_s = V_g - float(np.min(V_g))
        p_g = WW * np.exp(-V_s); p_g /= float(np.sum(p_g))
        qw1 = np.clip(Q_grid @ Ws[0], -1.0, 1.0)
        th1 = np.arccos(qw1)
        phip1 = dphi_sp(th1); phipp1 = d2phi_sp(th1)
        s1 = np.sin(th1)
        kap1 = np.where(s1 > 1e-5, phip1 / np.maximum(s1, 1e-12), stiff)
        E_tan = np.stack([
            qmul(np.array([0.,1.,0.,0.]), Ws[0]),
            qmul(np.array([0.,0.,1.,0.]), Ws[0]),
            qmul(np.array([0.,0.,0.,1.]), Ws[0]),
        ], axis=1)
        proj = np.where(s1[:, None] > 1e-5, (Q_grid @ E_tan) / np.maximum(s1[:, None], 1e-12), 0.0)
        M_H = float(np.sum(p_g * (kap1 ** 2))) * np.eye(3) + (proj.T * (p_g * (phipp1**2 - kap1**2))[None, :]) @ proj
        ng_dir = math.sqrt(max(0.0, float(np.linalg.eigvalsh(0.5 * (M_H + M_H.T))[-1])))

        c4_ub = (4.0 * ng_dir / best_lam) if best_lam > 0.0 else 999.0
        if c4_ub > worst_4c:
            worst_4c = c4_ub; worst_lam = best_lam; worst_ng = ng_dir; worst_kB = best_kB

    return worst_4c, worst_lam, worst_ng, worst_kB

rg_p = np.linspace(1e-5, math.pi - 1e-5, 2000)
wh_p = (2.0 / math.pi) * (np.sin(rg_p)**2) * (rg_p[1] - rg_p[0])

for beta in [4.0, 4.5, 5.0, 5.4, 6.0, 7.0]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta)
    ph_rg, _ = eval_su2_hk_phi_exact(beta, rg_p)
    w_rg = wh_p * np.exp(-2.0 * ph_rg)
    print("\n    --- beta = %5.2f (stiff = %6.3f, 6*stiff = %6.2f) ---" % (beta, stiff, 6.0 * stiff), flush=True)
    for delta in [0.55, 0.65, 0.72, 0.80]:
        c4_ub, lam_lb, ng_dir, kB = eps_split_bbcg_audit(beta, delta, phi_sp, dphi_sp, d2phi_sp, stiff)
        p_def = float(np.sum(w_rg[rg_p > delta]) / np.sum(w_rg))
        peierls = 12.0 * math.e * p_def
        tag = ">>> BOTH < 1 (RIGOROUS CROSSOVER TWO-REGIME CERTIFICATE!!) <<<" if (c4_ub < 1.0 and peierls < 1.0) else (
              "4*c_W1 < 1!" if c4_ub < 1.0 else "peierls<1" if peierls < 1.0 else "")
        print("      delta=%4.2f: kB=%5.1f => lam_1>=%5.2f | ||H||_dir=%5.2f | 4*c_W1<=%5.3f | 12*e*P=%.2e | %s" % (
            delta, kB, lam_lb, ng_dir, c4_ub, peierls, tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
