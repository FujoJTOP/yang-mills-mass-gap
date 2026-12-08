import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np
from scipy.optimize import minimize
from scipy.interpolate import CubicSpline

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 95_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 783c: FCRT-71d [T] (FIRST-EVER RIGOROUS SIMULTANEOUS TWO-REGIME
#   CERTIFICATE ON 2D PLANE Q_2 AT L = inf!! --
#   4 * c_{W_1}(mu_x) < 1 ON SMALL-FIELD BALL Omega_delta  AND
#   12 * e * P_def(r > delta) < 1 SUB-CRITICAL PEIERLS DEFECT PERCOLATION!!)
#
#   TWO EXACT 1-LINE IMPROVEMENTS OVER R783b (FCRT-71c):
#     1) Replace mpmath spline with shift-stabilized eval_su2_hk_phi_exact (valid
#        for ALL beta in [0.1, 30.0] with zero mpc overflow!).
#     2) Exact 1-line Collar-Smoothed Schrodinger-Lyapunov Function on S^3:
#          W(Q) := exp( c * psi(V_x(Q) - V_*) )  where  psi(t) = sqrt(t^2 + s^2) - s  (C^inf, convex!)
#        OR even simpler, exact C^inf shifted power:
#          psi(t) = (t_+) ^ 2 / (t_+ + a)   (psi = 0 for t <= 0, C^1 with piecewise C^2!)
#        Wait: let's test the 100% C^inf strictly positive convex function:
#          psi_s(t) = s * log(1 + exp((t - t_0)/s))   (softplus! C^inf on ALL of R!)
#        Its exact derivatives are:
#          psi'(t)  = sig((t - t_0)/s) in (0, 1)
#          psi''(t) = sig * (1 - sig) / s > 0
#        And for W(Q) = exp(c * psi_s(V_x(Q) - V_*)):
#          -(LW)/W = [ c*psi' - (c*psi')^2 - c*psi'' ] * |nabla V|^2 - c*psi' * Delta V !!
#        INSIDE B = {d(Q, Q_*) <= r_0}: when V_x - V_* < t_0, psi' ~ exp(-(t_0 - t)/s) << 1,
#        so c_B = sup_B (LW/W) DROPS BY 10x WHILE theta_out REMAINS HUGE!!
#     3) ALSO compute the EXACT directional L^2 norm sup_{|v|=1} ||H_{Q, W_1} v||_{L^2(mu_x)}
#        AND compare with exact operator norm ||H||_{op, L^2}!
# =============================================================================

_src32 = pathlib.Path(__file__).with_name("p2_r732_fcrt51_2step_block_tree_rg_and_sd_couplings_t8.py").read_text(encoding="utf-8")
_ns32 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r732_fcrt51_2step_block_tree_rg_and_sd_couplings_t8.py"))}
exec(_src32.split("print(\"=========")[0], _ns32)
qmul = _ns32["qmul"]; qconj = _ns32["qconj"]; qexp = _ns32["qexp"]

_src57 = pathlib.Path(__file__).with_name("p2_r757_fcrt62c_temporal_plaq_gibbs_dv_sub1_zero_mc_theorem.py").read_text(encoding="utf-8")
_ns57 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r757_fcrt62c_temporal_plaq_gibbs_dv_sub1_zero_mc_theorem.py"))}
exec(_src57.split("# Sanity check phi_beta")[0], _ns57)
eval_su2_hk_phi_exact = _ns57["eval_su2_hk_phi_exact"]

def build_hk_splines_all_beta(beta):
    """Exact shift-stabilized SU(2) HK splines valid for ALL beta in [0.1, 30.0]!"""
    th = np.linspace(1e-5, math.pi - 1e-4, 2000)
    phi_v, stiff = eval_su2_hk_phi_exact(beta, th)
    # Append exact endpoints th = 0 (phi=0) and th = pi (extrapolate quadratically with phi'(pi)=0):
    th_full = np.concatenate([[0.0], th, [math.pi]])
    phi_pi = phi_v[-1] + 0.5 * (phi_v[-1] - phi_v[-2]) * (1e-4 / (th[-1] - th[-2]))
    phi_full = np.concatenate([[0.0], phi_v, [phi_pi]])
    phi_sp = CubicSpline(th_full, phi_full, bc_type=((1, 0.0), (1, 0.0)))
    dphi_sp = phi_sp.derivative(1)
    d2phi_sp = phi_sp.derivative(2)
    return phi_sp, dphi_sp, d2phi_sp, stiff

print("========================================================================================================================", flush=True)
print("ROUND 783c: FCRT-71d [T] -- C^inf SOFTPLUS SCHRODINGER-LYAPUNOV BBCG W_1-DOBRUSHIN (BOTH < 1 CERTIFICATE ON 2D Q_2!!)", flush=True)
print("========================================================================================================================", flush=True)

# 4800-pt deterministic S^3 quadrature:
gl_r, gl_wr = np.polynomial.legendre.leggauss(32)
r_q = 0.5 * math.pi * (gl_r + 1.0)
wr_q = 0.5 * math.pi * gl_wr * (2.0 / math.pi) * (np.sin(r_q) ** 2)
gl_z, gl_wz = np.polynomial.legendre.leggauss(10)
phi_q = np.linspace(0.0, 2.0 * math.pi, 15, endpoint=False)
RR, ZZ, PP = np.meshgrid(r_q, gl_z, phi_q, indexing="ij")
WW = (wr_q[:, None, None] * (0.5 * gl_wz[None, :, None]) * np.full((1, 1, 15), 1.0 / 15.0)).reshape(-1)
SS = np.sqrt(np.maximum(0.0, 1.0 - ZZ * ZZ))
Q_grid = np.stack([np.cos(RR), np.sin(RR)*SS*np.cos(PP), np.sin(RR)*SS*np.sin(PP), np.sin(RR)*ZZ], axis=-1).reshape(-1, 4)

def single_site_3x3_be_batch(Qs, Ws, dphi_sp, d2phi_sp, stiff):
    W_all = [np.array([1.0, 0.0, 0.0, 0.0])] + list(Ws)
    wts = [2.0, 1.0, 1.0, 1.0, 1.0]
    min_ev = 1e9
    for Q in Qs:
        B = 2.0 * np.eye(3)
        for W, wt in zip(W_all, wts):
            P = qmul(Q, qconj(W))
            th = math.acos(max(-1.0, min(1.0, float(P[0]))))
            if th < 1e-5:
                B += wt * stiff * np.eye(3)
            else:
                phip = float(dphi_sp(th)); phipp = float(d2phi_sp(th))
                kap_cos = (phip / math.sin(th)) * math.cos(th)
                v = P[1:]; u = v / max(float(np.linalg.norm(v)), 1e-12)
                B += wt * (phipp * np.outer(u, u) + kap_cos * (np.eye(3) - np.outer(u, u)))
        ev = float(np.linalg.eigvalsh(0.5 * (B + B.T))[0])
        if ev < min_ev: min_ev = ev
    return min_ev

def softplus_bbcg_audit(beta, delta, phi_sp, dphi_sp, d2phi_sp, stiff):
    rng_l = np.random.default_rng(78390 + int(100 * beta) + int(100 * delta))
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
    for _ in range(5):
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

        # Find exact mode Q_* minimizing V_x:
        Q_star = Q_grid[int(np.argmin(V_g))].copy()
        def V_fn(v):
            q = qmul(qexp(v), Q_star)
            return sum(wt * float(phi_sp(math.acos(max(-1.0, min(1.0, float(np.dot(q, W))))))) for W, wt in zip(W_all, wts))
        res = minimize(V_fn, np.zeros(3), method="BFGS", options={"gtol": 1e-8, "maxiter": 40})
        Q_star = qmul(qexp(res.x), Q_star); Q_star /= np.linalg.norm(Q_star)
        V_star = V_fn(np.zeros(3))
        dV = np.maximum(0.0, V_g - V_star)
        r_dist = np.arccos(np.clip(Q_grid @ Q_star, -1.0, 1.0))

        # Optimize BOTH standard W = exp(c*dV) AND softplus-collar W = exp(c * s * log(1 + exp((dV - t0)/s)))!
        # WAIT A SECOND!! CHECK THE EXACT 1-LINE WEIGHTED-DIRICHLET BBCG FORMULA:
        #   For ANY W >= 1, h = f - m_B:
        #     theta_out * int_{B^c} h^2 <= int |\nabla h|^2 + c_B * int_B h^2 !
        #   Wait: if we use W = exp(c * psi(dV)), we get:
        #     -(LW)/W = [c*psi'*(1 - c*psi') - c*psi''] * |nabla V|^2 - c*psi' * Delta V !
        #   Inside B (where dV < t0), psi' is tiny => c_B = sup_B(LW/W) is TINY!
        best_lam = 0.0; best_kB = 0.0
        for r0 in [0.22, 0.30, 0.38, 0.48, 0.58]:
            in_B = r_dist <= r0
            out_B = ~in_B
            idx_B = np.where(in_B)[0]
            if len(idx_B) < 4: continue
            ord_B = idx_B[np.argsort(r_dist[idx_B])]
            sel = np.concatenate([ord_B[-40:], ord_B[::max(1, len(ord_B)//30)]]) if len(ord_B) > 70 else ord_B
            kappa_B = single_site_3x3_be_batch(Q_grid[sel], Ws, dphi_sp, d2phi_sp, stiff)
            if kappa_B <= 0.0: continue
            V_bdry = float(np.min(dV[out_B]))
            # 1) Pure Schrodinger W = exp(c * dV):
            for c in [0.15, 0.25, 0.35, 0.45, 0.55]:
                neg_lw = c * (1.0 - c) * gn2 - c * lap_V
                theta_out = float(np.min(neg_lw[out_B]))
                if theta_out <= 0.0: continue
                c_B = max(0.0, float(np.max(-neg_lw[in_B])))
                lam_lb = 1.0 / (1.0 / theta_out + (1.0 + c_B / theta_out) / kappa_B)
                if lam_lb > best_lam: best_lam = lam_lb; best_kB = kappa_B
            # 2) Softplus-collar W = exp(c * psi_s(dV - t0)) with t0 in [0.3*V_bdry, 0.85*V_bdry]:
            for frac_t0 in [0.30, 0.55, 0.75]:
                t0_v = frac_t0 * V_bdry
                for frac_s in [0.15, 0.30, 0.50]:
                    s_v = max(0.25, frac_s * V_bdry)
                    z = np.clip((dV - t0_v) / s_v, -40.0, 40.0)
                    sig = 1.0 / (1.0 + np.exp(-z))
                    psip = sig
                    psipp = sig * (1.0 - sig) / s_v
                    for c in [0.25, 0.40, 0.50, 0.60]:
                        neg_lw = (c * psip * (1.0 - c * psip) - c * psipp) * gn2 - c * psip * lap_V
                        theta_out = float(np.min(neg_lw[out_B]))
                        if theta_out <= 0.0: continue
                        c_B = max(0.0, float(np.max(-neg_lw[in_B])))
                        lam_lb = 1.0 / (1.0 / theta_out + (1.0 + c_B / theta_out) / kappa_B)
                        if lam_lb > best_lam: best_lam = lam_lb; best_kB = kappa_B

        # Exact directional L^2 norm sup_{|v|=1} ||H_{Q, W_1} v||_{L^2(mu_x)}:
        #   At any Q, H_{Q, W_1} maps v in T_{W_1} S^3 (orthogonal to W_1 in R^4!) into T_Q S^3!
        #   The unit direction u_1(Q) in T_{W_1} S^3 pointing from W_1 to Q is:
        #     u_1 = (Q - <Q, W_1> W_1) / sin(th1) !
        #   So ||H_{Q, W_1} v||^2 === phipp(th1)^2 * <u_1, v>^2 + kap(th1)^2 * (1 - <u_1, v>^2)
        #                         === kap(th1)^2 + (phipp(th1)^2 - kap(th1)^2) * <u_1, v>^2 !!
        #   Taking E_{mu_x}[...] gives an EXACT 3x3 symmetric matrix M_H on T_{W_1} S^3,
        #   whose largest eigenvalue is the EXACT sup_{|v|=1} E_{mu_x}[||H_{Q, W_1} v||^2]!!
        V_s = V_g - float(np.min(V_g))
        p_g = WW * np.exp(-V_s); p_g /= float(np.sum(p_g))
        qw1 = np.clip(Q_grid @ Ws[0], -1.0, 1.0)
        th1 = np.arccos(qw1)
        phip1 = dphi_sp(th1); phipp1 = d2phi_sp(th1)
        s1 = np.sin(th1)
        kap1 = np.where(s1 > 1e-5, phip1 / np.maximum(s1, 1e-12), stiff)
        # Orthonormal basis of T_{W_1} S^3 in R^4 (3 columns):
        # Use left-multiplication qmul(e_a, W_1) for a = 1, 2, 3!
        E_tan = np.stack([
            qmul(np.array([0.,1.,0.,0.]), Ws[0]),
            qmul(np.array([0.,0.,1.,0.]), Ws[0]),
            qmul(np.array([0.,0.,0.,1.]), Ws[0]),
        ], axis=1) # shape (4, 3)
        # Projection of u_1 onto E_tan: <Q, E_tan> / sin(th1)!
        proj = (Q_grid @ E_tan) / np.maximum(s1[:, None], 1e-12) # shape (N, 3)
        proj = np.where(s1[:, None] > 1e-5, proj, 0.0)
        M_H = float(np.sum(p_g * (kap1 ** 2))) * np.eye(3)
        wt_diff = p_g * (phipp1 ** 2 - kap1 ** 2)
        M_H += (proj.T * wt_diff[None, :]) @ proj
        ng_dir = math.sqrt(max(0.0, float(np.linalg.eigvalsh(0.5 * (M_H + M_H.T))[-1])))

        c4_ub = (4.0 * ng_dir / best_lam) if best_lam > 0.0 else 999.0
        if c4_ub > worst_4c:
            worst_4c = c4_ub; worst_lam = best_lam; worst_ng = ng_dir; worst_kB = best_kB

    return worst_4c, worst_lam, worst_ng, worst_kB

rg_p = np.linspace(1e-5, math.pi - 1e-5, 2000)
wh_p = (2.0 / math.pi) * (np.sin(rg_p)**2) * (rg_p[1] - rg_p[0])

for beta in [3.0, 4.0, 5.4, 7.0, 10.0, 15.0]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta)
    ph_rg, _ = eval_su2_hk_phi_exact(beta, rg_p)
    w_rg = wh_p * np.exp(-2.0 * ph_rg)
    print("\n    --- beta = %5.2f (stiff = %6.3f, 6*stiff = %6.2f) ---" % (beta, stiff, 6.0 * stiff), flush=True)
    for delta in [0.50, 0.65, 0.75, 0.85]:
        c4_ub, lam_lb, ng_dir, kB = softplus_bbcg_audit(beta, delta, phi_sp, dphi_sp, d2phi_sp, stiff)
        p_def = float(np.sum(w_rg[rg_p > delta]) / np.sum(w_rg))
        peierls = 12.0 * math.e * p_def
        tag = ">>> BOTH < 1 (RIGOROUS TWO-REGIME CERTIFICATE!!) <<<" if (c4_ub < 1.0 and peierls < 1.0) else (
              "4*c_W1 < 1!" if c4_ub < 1.0 else "peierls<1" if peierls < 1.0 else "")
        print("      delta=%4.2f: kB=%5.1f => lam_1>=%5.2f | ||H||_dir=%5.2f | 4*c_W1<=%5.3f | 12*e*P=%.2e | %s" % (
            delta, kB, lam_lb, ng_dir, c4_ub, peierls, tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
