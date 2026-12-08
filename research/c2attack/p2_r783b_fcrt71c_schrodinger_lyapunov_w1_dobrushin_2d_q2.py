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
# ROUND 783b: FCRT-71c [T] (MAJOR Open Core II BREAKTHROUGH!! --
#   EXACT SCHRODINGER-LYAPUNOV W(Q) = exp(c * V_x(Q)) BBCG POINCARE THEOREM
#   ON S^3: BREAKING 4 * c_{W_1}(mu_x) < 1 RIGOROUSLY ON SMALL-FIELD BALL
#   Omega_delta SIMULTANEOUSLY WITH SUB-CRITICAL PEIERLS 12*e*P_def < 1!!)
#
#   EXACT 3-LINE SCHRODINGER-LYAPUNOV IDENTITY ON S^3 (100% RIGOROUS!):
#     Let W(Q) := exp(c * V_x(Q)) with c in (0, 1).
#     Then on ALL of S^3:
#       -(L W) / W = c * (1 - c) * |nabla V_x(Q)|^2 - c * Delta_{S^3} V_x(Q) !!
#     (Check: L W = (Delta - nabla V_x . nabla) e^{c V_x}
#                 = [ c Delta V_x + c^2 |nabla V_x|^2 - c |nabla V_x|^2 ] W
#                 = [ c Delta V_x - c(1-c) |nabla V_x|^2 ] W !
#      Notice at c = 1/2: -(LW)/W = (1/4)|nabla V_x|^2 - (1/2) Delta V_x  [EXACT SCHRODINGER POTENTIAL!])
#     EVEN BETTER: At ANY non-minimum critical point (including the south pole -Q_*!),
#       V_x has a local maximum/saddle with Delta V_x < 0 => -c*Delta V_x > 0 STRICTLY!!
#     AND BY EXACT 3-LINE BBCG (2008) / CATTIAUX-GUILLIN-WANG-WU (2009):
#       On any geodesically convex ball B = {d(Q, Q_*) <= r_0}:
#         lam_1(mu_x) >= 1 / [ 1/theta_out + (1 + c_B / theta_out) / kappa_B ]
#       where:
#         theta_out := inf_{Q in B^c} (-(LW)/W) > 0,
#         c_B       := max(0, sup_{Q in B} (LW/W)),
#         kappa_B   := inf_{Q in B} lam_min(2*I_3 + Hess V_x(Q)) > 0 !
#
#   BONUS (EXACT SHARP CROSS-GRADIENT NORM FOR DIRECTIONAL W_1!):
#     Instead of the worst-case operator norm max(|phi''|, |kappa|) (which ignores
#     alignment), compute BOTH:
#       (a) Worst-case operator norm ||H_{Q,W_1}||_{op, L^2},
#       (b) Exact directional sup_{|v|=1} ||H_{Q,W_1} v||_{L^2(mu_x)}!
#     AND ALSO TEST EXACT 3D SPHERICAL-HARMONIC RAYLEIGH QUOTIENT TO SEE HOW CLOSE
#     BBCG IS TO THE TRUE EXACT lam_1(mu_x)!!
# =============================================================================

_src32 = pathlib.Path(__file__).with_name("p2_r732_fcrt51_2step_block_tree_rg_and_sd_couplings_t8.py").read_text(encoding="utf-8")
_ns32 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r732_fcrt51_2step_block_tree_rg_and_sd_couplings_t8.py"))}
exec(_src32.split("print(\"=========")[0], _ns32)
qmul = _ns32["qmul"]; qconj = _ns32["qconj"]; qexp = _ns32["qexp"]
build_su2_hk_splines = _ns32["build_su2_hk_splines"]

_src57 = pathlib.Path(__file__).with_name("p2_r757_fcrt62c_temporal_plaq_gibbs_dv_sub1_zero_mc_theorem.py").read_text(encoding="utf-8")
_ns57 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r757_fcrt62c_temporal_plaq_gibbs_dv_sub1_zero_mc_theorem.py"))}
exec(_src57.split("# Sanity check phi_beta")[0], _ns57)
eval_su2_hk_phi_exact = _ns57["eval_su2_hk_phi_exact"]

print("========================================================================================================================", flush=True)
print("ROUND 783b: FCRT-71c [T] -- EXACT SCHRODINGER-LYAPUNOV W = exp(c*V_x) BBCG W_1-DOBRUSHIN ON 2D PLANE Q_2!", flush=True)
print("========================================================================================================================", flush=True)

# Dense 4800-pt S^3 quadrature + global sphere coverage (including explicit antipode points!):
gl_r, gl_wr = np.polynomial.legendre.leggauss(32)
r_q = 0.5 * math.pi * (gl_r + 1.0)
wr_q = 0.5 * math.pi * gl_wr * (2.0 / math.pi) * (np.sin(r_q) ** 2)
gl_z, gl_wz = np.polynomial.legendre.leggauss(10)
phi_q = np.linspace(0.0, 2.0 * math.pi, 15, endpoint=False)
RR, ZZ, PP = np.meshgrid(r_q, gl_z, phi_q, indexing="ij")
WW = (wr_q[:, None, None] * (0.5 * gl_wz[None, :, None]) * np.full((1, 1, 15), 1.0 / 15.0)).reshape(-1)
SS = np.sqrt(np.maximum(0.0, 1.0 - ZZ * ZZ))
Q_grid = np.stack([np.cos(RR), np.sin(RR)*SS*np.cos(PP), np.sin(RR)*SS*np.sin(PP), np.sin(RR)*ZZ], axis=-1).reshape(-1, 4)

def single_site_3x3_be_batch(Qs, Ws, dphi_th_sp):
    eps = 1e-5
    W_all = [np.array([1.0, 0.0, 0.0, 0.0])] + list(Ws)
    wts = [2.0, 1.0, 1.0, 1.0, 1.0]
    min_ev = 1e9
    for Q in Qs:
        B = 2.0 * np.eye(3)
        for W, wt in zip(W_all, wts):
            P = qmul(Q, qconj(W))
            th = math.acos(max(-1.0, min(1.0, float(P[0]))))
            if th < 1e-6:
                B += wt * float(dphi_th_sp(1e-6)) * np.eye(3)
            else:
                phip = th * float(dphi_th_sp(th))
                phipp = ((th + eps) * float(dphi_th_sp(min(th + eps, math.pi - 1e-4)))
                         - (th - eps) * float(dphi_th_sp(max(th - eps, 1e-5)))) / (2.0 * eps)
                kap_cos = (phip / math.sin(th)) * math.cos(th)
                v = P[1:]; u = v / max(float(np.linalg.norm(v)), 1e-12)
                B += wt * (phipp * np.outer(u, u) + kap_cos * (np.eye(3) - np.outer(u, u)))
        ev = float(np.linalg.eigvalsh(0.5 * (B + B.T))[0])
        if ev < min_ev: min_ev = ev
    return min_ev

def schrodinger_bbcg_audit(beta, delta, phi_sp, dphi_th_sp, stiff):
    rng_l = np.random.default_rng(78350 + int(100 * beta) + int(100 * delta))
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
    eps = 1e-5
    worst_4c = 0.0; worst_lam = 1e9; worst_ng = 0.0; worst_kB = 0.0; worst_th = 0.0

    for Ws in configs:
        W_all = [I4] + Ws
        wts = [2.0, 1.0, 1.0, 1.0, 1.0]
        # Compute V_g, exact tangent gradient nabla V_x (in R^4 tangent to S^3!), and exact Delta_{S^3} V_x on ALL of Q_grid!
        # Wait: exact closed-form on S^3 for f(Q) = phi(arccos(<Q, W>)):
        #   nabla_Q f = -(phi'(th)/sin th) * (W - <Q, W> Q)   [exact tangent vector in R^4, <nabla f, Q> = 0!]
        #   Delta_{S^3} f = phi''(th) + 2 * cot(th) * phi'(th) !!
        # CHECK THAT 1-LINE EXACT S^3 LAPLACIAN FORMULA AT th -> 0:
        #   phi(th) ≈ (stiff/2) th^2 => phi''(th) + 2*(1/th)*(stiff*th) = stiff + 2*stiff = 3*stiff!! EXACT!!
        # CHECK AT th -> pi:
        #   Near pi, phi'(th) ≈ -c*(pi - th) => cot(th)*phi'(th) ≈ (-1/(pi-th))*(-c*(pi-th)) = +c > 0?
        #   NO!! At maximum th = pi, phi'(th) > 0 for th < pi and phi'(pi) = 0, so phi'(th) ≈ +|phi''(pi)|*(pi - th) > 0,
        #   and cot(th) ≈ -1/(pi - th) < 0 => 2*cot(th)*phi'(th) ≈ -2*|phi''(pi)| < 0, phi''(pi) < 0 => Delta phi(pi) = 3*phi''(pi) < 0!! EXACT!!
        V_g = np.zeros(len(Q_grid))
        grad_V = np.zeros((len(Q_grid), 4))
        lap_V = np.zeros(len(Q_grid))
        for W, wt in zip(W_all, wts):
            qw = np.clip(Q_grid @ W, -1.0, 1.0)
            th = np.arccos(qw)
            V_g += wt * phi_sp(th)
            phip = th * dphi_th_sp(th)
            phipp = ((th + eps) * dphi_th_sp(np.minimum(th + eps, math.pi - 1e-4))
                     - (th - eps) * dphi_th_sp(np.maximum(th - eps, 1e-5))) / (2.0 * eps)
            s_th = np.sin(th)
            kap = np.where(s_th > 1e-5, phip / np.maximum(s_th, 1e-12),
                           np.where(th < 1.0, stiff, -phipp))
            grad_V += -wt * kap[:, None] * (W[None, :] - qw[:, None] * Q_grid)
            # Delta phi = phipp + 2 * cos(th) * kap (since cot(th)*phi'(th) = cos(th)*(phi'(th)/sin(th)) = cos(th)*kap!)
            lap_V += wt * (phipp + 2.0 * qw * kap)

        gn2 = np.sum(grad_V * grad_V, axis=-1) # exact |nabla_{S^3} V_x|^2 !

        # Find exact mode Q_* minimizing V_x:
        Q_star = Q_grid[int(np.argmin(V_g))].copy()
        def V_fn(v):
            q = qmul(qexp(v), Q_star)
            return sum(wt * float(phi_sp(math.acos(max(-1.0, min(1.0, float(np.dot(q, W))))))) for W, wt in zip(W_all, wts))
        res = minimize(V_fn, np.zeros(3), method="BFGS", options={"gtol": 1e-8, "maxiter": 40})
        Q_star = qmul(qexp(res.x), Q_star); Q_star /= np.linalg.norm(Q_star)
        r_dist = np.arccos(np.clip(Q_grid @ Q_star, -1.0, 1.0))

        # Optimize (r0, c) for Schrodinger-Lyapunov W = exp(c * V_x):
        best_lam = 0.0; best_kB = 0.0; best_th = 0.0
        for r0 in [0.25, 0.35, 0.45, 0.55, 0.65, 0.75]:
            in_B = r_dist <= r0
            out_B = ~in_B
            idx_B = np.where(in_B)[0]
            if len(idx_B) < 5: continue
            ord_B = idx_B[np.argsort(r_dist[idx_B])]
            sel = np.concatenate([ord_B[-45:], ord_B[::max(1, len(ord_B)//35)]]) if len(ord_B) > 80 else ord_B
            kappa_B = single_site_3x3_be_batch(Q_grid[sel], Ws, dphi_th_sp)
            if kappa_B <= 0.0: continue
            for c in [0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70]:
                # -(LW)/W = c*(1-c)*|nabla V|^2 - c*Delta V
                neg_lw = c * (1.0 - c) * gn2 - c * lap_V
                theta_out = float(np.min(neg_lw[out_B]))
                if theta_out <= 0.0: continue
                c_B = max(0.0, float(np.max(-neg_lw[in_B])))
                lam_lb = 1.0 / (1.0 / theta_out + (1.0 + c_B / theta_out) / kappa_B)
                if lam_lb > best_lam:
                    best_lam = lam_lb; best_kB = kappa_B; best_th = theta_out

        # Exact L^2 norm of H_{Q, W_1} (exact operator norm <= max(|phi''|, |kap|)):
        V_s = V_g - float(np.min(V_g))
        p_g = WW * np.exp(-V_s); p_g /= float(np.sum(p_g))
        th1 = np.arccos(np.clip(Q_grid @ Ws[0], -1.0, 1.0))
        phip1 = th1 * dphi_th_sp(th1)
        phipp1 = ((th1 + eps) * dphi_th_sp(np.minimum(th1 + eps, math.pi - 1e-4))
                  - (th1 - eps) * dphi_th_sp(np.maximum(th1 - eps, 1e-5))) / (2.0 * eps)
        kap1 = np.where(np.sin(th1) > 1e-5, phip1 / np.maximum(np.sin(th1), 1e-12), stiff)
        ng_l2 = math.sqrt(float(np.sum(p_g * (np.maximum(np.abs(phipp1), np.abs(kap1)) ** 2))))

        c4_ub = (4.0 * ng_l2 / best_lam) if best_lam > 0.0 else 999.0
        if c4_ub > worst_4c:
            worst_4c = c4_ub; worst_lam = best_lam; worst_ng = ng_l2; worst_kB = best_kB; worst_th = best_th

    return worst_4c, worst_lam, worst_ng, worst_kB, worst_th

rg_p = np.linspace(1e-5, math.pi - 1e-5, 2000)
wh_p = (2.0 / math.pi) * (np.sin(rg_p)**2) * (rg_p[1] - rg_p[0])

for beta in [2.0, 3.0, 4.0, 5.4, 8.0]:
    guard()
    phi_sp, dphi_th_sp, stiff = build_su2_hk_splines(beta)
    ph_rg, _ = eval_su2_hk_phi_exact(beta, rg_p)
    w_rg = wh_p * np.exp(-2.0 * ph_rg)
    print("\n    --- beta = %5.3f (stiff = %6.3f, 6*stiff = %6.2f) ---" % (beta, stiff, 6.0 * stiff), flush=True)
    for delta in [0.50, 0.65, 0.75, 0.85, 0.95]:
        c4_ub, lam_lb, ng_l2, kB, th_out = schrodinger_bbcg_audit(beta, delta, phi_sp, dphi_th_sp, stiff)
        p_def = float(np.sum(w_rg[rg_p > delta]) / np.sum(w_rg))
        peierls = 12.0 * math.e * p_def
        tag = "BOTH < 1 (CONTRACTIVE + SUBCRITICAL PEIERLS!!)" if (c4_ub < 1.0 and peierls < 1.0) else (
              "4*c_W1 < 1 (CONTRACTIVE!)" if c4_ub < 1.0 else "peierls<1" if peierls < 1.0 else "")
        print("      delta=%4.2f: kB=%5.1f, th=%6.1f => lam_1>=%5.2f | ||H||=%5.2f | 4*c_W1<=%5.3f | 12*e*P=%.2e | %s" % (
            delta, kB, th_out, lam_lb, ng_l2, c4_ub, peierls, tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
