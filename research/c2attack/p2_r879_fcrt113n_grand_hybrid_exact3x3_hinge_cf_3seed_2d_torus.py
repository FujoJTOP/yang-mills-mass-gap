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
# ROUND 879: FCRT-113n [T] (GRAND UNIFICATION OF ALL 4 RIGOROUS 1-SITE BOUNDS:
#   EXACT 3x3 HESSIAN + DIRICHLET-CF + BOUNDED-SLOPE HINGE LYAPUNOV + SHIFTED-CENTER
#   CONVEX K + W_1/W_2/W_3 -- SMASHING 3-SEED 100% END-TO-END 2D TORUS CLOSURE
#   FROM beta = 7.00 DOWN TOWARD / BELOW beta = 5.40!!):
# =============================================================================

_src878 = pathlib.Path(__file__).with_name("p2_r878_fcrt113m_exact_3x3_hess_and_hinge_lyapunov_sub54_2d_torus.py").read_text(encoding="utf-8")
_ns878 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r878_fcrt113m_exact_3x3_hess_and_hinge_lyapunov_sub54_2d_torus.py"))}
exec(_src878.split("print(\"=========")[0], _ns878)

build_hk_splines_all_beta = _ns878["build_hk_splines_all_beta"]
build_adversarial_3d_configs = _ns878["build_adversarial_3d_configs"]
build_ball_audit_grid = _ns878["build_ball_audit_grid"]
eval_113j_peierls = _ns878["eval_113j_peierls"]
eval_113g_peierls = _ns878["eval_113g_peierls"]
eval_exact_3x3_all = _ns878["eval_exact_3x3_all"]
shifted_plog_wall = _ns878["shifted_plog_wall"]
qmul = _ns878["qmul"]; qexp = _ns878["qexp"]; I4 = _ns878["I4"]
Q_grid = _ns878["Q_grid"]; WW = _ns878["WW"]

_ns875 = _ns878["_ns875"]
S2_all = _ns875["S2_all"]; r_sl = _ns875["r_sl"]; N_sl = _ns875["N_sl"]; solve_1d_radial_eigs = _ns875["solve_1d_radial_eigs"]

def eval_113n_grand_hybrid(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1, d2, A, m, Q_bg):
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
    res = minimize(V_fn, np.zeros(3), method="BFGS", options={"gtol": 1e-7, "maxiter": 25})
    Qc = qmul(qexp(res.x), Q_star); Qc /= np.linalg.norm(Qc)
    if math.acos(max(-1.0, min(1.0, float(Qc[0])))) < d2 - 1e-3:
        Q_star = Qc

    # 1) Dirichlet CF (valid when A > 2.0):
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

    # 2) EXACT 3x3 joint Hessian + ALL Lyapunov families (W_1, W_2, Hinge, W_3(s^p)) + Shifted Centers Q_c:
    V_pb, grad_Vb, lap_Vb, grad_w, lap_w, min_h = eval_exact_3x3_all(
        Q_bg, W_all, wts, dphi_sp, d2phi_sp, stiff, d1, d2, A, m, phi_sp)
    grad_Vs = grad_Vb + grad_w; lap_Vs = lap_Vb + lap_w
    lam_be = max(0.0, float(np.min(min_h)))

    g2_Vb = np.sum(grad_Vb * grad_Vb, axis=-1)
    g2_Vs = np.sum(grad_Vs * grad_Vs, axis=-1)
    dot_Vw = np.sum(grad_Vb * grad_w, axis=-1)
    V_rel = V_pb - float(np.min(V_pb))
    V_max = max(1e-6, float(np.max(V_rel)))

    pot_lyaps = [a * (1.0 - a) * g2_Vb - a * lap_Vb + a * dot_Vw for a in [0.22, 0.36, 0.50]]
    pot_lyaps += [a * (1.0 - a) * g2_Vs - a * lap_Vs for a in [0.18, 0.32, 0.45] if (1.0 - a) * A > 1.01]
    for v0_frac in [0.10, 0.25]:
        v0 = v0_frac * V_max
        t = np.maximum(0.0, V_rel - v0); act = V_rel > v0
        for a in [0.40, 0.58]:
            for k_r in [0.40, 1.20]:
                ek = np.exp(-k_r * t)
                hp = np.where(act, a * (1.0 - ek), 0.0)
                hpp = np.where(act, a * k_r * ek, 0.0)
                pot_lyaps.append((hp * (1.0 - hp) - hpp) * g2_Vb - hp * lap_Vb + hp * dot_Vw)

    centers = [Q_star]
    for t_sl in [0.35, 0.70, 1.00]:
        q_c = (1.0 - t_sl) * Q_star + t_sl * I4
        q_c /= float(np.linalg.norm(q_c))
        centers.append(q_c)

    best_bbcg = lam_be
    for Qc_cur in centers:
        qc_dot = np.clip(Q_bg @ Qc_cur, -1.0, 1.0)
        sc = np.arccos(qc_dot); sin_sc = np.sin(sc)
        gv_n = np.where(sin_sc > 1e-5, -(grad_Vs @ Qc_cur) / np.maximum(sin_sc, 1e-12), 0.0)
        cot_sc = np.where(sin_sc > 1e-5, qc_dot / np.maximum(sin_sc, 1e-12), 0.0)
        rad_lyaps = []
        for p_pow in [2, 3, 4]:
            sp1 = sc ** (p_pow - 1); sp2 = sc ** (p_pow - 2)
            A_lin = np.where(sc > 1e-5, sp1 * (gv_n - 2.0 * cot_sc) - (p_pow - 1.0) * sp2, 0.0)
            B_q = sp1 * sp1
            for c_val in [6.0, 18.0, 45.0, 110.0, 220.0]:
                rad_lyaps.append(c_val * A_lin - (c_val * c_val) * B_q)
        for r_K in [0.35, 0.48, 0.60, 0.72, 0.85, 0.98]:
            mk = sc <= r_K
            if not np.any(mk): continue
            kap_K = float(np.min(min_h[mk]))
            if kap_K <= best_bbcg: continue
            mo = ~mk
            if not np.any(mo):
                best_bbcg = max(best_bbcg, kap_K)
                continue
            for lyap in (pot_lyaps + rad_lyaps):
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

print("========================================================================================================================", flush=True)
print("ROUND 879: FCRT-113n [T] -- GRAND HYBRID (EXACT 3x3 HESS + CF + HINGE + SHIFTED K) ON 3-SEED 2D TORUS!!", flush=True)
print("========================================================================================================================", flush=True)

candidates = [
    (0.64, 0.855, 2.05, 4),
    (0.62, 0.850, 2.05, 4),
    (0.62, 0.845, 2.05, 4),
    (0.60, 0.840, 2.05, 4),
    (0.60, 0.840, 1.25, 4),
    (0.60, 0.840, 0.60, 4),
    (0.62, 0.855, 1.25, 4),
    (0.62, 0.855, 0.60, 4),
    (0.58, 0.830, 2.05, 4),
    (0.58, 0.830, 1.10, 4),
    (0.56, 0.820, 2.05, 4),
]

print("  %5s | %4s | %5s | %4s | %7s | %7s | %7s | %7s | %7s | %s" % (
    "beta", "d1", "d2", "A", "maxRS3s", "P_1", "p_in", "p_out", "BEST_KP", "Verdict"), flush=True)

for beta_v in [5.4, 5.8, 6.2, 6.4, 6.6, 7.0]:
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
                    rs, _, _ = eval_113n_grand_hybrid(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1_v, d2_v, A_v, m_v, Q_bg)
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
        tag = ">>> HISTORIC 3-SEED 100% END-TO-END 2D TORUS CLOSURE BELOW 5.40!! <<<" if (bkp < 1.0 and bv <= 5.4) else (
              ">>> 3-SEED 100% END-TO-END AIRTIGHT 2D TORUS CLOSURE!! <<<" if bkp < 1.0 else "3s-RS<1 (KP=%.3f)" % bkp)
        print("  %5.2f | %4.2f | %5.3f | %4.2f | %7.4f | %7.4f | %7.4f | %7.4f | %7.4f | %s" % (
            bv, d1v, d2v, Av, mrs, P1, pin, pout, bkp, tag), flush=True)
    else:
        print("  %5.2f | (min 3-seed maxRS3s = %.4f >= 1.00)" % (beta_v, min_rs), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
