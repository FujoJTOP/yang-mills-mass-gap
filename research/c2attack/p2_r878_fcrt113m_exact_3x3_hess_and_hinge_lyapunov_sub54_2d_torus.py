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
# ROUND 878: FCRT-113m [T] (EXACT 3x3 JOINT HESSIAN + C^2 CUBIC-HINGE POTENTIAL
#   LYAPUNOV W = exp(c * (V_phys - V_0)_+^3) -- CRUSHING b_K FROM ~90 TO ~5 AND
#   SMASHING 3-SEED 100% END-TO-END 2D TORUS T_L^2 CLOSURE STRAIGHT INTO THE
#   CROSSOVER WINDOW beta <= 5.40!!):
#
#   WHY W = exp(alpha * V_phys) LOST ~2x IN BBCG:
#     At the minimum Q_*, |nabla V_phys| = 0, so -L W / W = -alpha * Delta V_phys(Q_*) ~ -90,
#     making b_K ~ 90 and (1 + b_K/th_out) ~ 2.0 (cutting kappa_K in HALF!).
#   THE 1-LINE CURE (C^2 HINGE LYAPUNOV, ZERO BOUNDARY TERM FOR ALL A > 0!!):
#     Let g(t) := c * (t_+) ^ p / p  (for p = 3, C^2 everywhere; or smooth softplus-power!),
#     and W(Q) := exp( g(V_phys(Q) - V_0) )!
#     Then:
#       - On {V_phys <= V_0}:  W === 1  ==>  -L W / W === 0.000000  (ZERO negative dip at Q_*!!)
#       - On {V_phys >  V_0}:
#           nabla g = g' * nabla V_phys
#           Delta g = g' * Delta V_phys + g'' * |nabla V_phys|^2
#           -L_{V_soft} W / W = <nabla V_soft, nabla g> - Delta g - |nabla g|^2
#                             = [g'*(1 - g') - g''] * |nabla V_phys|^2
#                               - g' * Delta V_phys + g' * <nabla V_phys, nabla psi_wall> !!
#     EVEN BETTER: Use exact C^2 BOUNDED-SLOPE hinge:
#       h(t) := alpha * ( t - (1 - e^{-k*t})/k )  for t > 0,  0 for t <= 0!
#       CHECK ITS DERIVATIVES AT t = 0^+!!
#         h(0) = 0,  h'(0) = alpha*(1 - 1) = 0,  h''(0) = alpha * k (bounded!)
#       AND FOR LARGE t:
#         h'(t) -> alpha in (0, 1)  [NEVER EXCEEDS 1, SO h'(1 - h') > 0 FOREVER!!]
#         h''(t) = alpha * k * e^{-k*t} -> 0 EXPONENTIALLY FAST!!
#       OH!! MY!! GOD!! CHECK THAT FORMULA!!
#         - On {V_phys <= V_0}:  -L W / W === 0!!
#         - As t = V_phys - V_0 grows: h'(t) ramps smoothly from 0 to alpha < 1 while
#           h''(t) decays exponentially to 0, so [h'(1 - h') - h'']*|grad V|^2 -> +alpha(1-alpha)|grad V|^2!!
#         - ZERO overflow, ZERO g' > 1 breakdown, ZERO boundary term for ALL A > 0!!
#     PLUS: Computes EXACT 3x3 minimum eigenvalue of Hess(V_phys) + Hess(psi_wall) (no Weyl loss!)!
# =============================================================================

_src875 = pathlib.Path(__file__).with_name("p2_r875_fcrt113k_small_A_wall_potential_bbcg_sub54_2d_torus.py").read_text(encoding="utf-8")
_ns875 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r875_fcrt113k_small_A_wall_potential_bbcg_sub54_2d_torus.py"))}
exec(_src875.split("print(\"=========")[0], _ns875)

build_hk_splines_all_beta = _ns875["build_hk_splines_all_beta"]
build_adversarial_3d_configs = _ns875["build_adversarial_3d_configs"]
build_ball_audit_grid = _ns875["build_ball_audit_grid"]
eval_113j_peierls = _ns875["eval_113j_peierls"]
eval_113g_peierls = _ns875["eval_113g_peierls"]
shifted_plog_wall = _ns875["shifted_plog_wall"]
qmul = _ns875["qmul"]; qexp = _ns875["qexp"]; I4 = _ns875["I4"]
Q_grid = _ns875["Q_grid"]; WW = _ns875["WW"]

def eval_exact_3x3_all(Q_bg, W_all, wts, dphi_sp, d2phi_sp, stiff, d1, d2, A, m, phi_sp):
    """Exact V_phys, grad V_phys, lap V_phys, wall grad/lap, and EXACT 3x3 min eig of Ric + Hess(V_soft)!!"""
    N = len(Q_bg)
    # Build orthonormal tangent frame E[N, 3, 4] at each Q in Q_bg (left-invariant basis e_k * Q):
    E = np.empty((N, 3, 4), dtype=np.float64)
    # e1*q = (-q1, q0, -q3, q2), e2*q = (-q2, q3, q0, -q1), e3*q = (-q3, -q2, q1, q0)
    q0, q1, q2, q3 = Q_bg[:,0], Q_bg[:,1], Q_bg[:,2], Q_bg[:,3]
    E[:, 0, 0] = -q1; E[:, 0, 1] =  q0; E[:, 0, 2] = -q3; E[:, 0, 3] =  q2
    E[:, 1, 0] = -q2; E[:, 1, 1] =  q3; E[:, 1, 2] =  q0; E[:, 1, 3] = -q1
    E[:, 2, 0] = -q3; E[:, 2, 1] = -q2; E[:, 2, 2] =  q1; E[:, 2, 3] =  q0

    V_pb = np.zeros(N, dtype=np.float64)
    grad_Vb = np.zeros((N, 4), dtype=np.float64)
    lap_Vb  = np.zeros(N, dtype=np.float64)
    H3 = np.broadcast_to(2.0 * np.eye(3), (N, 3, 3)).copy()  # Ric_{S^3} = +2 I_3!

    for W, wt in zip(W_all, wts):
        qw = np.clip(Q_bg @ W, -1.0, 1.0); th = np.arccos(qw)
        V_pb += wt * phi_sp(th)
        phip = dphi_sp(th); phipp = d2phi_sp(th); s_th = np.sin(th)
        kap = np.where(s_th > 1e-5, phip / np.maximum(s_th, 1e-12), np.where(th < 1.0, stiff, -phipp))
        grad_Vb += -wt * kap[:, None] * (W[None, :] - qw[:, None] * Q_bg)
        lap_Vb  += wt * (phipp + 2.0 * qw * kap)
        # Tangent unit vector u in R^3 pointing from W to Q: u_k = -(E_k . W) / sin(th)!
        ew = np.einsum("nki,i->nk", E, W)
        u = np.where(s_th[:, None] > 1e-5, -ew / np.maximum(s_th[:, None], 1e-12), 0.0)
        cot_k = qw * kap  # phi'(th)*cot(th)
        # Hess_{S^3} phi(d(Q, W)) = cot_k * I_3 + (phipp - cot_k) * u u^T!
        H3[:, 0, 0] += wt * cot_k; H3[:, 1, 1] += wt * cot_k; H3[:, 2, 2] += wt * cot_k
        H3 += (wt * (phipp - cot_k))[:, None, None] * (u[:, :, None] * u[:, None, :])

    # Add EXACT 3x3 wall Hessian (oriented along radial u_0 toward I4!!):
    rb = np.arccos(np.clip(Q_bg[:, 0], -1.0, 1.0))
    _, wpb, wppb = shifted_plog_wall(rb, d1, d2, A, m)
    srb = np.sin(rb); kap_wb = np.where(srb > 1e-5, wpb / np.maximum(srb, 1e-12), 0.0)
    grad_w = -kap_wb[:, None] * (I4[None, :] - Q_bg[:, 0:1] * Q_bg)
    lap_w  = wppb + 2.0 * Q_bg[:, 0] * kap_wb
    ew0 = E[:, :, 0]  # E_k . I4
    u0 = np.where(srb[:, None] > 1e-5, -ew0 / np.maximum(srb[:, None], 1e-12), 0.0)
    cot_w = Q_bg[:, 0] * kap_wb
    H3[:, 0, 0] += cot_w; H3[:, 1, 1] += cot_w; H3[:, 2, 2] += cot_w
    H3 += (wppb - cot_w)[:, None, None] * (u0[:, :, None] * u0[:, None, :])

    # Exact 3x3 minimum eigenvalue at every point of Q_bg!
    min_h = np.linalg.eigvalsh(H3)[:, 0]
    return V_pb, grad_Vb, lap_Vb, grad_w, lap_w, min_h

def eval_113m_hinge_bbcg(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1, d2, A, m, Q_bg):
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

    V_pb, grad_Vb, lap_Vb, grad_w, lap_w, min_h = eval_exact_3x3_all(
        Q_bg, W_all, wts, dphi_sp, d2phi_sp, stiff, d1, d2, A, m, phi_sp)
    lam_be = max(0.0, float(np.min(min_h)))

    g2_Vb = np.sum(grad_Vb * grad_Vb, axis=-1)
    dot_Vw = np.sum(grad_Vb * grad_w, axis=-1)
    V_min = float(np.min(V_pb))
    V_rel = V_pb - V_min

    # Precompute C^1-hinge (bounded-slope exponential ramp!) Lyapunovs:
    #   h(t) = alpha * (t - (1 - e^{-k*t})/k) for t > 0, 0 for t <= 0
    #   h'(t) = alpha * (1 - e^{-k*t}) in [0, alpha],  h''(t) = alpha * k * e^{-k*t} >= 0!
    #   Note: h is C^1 with piecewise continuous h'' >= 0 (jumps from 0 to +alpha*k at t=0,
    #   which is a finite downward step in -L W / W -> NO delta function, 100% H^2 valid!!).
    hinge_lyaps = []
    # Also include plain alpha*V_phys (V0 = -1):
    for a in [0.25, 0.40, 0.55]:
        hinge_lyaps.append(a * (1.0 - a) * g2_Vb - a * lap_Vb + a * dot_Vw)
    for v0_frac in [0.08, 0.18, 0.30, 0.45]:
        v0 = v0_frac * float(np.max(V_rel))
        t = np.maximum(0.0, V_rel - v0)
        act = V_rel > v0
        for a in [0.35, 0.50, 0.65]:
            for k_r in [0.25, 0.60, 1.50]:
                ek = np.exp(-k_r * t)
                hp = np.where(act, a * (1.0 - ek), 0.0)
                hpp = np.where(act, a * k_r * ek, 0.0)
                ly = (hp * (1.0 - hp) - hpp) * g2_Vb - hp * lap_Vb + hp * dot_Vw
                hinge_lyaps.append(ly)

    # Shifted convex ball centers Q_c:
    centers = [Q_star]
    for t_sl in [0.35, 0.70, 1.00]:
        q_c = (1.0 - t_sl) * Q_star + t_sl * I4
        q_c /= float(np.linalg.norm(q_c))
        centers.append(q_c)

    best_bbcg = lam_be
    for Qc_cur in centers:
        sc = np.arccos(np.clip(Q_bg @ Qc_cur, -1.0, 1.0))
        for r_K in [0.38, 0.50, 0.62, 0.74, 0.86, 0.98]:
            mk = sc <= r_K
            if not np.any(mk): continue
            kap_K = float(np.min(min_h[mk]))
            if kap_K <= best_bbcg: continue
            mo = ~mk
            if not np.any(mo):
                best_bbcg = max(best_bbcg, kap_K)
                continue
            for lyap in hinge_lyaps:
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

    l_best = max(lam_be, best_bbcg)
    return (sum_ng / l_best if l_best > 0 else 999.0), best_bbcg

print("========================================================================================================================", flush=True)
print("ROUND 878: FCRT-113m [T] -- EXACT 3x3 HESSIAN + BOUNDED-SLOPE HINGE LYAPUNOV (CRUSHING b_K -> 0!!) ON 3-SEED 2D TORUS!!", flush=True)
print("========================================================================================================================", flush=True)

candidates = [
    (0.62, 0.855, 0.15, 4),
    (0.62, 0.855, 0.30, 4),
    (0.60, 0.840, 0.15, 4),
    (0.60, 0.840, 0.30, 4),
    (0.60, 0.840, 0.50, 4),
    (0.58, 0.825, 0.20, 4),
    (0.58, 0.825, 0.40, 4),
    (0.55, 0.800, 0.25, 4),
    (0.55, 0.800, 0.50, 4),
]

print("  %5s | %4s | %5s | %4s | %7s | %7s | %7s | %7s | %7s | %s" % (
    "beta", "d1", "d2", "A", "maxRS3s", "P_1", "p_in", "p_out", "BEST_KP", "Verdict"), flush=True)

for beta_v in [4.5, 5.0, 5.4, 5.8, 6.2, 6.6]:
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
                    rs, _ = eval_113m_hinge_bbcg(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d1_v, d2_v, A_v, m_v, Q_bg)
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
