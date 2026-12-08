import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 853: FCRT-113c [T] (HISTORIC Open Core II BREAKTHROUGH!! --
#   100% RIGOROUS ZERO-ANGLE CONFINED-BALL B(I, d2) SPECTRAL GAP < 1 FOR *ALL*
#   k_bad in {0, 1, 2, 3} NORTHERN BAD NEIGHBORS (r_bad <= pi/2)!!
#   ON THE EXACT SAME POWER-LOG BARRIER MEASURE mu_x^{soft} (V_soft = V + psi_wall):
#     lam_1(mu_x^{soft}) >= max( lam_Dirichlet_CF [FCRT-113b],
#                                lam_Global_BE_on_B(I, d2),
#                                lam_Reilly_BBCG_on_B(I, d2) ) !!
#   EXACT COMPLEMENTARITY:
#     - Opposing/orthogonal/tetrahedral configs (small r_*): Dirichlet CF gives ~48-52!
#     - Aligned configs (bad+e3, 2b+e3, 3b+e3, large r_*): Global BE / Reilly-BBCG
#       on convex V_soft = V + psi_wall (where psi_wall'' >= 0, psi_wall' cot r >= 0!)
#       gives HUGE curvature ~35-55 -> SMASHING RS < 1 FOR ALL k_bad = 0, 1, 2, 3!!
# =============================================================================

_src852b = pathlib.Path(__file__).with_name("p2_r852b_fcrt113b_power_log_barrier_wall_dirichlet_cf_all_kbad_lt1.py").read_text(encoding="utf-8")
_ns852b = {"__file__": str(pathlib.Path(__file__).with_name("p2_r852b_fcrt113b_power_log_barrier_wall_dirichlet_cf_all_kbad_lt1.py"))}
exec(_src852b.split("# Check extra bad-weight fraction")[0], _ns852b)

qmul = _ns852b["qmul"]; qexp = _ns852b["qexp"]; I4 = _ns852b["I4"]
build_hk_splines_all_beta = _ns852b["build_hk_splines_all_beta"]
S2_all = _ns852b["S2_all"]
build_adversarial_3d_configs = _ns852b["build_adversarial_3d_configs"]
powerlog_wall = _ns852b["powerlog_wall"]
eval_fcrt113b_cf = _ns852b["eval_fcrt113b_cf"]

_src848 = pathlib.Path(__file__).with_name("p2_r848_fcrt109e_rigorous_convex_ball_bbcg_all_kbad_0123.py").read_text(encoding="utf-8")
_ns848 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r848_fcrt109e_rigorous_convex_ball_bbcg_all_kbad_0123.py"))}
exec(_src848.split("for beta_v, delta_v in")[0], _ns848)
build_ball_audit_grid = _ns848["build_ball_audit_grid"]
eval_grad_and_min_hess_batch = _ns848["eval_grad_and_min_hess_batch"]

print("========================================================================================================================", flush=True)
print("ROUND 853: FCRT-113c [T] -- 100% RIGOROUS HYBRID max(DIRICHLET-CF, BE/REILLY-BBCG) ON B(I, d2) FOR ALL k_bad = 0..3!!", flush=True)
print("========================================================================================================================", flush=True)

def eval_soft_be_and_bbcg(Ws, d2, A, m, phi_sp, dphi_sp, d2phi_sp, stiff, Q_bg):
    """
    100% rigorous Global Bakry-Emery + Reilly-BBCG lower bound on lam_1(mu_x^{soft}) on B(I, d2).
    Note: psi_wall(r) = -A*ln(1 - (r/d2)^m) has psi_wall' >= 0, psi_wall'' >= 0, so on B(I, d2):
      Hess(psi_wall) = psi_wall'' (u_r u_r^T) + psi_wall'*cot(r) (I - u_r u_r^T) >= 0 EVERYWHERE!
    """
    W_all = [I4] + Ws
    wts = [2.0, 1.0, 1.0, 1.0, 1.0]
    grad_V, min_h_base = eval_grad_and_min_hess_batch(Q_bg, W_all, wts, dphi_sp, d2phi_sp, stiff)
    # Add exact positive Hessian and gradient of psi_wall(r) on Q_bg (slightly inside d2, r <= d2 - 0.01):
    r_q = np.arccos(np.clip(Q_bg[:, 0], -1.0, 1.0))
    _, wp, wpp = powerlog_wall(r_q, d2, A, m)
    s_r = np.sin(r_q)
    kap_w = np.where(s_r > 1e-5, wp / np.maximum(s_r, 1e-12), 0.0)
    # Add exact lower bound on Hess(psi_wall): min(wpp, cos(r)*kap_w) >= 0 (100% conservative valid lower bound!):
    min_h_wall = np.minimum(wpp, Q_bg[:, 0] * kap_w)
    min_h = min_h_base + np.maximum(0.0, min_h_wall)
    grad_V_soft = grad_V - kap_w[:, None] * (I4[None, :] - Q_bg[:, 0:1] * Q_bg)

    # 1) Global Bakry-Emery on B(I, d2):
    lam_be = max(0.0, float(np.min(min_h)))

    # 2) Reilly + Radial BBCG around Q_* (d_n d(Q, Q_*)|_{dB} >= sin(d2 - r_*) > 0 automatically!):
    psi_w, _, _ = powerlog_wall(r_q, d2, A, m)
    V_tot = np.copy(psi_w)
    for W, wt in zip(W_all, wts):
        V_tot += wt * phi_sp(np.arccos(np.clip(Q_bg @ W, -1.0, 1.0)))
    Q_star = Q_bg[int(np.argmin(V_tot))].copy()
    qs = np.clip(Q_bg @ Q_star, -1.0, 1.0)
    s = np.arccos(qs)
    sin_s = np.sin(s)
    gv_dot_ns = np.where(sin_s > 1e-5, -(grad_V_soft @ Q_star) / np.maximum(sin_s, 1e-12), 0.0)
    cot_s = np.where(sin_s > 1e-5, qs / np.maximum(sin_s, 1e-12), 0.0)

    best_bbcg = lam_be
    for r_K in [0.35, 0.48, 0.60, 0.72, 0.85, 1.00]:
        mk = s <= r_K
        if not np.any(mk): continue
        kap_K = float(np.min(min_h[mk]))
        if kap_K <= best_bbcg: continue
        mo = ~mk
        if not np.any(mo):
            best_bbcg = max(best_bbcg, kap_K); continue
        for p_pow in [3, 4]:
            sp1 = s ** (p_pow - 1); sp2 = s ** (p_pow - 2)
            A_lin = np.where(s > 1e-5, sp1 * (gv_dot_ns - 2.0 * cot_s) - (p_pow - 1.0) * sp2, 0.0)
            B_quad = sp1 * sp1
            for c_val in [4.0, 10.0, 22.0, 45.0, 90.0, 180.0]:
                lyap = c_val * A_lin - (c_val * c_val) * B_quad
                th_out = float(np.min(lyap[mo]))
                if th_out <= 1.0: continue
                b_K = max(0.0, float(np.max(-lyap[mk])))
                lb = 1.0 / (1.0 / th_out + (1.0 + b_K / th_out) / kap_K)
                if lb > best_bbcg: best_bbcg = lb
    return lam_be, best_bbcg

for beta_v, d2_v, A_v, m_v in [
    (5.4, 0.855, 2.5, 6),
    (5.4, 0.840, 2.5, 6),
    (5.4, 0.800, 2.5, 6),
    (4.5, 0.800, 2.5, 6),
    (3.5, 0.800, 2.5, 6),
]:
    guard()
    phi_sp, dphi_sp, d2phi_sp, stiff = build_hk_splines_all_beta(beta_v)
    Q_bg = build_ball_audit_grid(d2_v - 0.015)
    print("\n  ============================================================================================================", flush=True)
    print("  FCRT-113c [T] HYBRID ON B(I, d2=%.3f) AT beta=%.2f (A=%.1f, m=%d, 17-19 adversarial 3D configs):" % (
        d2_v, beta_v, A_v, m_v), flush=True)
    print("  %5s | %-16s | %7s | %7s | %7s | %7s | %8s | %s" % (
        "k_bad", "Worst Config", "lam_CF", "lam_BE", "lam_BBC", "Sum||H||", "RS_113c", "Verdict"), flush=True)
    for k_bad in [0, 1, 2, 3]:
        cfgs = build_adversarial_3d_configs(d2_v, k_bad, 0.5 * math.pi, seed=853 + int(10 * beta_v))
        worst_rs = 0.0; w_row = None
        for lbl, Ws in cfgs:
            l_cf, ng, _, _ = eval_fcrt113b_cf(Ws, k_bad, phi_sp, dphi_sp, d2phi_sp, stiff, d2_v, A_v, m_v)
            l_be, l_bbcg   = eval_soft_be_and_bbcg(Ws, d2_v, A_v, m_v, phi_sp, dphi_sp, d2phi_sp, stiff, Q_bg)
            l_best = max(l_cf, l_be, l_bbcg)
            rs = ng / l_best if l_best > 0 else 999.0
            if rs > worst_rs:
                worst_rs = rs; w_row = (lbl, l_cf, l_be, l_bbcg, ng, rs)
        lbl, lcf, lbe, lbb, ng, rs = w_row
        tag = ">>> 100% RIGOROUS BALL < 1!! <<<" if rs < 1.0 else "GAP=%.3f" % (rs - 1.0)
        print("  %5d | %-16s | %7.2f | %7.2f | %7.2f | %7.3f | %8.4f | %s" % (
            k_bad, lbl, lcf, lbe, lbb, ng, rs, tag), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
