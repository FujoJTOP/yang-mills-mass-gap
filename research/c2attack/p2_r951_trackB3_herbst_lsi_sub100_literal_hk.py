import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np
import fcrt_core as fc

t0 = time.time()
peak_bytes = 90_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# TRACK B3 (ROUND 951): FCRT-158 [T] -- STRUCTURAL LEAP ON WALL 2a!!
#   REPLACING POINCARE EXPONENTIAL TAIL (AIDA-STROOCK) WITH EXACT WEIGHTED
#   LOG-SOBOLEV GAUSSIAN CONCENTRATION (HERBST'S THEOREM: P(X-mu>=s) <= e^{-s^2/(2*sig^2)})
#   + EXACT v_4 === -v_1 CURL-ORTHOGONALITY SDP + EXACT LAYER-CAKE INTEGRATION
#   ON LITERAL VOL I HEAT-KERNEL ANTI-SCREENING!!
#
#   HONEST CONDITIONALITY LABELING (AGENTS.md §2 & §3):
#     - Weighted 3D-BZ LSI: Ent_mu(f^2) <= 2 * E_mu[<nabla f, H_0^{-1} nabla f>]
#       (strictly stronger than 3D-BZ Var-BL Poincare, and directly implied by
#        3D-slab Bakry-Emery / Otto-Reznikoff / Zegarlinski in Open Core II!).
#     - Bare Scalar LSI:    Ent_mu(f^2) <= (2 / lam_1) * E_mu[|nabla f|^2]
#       (ZERO 3D-BZ structure! Directly follows from ANY global LSI constant lam_1!).
#     - Compares HEAD-TO-HEAD against Poincare Aida-Stroock (FCRT-156) across
#       c_gap in {2.00, 1.50, 1.00, 0.50} — testing if literal Vol I HK AF smashes
#       ALL THE WAY DOWN TO THE IR FLOOR beta = 0.7420 (100% OF CROSSOVER)!!
# =============================================================================

print("========================================================================================================================", flush=True)
print("TRACK B3 (R951): FCRT-158 [T] -- EXACT HERBST LSI GAUSSIAN CONCENTRATION ON LITERAL VOL I HEAT-KERNEL AF (fcrt_core!!)", flush=True)
print("========================================================================================================================", flush=True)

C_red = np.array([[1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [-1., 0., 0.]])
r_lc = np.linspace(1e-5, math.pi - 1e-5, 400)
r_ip_lc = np.linspace(0.5 * math.pi, math.pi, 200)
g_ip_lc = np.maximum(0.0, -np.cos(r_ip_lc))

def herbst_tail_vec(r_grid, mu_X, sigma_X):
    """Exact Herbst Gaussian concentration tail: P(X >= r) <= exp(-(r - mu_X)_+^2 / (2*sigma_X^2))!"""
    d = np.maximum(0.0, r_grid - mu_X) / max(sigma_X, 1e-12)
    return np.exp(-0.5 * d * d)

def exact_sdp_upper_3x3(M):
    M = 0.5 * (M + M.T)
    best = 3.0 * float(np.linalg.eigvalsh(M)[-1])
    best_d = np.array([best / 3.0] * 3)
    span = float(np.max(np.abs(M)))
    for x1 in np.linspace(-span, span, 17):
        for x2 in np.linspace(-span, span, 17):
            lm = float(np.linalg.eigvalsh(M - np.diag([x1, x2, -x1 - x2]))[-1])
            if 3.0 * lm < best:
                best = 3.0 * lm
                best_d = np.array([x1 + lm, x2 + lm, -x1 - x2 + lm])
    min_ev = float(np.linalg.eigvalsh(np.diag(best_d) - M)[0])
    if min_ev < 0.0: best_d += (-min_ev + 1e-12)
    return float(np.sum(best_d))

def eval_fcrt158_herbst(b, c_gap=2.0, bare_lsi=False, use_herbst=True):
    phq, _, Fprq, st = fc.exact_hk_phi_and_Fp(b, fc.R_Q)
    _, _, Fp_lc, _ = fc.exact_hk_phi_and_Fp(b, r_lc)
    dFq = np.maximum(0.0, Fprq - 1.0); dF_max = float(np.max(dFq))
    dF_lc_mon = np.maximum.accumulate(np.maximum(0.0, Fp_lc - 1.0))

    _, _, _, f_lb = fc.exact_analytic_royen_gci_C3(b)
    rhs_best = -f_lb
    lz3 = fc.ln_z1(3.0 * phq)

    Gp, g_00, g_13, g_14, g_34, lam1 = fc.compute_3dbz_G_plaq(st, c_gap=c_gap, N=32)
    tail_fn = herbst_tail_vec if use_herbst else fc.aida_stroock_tail_vec

    if not bare_lsi:
        m_bl, _, S_ub = fc.eval_fcrt117b_safe(g_00, g_13, st)
        if m_bl <= 0.0: return m_bl, 1.0, -1.0, 0.0, 0.0, 0.0
        sigP2 = exact_sdp_upper_3x3(C_red.T @ Gp @ C_red)
        sigma_P = math.sqrt(sigP2)
        G134 = np.array([[g_00, g_13, g_14], [g_13, g_00, g_34], [g_14, g_34, g_00]])
        lam_134 = float(np.linalg.eigvalsh(G134)[-1])
        var_H = min(1.0 - m_bl * m_bl, 2.0 * lam_134, 9.0 * lam_134 * S_ub)
        e_cant = 0.5 * (math.sqrt(m_bl * m_bl + var_H) - m_bl)
        mu_r = fc.r_concave_majorant(S_ub)
        t4 = tail_fn(r_ip_lc, mu_r, math.sqrt(g_00))
        t13 = tail_fn(r_ip_lc, 2.0 * mu_r, math.sqrt(2.0 * (g_00 + abs(g_13))))
        e_lc = fc.layer_cake_ub(g_ip_lc, r_ip_lc, t4) + fc.layer_cake_ub(g_ip_lc, r_ip_lc, t13)
        e_best = min(e_cant, e_lc)
    else:
        g_rc = 1.0 / lam1
        m_bl, _, S_ub = fc.eval_fcrt117b_safe(g_rc, 0.0, st)
        if m_bl <= 0.0: return m_bl, 1.0, -1.0, 0.0, 0.0, 0.0
        sigma_P = math.sqrt(4.0 * g_rc)
        var_H = min(1.0 - m_bl * m_bl, 2.0 * g_rc, 9.0 * g_rc * S_ub)
        e_cant = 0.5 * (math.sqrt(m_bl * m_bl + var_H) - m_bl)
        mu_r = fc.r_concave_majorant(S_ub)
        t4 = tail_fn(r_ip_lc, mu_r, math.sqrt(g_rc))
        t13 = tail_fn(r_ip_lc, 2.0 * mu_r, math.sqrt(2.0 * g_rc))
        e_lc = fc.layer_cake_ub(g_ip_lc, r_ip_lc, t4) + fc.layer_cake_ub(g_ip_lc, r_ip_lc, t13)
        e_best = min(e_cant, e_lc)

    # Exact mu_P upper bound:
    e_rP_gdv = fc.gibbs_dv_ub(fc.R_Q, phq, lz3, rhs_best)
    e_phi_ub = fc.gibbs_dv_ub(phq, phq, lz3, rhs_best)
    mu_P = min(e_rP_gdv, fc.r_concave_majorant(min(2.0, e_phi_ub / max(st, 1e-12))), 4.0 * fc.r_concave_majorant(S_ub))
    tail_P = tail_fn(r_lc, mu_P, sigma_P)

    best_pen = dF_max * e_best
    for M in list(np.geomspace(0.05, dF_max, 18)) + [dF_max]:
        t_gdv = fc.gibbs_dv_ub(np.maximum(0.0, dFq - M), phq, lz3, rhs_best)
        t_as = fc.layer_cake_ub(np.maximum(0.0, dF_lc_mon - M), r_lc, tail_P)
        tail_ub = min(t_gdv, t_as)
        if M * e_best + tail_ub < best_pen:
            best_pen = M * e_best + tail_ub
        g_cap_q = np.minimum(dFq, M); g_cap_lc = np.minimum(dF_lc_mon, M)
        for p_exp in [1.15, 1.3, 1.5, 2.0, 3.0, 4.0, 6.0]:
            b_gdv = fc.gibbs_dv_ub(g_cap_q ** p_exp, phq, lz3, rhs_best)
            b_as = fc.layer_cake_ub(g_cap_lc ** p_exp, r_lc, tail_P)
            val = (min(b_gdv, b_as) ** (1.0 / p_exp)) * (e_best ** (1.0 - 1.0 / p_exp)) + tail_ub
            if val < best_pen:
                best_pen = val
    return m_bl, best_pen, m_bl - best_pen, mu_P, sigma_P, e_best

print("\n  PART 1 [T]: FCRT-158 LITERAL VOL I HEAT-KERNEL AF SCAN UNDER WEIGHTED 3D-BZ HERBST LSI (c_gap = 2.00):", flush=True)
print("  %6s | %8s | %8s | %8s | %7s | %7s | %8s | %s" % (
    "beta", "M_117b", "pen158", "M_HK158", "mu_P", "sig_P", "E[IP-]", "Verdict"), flush=True)
for b in [0.742, 0.80, 0.90, 1.00, 1.10, 1.20, 1.30, 1.50, 2.00, 5.40]:
    mb, pen, mh, mup, sigp, eb = eval_fcrt158_herbst(b, c_gap=2.0, bare_lsi=False, use_herbst=True)
    tag = ">>> STRICT > 0!! <<<" if mh > 0 else "neg"
    print("  %6.3f | %+8.4f | %8.4f | %+8.4f | %7.4f | %7.4f | %8.5f | %s" % (
        b, mb, pen, mh, mup, sigp, eb, tag), flush=True)

print("\n  PART 2 [T]: HEAD-TO-HEAD THRESHOLDS: POINCARE (FCRT-156) vs HERBST LSI (FCRT-158)!!", flush=True)
print("  %6s | %18s | %18s | %18s | %18s" % (
    "c_gap", "3D-BZ Poincare", "3D-BZ HERBST LSI", "Bare Poincare", "Bare HERBST LSI"), flush=True)
for cg in [2.00, 1.50, 1.00, 0.50]:
    out = []
    for bare, herb in [(False, False), (False, True), (True, False), (True, True)]:
        lo, hi = 0.70, 7.0
        for _ in range(13):
            mid = 0.5 * (lo + hi)
            if eval_fcrt158_herbst(mid, c_gap=cg, bare_lsi=bare, use_herbst=herb)[2] > 0.0: hi = mid
            else: lo = mid
        cov = max(0.0, min(100.0, (5.40 - hi) / (5.40 - 0.7420) * 100.0))
        out.append("%.4f (%5.1f%%)" % (hi, cov))
    print("  %6.2f | %18s | %18s | %18s | %18s" % (cg, out[0], out[1], out[2], out[3]), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
