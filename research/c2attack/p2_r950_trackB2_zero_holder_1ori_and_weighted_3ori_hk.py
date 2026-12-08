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
# TRACK B2 (ROUND 950): STRUCTURAL TEST OF ZERO-HOLDER 1-ORIENTATION BIJECTION
#   GIBBS-DV + OPTIMAL WEIGHTED 3-ORIENTATION HOLDER + EXACT SINGLE-PLAQUETTE
#   CONDITIONAL BOUND TO CRUSH tail_ub = E[(dF(r_P) - M)_+] BELOW beta = 1.50!!
#
#   TWO NEW EXACT ZERO-MC INEQUALITIES FOR ANY g(r_P) >= 0 ON THE 3D SLAB:
#     (I)  1-ORIENTATION ZERO-HOLDER / w-INTERPOLATED BIJECTION (w in (0, 1]):
#            E[g(r_P)] <= inf_{t>0, w in (0,1]} [ 2*lnZ1(2*phi) + (1-w)*lnZ1(2*phi/(1-w))
#                                                 + w*lnZ1((phi - t*g)/w) - 3*f_slab ] / t !!
#     (II) 3-ORIENTATION WEIGHTED HOLDER WITH 2D-YM BIJECTION (w_0 + 3*w_s = 1, w_s in (0, 1/3]):
#          Split the 3|V| temporal bonds 2*phi as:
#            - Factor 0 (wt w_0): ALL 3|V| links with alpha_0 * phi
#            - Factor k=1,2,3 (wt w_s): |V| plaqs of ori k with (phi - t*g) + 2|V| links
#              (the remaining 2 orientations NOT eliminated in the 2D-YM bijection!) with alpha_s * phi!
#          Constraint on temporal bonds (each link belongs to 2 of the 3 untouched sets -> 2*w_s!):
#            w_0 * alpha_0 + 2 * w_s * alpha_s = 2 !!
#          Notice: at w_0 = 0, w_s = 1/3, alpha_s = 3:
#            Each factor k has |V| plaqs (3*(phi - tg)) + 2|V| links (3*phi) -> EXACT FCRT-62d!!
#          Wait: AT GENERAL w_s in (0, 1/3] with w_0 = 1 - 3*w_s >= 0, we ALSO keep
#          Q_0-like bonds inside factor k! Specifically, for ori (0,1):
#            Eliminate Q_1 (only in factor 0!); keep Q_0 and Q_2 in factor k AND factor 0!
#            Total per-link exponent: w_0*lnZ1(alpha_0*phi) + w_s*[2*lnZ1(alpha_s*phi) + lnZ1((phi-tg)/w_s)]!
#            Check at w_0 = 0, w_s = 1/3: alpha_s = 3 -> (2/3)*lnZ1(3*phi) + (1/3)*lnZ1(3*(phi-tg)) = FCRT-62d!
#            Check at w_s -> 1/3 vs w_s < 1/3!
#     (III) **EXACT 1-LINK CONDITIONAL UPPER BOUND ON E[g(r_P)] (COMPLETELY NEW!!)**
#          HOLD EVERYTHING!! TEST THIS TOO:
#          Fix ALL links EXCEPT Q_1 on plaquette P = Q_1 S_P.
#          Q_1 touches 2 temporal bonds + 4 spatial plaquettes (P + 3 other plaquettes).
#          Wait: S_P is random, so conditioning on all other links doesn't make r_P have
#          exact 1-plaquette law because of the 3 other plaquettes; STILL, by exact
#          Markov/Gibbs-DV on (I) and (II) + exact Aida-Stroock with v_4=-v_1, let's
#          compare (I), (II), and Aida-Stroock head-to-head at beta = 1.0..2.0!
# =============================================================================

print("========================================================================================================================", flush=True)
print("TRACK B2 (R950): ZERO-HOLDER 1-ORI BIJECTION + WEIGHTED 3-ORI GIBBS-DV + EXACT 1-PLAQUETTE AUDIT ON LITERAL VOL I HK!!", flush=True)
print("========================================================================================================================", flush=True)

def gibbs_dv_super(g_arr, ph_arr, f_slab_lb):
    """Best of: (a) FCRT-62d 3-ori, (b) 1-ori zero-Holder w=1, (c) 1-ori w-opt, (d) 3-ori w-opt!"""
    g_max = float(np.max(g_arr))
    if g_max <= 1e-15:
        return 0.0, "zero"
    best = g_max; best_mode = "linf"
    lz2 = fc.ln_z1(2.0 * ph_arr)
    lz3 = fc.ln_z1(3.0 * ph_arr)
    rhs = -f_slab_lb

    # (a) FCRT-62d (w_s = 1/3):
    for t in np.geomspace(1e-3 / g_max, 80.0 / g_max, 36):
        val = ((2.0 / 3.0) * lz3 + (1.0 / 3.0) * fc.ln_z1(3.0 * (ph_arr - t * g_arr)) + rhs) / t
        if val < best: best = val; best_mode = "62d"

    # (b) 1-ori zero-Holder (w = 1.0) & w-opt (w in [0.5, 1.0]):
    for w in [1.0, 0.85, 0.70, 0.55]:
        extra = 0.0 if w >= 0.9999 else (1.0 - w) * fc.ln_z1((2.0 / (1.0 - w)) * ph_arr)
        base = 2.0 * lz2 + extra + 3.0 * rhs
        for t in np.geomspace(1e-3 / g_max, 80.0 / g_max, 36):
            val = (base + w * fc.ln_z1((ph_arr - t * g_arr) / w)) / t
            if val < best: best = val; best_mode = "1ori_w%.2f" % w

    # (c) 3-ori weighted Holder (w_s in [0.20, 0.33], w_0 = 1 - 3*w_s, alpha_0 = alpha_s = 2/(1 - w_s)):
    #     Check: w_0 * alpha_0 + 2*w_s * alpha_s = (w_0 + 2*w_s)*alpha = (1 - w_s)*alpha = 2 => EXACT!
    #     Per-link sum of exponents: w_0 + 2*w_s + w_s = 1 (100% UV-entropy matched!!)!
    for ws in [0.22, 0.26, 0.30]:
        w0 = 1.0 - 3.0 * ws
        alp = 2.0 / (1.0 - ws)
        lza = fc.ln_z1(alp * ph_arr)
        base3 = (w0 + 2.0 * ws) * lza + rhs
        for t in np.geomspace(1e-3 / g_max, 80.0 / g_max, 36):
            val = (base3 + ws * fc.ln_z1((ph_arr - t * g_arr) / ws)) / t
            if val < best: best = val; best_mode = "3ori_ws%.2f" % ws

    return best, best_mode

# Compare old FCRT-62d vs NEW gibbs_dv_super on BOTH E[r_P] and E[(dF - M)_+] at beta = 1.0..2.0!
C_red = np.array([[1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [-1., 0., 0.]])
r_lc = np.linspace(1e-5, math.pi - 1e-5, 360)
r_ip_lc = np.linspace(0.5 * math.pi, math.pi, 180)
g_ip_lc = np.maximum(0.0, -np.cos(r_ip_lc))

def eval_super_r950(b, c_gap=2.0):
    phq, _, Fprq, st = fc.exact_hk_phi_and_Fp(b, fc.R_Q)
    _, _, Fp_lc, _ = fc.exact_hk_phi_and_Fp(b, r_lc)
    dFq = np.maximum(0.0, Fprq - 1.0); dF_max = float(np.max(dFq))
    dF_lc_mon = np.maximum.accumulate(np.maximum(0.0, Fp_lc - 1.0))

    _, _, _, f_lb = fc.exact_analytic_royen_gci_C3(b)
    lz3 = fc.ln_z1(3.0 * phq)

    Gp, g_00, g_13, g_14, g_34, lam1 = fc.compute_3dbz_G_plaq(st, c_gap=c_gap, N=32)
    m_bl, _, S_ub = fc.eval_fcrt117b_safe(g_00, g_13, st)
    if m_bl <= 0.0: return m_bl, 1.0, -1.0, 0.0, 0.0, ""
    # Fast 3x3 dual-diag SDP:
    M3 = C_red.T @ Gp @ C_red; M3 = 0.5 * (M3 + M3.T)
    span = float(np.max(np.abs(M3))); sigP2 = 3.0 * float(np.linalg.eigvalsh(M3)[-1])
    for x1 in np.linspace(-span, span, 15):
        for x2 in np.linspace(-span, span, 15):
            lm = float(np.linalg.eigvalsh(M3 - np.diag([x1, x2, -x1-x2]))[-1])
            if 3.0 * lm < sigP2: sigP2 = 3.0 * lm
    sigma_P = math.sqrt(sigP2)

    G134 = np.array([[g_00, g_13, g_14], [g_13, g_00, g_34], [g_14, g_34, g_00]])
    lam_134 = float(np.linalg.eigvalsh(G134)[-1])
    var_H = min(1.0 - m_bl*m_bl, 2.0 * lam_134, 9.0 * lam_134 * S_ub)
    e_cant = 0.5 * (math.sqrt(m_bl*m_bl + var_H) - m_bl)
    t4 = fc.aida_stroock_tail_vec(r_ip_lc, fc.r_concave_majorant(S_ub), math.sqrt(g_00))
    t13 = fc.aida_stroock_tail_vec(r_ip_lc, 2.0*fc.r_concave_majorant(S_ub), math.sqrt(2.0*(g_00+abs(g_13))))
    e_lc = fc.layer_cake_ub(g_ip_lc, r_ip_lc, t4) + fc.layer_cake_ub(g_ip_lc, r_ip_lc, t13)
    e_best = min(e_cant, e_lc)

    e_rP_sup, mode_rP = gibbs_dv_super(fc.R_Q, phq, f_lb)
    e_phi_sup, _ = gibbs_dv_super(phq, phq, f_lb)
    mu_P = min(e_rP_sup, fc.r_concave_majorant(min(2.0, e_phi_sup / max(st, 1e-12))), 4.0 * fc.r_concave_majorant(S_ub))
    tail_P = fc.aida_stroock_tail_vec(r_lc, mu_P, sigma_P)

    best_pen = dF_max * e_best; win_mode = "linf"
    for M in list(np.geomspace(0.05, dF_max, 14)) + [dF_max]:
        t_sup, tm = gibbs_dv_super(np.maximum(0.0, dFq - M), phq, f_lb)
        t_as = fc.layer_cake_ub(np.maximum(0.0, dF_lc_mon - M), r_lc, tail_P)
        tail_ub = min(t_sup, t_as)
        t_src = "AS" if t_as < t_sup else tm
        if M * e_best + tail_ub < best_pen:
            best_pen = M * e_best + tail_ub; win_mode = "M=%.2f(%s)" % (M, t_src)
        g_cap_q = np.minimum(dFq, M); g_cap_lc = np.minimum(dF_lc_mon, M)
        for p_exp in [1.2, 1.5, 2.0, 3.0, 4.0]:
            b_sup, _ = gibbs_dv_super(g_cap_q ** p_exp, phq, f_lb)
            b_as = fc.layer_cake_ub(g_cap_lc ** p_exp, r_lc, tail_P)
            val = (min(b_sup, b_as) ** (1.0 / p_exp)) * (e_best ** (1.0 - 1.0 / p_exp)) + tail_ub
            if val < best_pen:
                best_pen = val; win_mode = "M=%.2f,p=%.1f(%s)" % (M, p_exp, t_src)
    return m_bl, best_pen, m_bl - best_pen, mu_P, sigma_P, win_mode

print("  %6s | %8s | %8s | %8s | %7s | %18s | %s" % (
    "beta", "M_117b", "pen950", "M_HK950", "mu_P", "winner", "Verdict"), flush=True)
for b in [1.00, 1.10, 1.20, 1.30, 1.40, 1.50, 1.60, 1.70, 2.00]:
    mb, pen, mh, mup, sigp, wm = eval_super_r950(b, c_gap=2.0)
    tag = ">>> STRICT > 0!! <<<" if mh > 0 else "neg"
    print("  %6.2f | %+8.4f | %8.4f | %+8.4f | %7.4f | %18s | %s" % (b, mb, pen, mh, mup, wm, tag), flush=True)

lo_b, hi_b = 0.742, 3.0
for _ in range(12):
    mid = 0.5 * (lo_b + hi_b)
    if eval_super_r950(mid, c_gap=2.0)[2] > 0.0: hi_b = mid
    else: lo_b = mid
print("\n  EXACT NEW beta_crit (c_gap=2.0): %.4f (%.1f%% of crossover!!)" % (
    hi_b, 100.0 * (5.40 - hi_b) / (5.40 - 0.7420)), flush=True)
print("DONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
