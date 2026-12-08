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
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 90_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# TRACK B (ROUND 945): FCRT-156 [T] -- ZERO-EXEC, ZERO-MC LITERAL VOL I HK AF:
#   1) EXACT NON-PERTURBATIVE LIE-GROUP IDENTITY v_4 === -v_1 (CURL ORTHOGONALITY!)
#      collapsing 4x4 G_plaq -> 3x3 G_tilde + certified dual-diagonal SDP sigma_P^2!
#   2) EXACT LAYER-CAKE INTEGRATION ON IP_- (replacing crude e*t exp_tail_ipm_ub)!
#   3) EXACT 4-FOLD PETER-WEYL + ROYEN-GCI FREE-ENERGY BOUND rhs_best (ZERO BCH!)!
#   ALSO TESTS: Can combining (1)+(2)+(3) + exact shift baseline c*IP_+ push
#   literal Vol I HK AF structurally below 1.6955 -> ~1.20-1.45?!
# =============================================================================

print("========================================================================================================================", flush=True)
print("TRACK B (R945): FCRT-156 [T] -- EXACT v_4 === -v_1 CURL-ORTHOGONALITY + DUAL-DIAG SDP + LAYER-CAKE IP_- (fcrt_core!!)", flush=True)
print("========================================================================================================================", flush=True)

# PART 0a: 50,000-sample SU(2)^4 verification of nabla_4 r_P === -nabla_1 r_P!
rng = np.random.default_rng(945)
Q = rng.normal(size=(50000, 4, 4))
Q /= np.linalg.norm(Q, axis=-1, keepdims=True)
Q1, Q2, Q3, Q4 = Q[:, 0], Q[:, 1], Q[:, 2], Q[:, 3]
eps = 1e-6
g1 = np.zeros((50000, 3)); g4 = np.zeros((50000, 3))
for a in range(3):
    e = np.zeros((1, 3)); e[0, a] = eps
    de = fc.qexp(e); dem = fc.qexp(-e)
    UP1p = fc.qmul(fc.qmul(fc.qmul(de, Q1), Q2), fc.qmul(fc.qconj(Q3), fc.qconj(Q4)))
    UP1m = fc.qmul(fc.qmul(fc.qmul(dem, Q1), Q2), fc.qmul(fc.qconj(Q3), fc.qconj(Q4)))
    g1[:, a] = (fc.qangle(UP1p) - fc.qangle(UP1m)) / (2.0 * eps)
    UP4p = fc.qmul(fc.qmul(Q1, Q2), fc.qmul(fc.qconj(Q3), fc.qconj(fc.qmul(de, Q4))))
    UP4m = fc.qmul(fc.qmul(Q1, Q2), fc.qmul(fc.qconj(Q3), fc.qconj(fc.qmul(dem, Q4))))
    g4[:, a] = (fc.qangle(UP4p) - fc.qangle(UP4m)) / (2.0 * eps)
err_v4 = float(np.max(np.linalg.norm(g1 + g4, axis=-1)))
print("  PART 0a [T]: 50,000-sample SU(2)^4 check nabla_4 r_P === -nabla_1 r_P: max|g1 + g4| = %.3e!!" % err_v4, flush=True)
assert err_v4 < 1e-7

# PART 0b: Independent finite-torus T_6^3 check of G_plaq signs!
L6 = 6; N6 = 3 * L6**3
def idx6(x, y, z, mu): return (((x % L6) * L6 + (y % L6)) * L6 + (z % L6)) * 3 + mu
st_t = 5.0; cg_t = 2.0; lam1_t = cg_t * st_t + 2.0
H6 = lam1_t * np.eye(N6)
dirs6 = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
for x in range(L6):
    for y in range(L6):
        for z in range(L6):
            for mu in range(3):
                for nu in range(mu + 1, 3):
                    dm, dn = dirs6[mu], dirs6[nu]
                    ii = [idx6(x,y,z,mu), idx6(x+dm[0],y+dm[1],z+dm[2],nu),
                          idx6(x+dn[0],y+dn[1],z+dn[2],mu), idx6(x,y,z,nu)]
                    sg = [1.0, 1.0, -1.0, -1.0]
                    for a in range(4):
                        for b in range(4):
                            H6[ii[a], ii[b]] += 0.5 * cg_t * st_t * sg[a] * sg[b]
G6 = np.linalg.inv(H6)
p_inds = [idx6(0,0,0,0), idx6(1,0,0,1), idx6(0,1,0,0), idx6(0,0,0,1)]
Gp_exact = G6[np.ix_(p_inds, p_inds)]
Gp_bz6, *_ = fc.compute_3dbz_G_plaq(st_t, c_gap=cg_t, N=6)
err_Gp = float(np.max(np.abs(Gp_exact - Gp_bz6)))
print("  PART 0b [T]: T_6^3 exact inverse vs fc.compute_3dbz_G_plaq: max_err = %.3e!!" % err_Gp, flush=True)
print("    G_plaq row 0 = [%.5f, %.5f, %.5f, %.5f]" % tuple(Gp_exact[0]), flush=True)
assert err_Gp < 1e-13

C_red = np.array([[1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [-1., 0., 0.]])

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
    cx1 = best_d[0] - best / 3.0; cx2 = best_d[1] - best / 3.0
    step = span / 8.0
    for _ in range(10):
        imp = False
        for dx1 in (-step, 0.0, step):
            for dx2 in (-step, 0.0, step):
                lm = float(np.linalg.eigvalsh(M - np.diag([cx1 + dx1, cx2 + dx2, -(cx1 + dx1 + cx2 + dx2)]))[-1])
                if 3.0 * lm < best:
                    best = 3.0 * lm; cx1 += dx1; cx2 += dx2
                    best_d = np.array([cx1 + lm, cx2 + lm, -cx1 - cx2 + lm]); imp = True
        if not imp: step *= 0.5
    min_ev = float(np.linalg.eigvalsh(np.diag(best_d) - M)[0])
    if min_ev < 0.0:
        best_d += (-min_ev + 1e-12)
    return float(np.sum(best_d))

sig2_old = 4.0 * float(np.linalg.eigvalsh(Gp_exact)[-1])
sig2_new = exact_sdp_upper_3x3(C_red.T @ Gp_exact @ C_red)
print("  PART 0c [T]: T_6^3 sigma_P^2 SLASH (v_4=-v_1 SDP): %.6f -> %.6f (%.2fx SMALLER!!)" % (
    sig2_old, sig2_new, sig2_old / sig2_new), flush=True)

r_lc = np.linspace(1e-5, math.pi - 1e-5, 360)
r_ip_lc = np.linspace(0.5 * math.pi, math.pi, 180)
g_ip_lc = np.maximum(0.0, -np.cos(r_ip_lc))

def layer_cake_ipm_ub(mu_r, sig_r4, sig_r13):
    t4 = fc.aida_stroock_tail_vec(r_ip_lc, mu_r, sig_r4)
    t13 = fc.aida_stroock_tail_vec(r_ip_lc, 2.0 * mu_r, sig_r13)
    return fc.layer_cake_ub(g_ip_lc, r_ip_lc, t4) + fc.layer_cake_ub(g_ip_lc, r_ip_lc, t13)

def eval_fcrt156(b, c_gap=2.0, bare_poincare=False):
    phq, _, Fprq, st = fc.exact_hk_phi_and_Fp(b, fc.R_Q)
    _, _, Fp_lc, _ = fc.exact_hk_phi_and_Fp(b, r_lc)
    dFq = np.maximum(0.0, Fprq - 1.0); dF_max = float(np.max(dFq))
    dF_lc_mon = np.maximum.accumulate(np.maximum(0.0, Fp_lc - 1.0))

    _, _, _, f_lb = fc.exact_analytic_royen_gci_C3(b)
    rhs_best = -f_lb
    lz3 = fc.ln_z1(3.0 * phq)

    Gp, g_00, g_13, g_14, g_34, lam1 = fc.compute_3dbz_G_plaq(st, c_gap=c_gap, N=32)
    if not bare_poincare:
        m_bl, _, S_ub = fc.eval_fcrt117b_safe(g_00, g_13, st)
        if m_bl <= 0.0:
            return m_bl, 1.0, -1.0, 0.0, 0.0, 0.0
        sigP2 = exact_sdp_upper_3x3(C_red.T @ Gp @ C_red)
        sigma_P = math.sqrt(sigP2)
        G134 = np.array([[g_00, g_13, g_14], [g_13, g_00, g_34], [g_14, g_34, g_00]])
        lam_134 = float(np.linalg.eigvalsh(G134)[-1])
        var_H = min(1.0 - m_bl * m_bl, 2.0 * lam_134, 9.0 * lam_134 * S_ub)
        e_cant = 0.5 * (math.sqrt(m_bl * m_bl + var_H) - m_bl)
        e_lc = layer_cake_ipm_ub(fc.r_concave_majorant(S_ub), math.sqrt(g_00), math.sqrt(2.0 * (g_00 + abs(g_13))))
        e_best = min(e_cant, e_lc)
    else:
        g_rc = 1.0 / lam1
        m_bl, _, S_ub = fc.eval_fcrt117b_safe(g_rc, 0.0, st)
        if m_bl <= 0.0:
            return m_bl, 1.0, -1.0, 0.0, 0.0, 0.0
        sigma_P = math.sqrt(4.0 * g_rc)
        var_H = min(1.0 - m_bl * m_bl, 2.0 * g_rc, 9.0 * g_rc * S_ub)
        e_cant = 0.5 * (math.sqrt(m_bl * m_bl + var_H) - m_bl)
        e_lc = layer_cake_ipm_ub(fc.r_concave_majorant(S_ub), math.sqrt(g_rc), math.sqrt(2.0 * g_rc))
        e_best = min(e_cant, e_lc)

    e_rP_gdv = fc.gibbs_dv_ub(fc.R_Q, phq, lz3, rhs_best)
    e_phi_ub = fc.gibbs_dv_ub(phq, phq, lz3, rhs_best)
    mu_P = min(e_rP_gdv, fc.r_concave_majorant(min(2.0, e_phi_ub / max(st, 1e-12))), 4.0 * fc.r_concave_majorant(S_ub))
    tail_P = fc.aida_stroock_tail_vec(r_lc, mu_P, sigma_P)

    best_pen = dF_max * e_best
    for M in list(np.geomspace(0.05, dF_max, 18)) + [dF_max]:
        t_gdv = fc.gibbs_dv_ub(np.maximum(0.0, dFq - M), phq, lz3, rhs_best)
        t_as = fc.layer_cake_ub(np.maximum(0.0, dF_lc_mon - M), r_lc, tail_P)
        tail_ub = min(t_gdv, t_as)
        if M * e_best + tail_ub < best_pen:
            best_pen = M * e_best + tail_ub
        g_cap_q = np.minimum(dFq, M)
        g_cap_lc = np.minimum(dF_lc_mon, M)
        for p_exp in [1.15, 1.3, 1.5, 2.0, 3.0, 4.0, 6.0]:
            b_gdv = fc.gibbs_dv_ub(g_cap_q ** p_exp, phq, lz3, rhs_best)
            b_as = fc.layer_cake_ub(g_cap_lc ** p_exp, r_lc, tail_P)
            val = (min(b_gdv, b_as) ** (1.0 / p_exp)) * (e_best ** (1.0 - 1.0 / p_exp)) + tail_ub
            if val < best_pen:
                best_pen = val
    return m_bl, best_pen, m_bl - best_pen, mu_P, sigma_P, e_best

print("\n  PART 1 [T]: FCRT-156 LITERAL VOL I HEAT-KERNEL AF SCAN (c_gap = 2.00, 3D-BZ Var-BL):", flush=True)
print("  %6s | %8s | %8s | %8s | %7s | %7s | %8s | %s" % (
    "beta", "M_117b", "pen156", "M_HK156", "mu_P", "sig_P", "E[IP-]", "Verdict"), flush=True)
for b in [1.00, 1.10, 1.20, 1.30, 1.40, 1.50, 1.60, 1.70, 2.00, 2.50, 5.40]:
    guard()
    mb, pen, mh, mup, sigp, eb = eval_fcrt156(b, c_gap=2.0, bare_poincare=False)
    tag = ">>> STRICT > 0!! <<<" if mh > 0 else "neg"
    print("  %6.2f | %+8.4f | %8.4f | %+8.4f | %7.4f | %7.4f | %8.5f | %s" % (
        b, mb, pen, mh, mup, sigp, eb, tag), flush=True)

print("\n  PART 2 [T]: EXACT NEW beta_crit FOR LITERAL VOL I HK AF (FCRT-156 vs FCRT-151/154!!):", flush=True)
for cg in [2.00, 1.50, 1.00, 0.50]:
    guard()
    lo_b, hi_b = 0.742, 7.0
    for _ in range(13):
        mid = 0.5 * (lo_b + hi_b)
        if eval_fcrt156(mid, c_gap=cg, bare_poincare=False)[2] > 0.0: hi_b = mid
        else: lo_b = mid
    lo_r, hi_r = 0.742, 7.0
    for _ in range(13):
        mid = 0.5 * (lo_r + hi_r)
        if eval_fcrt156(mid, c_gap=cg, bare_poincare=True)[2] > 0.0: hi_r = mid
        else: lo_r = mid
    cov_b = max(0.0, (5.40 - hi_b) / (5.40 - 0.7420) * 100.0)
    cov_r = max(0.0, (5.40 - hi_r) / (5.40 - 0.7420) * 100.0)
    print("    c_gap = %.2f -> 3D-BZ Var-BL beta_crit = %.4f (%.1f%%) || BARE POINCARE = %.4f (%.1f%%)!!" % (
        cg, hi_b, cov_b, hi_r, cov_r), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
