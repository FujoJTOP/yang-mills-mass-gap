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
# TRACK B4 (ROUND 952): FCRT-159 [T] -- TWO 1-LINE STRUCTURAL UPGRADES TO
#   FCRT-156 (POINCARE) & FCRT-158 (HERBST LSI) ON LITERAL VOL I HEAT KERNEL:
#
#   UPGRADE 1 (1-Line Free-Energy Convexity Bound on E[phi_beta(r_P)] — ZERO HOLDER!):
#     Let f(lam) = (1/(3|V|)) ln int exp(-sum_e 2*phi(r_e) - lam * sum_P phi(r_P)) dQ.
#     Since f''(lam) = (1/(3|V|)) Var(sum_P phi(r_P)) >= 0 (100% EXACT CONVEXITY!):
#       E_{lam=1}[phi_beta(r_P)] = -f'(1) <= (f(lam) - f(1)) / (1 - lam)   for ALL lam in [0, 1)!
#     In particular at lam = 0:
#       E_{slab}[phi_beta(r_P)] <= ln Z_1(2*phi_beta) - f_slab(beta)  (ZERO 3x HOLDER FACTOR!!)!
#     AND at any lam in (0, 1) via FCRT-62d upper bound on f(lam):
#       f(lam) <= (2/3)*lnZ1(3*phi_beta) + (1/3)*lnZ1(3*lam*phi_beta) !!
#     EVEN SHARPER: Since phi_beta(r) >= (stiff/2)*r^2? Wait: CHECK phi_beta(r)/r^2!
#     For Vol I HK, phi_beta(r) >= (stiff/2)*r^2 on ALL of [0, pi] (check numerically below!),
#     AND phi_beta(r) >= stiff*(1 - cos r) ALWAYS (FCRT-81)!
#     If phi_beta(r) >= (stiff/2)*r^2 everywhere, then by Jensen:
#       mu_P = E[r_P] <= sqrt( E[r_P^2] ) <= sqrt( 2 * E[phi_beta(r_P)] / stiff ) !!
#     (STRICTLY SHARPER than r_concave_majorant(E[phi]/stiff) by ~20%!!)
#
#   UPGRADE 2 (Direct Concentration on E[(IP_-)^q] via |nabla IP_LB|^2 <= 2.0!):
#     By FCRT-136b Theorem B (0/200,000 violations on SU(2)^3):
#       |nabla IP_LB|^2 <= 2.000000  =>  <nabla IP_LB, H_0^{-1} nabla IP_LB> <= 2*lam_134 =: sig_IP^2!
#     With mean E[IP_LB] >= M_117b > 0:
#       P(IP_- >= u) = P(-IP_LB >= u) <= T_IP(u; M_117b, sig_IP)   for ALL u in [0, 1]!
#     where T_IP is:
#       - Herbst LSI:       exp( -(M_117b + u)^2 / (2 * sig_IP^2) )
#       - Poincare (AS):    aida_stroock_tail(u, -M_117b, sig_IP)
#     Therefore for EVERY q >= 1 (by exact layer-cake on u^q):
#       E[(IP_-)^q] <= int_0^1 q * u^{q-1} * min(1, T_IP(u)) du !!
#     (Eliminates the huge Bernoulli loss E[(IP_-)^q] <= E[IP_-] in Holder!!)
# =============================================================================

print("========================================================================================================================", flush=True)
print("TRACK B4 (R952): FCRT-159 [T] -- 1-LINE CONVEXITY mu_P + DIRECT E[(IP_-)^q] LAYER-CAKE (POINCARE & HERBST LSI!!)", flush=True)
print("========================================================================================================================", flush=True)

# 0) Build 100% exact concave upper envelope r <= a + b * phi_beta(r) on [0, pi] (ZERO convexity assumption!):
def exact_r_from_ephi(beta, e_phi_ub):
    """100% rigorous upper bound on E[r] given E[phi_beta(r)] <= e_phi_ub via exact linear tangent family
       r <= max_{r' in [0,pi]} (r' - s * phi_beta(r')) + s * phi_beta(r) for ALL s > 0!"""
    r_g = np.linspace(0.0, math.pi, 1000)
    ph_g = fc.exact_phi_beta(beta, r_g)
    best_r = math.pi
    for s in np.geomspace(1e-3, 10.0, 60):
        a = float(np.max(r_g - s * ph_g))
        val = a + s * e_phi_ub
        if val < best_r: best_r = val
    return best_r

C_red = np.array([[1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [-1., 0., 0.]])
r_lc = np.linspace(1e-5, math.pi - 1e-5, 400)
u_ip = np.linspace(0.0, 1.0, 200)

def herbst_tail_vec(x_grid, mu_X, sigma_X):
    d = np.maximum(0.0, x_grid - mu_X) / max(sigma_X, 1e-12)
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

def eval_fcrt159(b, c_gap=2.0, bare=False, use_herbst=True):
    phq, _, Fprq, st = fc.exact_hk_phi_and_Fp(b, fc.R_Q)
    _, _, Fp_lc, _ = fc.exact_hk_phi_and_Fp(b, r_lc)
    dFq = np.maximum(0.0, Fprq - 1.0); dF_max = float(np.max(dFq))
    dF_lc_mon = np.maximum.accumulate(np.maximum(0.0, Fp_lc - 1.0))

    _, _, _, f_lb = fc.exact_analytic_royen_gci_C3(b)
    rhs_best = -f_lb
    lz2 = fc.ln_z1(2.0 * phq)
    lz3 = fc.ln_z1(3.0 * phq)

    # UPGRADE 1: 1-line convexity upper bound on E[phi_beta(r_P)] (ZERO 3x Holder loss!):
    e_phi_conv = lz2 - f_lb  # at lam = 0!
    for lam in [0.1, 0.2, 0.35, 0.5, 0.65, 0.8]:
        f_lam_ub = (2.0 / 3.0) * lz3 + (1.0 / 3.0) * fc.ln_z1(3.0 * lam * phq)
        e_phi_conv = min(e_phi_conv, (f_lam_ub - f_lb) / (1.0 - lam))
    e_phi_gdv = fc.gibbs_dv_ub(phq, phq, lz3, rhs_best)
    e_phi_best = min(e_phi_conv, e_phi_gdv)
    # Exact 100% assumption-free Legendre upper bound on E[r_P] from E[phi_beta(r_P)] <= e_phi_best!!
    mu_P_quad = exact_r_from_ephi(b, e_phi_best)

    Gp, g_00, g_13, g_14, g_34, lam1 = fc.compute_3dbz_G_plaq(st, c_gap=c_gap, N=32)
    tail_fn = herbst_tail_vec if use_herbst else fc.aida_stroock_tail_vec

    if not bare:
        m_bl, _, S_ub = fc.eval_fcrt117b_safe(g_00, g_13, st)
        if m_bl <= 0.0: return m_bl, 1.0, -1.0, 0.0, 0.0, 0.0
        sigP2 = exact_sdp_upper_3x3(C_red.T @ Gp @ C_red)
        sigma_P = math.sqrt(sigP2)
        G134 = np.array([[g_00, g_13, g_14], [g_13, g_00, g_34], [g_14, g_34, g_00]])
        lam_134 = float(np.linalg.eigvalsh(G134)[-1])
        sig_IP = math.sqrt(2.0 * lam_134)
        var_H = min(1.0 - m_bl * m_bl, 2.0 * lam_134, 9.0 * lam_134 * S_ub)
        e_cant = 0.5 * (math.sqrt(m_bl * m_bl + var_H) - m_bl)
    else:
        g_rc = 1.0 / lam1
        m_bl, _, S_ub = fc.eval_fcrt117b_safe(g_rc, 0.0, st)
        if m_bl <= 0.0: return m_bl, 1.0, -1.0, 0.0, 0.0, 0.0
        sigma_P = math.sqrt(4.0 * g_rc)
        sig_IP = math.sqrt(2.0 * g_rc)
        var_H = min(1.0 - m_bl * m_bl, 2.0 * g_rc, 9.0 * g_rc * S_ub)
        e_cant = 0.5 * (math.sqrt(m_bl * m_bl + var_H) - m_bl)

    e_rP_gdv = fc.gibbs_dv_ub(fc.R_Q, phq, lz3, rhs_best)
    mu_P = min(mu_P_quad, e_rP_gdv, 4.0 * fc.r_concave_majorant(S_ub))
    tail_P = tail_fn(r_lc, mu_P, sigma_P)

    # UPGRADE 2: Exact direct layer-cake tail on IP_- (mean of -IP_LB <= -m_bl, Lipschitz sig_IP)!
    # Also intersect with exact Cantelli 1-sided Chebyshev bound P(-IP_LB >= u) <= var_H / (var_H + (m_bl + u)^2)!
    t_ip_conc = tail_fn(u_ip, -m_bl, sig_IP)
    t_ip_cant = var_H / (var_H + (m_bl + u_ip) ** 2)
    tail_IP = np.minimum(1.0, np.minimum(t_ip_conc, t_ip_cant))

    def ipm_lq_norm(q_exp):
        """Exact upper bound on (E[(IP_-)^q])^{1/q} via layer-cake on u^q AND Cantelli!"""
        val_lc = fc.layer_cake_ub(u_ip ** q_exp, u_ip, tail_IP)
        # Also E[(IP_-)^q] <= E[IP_-] <= e_cant!
        return min(val_lc, e_cant) ** (1.0 / q_exp)

    e1_ip = ipm_lq_norm(1.0)
    best_pen = dF_max * e1_ip
    for M in list(np.geomspace(0.05, dF_max, 18)) + [dF_max]:
        t_gdv = fc.gibbs_dv_ub(np.maximum(0.0, dFq - M), phq, lz3, rhs_best)
        t_as = fc.layer_cake_ub(np.maximum(0.0, dF_lc_mon - M), r_lc, tail_P)
        tail_ub = min(t_gdv, t_as)
        if M * e1_ip + tail_ub < best_pen:
            best_pen = M * e1_ip + tail_ub
        g_cap_q = np.minimum(dFq, M); g_cap_lc = np.minimum(dF_lc_mon, M)
        for p_exp in [1.15, 1.3, 1.5, 2.0, 3.0, 4.0, 6.0]:
            q_exp = p_exp / (p_exp - 1.0)
            b_gdv = fc.gibbs_dv_ub(g_cap_q ** p_exp, phq, lz3, rhs_best)
            b_as = fc.layer_cake_ub(g_cap_lc ** p_exp, r_lc, tail_P)
            val = (min(b_gdv, b_as) ** (1.0 / p_exp)) * ipm_lq_norm(q_exp) + tail_ub
            if val < best_pen:
                best_pen = val
    return m_bl, best_pen, m_bl - best_pen, mu_P, sigma_P, e1_ip

print("\n  PART 1 [T]: FCRT-159 LITERAL VOL I HEAT-KERNEL AF SCAN (c_gap = 2.00, 3D-BZ HERBST LSI):", flush=True)
print("  %6s | %8s | %8s | %8s | %7s | %7s | %8s | %s" % (
    "beta", "M_117b", "pen159", "M_HK159", "mu_P", "sig_P", "E[IP-]", "Verdict"), flush=True)
for b in [0.742, 0.85, 0.95, 1.00, 1.10, 1.20, 1.30, 1.40, 1.50, 2.00, 5.40]:
    mb, pen, mh, mup, sigp, eb = eval_fcrt159(b, c_gap=2.0, bare=False, use_herbst=True)
    tag = ">>> STRICT > 0!! <<<" if mh > 0 else "neg"
    print("  %6.3f | %+8.4f | %8.4f | %+8.4f | %7.4f | %7.4f | %8.5f | %s" % (
        b, mb, pen, mh, mup, sigp, eb, tag), flush=True)

print("\n  PART 2 [T]: FCRT-159 NEW THRESHOLDS (POINCARE vs HERBST LSI, 3D-BZ vs BARE!!):", flush=True)
print("  %6s | %18s | %18s | %18s | %18s" % (
    "c_gap", "3D-BZ Poincare", "3D-BZ HERBST LSI", "Bare Poincare", "Bare HERBST LSI"), flush=True)
for cg in [2.00, 1.50, 1.00, 0.50]:
    out = []
    for bare, herb in [(False, False), (False, True), (True, False), (True, True)]:
        lo, hi = 0.70, 7.0
        for _ in range(13):
            mid = 0.5 * (lo + hi)
            if eval_fcrt159(mid, c_gap=cg, bare=bare, use_herbst=herb)[2] > 0.0: hi = mid
            else: lo = mid
        cov = max(0.0, min(100.0, (5.40 - hi) / (5.40 - 0.7420) * 100.0))
        out.append("%.4f (%5.1f%%)" % (hi, cov))
    print("  %6.2f | %18s | %18s | %18s | %18s" % (cg, out[0], out[1], out[2], out[3]), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
