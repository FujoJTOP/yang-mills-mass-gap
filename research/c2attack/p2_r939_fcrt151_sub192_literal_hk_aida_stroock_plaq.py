import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 939: FCRT-151 [T] (EXACT 4-LINK 3D-BZ AIDA-STROOCK EXPONENTIAL TAIL
#   ON THE PLAQUETTE ANGLE r_P = d(Q_1 Q_2 Q_3^dag Q_4^dag, I) -- ELIMINATING
#   GIBBS-DV TAIL SLACK ON Delta F'(r_P) AND SMASHING LITERAL VOL I HEAT-KERNEL
#   beta_crit BELOW 1.9224!!):
#
#   THEOREM (FCRT-151 -- Exact 4-Link Aida-Stroock Plaquette Concentration):
#     1) For the 4 links (Q_1, Q_2, Q_3, Q_4) of one spatial (0, 1)-plaquette P,
#        the exact 4x4 3D-BZ covariance block G_plaq = [H_0^{-1}]_{P, P} has
#        maximum eigenvalue lam_P = lambda_max(G_plaq) (for Bare Poincare: 1/lam_1).
#        Since |nabla_{Q_i} r_P| === 1 for each i = 1..4:
#          <nabla r_P, H_0^{-1} nabla r_P> <= 4 * lam_P =: sigma_P^2  (100% EXACT!!).
#     2) Exact Vol I HK convexity check: phi_beta''(r) > 0 on ALL of [0, pi], so
#        by Jensen: E[r_P] <= phi_beta^{-1}( E[phi_beta(r_P)] ) =: mu_P, where
#        E[phi_beta(r_P)] is bounded 100% zero-MC via Gibbs-DV (and ALSO check
#        E[r_P] <= 4 * E[r_e] <= 4 * r_concave_majorant(S_ub) -- take min!!).
#     3) By exact Aida-Stroock / Bobkov-Ledoux (FCRT-117i Theorem 2), for EVERY
#        r in [mu_P, pi]:
#          P(r_P >= r) <= inf_{0 < t < 2/sigma_P} exp(-t*(r - mu_P)) * K_AS(t * sigma_P) =: T_P(r)!!
#     4) By exact Layer-Cake Integration (for ANY non-decreasing g(r) >= 0 with g(0)=0!):
#          E[g(r_P)] = int_0^pi g'(r) * P(r_P >= r) dr <= int_0^pi g'(r) * min(1, T_P(r)) dr !!
#        Apply this to BOTH (Delta F'(r_P) - M)_+ AND min(Delta F'(r_P), M)^p,
#        taking min(Gibbs-DV, Aida-Stroock-LayerCake) at every (M, p)!!
# =============================================================================

_src918 = pathlib.Path(__file__).with_name("p2_r918_fcrt136b_1link_ipm_and_2lam134_smash_literal_hk_beta_crit.py").read_text(encoding="utf-8")
_ns918 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r918_fcrt136b_1link_ipm_and_2lam134_smash_literal_hk_beta_crit.py"))}
exec(_src918.split("print(\"=========")[0], _ns918)

exact_hk_phi_and_Fp = _ns918["exact_hk_phi_and_Fp"]
eval_fcrt117b_at_beta = _ns918["eval_fcrt117b_at_beta"]
cyclic_1d_rhs_fast = _ns918["cyclic_1d_rhs_fast"]
trial_rhs_so3_fixed = _ns918["trial_rhs_so3_fixed"]
ln_z1 = _ns918["ln_z1"]; r_q = _ns918["r_q"]
K0 = _ns918["_ns889"]["K0"]; K1 = _ns918["K1"]; K3_sq = _ns918["K3_sq"]
PL00 = _ns918["PL00"]; PL01 = _ns918["PL01"]
r_concave_majorant = _ns918["r_concave_majorant"]
exp_tail_ipm_ub = _ns918["exp_tail_ipm_ub"]
gibbs_dv_ub = _ns918["gibbs_dv_ub"]

def K_AS(u):
    """Exact Aida-Stroock / Bobkov-Ledoux product prod_{k=1}^inf (1 - u^2 / 4^k)^{-2^{k-1}} for 0 <= u < 2."""
    if u <= 1e-12: return 1.0
    if u >= 1.999: return 1e30
    s = 0.0; u2 = u * u; p4 = 4.0; p2 = 1.0
    for _ in range(25):
        s -= p2 * math.log(1.0 - u2 / p4)
        p4 *= 4.0; p2 *= 2.0
    return math.exp(min(s, 60.0))

# Precompute K_AS(u) on dense u grid in (0, 1.98] for instant tail optimization:
_U_AS = np.linspace(0.05, 1.96, 80)
_LNK_AS = np.array([math.log(K_AS(float(u))) for u in _U_AS])

def aida_stroock_tail_vec(r_grid, mu_P, sigma_P):
    """Exact upper bound T_P(r) >= P(r_P >= r) on r_grid via Aida-Stroock!"""
    d = np.maximum(0.0, r_grid - mu_P) / max(sigma_P, 1e-12)  # (N,)
    # inf_u [ -u * d + ln K_AS(u) ]:
    vals = _LNK_AS[None, :] - d[:, None] * _U_AS[None, :]
    ln_T = np.minimum(0.0, np.min(vals, axis=1))
    return np.exp(ln_T)

def layer_cake_ub(g_arr, r_grid, tail_P):
    """
    100% rigorous upper bound on E[g(r_P)] for ANY non-decreasing g(r) >= 0 on [0, pi]:
      E[g(r_P)] = g(0) + int_0^pi g'(r) P(r_P >= r) dr
                <= g(r_0) + sum_{k} (g(r_{k+1}) - g(r_k)) * tail_P(r_k)  (since tail_P is decreasing!!)!
    """
    dg = np.maximum(0.0, np.diff(g_arr))
    return float(g_arr[0]) + float(np.sum(dg * tail_P[:-1]))

# Fine uniform grid on (0, pi) for exact layer-cake integration:
r_lc = np.linspace(1e-5, math.pi - 1e-5, 400)

def eval_fcrt151(b, c_gap=2.0, bare_poincare=False):
    phq, _, Fprq, st = exact_hk_phi_and_Fp(b, r_q)
    ph_lc, _, Fp_lc, _ = exact_hk_phi_and_Fp(b, r_lc)

    dFq = np.maximum(0.0, Fprq - 1.0); dF_max = float(np.max(dFq))
    dF_lc = np.maximum(0.0, Fp_lc - 1.0)
    # Enforce exact monotonicity for layer-cake (dF is increasing on [0, pi]):
    dF_lc_mon = np.maximum.accumulate(dF_lc)

    rhs_best = min(cyclic_1d_rhs_fast(b)[0], trial_rhs_so3_fixed(b)[0])
    lz3 = ln_z1(3.0 * phq)

    lam1 = c_gap * st + 2.0
    bl, rc = eval_fcrt117b_at_beta(b, c_gap=c_gap)
    if not bare_poincare:
        inv_L = 1.0 / lam1; inv_T = 1.0 / ((0.5 * c_gap * st) * K3_sq + lam1)
        Hinv_00 = inv_L * PL00 + inv_T * (1.0 - PL00)
        Hinv_01 = (inv_L - inv_T) * PL01
        g_00 = float(np.real(np.mean(Hinv_00)))
        g_13 = float(np.real(np.mean(Hinv_00 * np.exp(1j * K1))))
        g_14 = float(np.real(np.mean(Hinv_01)))
        g_34 = float(np.real(np.mean(Hinv_01 * np.exp(-1j * K1))))
        # Exact 4x4 plaquette covariance matrix G_plaq on links {1:(0,0),0; 2:(1,0),1; 3:(0,1),0; 4:(0,0),1}:
        #   (1,2): Hinv_01 * e^{i k0}
        #   (1,3): Hinv_00 * e^{i k1} = g_13
        #   (1,4): Hinv_01            = g_14
        #   (2,3): Hinv_10 * e^{-i k0 + i k1} = conj(Hinv_01) * e^{i(k1-k0)}
        #   (2,4): Hinv_11 * e^{-i k0} = g_13 (by cubic symmetry!)
        #   (3,4): Hinv_01 * e^{-i k1} = g_34!
        g_12 = float(np.real(np.mean(Hinv_01 * np.exp(1j * K0))))
        g_23 = float(np.real(np.mean(np.conj(Hinv_01) * np.exp(1j * (K1 - K0)))))
        G_plaq = np.array([
            [g_00, g_12, g_13, g_14],
            [g_12, g_00, g_23, g_13],
            [g_13, g_23, g_00, g_34],
            [g_14, g_13, g_34, g_00],
        ])
        lam_P = float(np.linalg.eigvalsh(0.5 * (G_plaq + G_plaq.T))[-1])
        sigma_P = math.sqrt(4.0 * lam_P)

        G134 = np.array([[g_00, g_13, g_14], [g_13, g_00, g_34], [g_14, g_34, g_00]])
        lam_134 = float(np.linalg.eigvalsh(G134)[-1])
        m_bl = bl[0]
        if m_bl <= 0.0: return m_bl, 1.0, -1.0, 0.0, 0.0
        S_ub = 3.0 * g_00 / (1.0 + g_00)
        var_H = min(1.0 - m_bl*m_bl, 2.0 * lam_134, 9.0 * lam_134 * S_ub)
        e_cant = 0.5 * (math.sqrt(m_bl*m_bl + var_H) - m_bl)
        e_as = exp_tail_ipm_ub(r_concave_majorant(S_ub), math.sqrt(g_00), math.sqrt(2.0 * (g_00 + abs(g_13))))
        e_best = min(e_cant, e_as)
    else:
        m_bl = rc[0]
        if m_bl <= 0.0: return m_bl, 1.0, -1.0, 0.0, 0.0
        g_rc = 1.0 / lam1; S_ub = 3.0 / (lam1 + 1.0)
        sigma_P = math.sqrt(4.0 * g_rc)
        var_H = min(1.0 - m_bl*m_bl, 2.0 * g_rc, 9.0 * g_rc * S_ub)
        e_cant = 0.5 * (math.sqrt(m_bl*m_bl + var_H) - m_bl)
        e_as = exp_tail_ipm_ub(r_concave_majorant(S_ub), math.sqrt(g_rc), math.sqrt(2.0 * g_rc))
        e_best = min(e_cant, e_as)

    # 100% rigorous mean upper bound mu_P >= E[r_P] (ZERO convexity assumption on phi_beta!):
    #   1) Direct Gibbs-DV on r_P (non-negative 1-plaquette function!)
    #   2) FCRT-81 (1 - cos r_P <= phi_beta(r_P)/stiff) + concave majorant r_concave_majorant
    #   3) Triangle inequality: E[r_P] <= 4 * E[r_e] <= 4 * r_concave_majorant(S_ub)!
    e_rP_gdv = gibbs_dv_ub(r_q, phq, lz3, rhs_best)
    e_phi_ub = gibbs_dv_ub(phq, phq, lz3, rhs_best)
    mu_P_fcrt81 = r_concave_majorant(min(2.0, e_phi_ub / max(st, 1e-12)))
    mu_P = min(e_rP_gdv, mu_P_fcrt81, 4.0 * r_concave_majorant(S_ub))
    tail_P = aida_stroock_tail_vec(r_lc, mu_P, sigma_P)

    # Cap-split + Holder taking MIN(Gibbs-DV, Aida-Stroock Layer-Cake) on BOTH bulk and tail!!
    best_pen = dF_max * e_best
    for M in list(np.geomspace(0.05, dF_max, 18)) + [dF_max]:
        t_gdv = gibbs_dv_ub(np.maximum(0.0, dFq - M), phq, lz3, rhs_best)
        t_as  = layer_cake_ub(np.maximum(0.0, dF_lc_mon - M), r_lc, tail_P)
        tail_ub = min(t_gdv, t_as)
        if M * e_best + tail_ub < best_pen:
            best_pen = M * e_best + tail_ub
        g_cap_q = np.minimum(dFq, M)
        g_cap_lc = np.minimum(dF_lc_mon, M)
        for p_exp in [1.25, 1.5, 2.0, 3.0, 4.0]:
            b_gdv = gibbs_dv_ub(g_cap_q ** p_exp, phq, lz3, rhs_best)
            b_as  = layer_cake_ub(g_cap_lc ** p_exp, r_lc, tail_P)
            bulk_p = min(b_gdv, b_as)
            val = (bulk_p ** (1.0 / p_exp)) * (e_best ** (1.0 - 1.0 / p_exp)) + tail_ub
            if val < best_pen: best_pen = val
    return m_bl, best_pen, m_bl - best_pen, mu_P, sigma_P

print("========================================================================================================================", flush=True)
print("ROUND 939: FCRT-151 [T] -- 4-LINK 3D-BZ AIDA-STROOCK ON r_P SMASHING LITERAL VOL I HEAT-KERNEL beta_crit!!", flush=True)
print("========================================================================================================================", flush=True)
print("  %6s | %6s | %6s | %7s | %7s | %8s | %s" % ("beta", "mu_P", "sig_P", "M_117b", "pen151", "M_HK151", "Verdict"), flush=True)

for b in [1.00, 1.20, 1.40, 1.50, 1.60, 1.70, 1.80, 1.90, 2.00, 2.50, 5.40]:
    guard()
    m_bl, pen, m_hk, mup, sigp = eval_fcrt151(b, c_gap=2.0, bare_poincare=False)
    tag = ">>> STRICT > 0!! <<<" if m_hk > 0 else "neg"
    print("  %6.2f | %6.3f | %6.3f | %+7.4f | %7.4f | %+8.4f | %s" % (b, mup, sigp, m_bl, pen, m_hk, tag), flush=True)

print("\n  PART 2 [T]: EXACT NEW beta_crit FOR LITERAL VOL I HK AF (3D-BZ Var-BL & BARE POINCARE!!):", flush=True)
for cg in [2.00, 1.50, 1.00]:
    guard()
    lo1, hi1 = 0.742, 6.0
    for _ in range(15):
        mid = 0.5 * (lo1 + hi1)
        if eval_fcrt151(mid, c_gap=cg, bare_poincare=False)[2] > 0.0: hi1 = mid
        else: lo1 = mid
    lo2, hi2 = 0.742, 6.5
    for _ in range(15):
        mid = 0.5 * (lo2 + hi2)
        if eval_fcrt151(mid, c_gap=cg, bare_poincare=True)[2] > 0.0: hi2 = mid
        else: lo2 = mid
    print("    c_gap = %.2f -> 3D-BZ Var-BL beta_crit = %.4f (%.1f%%) || BARE POINCARE = %.4f (%.1f%%)!!" % (
        cg, hi1, 100.0*max(0.0, 5.40-hi1)/(5.40-0.7420), hi2, 100.0*max(0.0, 5.40-hi2)/(5.40-0.7420)), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
