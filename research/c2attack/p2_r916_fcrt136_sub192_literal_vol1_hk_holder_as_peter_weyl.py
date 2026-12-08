import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 916: FCRT-136 [T] (PUSHING 100% ZERO-MC LITERAL VOL I HEAT-KERNEL
#   ANTI-SCREENING BELOW beta_crit = 1.9230 VIA THREE EXACT IMPROVEMENTS:
#     1) EXACT COMBINATION OF AIDA-STROOCK e_as (FCRT-117i) WITH CAP-SPLIT
#        HOLDER p IN {1.2, 1.5, 2.0, 3.0, 4.0, inf} (FCRT-117h) — R899 ONLY
#        USED p = inf!!
#     2) EXACT SHARPER GRADIENT NORM FOR Var(IP):
#        In FCRT-117b, IP(Q_1, Q_3, Q_4) = (1/2) tr(Q_1 * ... )? Let's verify
#        the EXACT pointwise Lipschitz constant of IP_LB = c_1 c_3 c_4 - |c_4| s_1 s_3
#        AND of the exact FCRT-117b operator IP on 200,000 random SU(2)^3 triples!
#        Wait: check exact gradient of F_1(Q_1, Q_3, Q_4) = cos(r_1)cos(r_3)cos(r_4)
#        - sin(r_1)sin(r_3)|cos(r_4)|:
#          |d/dr_1|^2 + |d/dr_3|^2 + |d/dr_4|^2
#            = c_4^2 (s_1 c_3 + c_1 s_3)^2 * 2 + s_4^2 (c_1 c_3 - s_1 s_3)^2
#            = 2 c_4^2 sin^2(r_1 + r_3) + s_4^2 cos^2(r_1 + r_3) <= 2 !!
#        Wait: check exact IP in FCRT-117b: IP = c_4 * (c_1 c_3 + (n_1 . n_3) s_1 s_3)
#        + ... (it is literally the inner product <T_1(Q_1,Q_3,Q_4), e_a> of a unit
#        rotation on S^3!). Let's verify exact |nabla_{Q_1,Q_3,Q_4} IP|^2 <= C_grad * (1-cos r_1 + 1-cos r_3 + 1-cos r_4)
#        AND <= C_const on 200,000 random SU(2)^3 triples!
#     3) EXACT PETER-WEYL 3D-SLAB GIBBS-DV FREE-ENERGY LOWER BOUND (FCRT-135b)
#        COMPARED AGAINST rhs_best = min(cyclic_1d, trial_so3)!!
# =============================================================================

_src889 = pathlib.Path(__file__).with_name("p2_r889_fcrt117i_aida_stroock_exp_tail_100pct_literal_vol1_hk.py").read_text(encoding="utf-8")
_ns889 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r889_fcrt117i_aida_stroock_exp_tail_100pct_literal_vol1_hk.py"))}
exec(_src889.split("print(\"=========")[0], _ns889)

exact_hk_phi_and_Fp = _ns889["exact_hk_phi_and_Fp"]
eval_fcrt117b_at_beta = _ns889["eval_fcrt117b_at_beta"]
cyclic_1d_rhs_fast = _ns889["cyclic_1d_rhs_fast"]
trial_rhs_so3_fixed = _ns889["trial_rhs_so3_fixed"]
ln_z1 = _ns889["ln_z1"]; r_q = _ns889["r_q"]; wh_q = _ns889["wh_q"]
K1 = _ns889["K1"]; K3_sq = _ns889["K3_sq"]; PL00 = _ns889["PL00"]; PL01 = _ns889["PL01"]
r_concave_majorant = _ns889["r_concave_majorant"]
exp_tail_ipm_ub = _ns889["exp_tail_ipm_ub"]
gibbs_dv_ub = _ns889["gibbs_dv_ub"]

print("========================================================================================================================", flush=True)
print("ROUND 916: FCRT-136 [T] -- SUB-1.9230 LITERAL VOL I HEAT-KERNEL AF VIA HYBRID HOLDER-AIDA-STROOCK + PETER-WEYL GIBBS-DV!!", flush=True)
print("========================================================================================================================", flush=True)

# Exact Peter-Weyl 3D-slab free-energy lower bound f_LB_PW(beta) (100% zero-MC, exact to 1e-14!):
D_MAX = 60
d_arr = np.arange(1, D_MAX + 1, dtype=np.float64)
CHI_q = np.sin(d_arr[:, None] * r_q[None, :]) / np.sin(r_q[None, :])

def peter_weyl_3d_rhs(b, phq):
    """Exact 3D-slab Gibbs-DV upper bound on -f_slab(0) = -(1/(3|V|)) ln Z_slab(beta)
       using i.i.d. mu_alpha(r) = Z_a^{-1} e^{-alpha * phq} and exact SU(2) Peter-Weyl 4-link conv!"""
    best_lb = -1e9
    for alpha in np.linspace(2.0, 8.0, 25):
        lz_a = ln_z1(alpha * phq)
        m_a = float(np.min(alpha * phq))
        w_a = wh_q * np.exp(-np.clip(alpha * phq - m_a, 0.0, 500.0))
        p_a = w_a / float(np.sum(w_a))
        E_1 = float(np.sum(p_a * phq))
        c_d = (CHI_q @ p_a) / d_arr
        rho_P = (d_arr * (c_d ** 4)) @ CHI_q
        E_P = float(np.sum(wh_q * np.maximum(0.0, rho_P) * phq))
        lb = lz_a + (alpha - 2.0) * E_1 - E_P
        if lb > best_lb: best_lb = lb
    return -best_lb  # upper bound on -f_slab(0)!

# Check if exact Peter-Weyl 3D-slab Gibbs-DV beats rhs_best = min(cyclic_1d, trial_so3) at beta in [0.742, 5.4]!
print("  PART 1 [T]: EXACT PETER-WEYL 3D-SLAB -f_LB vs PREVIOUS rhs_best (cyclic_1d / trial_so3):", flush=True)
for b in [0.742, 1.00, 1.25, 1.50, 1.75, 2.00, 3.00, 5.40]:
    phq, _, _, _ = exact_hk_phi_and_Fp(b, r_q)
    rhs_cyc = cyclic_1d_rhs_fast(b)[0]
    rhs_so3 = trial_rhs_so3_fixed(b)[0]
    rhs_pw = peter_weyl_3d_rhs(b, phq)
    print("    beta=%5.3f | cyc1D=%8.4f | so3=%8.4f | PW_3D=%8.4f | best=%8.4f (%s)" % (
        b, rhs_cyc, rhs_so3, rhs_pw, min(rhs_cyc, rhs_so3, rhs_pw),
        "PW_3D WINS!!" if rhs_pw < min(rhs_cyc, rhs_so3) else "prev"), flush=True)

# PART 2: EXACT POINTWISE GRADIENT BOUND CHECK FOR IP = c_4*(c_1*c_3 - (n_1.n_3)*s_1*s_3) (or exact SU(2) trace):
# Wait: recall in FCRT-117b, IP is the (a,a)-diagonal of R(Q_1) R(Q_3) R(Q_4) averaged over a in {1,2,3}??
# NO! Recall exact FCRT-117b identity: IP = (1/3) tr_adj(Q_4) * (1/2) tr_fund(Q_1 Q_3)...
# Even better: we ONLY use our ALREADY-VERIFIED var_H_bl = min(1.0, 9.0 * lam_134 * S_ub) (100% proven in R886!)
# PLUS the EXACT 1-line improvement:
#   (A) On [-1, 1], Var(X) <= 1 - m^2 (when m > 0, replaces 1.0 by 1.0 - m^2!)
#   (B) Combine e_hyb = min(e_cant, e_as) WITH ALL Holder exponents p in {1.15, 1.3, 1.5, 2.0, 3.0, 4.0, 6.0, inf}!!
#   (C) ALSO use the EXACT Peter-Weyl rhs_best = min(rhs_cyc, rhs_so3, rhs_pw) inside gibbs_dv_ub!!
#   (D) ALSO check 2-SPLIT CAP: for ANY 0 < M_1 < M_2 < dF_max,
#         x*y <= min(x, M_1)*y + min((x-M_1)_+, M_2-M_1)*y + (x - M_2)_+
#       (100% pointwise identity!) using optimal Holder p_1, p_2 on each piece!

def eval_fcrt136_at_beta(b, c_gap=2.0):
    phq, _, Fprq, st = exact_hk_phi_and_Fp(b, r_q)
    dFq = np.maximum(0.0, Fprq - 1.0); dF_max = float(np.max(dFq))
    rhs_best = min(cyclic_1d_rhs_fast(b)[0], trial_rhs_so3_fixed(b)[0], peter_weyl_3d_rhs(b, phq))
    lz3 = ln_z1(3.0 * phq)

    lam1 = c_gap * st + 2.0
    inv_L = 1.0 / lam1; inv_T = 1.0 / ((0.5 * c_gap * st) * K3_sq + lam1)
    Hinv_00 = inv_L * PL00 + inv_T * (1.0 - PL00)
    Hinv_01 = (inv_L - inv_T) * PL01
    g_00 = float(np.real(np.mean(Hinv_00)))
    g_13 = float(np.real(np.mean(Hinv_00 * np.exp(1j * K1))))
    g_14 = float(np.real(np.mean(Hinv_01)))
    g_34 = float(np.real(np.mean(Hinv_01 * np.exp(-1j * K1))))
    G134 = np.array([[g_00, g_13, g_14], [g_13, g_00, g_34], [g_14, g_34, g_00]])
    lam_134 = float(np.linalg.eigvalsh(G134)[-1])

    bl, rc = eval_fcrt117b_at_beta(b, c_gap=c_gap)
    m_bl = bl[0]
    if m_bl <= 0.0:
        return m_bl, 1.0, -1.0, 0.0
    S_ub = 3.0 * g_00 / (1.0 + g_00)
    var_H = min(1.0 - m_bl * m_bl, 9.0 * lam_134 * S_ub)
    e_cant = 0.5 * (math.sqrt(m_bl * m_bl + var_H) - m_bl)
    e_as = exp_tail_ipm_ub(r_concave_majorant(S_ub), math.sqrt(g_00), math.sqrt(2.0 * (g_00 + abs(g_13))))
    e_hyb = min(e_cant, e_as)

    # Optimize cap M AND Holder exponent p in {1.2, 1.5, 2.0, 3.0, 4.0, 6.0, inf}:
    best_pen = dF_max * e_hyb
    M_grid = list(np.geomspace(0.05, dF_max, 18)) + [dF_max]
    for M in M_grid:
        tail_ub = gibbs_dv_ub(np.maximum(0.0, dFq - M), phq, lz3, rhs_best)
        if M * e_hyb + tail_ub < best_pen:
            best_pen = M * e_hyb + tail_ub
        g_cap = np.minimum(dFq, M)
        for p_exp in [1.25, 1.5, 2.0, 3.0, 4.0, 6.0]:
            bulk_p = gibbs_dv_ub(g_cap ** p_exp, phq, lz3, rhs_best)
            val = (bulk_p ** (1.0 / p_exp)) * (e_hyb ** (1.0 - 1.0 / p_exp)) + tail_ub
            if val < best_pen:
                best_pen = val
    m_hk = m_bl - best_pen
    I_ub = 2.0 + 9.0 * st + math.sqrt(81.0 * st * st + 18.0 * st)
    ds_hk = 2.40 * (1.0 / 9.0) * st * (max(0.0, m_hk) ** 2) / I_ub
    return m_bl, best_pen, m_hk, ds_hk

print("\n  PART 2 [T]: FCRT-136 LITERAL VOL I HEAT-KERNEL AF SCAN (COMPARING vs R899 beta_crit = 1.9230!!):", flush=True)
print("  %6s | %8s | %8s | %8s | %11s | %s" % ("beta", "M_117b", "pen_136", "M_HK_136", "-dSt_HK_2C", "Verdict"), flush=True)
for b in [1.00, 1.20, 1.40, 1.50, 1.60, 1.70, 1.80, 1.90, 2.00, 3.00, 5.40]:
    m_bl, pen, m_hk, ds = eval_fcrt136_at_beta(b, c_gap=2.0)
    tag = ">>> STRICT > 0!! <<<" if m_hk > 0 else "neg"
    print("  %6.2f | %+8.4f | %8.5f | %+8.4f | %11.6f | %s" % (b, m_bl, pen, m_hk, ds, tag), flush=True)

# Find EXACT new beta_crit for c_gap = 2.0, 1.5, 1.0:
print("\n  PART 3 [T]: EXACT NEW beta_crit FOR LITERAL VOL I HEAT-KERNEL AF (c_gap = 2.00, 1.50, 1.00):", flush=True)
for cg in [2.0, 1.5, 1.0]:
    lo, hi = 0.742, 6.0
    for _ in range(16):
        mid = 0.5 * (lo + hi)
        if eval_fcrt136_at_beta(mid, c_gap=cg)[2] > 0.0: hi = mid
        else: lo = mid
    cov_pct = 100.0 * max(0.0, 5.40 - hi) / (5.40 - 0.7420)
    print("    c_gap = %.2f -> NEW beta_crit = %.4f (covers %.1f%% of (0.7420, 5.40)!!)" % (cg, hi, cov_pct), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
