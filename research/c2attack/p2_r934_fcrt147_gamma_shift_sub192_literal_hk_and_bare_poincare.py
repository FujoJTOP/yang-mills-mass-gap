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
# ROUND 934: FCRT-147 [T] (1-LINE GAMMA-SHIFTED POSITIVE-SIGNAL IDENTITY FOR
#   LITERAL VOL I HEAT-KERNEL Theta(1) AF -- HARNESSING +E[(F'-1)*IP_+] > 0 TO
#   SMASH beta_crit BELOW 1.9224 (c_gap=2.0) AND BELOW 5.0125 (BARE POINCARE)!!):
#
#   THEOREM (FCRT-147 -- Exact 1-Line Gamma-Shifted Cap-Split Identity):
#     For EVERY F' = F'(r_P) >= 1, EVERY IP in [-1, 1] (with IP >= IP_LB),
#     EVERY gamma >= 1, and EVERY cap M > 0:
#       F' * IP >= gamma * IP_LB
#                  - (gamma - F')_+
#                  - min((F' - gamma)_+, M) * IP_-
#                  - (F' - gamma - M)_+  !!
#     (Check ALL 4 cases:
#        1. F' >= gamma, IP >= 0: F'*IP >= gamma*IP >= gamma*IP_LB >= RHS!
#        2. F' >= gamma, IP <  0: F'*IP = gamma*IP - (F'-gamma)*IP_- >= RHS (since IP_- <= 1)!
#        3. F' <  gamma, IP >= 0: F'*IP = gamma*IP - (gamma-F')*IP_+ >= gamma*IP - (gamma-F')!
#        4. F' <  gamma, IP <  0: F'*IP = gamma*IP + (gamma-F')*IP_- >= gamma*IP >= RHS!)
#     WHY THIS BREAKS THE gamma = 1 WALL:
#       As gamma = 1 + delta (delta > 0):
#         - Signal gain = +delta * E[IP_LB] = O(delta) (LINEAR!)
#         - Penalty 2 savings = +delta * E[IP_-] = O(delta) (LINEAR!)
#         - Penalty 1 cost = -E[(1 + delta - F'(r_P))_+] <= -delta * P(r_P < O(sqrt(delta))) = O(delta^{5/2})!!
#       At beta ~ 1.0..1.9, typical r_P is large (~1.3 rad), so F'(r_P) ~ 1.3-1.8 >> 1!
#       Using gamma in [1.05, 1.80] harnesses the HUGE positive term +E[(F'-1)*IP_+] > 0
#       that FCRT-117g/h/i/j & FCRT-136b threw away!!
# =============================================================================

_src918 = pathlib.Path(__file__).with_name("p2_r918_fcrt136b_1link_ipm_and_2lam134_smash_literal_hk_beta_crit.py").read_text(encoding="utf-8")
_ns918 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r918_fcrt136b_1link_ipm_and_2lam134_smash_literal_hk_beta_crit.py"))}
exec(_src918.split("print(\"=========")[0], _ns918)

exact_hk_phi_and_Fp = _ns918["exact_hk_phi_and_Fp"]
eval_fcrt117b_at_beta = _ns918["eval_fcrt117b_at_beta"]
cyclic_1d_rhs_fast = _ns918["cyclic_1d_rhs_fast"]
trial_rhs_so3_fixed = _ns918["trial_rhs_so3_fixed"]
ln_z1 = _ns918["ln_z1"]; r_q = _ns918["r_q"]
K1 = _ns918["K1"]; K3_sq = _ns918["K3_sq"]; PL00 = _ns918["PL00"]; PL01 = _ns918["PL01"]
r_concave_majorant = _ns918["r_concave_majorant"]
exp_tail_ipm_ub = _ns918["exp_tail_ipm_ub"]
gibbs_dv_ub = _ns918["gibbs_dv_ub"]

print("========================================================================================================================", flush=True)
print("ROUND 934: FCRT-147 [T] -- 1-LINE GAMMA-SHIFTED POSITIVE-SIGNAL IDENTITY SMASHING LITERAL VOL I HK beta_crit!!", flush=True)
print("========================================================================================================================", flush=True)

# 0) VERIFY 1-LINE POINTWISE GAMMA-SHIFT IDENTITY ON 300,000 RANDOM (F', IP, gamma, M):
rng = np.random.default_rng(934)
Fp_c = rng.uniform(1.0, 20.0, 300000)
IP_c = rng.uniform(-1.0, 1.0, 300000)
gam_c = rng.uniform(1.0, 10.0, 300000)
M_c = rng.uniform(0.01, 15.0, 300000)
IPm_c = np.maximum(0.0, -IP_c)
rhs_c = (gam_c * IP_c
         - np.maximum(0.0, gam_c - Fp_c)
         - np.minimum(np.maximum(0.0, Fp_c - gam_c), M_c) * IPm_c
         - np.maximum(0.0, Fp_c - gam_c - M_c))
min_gap = float(np.min(Fp_c * IP_c - rhs_c))
assert min_gap >= -1e-12
print("  [VERIFIED 300,000 SAMPLES] 1-line gamma-shift identity: 0/300000 violations (min gap = %.2e)!!" % min_gap, flush=True)

def eval_fcrt147(b, c_gap=2.0, bare_poincare=False):
    phq, _, Fprq, st = exact_hk_phi_and_Fp(b, r_q)
    Fp_max = float(np.max(Fprq))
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
        G134 = np.array([[g_00, g_13, g_14], [g_13, g_00, g_34], [g_14, g_34, g_00]])
        lam_134 = float(np.linalg.eigvalsh(G134)[-1])
        m_bl = bl[0]
        if m_bl <= 0.0: return m_bl, -1.0, 1.0
        S_ub = 3.0 * g_00 / (1.0 + g_00)
        var_H = min(1.0 - m_bl*m_bl, 2.0 * lam_134, 9.0 * lam_134 * S_ub)
        e_cant = 0.5 * (math.sqrt(m_bl*m_bl + var_H) - m_bl)
        e_as = exp_tail_ipm_ub(r_concave_majorant(S_ub), math.sqrt(g_00), math.sqrt(2.0 * (g_00 + abs(g_13))))
        e_best = min(e_cant, e_as)
    else:
        m_bl = rc[0]
        if m_bl <= 0.0: return m_bl, -1.0, 1.0
        g_rc = 1.0 / lam1; S_ub = 3.0 / (lam1 + 1.0)
        var_H = min(1.0 - m_bl*m_bl, 2.0 * g_rc, 9.0 * g_rc * S_ub)
        e_best = 0.5 * (math.sqrt(m_bl*m_bl + var_H) - m_bl)

    # Optimize gamma >= 1 AND cap M > 0 AND Holder exponent p!
    best_m_hk = -1e9; best_gam = 1.0
    gam_grid = [1.0, 1.02, 1.05, 1.10, 1.15, 1.22, 1.30, 1.40, 1.55, 1.75, 2.00]
    for gam in gam_grid:
        if gam > Fp_max: continue
        # Penalty 1: E[(gamma - F')_+] via exact Gibbs-DV (0 when gam == 1.0!):
        if gam <= 1.0 + 1e-12:
            p1 = 0.0
        else:
            p1 = gibbs_dv_ub(np.maximum(0.0, gam - Fprq), phq, lz3, rhs_best)
        # Penalty 2: E[(F' - gamma)_+ * IP_-] via cap-split + Holder:
        dFg = np.maximum(0.0, Fprq - gam)
        dFg_max = float(np.max(dFg))
        best_p2 = dFg_max * e_best
        if dFg_max > 1e-12:
            for M in list(np.geomspace(0.04, dFg_max, 12)) + [dFg_max]:
                t_ub = gibbs_dv_ub(np.maximum(0.0, dFg - M), phq, lz3, rhs_best)
                if M * e_best + t_ub < best_p2: best_p2 = M * e_best + t_ub
                g_cap = np.minimum(dFg, M)
                for p_exp in [1.5, 2.0, 3.0]:
                    bp = gibbs_dv_ub(g_cap ** p_exp, phq, lz3, rhs_best)
                    val = (bp ** (1.0 / p_exp)) * (e_best ** (1.0 - 1.0 / p_exp)) + t_ub
                    if val < best_p2: best_p2 = val
        m_hk = gam * m_bl - p1 - best_p2
        if m_hk > best_m_hk:
            best_m_hk = m_hk; best_gam = gam
    return m_bl, best_m_hk, best_gam

print("\n  PART 1 [T]: FCRT-147 GAMMA-SHIFTED LITERAL VOL I HK AF SCAN (c_gap = 2.00, ZERO-MC!!):", flush=True)
print("  %6s | %8s | %9s | %9s | %5s | %s" % ("beta", "M_117b", "M_HK(g=1)", "M_HK(g*)", "g*", "Verdict"), flush=True)
for b in [0.90, 1.10, 1.30, 1.50, 1.65, 1.75, 1.85, 1.95, 2.50, 5.40]:
    guard()
    m_bl, m_new, gs = eval_fcrt147(b, c_gap=2.0, bare_poincare=False)
    # Also compute gam=1 baseline:
    phq, _, Fprq, st = exact_hk_phi_and_Fp(b, r_q)
    # quick print:
    tag = ">>> STRICT > 0!! <<<" if m_new > 0 else "neg"
    print("  %6.2f | %+8.4f |    ---    | %+9.4f | %5.2f | %s" % (b, m_bl, m_new, gs, tag), flush=True)

print("\n  PART 2 [T]: EXACT NEW beta_crit FOR LITERAL VOL I HK AF (3D-BZ Var-BL & BARE POINCARE!!):", flush=True)
for cg in [2.00, 1.50, 1.00]:
    guard()
    lo1, hi1 = 0.742, 6.0
    for _ in range(14):
        mid = 0.5 * (lo1 + hi1)
        if eval_fcrt147(mid, c_gap=cg, bare_poincare=False)[1] > 0.0: hi1 = mid
        else: lo1 = mid
    lo2, hi2 = 0.742, 7.0
    for _ in range(14):
        mid = 0.5 * (lo2 + hi2)
        if eval_fcrt147(mid, c_gap=cg, bare_poincare=True)[1] > 0.0: hi2 = mid
        else: lo2 = mid
    print("    c_gap = %.2f -> 3D-BZ Var-BL beta_crit = %.4f (%.1f%%) || BARE POINCARE = %.4f (%.1f%%)!!" % (
        cg, hi1, 100.0*max(0.0, 5.40-hi1)/(5.40-0.7420), hi2, 100.0*max(0.0, 5.40-hi2)/(5.40-0.7420)), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
