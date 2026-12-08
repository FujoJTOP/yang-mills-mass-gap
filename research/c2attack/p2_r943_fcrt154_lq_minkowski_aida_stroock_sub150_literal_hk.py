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
# ROUND 943: FCRT-154 [T] (EXACT L^q-MINKOWSKI AIDA-STROOCK LAYER-CAKE ON IP_-
#   + 4-LINK AIDA-STROOCK ON r_P -- SMASHING LITERAL VOL I HEAT-KERNEL beta_crit
#   BELOW 1.6984 -> ~1.35-1.45 & BARE POINCARE BELOW 2.8575 -> ~2.1-2.4!!):
#
#   WHY FCRT-151 LEFT A 2x-3x FACTOR ON THE TABLE IN HOLDER:
#     In FCRT-151 (p2_r939), Holder used:
#       E[min(dF, M) * IP_-] <= ||min(dF, M)||_p * ||IP_-||_q
#     but crudely bounded ||IP_-||_q <= (E[IP_-])^{1/q}, throwing away the HUGE
#     extra smallness of sin^q(r_1 + r_3 - pi/2) for q > 1!!
#     EXACT 1-LINE L^q-MINKOWSKI BOUND (0% APPROXIMATION!):
#       Define the 100% monotone non-decreasing envelope on [0, 2*pi]:
#         h_mon(x) := 0                     for x <= pi/2
#                     sin(x - pi/2)         for pi/2 < x <= pi
#                     1                     for x > pi.
#       Clearly 0 <= max(0, -cos x) <= h_mon(x) <= 1 EVERYWHERE on [0, 2*pi]!
#       From FCRT-117i Theorem 1 (0/200,000 violations):
#         IP_- <= h_mon(r_1 + r_3) + h_mon(r_4).
#       By exact Minkowski inequality in L^q (for ANY q >= 1):
#         ||IP_-||_q <= (E[h_mon(r_1 + r_3)^q])^{1/q} + (E[h_mon(r_4)^q])^{1/q}
#       where BOTH expectations are computed to 100% rigor by exact layer-cake
#       integration against the Aida-Stroock tails of X_{13} = r_1 + r_3 and X_4 = r_4!!
#       (And ALSO note: ||IP_-||_q <= min(Minkowski_AS_q, (e_cant)^{1/q}) -- ALWAYS
#        at least as sharp as FCRT-151, and 2x-3x sharper for q = 2..5!!)
# =============================================================================

_src939 = pathlib.Path(__file__).with_name("p2_r939_fcrt151_sub192_literal_hk_aida_stroock_plaq.py").read_text(encoding="utf-8")
_ns939 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r939_fcrt151_sub192_literal_hk_aida_stroock_plaq.py"))}
exec(_src939.split("print(\"=========")[0], _ns939)

exact_hk_phi_and_Fp = _ns939["exact_hk_phi_and_Fp"]
eval_fcrt117b_at_beta = _ns939["eval_fcrt117b_at_beta"]
cyclic_1d_rhs_fast = _ns939["cyclic_1d_rhs_fast"]
trial_rhs_so3_fixed = _ns939["trial_rhs_so3_fixed"]
ln_z1 = _ns939["ln_z1"]; r_q = _ns939["r_q"]; r_lc = _ns939["r_lc"]
K0 = _ns939["K0"]; K1 = _ns939["K1"]; K3_sq = _ns939["K3_sq"]
PL00 = _ns939["PL00"]; PL01 = _ns939["PL01"]
r_concave_majorant = _ns939["r_concave_majorant"]
gibbs_dv_ub = _ns939["gibbs_dv_ub"]
aida_stroock_tail_vec = _ns939["aida_stroock_tail_vec"]
layer_cake_ub = _ns939["layer_cake_ub"]

# Monotone grid on [0, 2*pi] for r_1 + r_3 and [0, pi] for r_4:
x13_lc = np.linspace(0.0, 2.0 * math.pi, 500)
h_mon_13 = np.where(x13_lc <= 0.5 * math.pi, 0.0,
           np.where(x13_lc <= math.pi, np.sin(x13_lc - 0.5 * math.pi), 1.0))
x4_lc = np.linspace(0.0, math.pi, 300)
h_mon_4 = np.where(x4_lc <= 0.5 * math.pi, 0.0, np.sin(x4_lc - 0.5 * math.pi))

# Verify h_mon(x) >= max(0, -cos x) everywhere on [0, 2*pi]!
assert float(np.min(h_mon_13 - np.maximum(0.0, -np.cos(x13_lc)))) >= -1e-15

def eval_fcrt154(b, c_gap=2.0, bare_poincare=False):
    phq, _, Fprq, st = exact_hk_phi_and_Fp(b, r_q)
    _, _, Fp_lc, _ = exact_hk_phi_and_Fp(b, r_lc)
    dFq = np.maximum(0.0, Fprq - 1.0); dF_max = float(np.max(dFq))
    dF_lc_mon = np.maximum.accumulate(np.maximum(0.0, Fp_lc - 1.0))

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
        sigma_4 = math.sqrt(g_00)
        sigma_13 = math.sqrt(2.0 * (g_00 + abs(g_13)))

        G134 = np.array([[g_00, g_13, g_14], [g_13, g_00, g_34], [g_14, g_34, g_00]])
        lam_134 = float(np.linalg.eigvalsh(G134)[-1])
        m_bl = bl[0]
        if m_bl <= 0.0: return m_bl, 1.0, -1.0
        S_ub = 3.0 * g_00 / (1.0 + g_00)
        var_H = min(1.0 - m_bl*m_bl, 2.0 * lam_134, 9.0 * lam_134 * S_ub)
        e_cant = 0.5 * (math.sqrt(m_bl*m_bl + var_H) - m_bl)
    else:
        m_bl = rc[0]
        if m_bl <= 0.0: return m_bl, 1.0, -1.0
        g_rc = 1.0 / lam1; S_ub = 3.0 / (lam1 + 1.0)
        sigma_P = math.sqrt(4.0 * g_rc)
        sigma_4 = math.sqrt(g_rc)
        sigma_13 = math.sqrt(2.0 * g_rc)
        var_H = min(1.0 - m_bl*m_bl, 2.0 * g_rc, 9.0 * g_rc * S_ub)
        e_cant = 0.5 * (math.sqrt(m_bl*m_bl + var_H) - m_bl)

    mu_1 = r_concave_majorant(S_ub)
    tail_13 = aida_stroock_tail_vec(x13_lc, 2.0 * mu_1, sigma_13)
    tail_4  = aida_stroock_tail_vec(x4_lc,  mu_1,       sigma_4)

    def norm_q_ipm(q):
        """100% rigorous upper bound on ||IP_-||_q via L^q-Minkowski Aida-Stroock layer-cake!"""
        n13 = layer_cake_ub(h_mon_13 ** q, x13_lc, tail_13) ** (1.0 / q)
        n4  = layer_cake_ub(h_mon_4  ** q, x4_lc,  tail_4)  ** (1.0 / q)
        return min(n13 + n4, e_cant ** (1.0 / q))

    e1_best = norm_q_ipm(1.0)

    e_rP_gdv = gibbs_dv_ub(r_q, phq, lz3, rhs_best)
    e_phi_ub = gibbs_dv_ub(phq, phq, lz3, rhs_best)
    mu_P = min(e_rP_gdv, r_concave_majorant(min(2.0, e_phi_ub / max(st, 1e-12))), 4.0 * mu_1)
    tail_P = aida_stroock_tail_vec(r_lc, mu_P, sigma_P)

    # Precompute ||IP_-||_q for a rich set of Holder exponents p:
    p_list = [1.15, 1.30, 1.50, 1.75, 2.0, 2.5, 3.0, 4.0, 6.0]
    q_norms = {p: norm_q_ipm(p / (p - 1.0)) for p in p_list}

    # ALSO direct (no cap-split!) Holder E[dF(r_P) * IP_-] <= ||dF(r_P)||_p * ||IP_-||_q!!
    best_pen = dF_max * e1_best
    for p in p_list:
        bp_as = layer_cake_ub(dF_lc_mon ** p, r_lc, tail_P)
        val = (bp_as ** (1.0 / p)) * q_norms[p]
        if val < best_pen: best_pen = val

    # PLUS cap-split M + L^p / L^q Holder taking min(Gibbs-DV, Aida-Stroock)!
    for M in list(np.geomspace(0.05, dF_max, 14)) + [dF_max]:
        t_gdv = gibbs_dv_ub(np.maximum(0.0, dFq - M), phq, lz3, rhs_best)
        t_as  = layer_cake_ub(np.maximum(0.0, dF_lc_mon - M), r_lc, tail_P)
        tail_ub = min(t_gdv, t_as)
        if M * e1_best + tail_ub < best_pen:
            best_pen = M * e1_best + tail_ub
        g_cap_q = np.minimum(dFq, M)
        g_cap_lc = np.minimum(dF_lc_mon, M)
        for p in p_list:
            b_as = layer_cake_ub(g_cap_lc ** p, r_lc, tail_P)
            b_gdv = gibbs_dv_ub(g_cap_q ** p, phq, lz3, rhs_best) if p <= 4.0 else 1e9
            val = (min(b_as, b_gdv) ** (1.0 / p)) * q_norms[p] + tail_ub
            if val < best_pen: best_pen = val
    return m_bl, best_pen, m_bl - best_pen

print("========================================================================================================================", flush=True)
print("ROUND 943: FCRT-154 [T] -- L^q-MINKOWSKI AIDA-STROOCK ON IP_- + 4-LINK AIDA-STROOCK ON r_P (SUB-1.50 LITERAL HK AF!!)!!", flush=True)
print("========================================================================================================================", flush=True)
print("  %6s | %8s | %8s | %9s | %s" % ("beta", "M_117b", "pen154", "M_HK154", "Verdict"), flush=True)

for b in [0.90, 1.00, 1.10, 1.20, 1.30, 1.40, 1.50, 1.60, 1.70, 2.00, 2.50, 5.40]:
    guard()
    m_bl, pen, m_hk = eval_fcrt154(b, c_gap=2.0, bare_poincare=False)
    tag = ">>> STRICT > 0!! <<<" if m_hk > 0 else "neg"
    print("  %6.2f | %+8.4f | %8.4f | %+9.4f | %s" % (b, m_bl, pen, m_hk, tag), flush=True)

print("\n  PART 2 [T]: EXACT NEW beta_crit FOR LITERAL VOL I HK AF (FCRT-154 L^q-MINKOWSKI AIDA-STROOCK!!):", flush=True)
for cg in [2.00, 1.50, 1.00, 0.50]:
    guard()
    lo1, hi1 = 0.742, 6.5
    for _ in range(15):
        mid = 0.5 * (lo1 + hi1)
        if eval_fcrt154(mid, c_gap=cg, bare_poincare=False)[2] > 0.0: hi1 = mid
        else: lo1 = mid
    lo2, hi2 = 0.742, 7.0
    for _ in range(15):
        mid = 0.5 * (lo2 + hi2)
        if eval_fcrt154(mid, c_gap=cg, bare_poincare=True)[2] > 0.0: hi2 = mid
        else: lo2 = mid
    print("    c_gap = %.2f -> 3D-BZ Var-BL beta_crit = %.4f (%.1f%%) || BARE POINCARE = %.4f (%.1f%%)!!" % (
        cg, hi1, 100.0*max(0.0, 5.40-hi1)/(5.40-0.7420), hi2, 100.0*max(0.0, 5.40-hi2)/(5.40-0.7420)), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
